#!/usr/bin/env perl
# Audit four dereplication configurations on 1,000 mixed-quality read pairs.
#
# Conservation and retained-100/coarse agreement are required. Only the documented empty-mate exclusion may differ
# from ordinary R1 counts. Use --observe for historical binaries, or --complete-mates --require-parity to
# require full abundance parity on a fixture without that exclusion.
#
# Usage: perl tests/test_derep_behavior_parity.pl /path/to/sdm [--output DIR] [--identity 97]
#        [--consensus-errors] [--main-format fa|fq] [--require-parity] [--observe] [--complete-mates]
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Digest::SHA qw(sha256_hex);
use File::Basename qw(basename);
use File::Path qw(make_path);
use File::Spec;
use Getopt::Long qw(:config no_ignore_case permute);
use SdmTest qw(read_text read_bytes write_text splitlines fasta_records quality_fastq make_tempdir resolve_path);
use DerepAudit qw(audit audit_records);
use DerepParityFixture qw(:all);

$| = 1;

my $PROG = basename($0);
my $USAGE = "usage: $PROG [-h] [--output OUTPUT] [--identity IDENTITY] [--consensus-errors]\n"
    . "       [--main-format {fa,fq}] [--require-parity] [--observe] [--complete-mates] [binary]\n";
my $HELP = <<'END';

Audit four dereplication configurations on 1,000 mixed-quality read pairs.

Conservation and retained-100/coarse agreement are required. Only the documented empty-mate exclusion may differ
from ordinary R1 counts. Use --observe for historical binaries, or --complete-mates --require-parity to
require full abundance parity on a fixture without that exclusion.

positional arguments:
  binary

options:
  -h, --help            show this help message and exit
  --output OUTPUT       Fresh directory for commands, fixtures and results
  --identity IDENTITY
  --consensus-errors    Introduce R1-only overlap errors that merging can correct
  --main-format {fa,fq}
  --require-parity
  --observe             Report historical admission gaps without enforcing the fixes
  --complete-mates      Keep the 40 otherwise empty R2 mates
END

sub usage_error { print STDERR $USAGE, "$PROG: error: $_[0]\n"; exit 2; }

my @SUFFIXES = ('.fna', '.merg.fna', '.fna.rest');
my @ADMISSION = qw(high mid failed unmatched deferred published);
my @FILTERING = ('Reads processed', 'Rejected', 'Accepted (high quality)', 'Accepted (mid quality)',
    'Reads trimmed at the end');

sub sum { my $total = 0; $total += $_ for @_; return $total; }

# int(header.split(';size=')[1].split(';')[0])
sub header_size {
    my ($header) = @_;
    my @parts = split /;size=/, $header, -1;
    die "IndexError: list index out of range ($header)\n" unless @parts > 1;
    return py_int((split /;/, $parts[1], -1)[0]);
}

# text.split(separator)[0]
sub before { my ($text, $separator) = @_; my $i = index($text, $separator); return $i < 0 ? $text : substr($text, 0, $i); }

sub none_subscript { die "TypeError: 'NoneType' object is not subscriptable\n" }

# Python float() of a decimal string.
sub py_float {
    my ($text) = @_;
    die "ValueError: could not convert string to float: '$text'\n"
        unless $text =~ /\A\s*[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\s*\z/;
    return 0 + $text;
}

sub ordered { my ($hash, $order) = @_; return json_obj(map { ($_ => $hash->{$_}) } @$order); }

# A results.json run row in the key order of the Python dict.
sub row_json {
    my ($row) = @_;
    my @pairs = (profile => $row->{profile}, cap => $row->{cap}, threads => $row->{threads}, mode => $row->{mode},
        map_total => $row->{map_total}, samples => ordered($row->{samples}, $row->{samples_order}),
        categories => ordered($row->{categories}, $row->{categories_order}),
        outputs => ordered($row->{outputs}, \@SUFFIXES), recovered => $row->{recovered},
        passing => $row->{passing}, rest => $row->{rest});
    push @pairs, admission => ordered($row->{admission}, \@ADMISSION) if $row->{admission};
    push @pairs, hq_lengths => json_obj(map { ($_ + 1 => ordered(@{ $row->{hq_lengths}[$_] })) } 0, 1),
        filtering => json_obj(map { ($_ => json_str($row->{filtering}{$_})) } @FILTERING),
        search_groups => $row->{search_groups};
    push @pairs, coarse_work => ordered($row->{coarse_work}, [qw(exact_hits queries candidates rejected)])
        if $row->{coarse_work};
    push @pairs, retained_pairs => $row->{retained_pairs} if exists $row->{retained_pairs};
    push @pairs, hq_sha256 => json_str($row->{hq_sha256}) if exists $row->{hq_sha256};
    return json_obj(@pairs);
}

sub main {
    my %args = (identity => '97', 'main-format' => 'fa');
    {
        local $SIG{__WARN__} = sub { (my $message = $_[0]) =~ s/\n\z//; usage_error(lcfirst $message); };
        GetOptions(\%args, 'output=s', 'identity=s', 'consensus-errors', 'main-format=s', 'require-parity',
            'observe', 'complete-mates', 'help|h') or usage_error('invalid arguments');
    }
    if ($args{help}) { print $USAGE, $HELP; exit 0; }
    usage_error("argument --main-format: invalid choice: '$args{'main-format'}' (choose from 'fa', 'fq')")
        unless $args{'main-format'} eq 'fa' || $args{'main-format'} eq 'fq';
    usage_error('unrecognized arguments: ' . join(' ', @ARGV[1 .. $#ARGV])) if @ARGV > 1;
    my ($observe, $complete_mates, $consensus_errors) = map { $args{$_} ? 1 : 0 } qw(observe complete-mates
        consensus-errors);
    my $main_format = $args{'main-format'};
    my $binary = resolve_path(File::Spec->canonpath($ARGV[0] // './sdm'));
    my $root;
    if (defined $args{output}) {
        $root = File::Spec->rel2abs(File::Spec->canonpath($args{output}));
        die "FileExistsError: [Errno 17] File exists: '$root'\n" if -e $root;
        make_path($root);
        $root = resolve_path($root);
    } else {
        $root = make_tempdir('sdm-derep-parity-');
    }
    my ($settings, $raw_mates, $raw_pairs) = create_fixture($root, $complete_mates, $consensus_errors);
    my @mode_options = (
        [ordinary_merged => ['-merge_pairs_derep', '1', '-merge_pairs_filter', '1', '-merge_pairs_demulti', '1']],
        [ordinary_r1 => ['-merge_pairs_derep', '0', '-merge_pairs_filter', '0', '-merge_pairs_demulti', '0',
            '-noSearchWithMerge', '1']],
        [retained_100 => ['-merge_pairs_derep', '0', '-merge_pairs_filter', '0', '-merge_pairs_demulti', '0',
            '-derepStoreQuals', '1', '-derepIdentity', '100']],
        [retained_coarse => ['-merge_pairs_derep', '0', '-merge_pairs_filter', '0', '-merge_pairs_demulti', '0',
            '-derepStoreQuals', '1', '-derepIdentity', $args{identity}]]);
    my @results;
    my %parent_sequences;
    my @admitted;
    for my $profile_spec (['capped', 200, -1, 0], ['prefix', -1, -1, 0], ['trimmed', 200, 200, 25],
        ['alternate', 200, -1, 0]) {
        my ($profile, $cap, $truncate, $trim) = @$profile_spec;
        set_setting($settings, '*minAvgQuality' => 8) if $profile eq 'alternate';
        set_setting($settings, TruncateSequenceLength => $truncate);
        set_setting($settings, TrimWindowThreshhold => $trim);
        set_setting($settings, TrimWindowWidth => 20);
        my $config = "$root/$profile.options";
        write_text($config, options_text($settings));
        for my $threads (1, 4, 12) {
            for my $mode_spec (@mode_options) {
                my ($mode, $options) = @$mode_spec;
                my $folder = "$root/${profile}_${threads}_$mode";
                mkdir $folder or -d $folder or die "Cannot create $folder: $!\n";
                my @command = ($binary, '-i_path', $root, '-map', "$root/input.map", '-options', $config,
                    '-paired', '2', '-o_dereplicate', "$folder/derep.fna",
                    '-o_fna', "$folder/filtered.1.fna,$folder/filtered.2.fna",
                    '-o_fna2', "$folder/filtered.1.add.fna,$folder/filtered.2.add.fna", '-threads', "$threads",
                    '-threadIO', '0', '-derep_format', $main_format, '-derepSrchLen', "$cap", '-min_derep_copies', '40',
                    '-derep_reserve', '1', '-sample_sep', '___', '-5PR2cut', '20', '-log', "$folder/filter.log",
                    @$options);
                my ($code, $stdout, $stderr) = run_timeout(\@command, timeout => 120);
                write_text("$folder/command.json", json_dumps([map { json_str($_) } @command], 2) . "\n");
                write_text("$folder/console.log", $stdout . $stderr);
                $code == 0 or fail("('$mode', '" . (length $stderr > 2000 ? substr($stderr, -2000) : $stderr) . "')");
                my (%counts, @counts_order, %categories, @categories_order, %mapids, @mapids_order);
                for my $line (splitlines(read_text("$folder/derep.map"))) {
                    next if $line =~ /^#/;
                    my ($header, @entries) = split /\t/, $line, -1;
                    $header //= '';
                    my (%per, @per_order);
                    for my $entry (grep { index($_, ':') >= 0 } @entries) {
                        my @pair = split /:/, $entry, -1;
                        die "ValueError: too many values to unpack ($entry)\n" unless @pair == 2;
                        my ($key, $value) = (py_int($pair[0]), py_int($pair[1]));
                        push @per_order, $key unless exists $per{$key};
                        $per{$key} = $value;
                    }
                    my $total = sum(map { $per{$_} } @per_order);
                    push @mapids_order, $header unless exists $mapids{$header};
                    $mapids{$header} = $total;
                    my ($family) = $header =~ /_f([^_]+)_/ or none_subscript();
                    push @categories_order, $family unless exists $categories{$family};
                    $categories{$family} += $total;
                    for my $key (@per_order) {
                        push @counts_order, $key unless exists $counts{$key};
                        $counts{$key} += $per{$key};
                    }
                }
                my (%outputs, %seen, %sequences);
                for my $suffix (@SUFFIXES) {
                    my $path = "$folder/derep$suffix";
                    my @records;
                    if (-e $path) {
                        @records = $main_format eq 'fa' ? fasta_records($path)
                            : map { [">$_->[0]", $_->[1]] } quality_fastq($path);
                    }
                    $outputs{$suffix} = sum(map { header_size($_->[0]) } @records);
                    my @kept = sort { $a->[0] cmp $b->[0] || $a->[1] <=> $b->[1] }
                        map { [$_->[1], header_size($_->[0])] }
                        grep { $complete_mates || index($_->[0], '_fzero_') < 0 } @records;
                    $sequences{$suffix} = [map { "$_->[0]\t$_->[1]" } @kept];
                    for my $record (@records) {
                        my $h = $record->[0];
                        (exists $mapids{substr($h, 1)} && !exists $seen{$h}) or fail();
                        $seen{$h} = 1;
                    }
                }
                $parent_sequences{"$profile\0$threads\0$mode"} = \%sequences;
                keys %seen == keys %mapids or fail("('$mode', " . scalar(keys %seen) . ', ' . scalar(keys %mapids) . ')');
                sum(values %outputs) == sum(values %counts) or fail();
                my $filt = read_text("$folder/filter.log");
                my $recovered = $filt =~ /Low-quality reads recovered \(dereplication\):\s*([\d,]+)/ ? comma_int($1) : undef;
                my %row = (profile => $profile, cap => $cap, threads => $threads, mode => $mode,
                    map_total => sum(values %counts), samples => \%counts, samples_order => \@counts_order,
                    categories => \%categories, categories_order => \@categories_order, outputs => \%outputs,
                    recovered => $recovered);
                my $check = audit("$folder/derep.fna");
                ($check->{map_total} == $row{map_total}
                    && $check->{passing} == sum(map { $outputs{$_} } grep { $_ ne '.fna.rest' } @SUFFIXES)) or fail();
                $row{passing} = $check->{passing};
                $row{rest} = $check->{rest};
                if ($stderr =~ /Dereplication admission before prefix recovery: ([\d,]+) high-quality R1; ([\d,]+) mid-quality R1; ([\d,]+) failed R1; ([\d,]+) unmatched; ([\d,]+) deferred; ([\d,]+) published/) {
                    @admitted = map { comma_int($_) } ($1, $2, $3, $4, $5, $6);
                    my $recovered_prefix = $stderr =~ /(?:Prefix|Exact-key) matching: ([\d,]+) non-passing/
                        ? comma_int($1) : 0;
                    sum(@admitted[0 .. 2]) + $recovered_prefix == $row{map_total}
                        or fail('Final admission ledger disagrees with map');
                    my ($queries) = $stderr =~ /Search sequence length:.*total over ([\d,]+) reads/ or none_subscript();
                    sum(@admitted) == comma_int($queries) or fail('Admission outcomes do not partition submitted reads');
                    $row{admission} = { map { ($ADMISSION[$_] => $admitted[$_]) } 0 .. $#ADMISSION };
                } elsif (!$observe) {
                    fail('Missing finalized admission diagnostics');
                }
                if (!$observe) {
                    for my $mate (1, 2) {
                        for my $record (quality_fastq("$folder/derep.$mate.hq.fq", 1)) {
                            $raw_mates->[$mate - 1]{"$record->[1]\0$record->[2]"}
                                or fail('HQ output lost full observed bases or qualities');
                        }
                    }
                }
                $row{hq_lengths} = [];
                for my $mate (1, 2) {
                    my (%lengths, @order);
                    for my $record (audit_records("$folder/derep.$mate.hq.fq")) {
                        push @order, $record->[1] unless exists $lengths{$record->[1]};
                        $lengths{$record->[1]}++;
                    }
                    push @{ $row{hq_lengths} }, [\%lengths, \@order];
                }
                if (!$observe) {
                    my $summary = commify($row{map_total}) . ' total in map; ' . commify($row{passing}) . ' passing; '
                        . commify($row{rest}) . ' in rest';
                    index($stderr, $summary) >= 0 or fail();
                }
                for my $name (@FILTERING) {
                    $filt =~ /\Q$name\E:\s*(.*)/ or none_subscript();
                    $row{filtering}{$name} = $1;
                }
                $row{search_groups} = $stderr =~ /Coarse search groups: ([\d,]+);/ ? comma_int($1) : undef;
                if ($mode =~ /^retained/) {
                    $stderr =~ /Coarse exact reuse: ([\d,]+) of ([\d,]+) queries; ([\d,]+) candidate searches/
                        or die "AttributeError: 'NoneType' object has no attribute 'groups'\n";
                    my ($exact_hits, $queries, $candidates) = map { comma_int($_) } ($1, $2, $3);
                    my $rejected = $stderr =~ /Coarse admission shortcut: ([\d,]+)/ ? comma_int($1) : 0;
                    $queries == $exact_hits + $candidates + $rejected or fail();
                    $row{coarse_work} = { exact_hits => $exact_hits, queries => $queries, candidates => $candidates,
                        rejected => $rejected };
                    if (!$observe) {
                        $rejected == $row{admission}{unmatched} or fail('Shortcut changed exact-parent admission');
                        $queries == sum(@admitted[0 .. 3]) or fail('Deferred reads unexpectedly entered coarse search');
                    }
                    my @r1 = quality_fastq("$folder/derep.1.hq.fq");
                    my @r2 = quality_fastq("$folder/derep.2.hq.fq");
                    @r1 == @r2 or fail();
                    my %observed;
                    for my $i (0 .. $#r1) {
                        my ($a, $b) = ($r1[$i], $r2[$i]);
                        ($a->[0] eq $b->[0] && $a->[3] == $b->[3] && $a->[1] ne '' && $b->[1] ne '') or fail();
                        if (!$observe) {
                            $raw_pairs->{join "\0", $a->[1], $a->[2], $b->[1], $b->[2]}
                                or fail('HQ mates no longer belong to one full observation');
                        }
                        my $name = before($a->[0], ';size=');
                        my $sub = rindex($name, '.sub');
                        $name = substr($name, 0, $sub) if $sub >= 0;
                        $observed{$name} += $a->[3];
                    }
                    my %expected;
                    $expected{ before($_, ';size=') } = $mapids{$_} for @mapids_order;
                    counter_equal(\%observed, \%expected) or fail();
                    $row{retained_pairs} = scalar @r1;
                    # Equal-scoring copies may supply different source IDs under scheduling.
                    # Compare linked sequences, observed qualities and counts; validate IDs above.
                    my @linked = sort {
                        $a->[0] cmp $b->[0] || $a->[1] cmp $b->[1] || $a->[2] <=> $b->[2]
                            || $a->[3] cmp $b->[3] || $a->[4] cmp $b->[4] || $a->[5] <=> $b->[5]
                    } map { [@{ $r1[$_] }[1 .. 3], @{ $r2[$_] }[1 .. 3]] } 0 .. $#r1;
                    my $text = json_dumps([map {
                        [[json_str($_->[0]), json_str($_->[1]), $_->[2]], [json_str($_->[3]), json_str($_->[4]), $_->[5]]]
                    } @linked]);
                    $row{hq_sha256} = sha256_hex($text);
                    if (!$observe) {
                        index($stderr, 'Retention exclusions: ' . ($complete_mates ? 0 : 40) . ' pairs with empty R2') >= 0
                            or fail();
                    }
                }
                push @results, \%row;
                printf "%-7s %2dt %-17s map=%4d passing=%4d rest=%3d\n", $profile, $threads, $mode, $row{map_total},
                    $row{passing}, $row{rest};
            }
        }
    }
    # Counts must be independent of scheduling as well as internal identity.
    my %by_profile_mode;
    for my $row (@results) {
        my $baseline = $by_profile_mode{"$row->{profile}\0$row->{mode}"} //= $row;
        for my $field (qw(map_total passing rest samples categories)) {
            py_equal($row->{$field}, $baseline->{$field})
                or fail("Thread count changed ('$row->{profile}', '$row->{mode}'): $field");
        }
    }
    my @gaps;
    for (my $i = 0; $i < @results; $i += 4) {
        my ($merged, $ordinary, $exact, $coarse) = @results[$i .. $i + 3];
        (!grep { !py_equal($_->{filtering}, $ordinary->{filtering}) } $merged, $exact, $coarse)
            or fail('Filtering outcomes changed');
        for my $field (qw(map_total samples categories outputs retained_pairs hq_sha256)) {
            die "KeyError: '$field'\n" unless exists $exact->{$field} && exists $coarse->{$field};
            py_equal($exact->{$field}, $coarse->{$field}) or fail("Internal coarse grouping changed $field");
        }
        if ($consensus_errors && grep { $ordinary->{profile} eq $_ } qw(capped trimmed alternate)) {
            $merged->{passing} > $ordinary->{passing}
                or fail('Merged consensus did not repair the overlap error families');
        }
        if (!$observe) {
            my %expected = %{ $ordinary->{categories} };
            delete $expected{zero} unless $complete_mates;
            py_equal($exact->{categories}, \%expected)
                or fail("('$exact->{profile}', 'Unexpected retention admission difference', "
                    . json_dumps(\%expected) . ', ' . json_dumps($exact->{categories}) . ')');
            $ordinary->{passing} == $exact->{passing} or fail('Retention changed minimum-copy decisions');
            py_equal($parent_sequences{"$ordinary->{profile}\0$ordinary->{threads}\0ordinary_r1"},
                $parent_sequences{"$exact->{profile}\0$exact->{threads}\0retained_100"})
                or fail('Retention changed representative sequences or counts');
        }
        if ($exact->{threads} == 1 && py_float($args{identity}) <= 97) {
            die "TypeError: '<' not supported between instances of 'NoneType' and 'int'\n"
                unless defined $coarse->{search_groups} && defined $exact->{search_groups};
            $coarse->{search_groups} < $exact->{search_groups} or fail('Fixture did not exercise approximate grouping');
        }
        if (grep { !py_equal($ordinary->{$_}, $exact->{$_}) } qw(map_total passing rest categories)) {
            push @gaps, json_obj(profile => $exact->{profile}, threads => $exact->{threads},
                map_difference => $ordinary->{map_total} - $exact->{map_total},
                passing_difference => $ordinary->{passing} - $exact->{passing},
                rest_difference => $ordinary->{rest} - $exact->{rest});
        }
    }
    my $report = json_obj(binary => json_str($binary), sha256 => json_str(sha256_hex(read_bytes($binary))),
        input_fragments => 1000, samples => 2, consensus_errors => json_bool($consensus_errors),
        complete_mates => json_bool($complete_mates), main_format => json_str($main_format),
        runs => [map { row_json($_) } @results], ordinary_retention_gaps => \@gaps);
    write_text("$root/results.json", json_dumps($report, 2) . "\n");
    print 'PASS count reconciliation and retained identity comparison; ' . scalar(@gaps) . " ordinary/retention gaps\n";
    print "Inputs, commands, logs and results: $root\n";
    if ($args{'require-parity'}) { !@gaps or fail('Ordinary/retained behavior differs; see results.json'); }
}

eval { main(); 1 } or do { print STDERR $@; exit 1; };
