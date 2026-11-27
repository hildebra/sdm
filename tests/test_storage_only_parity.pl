#!/usr/bin/env perl
# Compare ordinary and 97% storage outputs, including IDs, qualities and normal seeds.
#
# Uses the shared 1,000-pair mixed-quality fixture. No variant-retention flags are
# implied by identity. --observe records differences for a historical executable.
#
# Usage: perl tests/test_storage_only_parity.pl /path/to/sdm [--output DIR] [--observe]
#        [--threads N [N ...]] [--case NAME ...]
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Digest::SHA qw(sha256_hex);
use File::Basename qw(basename);
use File::Path qw(make_path);
use File::Spec;
use Getopt::Long qw(:config no_ignore_case permute);
use PyRandom;
use SdmTest qw(read_text read_bytes write_text splitlines fasta_records make_tempdir resolve_path);
use DerepParityFixture qw(:all);

$| = 1;

my $PROG = basename($0);
my $USAGE = "usage: $PROG [-h] [--output OUTPUT] [--observe] [--threads THREADS [THREADS ...]] [--case CASE]\n"
    . "       [binary]\n";
my $HELP = <<'END';

Compare ordinary and 97% storage outputs, including IDs, qualities and normal seeds.

Uses the shared 1,000-pair mixed-quality fixture. No variant-retention flags are
implied by identity. --observe records differences for a historical executable.

positional arguments:
  binary

options:
  -h, --help            show this help message and exit
  --output OUTPUT
  --observe
  --threads THREADS [THREADS ...]
  --case CASE
END

sub usage_error { print STDERR $USAGE, "$PROG: error: $_[0]\n"; exit 2; }

sub none_subscript { die "TypeError: 'NoneType' object is not subscriptable\n" }

# text.split(separator)[0]
sub before { my ($text, $separator) = @_; my $i = index($text, $separator); return $i < 0 ? $text : substr($text, 0, $i); }

sub replace_all { my ($text, $old, $new) = @_; $text =~ s/\Q$old\E/$new/g; return $text; }

# Path.suffix of a file name.
sub suffix {
    my ($name) = @_;
    my $i = rindex($name, '.');
    return 0 < $i && $i < length($name) - 1 ? substr($name, $i) : '';
}

# Directory entries (files and directories) whose names match $pattern, by name.
sub entries {
    my ($folder, $pattern) = @_;
    opendir(my $dir, $folder) or die "Cannot list $folder: $!\n";
    my @names = sort grep { $_ ne '.' && $_ ne '..' && /$pattern/ } readdir $dir;
    closedir $dir;
    return @names;
}

# Four-line FASTQ as [name without '@', sequence, quality].
sub fq {
    my ($path) = @_;
    my @lines = splitlines(read_text($path));
    @lines % 4 == 0 or fail($path);
    my @result;
    for (my $i = 0; $i < @lines; $i += 4) {
        my ($name, $sequence, $plus, $quality) = @lines[$i .. $i + 3];
        ($name =~ /^@/ && $plus =~ /^\+/ && length $sequence == length $quality) or fail($path);
        push @result, [substr($name, 1), $sequence, $quality];
    }
    return @result;
}

# File name => [record count, canonical sorted records] of the 'derep*' outputs.
sub snapshot {
    my ($folder, $fmt) = @_;
    my %result;
    for my $name (entries($folder, qr/^derep/s)) {
        my $path = "$folder/$name";
        my $suffix = suffix($name);
        next if $suffix eq '.log' || $suffix eq '.json';
        my @value;
        if ($suffix eq '.map') {
            # IDs and every sample entry are retained; only row/column order is irrelevant.
            @value = map {
                my @fields = split /\t/, $_, -1;
                join "\0", $fields[0] // '', sort @fields[1 .. $#fields]
            } splitlines(read_text($path));
        } elsif ($name =~ /\.hq\.fq\z/ || $fmt eq 'fq') {
            @value = map { join "\0", @$_ } fq($path);
        } else {
            @value = map { join "\0", @$_ } fasta_records($path);
        }
        $result{$name} = [scalar @value, join "\x01", sort @value];
    }
    return \%result;
}

sub same_state_value {
    my ($x, $y) = @_;
    return !defined $y if !defined $x;
    return defined $y && $x->[0] == $y->[0] && $x->[1] eq $y->[1];
}

sub run {
    my ($binary, $folder, $name, $args) = @_;
    my @command = ($binary, @$args);
    my ($code, $stdout, $stderr) = run_timeout(\@command, timeout => 120);
    write_text("$folder/$name.command.json", json_dumps([map { json_str($_) } @command], 2) . "\n");
    write_text("$folder/$name.console.log", $stdout . $stderr);
    $code == 0 or fail('(' . json_dumps([map { json_str($_) } @command]) . ', '
        . json_dumps(json_str(length $stderr > 3000 ? substr($stderr, -3000) : $stderr)) . ')');
    return @command;
}

sub prepare {
    my ($root) = @_;
    my ($settings) = create_fixture($root, 1, 1);
    my $rng = PyRandom->new(2026091523);
    my %raw;
    for my $sample (0, 1) {
        my @first = fq("$root/S$sample.1.fq");
        my @second = fq("$root/S$sample.2.fq");
        my @output = ([], []);
        my $unmergeable = join '', map { $rng->choice('ACGT') } 1 .. 230;
        my $pairs = @first < @second ? @first : @second;
        for my $i (0 .. $pairs - 1) {
            my @pair;
            my @mates = ($first[$i], $second[$i]);
            for my $mate (0, 1) {
                my ($name, $seq, $quality) = @{ $mates[$mate] };
                # Variable observed qualities, with a unique strong observation
                # in each family/subgroup, avoiding accidental ID ties here.
                die "ValueError: min() arg is an empty sequence\n" if $quality eq '';
                my ($lowest) = sort { $a <=> $b } map { ord } split //, $quality;
                if ($lowest >= 53) {
                    my $ending = '_0/' . ($mate + 1);
                    my $q = substr($name, -length $ending) eq $ending ? 50 : 30 + $rng->randrange(10);
                    $quality = join '', map { chr(33 + $q - ($_ % 3)) } 0 .. length($seq) - 1;
                }
                if ($mate == 1 && index($name, '_fr1first_') >= 0 && index($name, '_both_') >= 0) {
                    # Same R1, a distinct R2-only full-fragment variant.
                    my $pos = 23;
                    $seq = substr($seq, 0, $pos) . other_base(substr($seq, $pos, 1)) . tail_from($seq, $pos + 1);
                }
                if ($mate == 1 && index($name, '_fsplit_b_') >= 0) {
                    # Different overlap offset inside a shared capped search key.
                    ($seq, $quality) = (substr($seq, 0, 20) . tail_from($seq, 40),
                        substr($quality, 0, 20) . tail_from($quality, 40));
                }
                if (index($name, '_fzero_') >= 0) {
                    my $copy = py_int(before(substr($name, rindex($name, '_') + 1), '/'));
                    $seq = substr($seq, 0, 20) . $unmergeable if $mate == 1 && $copy < 19;
                    $quality = chr(33 + ($copy == 19 ? 60 : $copy == 0 ? 40 : 30 + $copy % 5)) x length $seq;
                }
                push @pair, [$name, $seq, $quality];
                push @{ $output[$mate] }, "\@$name\n$seq\n+\n$quality\n";
            }
            $raw{join "\0", $pair[0][1], $pair[0][2], tail_from($pair[1][1], 20), tail_from($pair[1][2], 20)} = 1;
        }
        write_text("$root/S$sample.$_.fq", join('', @{ $output[$_ - 1] })) for 1, 2;
    }
    my @rows = splitlines(read_text("$root/input.map"));
    write_text("$root/runs.map", $rows[0] . "\tSequencingRun\n"
        . join("\n", map { $rows[$_] . "\trun" . ($_ - 1) } 1 .. $#rows) . "\n");
    return ($settings, \%raw);
}

sub validate_parents {
    my ($folder, $raw, $fmt) = @_;
    my @first = fq("$folder/derep.1.hq.fq");
    my @second = fq("$folder/derep.2.hq.fq");
    @first == @second or fail();
    my %headers;
    my $norm = sub { (my $name = before($_[0], ';size=')) =~ s{/[12]$}{}; return $name; };
    for my $i (0 .. $#first) {
        my ($a, $b) = ($first[$i], $second[$i]);
        $raw->{join "\0", $a->[1], $a->[2], $b->[1], $b->[2]}
            or fail('HQ bases/qualities no longer belong to one full observed pair');
        $norm->($a->[0]) eq $norm->($b->[0]) or fail('HQ mate IDs are unlinked');
        index($a->[0], '.sub') < 0 or fail('Storage-only mode exported variant candidates');
        !exists $headers{ $a->[0] } or fail('Duplicate representative HQ ID');
        $headers{ $a->[0] } = 1;
    }
    my @rows = map { [split /\t/, $_, -1] } grep { !/^#/ } splitlines(read_text("$folder/derep.map"));
    my %ids = map { (($_->[0] // '') => 1) } @rows;
    py_equal(\%headers, \%ids) or fail('HQ parents and map IDs differ');
    my %counts;
    for my $row (@rows) {
        my $sum = 0;
        for my $entry (grep { index($_, ':') >= 0 } @$row[1 .. $#$row]) { $sum += py_int((split /:/, $entry, -1)[1]); }
        $counts{ $row->[0] // '' } = $sum;
    }
    my %emitted;
    for my $name (entries($folder, qr/^derep.*\.fna/s)) {
        my $path = "$folder/$name";
        my @records = $fmt eq 'fa' ? map { [substr($_->[0], 1), $_->[1]] } fasta_records($path)
            : map { [$_->[0], $_->[1]] } fq($path);
        for my $record (@records) {
            !exists $emitted{ $record->[0] } or fail('Parent emitted in more than one output partition');
            $record->[0] =~ /;size=(\d+);/ or none_subscript();
            $emitted{ $record->[0] } = py_int($1);
        }
    }
    py_equal(\%emitted, \%counts) or fail('Main + merged + rest records do not partition map abundance');
    my $total = 0;
    $total += $_ for values %counts;
    return $total;
}

sub seed {
    my ($binary, $folder, $config, $threads, $merge) = @_;
    my $out = "$folder/seed";
    mkdir $out or die "FileExistsError: [Errno 17] File exists: '$out'\n";
    my @parents = fq("$folder/derep.1.hq.fq");
    my (%targets, @families, @assignments);
    for my $parent (@parents) {
        my ($name, $seq) = @$parent;
        my ($family) = $name =~ /_f([^_]+)_/ or none_subscript();
        if (!exists $targets{$family}) {
            $targets{$family} = ['OTU' . scalar(@families), $seq];
            push @families, $family;
        }
        my $target = $targets{$family};
        my $length = length $seq;
        # PAF query IDs are ordinary parent IDs, without any coarse membership.
        push @assignments, "$name\t$length\t0\t$length\t+\t$target->[0]\t$length\t0\t$length\t$length\t$length\t60\n";
    }
    write_text("$out/assign.paf", join '', @assignments);
    write_text("$out/fallback.fna", join '', map { ">$targets{$_}[0]\n$targets{$_}[1]\n" } @families);
    my @command = run($binary, $out, 'seed', ['-i_fastq', "$folder/derep.1.hq.fq,$folder/derep.2.hq.fq",
        '-paired', 2, '-options', $config, '-sample_sep', '___', '-threads', $threads,
        '-i_qual_offset', 33, '-o_qual_offset', 33, '-merge_pairs_seed', $merge,
        '-optimalRead2Cluster', "$out/assign.paf", '-OTU_fallback', "$out/fallback.fna",
        '-derep_map', "$folder/derep.map", '-o_fastq', "$out/OTU.1.fq,$out/OTU.2.fq",
        '-otu_matrix', "$out/matrix.tsv", '-log', "$out/stats.log"]);
    (!grep { $_ eq '-seedSubclusters' } @command) or fail();
    my %wanted = map { $_ => 1 } qw(matrix.tsv stats.log assign.paf fallback.fna);
    my %outputs = map { ($_ => replace_all(read_text("$out/$_"), $folder, '<run>')) }
        grep { /^OTU\./ || $wanted{$_} } entries($out, qr/./s);
    return ([map { replace_all($_, $folder, '<run>') } @command], \%outputs);
}

sub main {
    my (%args, @threads, @cases_wanted);
    {
        local $SIG{__WARN__} = sub { (my $message = $_[0]) =~ s/\n\z//; usage_error(lcfirst $message); };
        GetOptions(\%args, 'output=s', 'observe', 'threads=i{1,}' => \@threads, 'case=s' => \@cases_wanted,
            'help|h') or usage_error('invalid arguments');
    }
    if ($args{help}) { print $USAGE, $HELP; exit 0; }
    usage_error('unrecognized arguments: ' . join(' ', @ARGV[1 .. $#ARGV])) if @ARGV > 1;
    @threads = (1, 4, 12) unless @threads;
    my $observe = $args{observe} ? 1 : 0;
    my $binary = resolve_path(File::Spec->canonpath($ARGV[0] // './sdm'));
    my $root;
    if (defined $args{output}) {
        $root = File::Spec->canonpath($args{output});
        die "FileExistsError: [Errno 17] File exists: '$root'\n" if -e $root;
        make_path($root);
    } else {
        $root = make_tempdir('sdm-storage-parity-');
    }
    my ($settings, $raw) = prepare($root);
    # name, cap, truncate, quality trim, preprocessing merge, R1-only search, per-run
    my @cases = (['capped-r1', 200, -1, 0, 0, 1, 0], ['capped-merged', 200, -1, 0, 1, 0, 0],
        ['merged-output-r1-search', 200, -1, 0, 1, 1, 0],
        ['prefix-r1', -1, -1, 0, 0, 1, 0], ['prefix-merged', -1, -1, 0, 1, 0, 0],
        ['trimmed-r1', 200, 200, 25, 0, 1, 0], ['trimmed-merged', 200, 200, 25, 1, 0, 0],
        ['runs-merged', 200, -1, 0, 1, 0, 1]);
    my (@results, %across_threads);
    for my $case (@cases) {
        my ($name, $cap, $truncate, $trim, $merge, $r1, $per_run) = @$case;
        next if @cases_wanted && !grep { $_ eq $name } @cases_wanted;
        my $cfg = copy_settings($settings);
        set_setting($cfg, TruncateSequenceLength => $truncate);
        set_setting($cfg, TrimWindowThreshhold => $trim);
        set_setting($cfg, TrimWindowWidth => 20);
        set_setting($cfg, '*minAvgQuality' => 8) if $name eq 'capped-r1';
        my $config = "$root/$name.options";
        write_text($config, options_text($cfg));
        for my $fmt ('fa', 'fq') {
            for my $threads (@threads) {
                my (@pair, @seeds, @commands, $total);
                for my $identity ('100', '97') {
                    my $folder = "$root/$name-$fmt-${threads}t-$identity";
                    mkdir $folder or die "FileExistsError: [Errno 17] File exists: '$folder'\n";
                    my @command = run($binary, $folder, 'primary', ['-i_path', $root,
                        '-map', "$root/" . ($per_run ? 'runs.map' : 'input.map'),
                        '-options', $config, '-paired', 2, '-i_qual_offset', 33, '-o_qual_offset', 33,
                        '-sample_sep', '___', '-threads', $threads, '-threadIO', 0, '-derepPerSR', $per_run,
                        '-o_dereplicate', "$folder/derep.fna", '-derep_format', $fmt, '-derepIdentity', $identity,
                        '-derepStoreQuals', 0, '-derepStoreDiffs', 0, '-derepCoarseClusters', 0, '-derepReassign', 0,
                        '-min_derep_copies', '40', '-derep_reserve', 1, '-derepSrchLen', $cap,
                        '-merge_pairs_derep', $merge, '-merge_pairs_filter', $merge, '-merge_pairs_demulti', $merge,
                        ($r1 ? ('-noSearchWithMerge', 1) : ()), '-5PR2cut', 20,
                        '-o_fna', "$folder/filtered.1.fna,$folder/filtered.2.fna",
                        '-o_fna2', "$folder/filtered.1.add.fna,$folder/filtered.2.add.fna", '-log', "$folder/filter.log"]);
                    my $console = read_text("$folder/primary.console.log");
                    if (!$observe) {
                        my $policy = $r1 ? 'R1 only' : 'merged when available';
                        index($console, "Dereplication search policy: $policy") >= 0 or fail();
                        $console =~ /Dereplication key sources: ([\d,]+) merged/ or none_subscript();
                        (comma_int($1) > 0 ? 1 : 0) == ($merge && !$r1 ? 1 : 0)
                            or fail('Fixture used the wrong search source');
                    }
                    $total = validate_parents($folder, $raw, $fmt);
                    my $state = snapshot($folder, $fmt);
                    (grep { $state->{$_}[0] } grep { /\.rest\z/ } keys %$state)
                        or fail('Fixture lacks below-cutoff parents');
                    (grep { $state->{$_}[0] } grep { /\.map\z/ } keys %$state) or fail();
                    push @pair, $state;
                    push @commands, [map { replace_all($_, $folder, '<run>') } @command];
                    push @seeds, [seed($binary, $folder, $config, $threads, $name eq 'capped-r1' ? 0 : 1)];
                }
                my %files = map { $_ => 1 } keys %{ $pair[0] }, keys %{ $pair[1] };
                my @differing = grep { !same_state_value($pair[0]{$_}, $pair[1]{$_}) } sort keys %files;
                my %seed_files = map { $_ => 1 } keys %{ $seeds[0][1] }, keys %{ $seeds[1][1] };
                my @seed_diff = grep { !py_equal($seeds[0][1]{$_}, $seeds[1][1]{$_}) } sort keys %seed_files;
                py_equal($seeds[0][0], $seeds[1][0]) or fail('Coarse storage changed the normal seed command');
                for my $command (@commands) {
                    my ($index) = grep { $command->[$_] eq '-derepIdentity' } 0 .. $#$command;
                    die "ValueError: '-derepIdentity' is not in list\n" unless defined $index;
                    $command->[$index + 1] = '<identity>';
                }
                py_equal($commands[0], $commands[1]) or fail('Preprocessing comparison changed another option');
                my %thread_differences;
                my @identities = ('100', '97');
                for my $i (0, 1) {
                    my ($identity, $state) = ($identities[$i], $pair[$i]);
                    my $baseline = $across_threads{"$name\0$fmt\0$identity"} //= $state;
                    $thread_differences{$identity} = [grep {
                        die "KeyError: '$_'\n" unless exists $baseline->{$_};
                        !same_state_value($state->{$_}, $baseline->{$_})
                    } sort keys %$state];
                }
                my $row = json_obj(case => json_str($name), format => json_str($fmt), threads => $threads,
                    map_total => $total, output_differences => [map { json_str($_) } @differing],
                    seed_differences => [map { json_str($_) } @seed_diff],
                    thread_differences => json_obj(map { ($_ => [map { json_str($_) } @{ $thread_differences{$_} }]) }
                        @identities));
                push @results, $row;
                print json_dumps($row), "\n";
                if (!$observe) {
                    (!@differing && !@seed_diff) or fail(json_dumps($row));
                    (!grep { @$_ } values %thread_differences) or fail(json_dumps($row));
                }
            }
        }
    }
    write_text("$root/results.json", json_dumps(json_obj(binary => json_str($binary),
        sha256 => json_str(sha256_hex(read_bytes($binary))), fragments => 1000, runs => \@results), 2) . "\n");
    print 'Completed ' . scalar(@results) . " ordinary/97% comparisons; artifacts: $root\n";
}

eval { main(); 1 } or do { print STDERR $@; exit 1; };
