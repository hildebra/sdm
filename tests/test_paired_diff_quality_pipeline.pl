#!/usr/bin/env perl
# Validate exact paired variants and selected fragment qualities through real FASTQ IO.
#
# Usage: perl tests/test_paired_diff_quality_pipeline.pl /path/to/sdm
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Glob qw(bsd_glob);
use File::Path qw(remove_tree);
use List::Util qw(max min sum0);
use DiffQuality qw(fasta);
use PyRandom;
use SdmTest qw(:all);

$| = 1;

sub fail { die 'AssertionError' . (@_ && length $_[0] ? ": $_[0]" : '') . "\n" }

# Python int() of a decimal string.
sub py_int {
    my ($text) = @_;
    die "ValueError: invalid literal for int() with base 10: '" . ($text // '') . "'\n"
        unless defined $text && $text =~ /\A\s*[+-]?\d+(?:_\d+)*\s*\z/;
    (my $digits = $text) =~ tr/_ \t\n\r\f\x0b//d;
    return 0 + $digits;
}

# Counter equality (Python 3.10+: missing and zero counts are equal).
sub counter_eq {
    my ($x, $y) = @_;
    for my $key (keys %$x, keys %$y) { return 0 unless ($x->{$key} // 0) == ($y->{$key} // 0); }
    return 1;
}

# Counter(keys) as a hash reference.
sub tally {
    my %counts;
    $counts{$_}++ for @_;
    return \%counts;
}

# Hash key of a tuple of strings and numbers (undef = None).
sub tuple_key { return join "\x00", map { defined $_ ? "=$_" : '~' } @_ }

# Hash key of a (R1, R2) sequence pair.
sub pair_key { return "$_[0][0]\t$_[0][1]" }

# Equal FASTQ abundances (both None or the same number).
sub same_count {
    my ($x, $y) = @_;
    return defined $x ? defined $y && $x == $y : !defined $y;
}

# next(b for b in 'ACGT' if b != base)
sub other_base {
    my ($base) = @_;
    for my $candidate (qw(A C G T)) { return $candidate if $candidate ne $base; }
    die "StopIteration\n";
}

# int(header.split(';size=')[1].split(';')[0])
sub size_of {
    my ($header) = @_;
    my @parts = split /;size=/, $header, -1;
    @parts > 1 or die "IndexError: list index out of range ($header)\n";
    return py_int((split /;/, $parts[1], -1)[0]);
}

# name.rsplit('.sub', 1)[0]
sub parent_of {
    my ($name) = @_;
    my $at = rindex($name, '.sub');
    return $at < 0 ? $name : substr($name, 0, $at);
}

sub map_total {
    my ($path) = @_;
    my $total = 0;
    for my $line (splitlines(read_text($path))) {
        next if $line =~ /^#/;
        my @entries = split /\t/, $line, -1;
        for my $entry (@entries[1 .. $#entries]) {
            next if index($entry, ':') < 0;
            $total += py_int((split /:/, $entry, -1)[1]);
        }
    }
    return $total;
}

sub no_subcluster_fastq {
    my ($stem) = @_;
    my @matches = bsd_glob("$stem.subclusters*.fq");
    return !@matches;
}

# Only record order may differ; retain IDs, counts, sequences and qualities.
#
# Comparing multisets also catches duplicate records that a set or a total
# abundance check would hide. Diagnose ID-only differences separately without
# accepting them as equal files.
sub assert_identity_output_equivalence {
    my ($exact_stem, $coarse_stem) = @_;
    my @differences;
    for my $spec (['.fna', 'fasta'], ['.fna.rest', 'fasta'], ['.1.hq.fq', 'fastq'], ['.2.hq.fq', 'fastq']) {
        my ($suffix, $reader) = @$spec;
        my $read = $reader eq 'fastq' ? sub { quality_fastq($_[0], 1) } : \&fasta;
        my @exact = $read->("$exact_stem$suffix");
        my @coarse = $read->("$coarse_stem$suffix");
        if (counter_eq(tally(map { tuple_key(@$_) } @exact), tally(map { tuple_key(@$_) } @coarse))) {
            print "PASS identity equivalence $suffix: " . scalar(@exact) . " records\n";
            next;
        }
        my $content = $reader eq 'fastq'
            ? sub { tuple_key(@{ $_[0] }[1 .. 3]) }  # sequence, quality, abundance
            : sub { tuple_key($_[0][1], size_of($_[0][0])) };
        my $same_content = counter_eq(tally(map { $content->($_) } @exact), tally(map { $content->($_) } @coarse));
        my $difference = $same_content ? 'read content/counts match but identifiers differ' : 'read content or abundances differ';
        push @differences, "$suffix: 100% has " . scalar(@exact) . ' records; 97% has ' . scalar(@coarse)
            . " records; $difference";
    }
    my $exact_map = tally(splitlines(read_text("$exact_stem.map")));
    my $coarse_map = tally(splitlines(read_text("$coarse_stem.map")));
    push @differences, '.map: exact dereplicate sample abundances or identifiers differ'
        unless counter_eq($exact_map, $coarse_map);
    !@differences or fail("100% versus 97% output equivalence failed:\n" . join("\n", @differences));
}

# 1,000 fragments: 250 nearby R1 keys, repeats, divergent R2s and tails.
#
# Abundances span both sides of the copy cutoff. Each seed winner has a
# uniquely better observed quality, so worker scheduling cannot choose a tied
# read ID. Compare whole records, then check independent input-derived truth.
sub thousand_pair_equivalence {
    my ($root, $inputs, $run) = @_;
    my $rng = PyRandom->new(2026091407);
    my @observations;
    for my $family (0 .. 49) {
        my $length = (200, 201, 220, 254, 255)[$family % 5];
        my $first = $rng->choices('ACGT', $length);
        my $second = $rng->choices('ACGT', 230);
        my @copies = (1, 2, 3, 4, 10);
        for my $variant (0 .. $#copies) {
            my $copies = $copies[$variant];
            my $r1 = $variant == 0 ? $first : substr($first, 0, 30 + $variant)
                . other_base(substr($first, 30 + $variant, 1)) . substr($first, 31 + $variant);
            for my $copy (0 .. $copies - 1) {
                my $pair = [$r1, $second];
                if ($copy >= max(1, int($copies / 2))) {
                    # An identical effective R1 must reuse its dereplicate even
                    # though the second mate falls well outside 97% identity.
                    my $r2 = join '', map { $_ < 20 ? other_base(substr($second, $_, 1)) : substr($second, $_, 1) }
                        0 .. length($second) - 1;
                    my $tail = $length == 200 ? $r1 : substr($r1, 0, -1) . other_base(substr($r1, -1));
                    $pair = [$tail, $r2];
                }
                my $quality = 10 + 3 * $copy;
                push @observations, [$pair, $quality];
            }
        }
    }
    @observations == 1000 or fail();
    $rng->shuffle(\@observations);
    for my $mate (0, 1) {
        write_text($inputs->[$mate], join('', map {
            my ($pair, $quality) = @{ $observations[$_] };
            "\@equivalence$_/" . ($mate + 1) . "\n$pair->[$mate]\n+\n" . (chr(33 + $quality) x length $pair->[$mate]) . "\n"
        } 0 .. $#observations));
    }
    my $expected = tally(map { pair_key($_->[0]) } @observations);
    my %best_quality;
    for my $observation (@observations) {
        my $k = pair_key($observation->[0]);
        $best_quality{$k} = $observation->[1] if !exists $best_quality{$k} || $observation->[1] > $best_quality{$k};
    }
    keys %$expected == 450 or fail();
    for my $cap (200, -1) {
        my $key = sub { $cap > 0 ? substr($_[0][0], 0, $cap) : $_[0][0] };
        my $counts = tally(map { $key->($_->[0]) } @observations);
        my %winners;
        for my $observation (@observations) {
            my ($pair, $quality) = @$observation;
            my $k = $key->($pair);
            $winners{$k} = [$pair, $quality] if !exists $winners{$k} || $quality > $winners{$k}[1];
        }
        for my $retain (0, 1) {
            my $baseline = "$root/equivalence-100-$cap-$retain";
            my @common = ('-derepSrchLen', $cap, '-derepStoreQuals', $retain,
                          '-min_derep_copies', '3', '-suppressOutput', '3');
            my $process = $run->($baseline, '-threads', '1', '-derepIdentity', '100', @common);
            $process->{returncode} == 0 or fail($process->{stderr});
            for my $threads (1, 4, 12) {
                my $name = "equivalence-97-$cap-$retain-$threads";
                my $stem = "$root/$name";
                $process = $run->($stem, '-threads', $threads, '-derepIdentity', '97', @common);
                $process->{returncode} == 0 or fail($process->{stderr});
                assert_identity_output_equivalence($baseline, $stem);
                my @first = quality_fastq("$stem.1.hq.fq");
                my @second = quality_fastq("$stem.2.hq.fq", !$retain);
                @first == @second && @second == ($retain ? keys %$expected : keys %$counts) or fail();
                my %actual;
                for my $i (0 .. min($#first, $#second)) {
                    my ($a, $b) = ($first[$i], $second[$i]);
                    if ($retain) {
                        $a->[0] eq $b->[0] && same_count($a->[3], $b->[3]) or fail('Unsynchronized paired FASTQ');
                    } else {
                        (my $mate_name = $b->[0]) =~ s{/2\z}{};
                        index($a->[0], $mate_name) >= 0 or fail('Representative mates came from different fragments');
                    }
                    my $pair = [$a->[1], $b->[1]];
                    $actual{pair_key($pair)} += $a->[3];
                    my $lookup = $retain ? pair_key($pair) : $key->($pair);
                    exists(($retain ? \%best_quality : \%winners)->{$lookup}) or die "KeyError: '$lookup'\n";
                    my $quality = $retain ? $best_quality{$lookup} : $winners{$lookup}[1];
                    $a->[2] eq chr(33 + $quality) x length $pair->[0] && $b->[2] eq chr(33 + $quality) x length $pair->[1]
                        or fail();
                }
                my $truth = $retain ? $expected : { map { pair_key($winners{$_}[0]) => $counts->{$_} } keys %$counts };
                counter_eq(\%actual, $truth) && sum0(values %actual) == 1000 or fail('Lost or double-counted fragments');
                for my $spec (['.fna', 1], ['.fna.rest', 0]) {
                    my ($suffix, $passing) = @$spec;
                    my $observed = tally(map { tuple_key($_->[1], size_of($_->[0])) } fasta("$stem$suffix"));
                    my $cutoff_truth = tally(map { tuple_key($winners{$_}[0][0], $counts->{$_}) }
                                             grep { ($counts->{$_} >= 3 ? 1 : 0) == $passing } keys %$counts);
                    counter_eq($observed, $cutoff_truth) or fail('Wrong exact R1 seed or abundance cutoff');
                }
                no_subcluster_fastq($stem) or fail();
                if ($threads == 1) {
                    my ($groups) = $process->{stderr}
                        =~ /Coarse search groups: ([\d,]+); output exact (?:R1|search-key) dereplicates/;
                    defined $groups && py_int($groups =~ tr/,//dr) < keys %$counts
                        or fail('Fixture did not exercise coarse grouping');
                }
                print "PASS 1,000 paired fragments: cap=$cap, retention=$retain, threads=$threads; "
                    . scalar(keys %$counts) . ' exact R1 dereplicates, ' . scalar(@first) . " synchronized FASTQ pairs\n";
            }
        }
    }
}

sub main {
    my ($binary) = @_;
    $binary = resolve_path($binary);
    my $rng = PyRandom->new(2026091504);
    my @templates = map { [$rng->choices('ACGT', 230), $rng->choices('ACGT', 260)] } 1 .. 12;
    my @pairs;
    for my $i (0 .. 239) {
        my ($first, $second) = @{ $templates[$i % 12] };
        # Many exact R1 repeats; variants differ solely in R2, including length.
        $first = substr($first, 0, 200 + ($i % 3) * 10);
        my @second = split //, substr($second, 0, 210 + ($i % 5) * 10);
        for (1 .. 1 + $i % 4) {
            my $p = $rng->randrange(scalar @second);
            my $old = $second[$p];
            $second[$p] = $rng->choice([grep { $_ ne $old } qw(A C G T)]);
        }
        push @pairs, [$first, join('', @second)];
    }
    my @observations;
    for my $pair (@pairs) {
        for my $q ([10, 20], [30, 40], [20, 30]) {
            # chr(33 + q + p % 5 - 2) for each position p of each mate
            my @qualities = map {
                my ($length, $quality) = (length $pair->[$_], $q->[$_]);
                my $period = join '', map { chr(33 + $quality + $_ - 2) } 0 .. 4;
                substr($period x (int($length / 5) + 1), 0, $length);
            } 0, 1;
            push @observations, [$pair, \@qualities, $q->[0]];
        }
    }
    $rng->shuffle(\@observations);
    my $expected = tally(map { pair_key($_->[0]) } @observations);
    my %winners = map { pair_key($_->[0]) => $_->[1] } grep { $_->[2] == 30 } @observations;
    my $root = make_tempdir('sdm-paired-diff-cli-');
    my $ok = eval {
        my @inputs = map { "$root/reads.$_.fq" } 1, 2;
        for my $mate (0, 1) {
            write_text($inputs[$mate], join('', map {
                my ($pair, $quality) = @{ $observations[$_] };
                "\@fragment$_/" . ($mate + 1) . "\n$pair->[$mate]\n+\n$quality->[$mate]\n"
            } 0 .. $#observations));
        }
        my @settings = (minSeqLength => 50, maxSeqLength => 500, minAvgQuality => 0,
                        QualWindowThreshhold => 0, TrimWindowThreshhold => 0,
                        maxAccumulatedError => -1, BinErrorModelAlpha => -1,
                        maxAmbiguousNT => 0, maxHomonucleotide => 0, trimHomonucleotide => 0,
                        TruncateSequenceLength => -1, fastqVersion => 1, derepStoreQuals => 1);
        my $config = "$root/options.txt";
        write_text($config, join('', map { "$settings[2 * $_]\t$settings[2 * $_ + 1]\n" } 0 .. @settings / 2 - 1));
        my $mapping = "$root/map.tsv";
        write_text($mapping, "#SampleID\tfastqFile\nS0\t$inputs[0],$inputs[1]\n");
        my $run = sub {
            my ($stem, @extra) = @_;
            my @args = ($binary, '-i_fastq', join(',', @inputs), '-paired', '2',
                        '-map', $mapping, '-options', $config, '-o_dereplicate', "$stem.fna",
                        '-o_fastq', "$stem.1.fq,$stem.2.fq",
                        '-threadIO', '0', '-derep_reserve', '1', '-log', "$stem.log", @extra);
            my ($code, $stdout, $stderr) = run_cmd(\@args, cwd => $root, merge => 0);
            s/\r\n?/\n/g for $stdout, $stderr;
            return { returncode => $code, stdout => $stdout, stderr => $stderr };
        };
        for my $case ([97, 0, 1, -1, 0], [99, 0, 1, -1, 1],
                      [100, 0, 1, -1, 0], [97, 1, 1, -1, 1], [97, 1, 4, 100, 0],
                      [97, 0, 4, -1, 0], [97, 0, 12, 100, 1]) {
            my ($identity, $reassign, $threads, $cap, $binary_output) = @$case;
            my $stem = "$root/out-$identity-$reassign-$threads";
            my $process = $run->($stem, '-threads', $threads, '-derepIdentity', $identity,
                                 '-derepReassign', $reassign, '-derepSrchLen', $cap,
                                 '-derepStoreDiffs', $binary_output, '-derepSubclusterFasta', $binary_output);
            $process->{returncode} == 0 or fail($process->{stderr});
            my @r1 = quality_fastq("$stem.1.hq.fq");
            my @r2 = quality_fastq("$stem.2.hq.fq");
            @r1 == @r2 && @r2 == keys %$expected or fail();
            my %actual;
            for my $i (0 .. min($#r1, $#r2)) {
                my ($a, $b) = ($r1[$i], $r2[$i]);
                $a->[0] eq $b->[0] && same_count($a->[3], $b->[3]) or fail('Mate names/counts are not synchronized');
                my $pair = pair_key([$a->[1], $b->[1]]);
                $actual{$pair} += $a->[3];
                exists $winners{$pair} or die "KeyError: '$pair'\n";
                $a->[2] eq $winners{$pair}[0] && $b->[2] eq $winners{$pair}[1]
                    or fail('Qualities do not match the selected source fragment');
            }
            counter_eq(\%actual, $expected) or fail('Pair identities or fragment counts differ');
            if (!$reassign) {
                my %parents;
                for my $record (@r1) {
                    my $key = $cap > 0 ? substr($record->[1], 0, $cap) : $record->[1];
                    my $parent = parent_of($record->[0]);
                    $parents{$key} = $parent unless exists $parents{$key};
                    $parents{$key} eq $parent or fail('An exact R1 key was split across parent dereplicates');
                }
            }

            map_total("$stem.map") == @observations or fail('Counted mates rather than fragments');
            no_subcluster_fastq($stem) or fail('Unexpected separate subcluster FASTQ');
            (-e "$stem.diff" ? 1 : 0) == ($binary_output ? 1 : 0) or fail();
            if ($binary_output) {
                substr(read_bytes("$stem.diff"), 0, 8) eq 'SDMDIFF3' or fail();
                my @fa1 = fasta("$stem.subclusters.1.fna");
                my @fa2 = fasta("$stem.subclusters.2.fna");
                my $same = sub {
                    my ($records, $fastq) = @_;
                    return 0 unless @$records == @$fastq;
                    for my $i (0 .. $#$records) {
                        return 0 unless $records->[$i][0] eq $fastq->[$i][0] && $records->[$i][1] eq $fastq->[$i][1];
                    }
                    return 1;
                };
                $same->(\@fa1, \@r1) && $same->(\@fa2, \@r2) or fail();
            }
            print "PASS paired: $identity% reassign=$reassign threads=$threads cap=$cap: "
                . scalar(keys %actual) . ' exact pairs / ' . sum0(values %actual) . " fragments, selected source qualities\n";
        }
        # One shared FASTQ output includes the original anchor, its better
        # replacement, and a singleton parent below the abundance cutoff.
        my $anchor = [map { substr($_, 0, 200) } @{ $templates[0] }];
        my $variant = [map { substr($_, 0, 31) . other_base(substr($_, 31, 1)) . substr($_, 32) } @$anchor];
        my $singleton = [map { substr($_, 0, 200) } @{ $templates[1] }];
        my @mixed = (([$anchor, 20]) x 2, ([$variant, 40]) x 3, [$singleton, 30]);
        for my $mate (0, 1) {
            write_text($inputs[$mate], join('', map {
                my ($pair, $quality) = @{ $mixed[$_] };
                "\@mixed$_/" . ($mate + 1) . "\n$pair->[$mate]\n+\n" . (chr(33 + $quality) x 200) . "\n"
            } 0 .. $#mixed));
        }
        my $stem = "$root/all-dereplicates";
        my $process = $run->($stem, '-threads', '1', '-derepIdentity', '97', '-derepSrchLen', '200',
                             '-min_derep_copies', '2', '-suppressOutput', '3');
        $process->{returncode} == 0 or fail($process->{stderr});
        my @first = quality_fastq("$stem.1.hq.fq");
        my @second = quality_fastq("$stem.2.hq.fq");
        @first == @second && @second == 3 or fail('Anchor, representative, and singleton must each appear once');
        my (%actual, %parents, %parent_totals);
        my %qualities = map { pair_key($_->[0]) => chr(33 + $_->[1]) x 200 } @mixed;
        for my $i (0 .. min($#first, $#second)) {
            my ($a, $b) = ($first[$i], $second[$i]);
            $a->[0] eq $b->[0] && same_count($a->[3], $b->[3]) or fail('Mixed output lost mate synchronization');
            my $pair = pair_key([$a->[1], $b->[1]]);
            $actual{$pair} += $a->[3];
            $a->[2] eq $b->[2] && $b->[2] eq ($qualities{$pair} // die "KeyError: '$pair'\n")
                or fail('Mixed output changed the selected pair qualities');
            $parents{$pair} = parent_of($a->[0]);
            $parent_totals{$parents{$pair}} += $a->[3];
        }
        counter_eq(\%actual, { pair_key($anchor) => 2, pair_key($variant) => 3, pair_key($singleton) => 1 })
            or fail('Omitted or duplicated exact dereplicates');
        keys %{ tally(values %parents) } == 3 or fail('Nearby R1 dereplicates must retain separate output parents');
        my %expected_totals;
        for my $spec ([$anchor, 2], [$variant, 3], [$singleton, 1]) {
            my $k = pair_key($spec->[0]);
            exists $parents{$k} or die "KeyError: '$k'\n";
            $expected_totals{$parents{$k}} = $spec->[1];
        }
        counter_eq(\%parent_totals, \%expected_totals) or fail();
        my @main_records = fasta("$stem.fna");
        my @rest_records = fasta("$stem.fna.rest");
        counter_eq(tally(map { $_->[1] } @main_records), tally($anchor->[0], $variant->[0]))
            or fail('Both exact R1 dereplicates must pass');
        @rest_records == 1 && $rest_records[0][1] eq $singleton->[0] or fail('Singleton must be below the parent cutoff');
        no_subcluster_fastq($stem) or fail('Separate subread FASTQ was emitted');
        !-e "$stem.diff" or fail('Unified FASTQ must not require binary export');
        print "PASS unified HQ FASTQ: anchor, selected representative, and below-cutoff singleton; 3 exact pairs / 6 fragments\n";
        for my $flag ('-merge_pairs_derep', '-merge_pairs_filter', '-merge_pairs_demulti') {
            my $failed = $run->("$root/invalid$flag", '-threads', '1', $flag, '1');
            $failed->{returncode} != 0 && index($failed->{stderr}, 'unmerged') >= 0 or fail($failed->{stderr});
        }
        # The same six observations were just run at 97% above. Change only
        # identity, retaining the same caps, quality retention, and copy cutoff.
        # Both near R1 variants must pass the cutoff separately at either identity.
        my $exact_stem = "$root/all-dereplicates-100";
        $process = $run->($exact_stem, '-threads', '1', '-derepIdentity', '100', '-derepSrchLen', '200',
                          '-min_derep_copies', '2', '-suppressOutput', '3');
        $process->{returncode} == 0 or fail($process->{stderr});
        assert_identity_output_equivalence($exact_stem, $stem);
        thousand_pair_equivalence($root, \@inputs, $run);
        1;
    };
    my $error = $@;
    remove_tree($root);
    die $error unless $ok;
    print "Paired diffDNA pipeline checks passed\n";
}

eval { main($ARGV[0] // './sdm'); 1 } or do { print STDERR $@; exit 1; };
