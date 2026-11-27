#!/usr/bin/env perl
# Full FASTQ pipeline checks for selected single-end diffDNA qualities.
#
# Rough ONT-like fixture: ~1,500 bp, 1% substitutions, variable terminal length,
# homopolymer insertion/deletion stress, and repeated observations with Q10/20/30
# profiles. The error and quality generators are intentionally independent.
# Usage: perl tests/test_diff_quality_pipeline.pl /path/to/sdm
#
# The FASTQ reader of this suite is SdmTest::quality_fastq; retained_fastq_paths
# lives in tests/lib/DiffQuality.pm.
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Glob qw(bsd_glob);
use File::Path qw(remove_tree);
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
    for my $key (keys %$x) { return 0 unless ($x->{$key} // 0) == ($y->{$key} // 0); }
    for my $key (keys %$y) { return 0 unless ($x->{$key} // 0) == ($y->{$key} // 0); }
    return 1;
}

# Number of paths matching a glob pattern (no whitespace splitting).
sub glob_count {
    my @matches = bsd_glob($_[0]);
    return scalar @matches;
}

# subprocess.run(..., text=True, capture_output=True): run_cmd with separate stderr.
sub run_text {
    my ($command, %options) = @_;
    return run_cmd($command, %options, merge => 0);
}

# Sum of the sample:count entries of a dereplicate .map file.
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

sub main {
    my ($binary) = @_;
    $binary = resolve_path($binary);
    my $rng = PyRandom->new(2026091307);
    my @templates;
    for (1 .. 12) {
        my $sequence = $rng->choices('ACGT', 1600);
        push @templates, substr($sequence, 0, 450) . 'AAAAAA' . substr($sequence, 456);
    }
    my @observations;
    for my $i (0 .. 599) {
        my @sequence = split //, substr($templates[$i % @templates], 0, $rng->randint(1400, 1600));
        for my $pos (0 .. $#sequence) {
            my $base = $sequence[$pos];
            if ($rng->random() < .01) {
                $sequence[$pos] = $rng->choice([grep { $_ ne $base } qw(A C G T)]);
            }
        }
        # Preserve internal indels exactly even though grouping is substitutions-only.
        if ($i % 10 == 0) {
            splice @sequence, 453, 0, 'A';
        } elsif ($i % 10 == 1) {
            splice @sequence, 453, 1;
        }
        my $sequence = join '', @sequence;
        for my $q (10, 30, 20) {
            # chr(33 + q + (p % 7) - 3) for each position p
            my $period = join '', map { chr(33 + $q + $_ - 3) } 0 .. 6;
            my $quality = substr($period x (int(length($sequence) / 7) + 1), 0, length $sequence);
            push @observations, [$sequence, $quality, $q];
        }
    }
    $rng->shuffle(\@observations);
    my %counts;
    $counts{$_->[0]}++ for @observations;
    my %winners = map { $_->[0] => $_->[1] } grep { $_->[2] == 30 } @observations;
    my $root = make_tempdir('sdm-diff-quality-cli-');
    my $ok = eval {
        my $reads = "$root/reads.fq";
        write_text($reads, join('', map { "\@r$_\n$observations[$_][0]\n+\n$observations[$_][1]\n" } 0 .. $#observations));
        my @settings = (minSeqLength => 50, maxSeqLength => 2000, minAvgQuality => 0,
                        QualWindowThreshhold => 0, TrimWindowThreshhold => 0,
                        maxAccumulatedError => -1, BinErrorModelAlpha => -1,
                        maxAmbiguousNT => 0, maxHomonucleotide => 0, trimHomonucleotide => 0,
                        TruncateSequenceLength => -1, fastqVersion => 1, derepStoreQuals => 1);
        my $config = "$root/options.txt";
        write_text($config, join('', map { "$settings[2 * $_]\t$settings[2 * $_ + 1]\n" } 0 .. @settings / 2 - 1));
        my $mapping = "$root/map.tsv";
        write_text($mapping, "#SampleID\tfastqFile\nS0\t$reads\n");
        my @cases = ([97, 0, 1, -1], [98, 0, 1, -1], [99, 0, 1, -1],
                     [97, 1, 1, -1], [100, 0, 1, -1], [97, 0, 4, 700]);
        for my $case (@cases) {
            my ($identity, $reassign, $threads, $cap) = @$case;
            my $name = "out-$identity-$reassign-$threads-$cap";
            my $stem = "$root/$name";
            my @args = ($binary, '-i_fastq', $reads, '-map', $mapping, '-options', $config,
                        '-o_fastq', "$stem.fq", '-o_dereplicate', "$stem.fna",
                        '-threads', $threads, '-threadIO', '0', '-derepIdentity', $identity,
                        '-derepReassign', $reassign, '-derepSrchLen', $cap, '-derep_reserve', '1',
                        '-log', "$stem.log");
            my ($code, undef, $stderr) = run_text(\@args, cwd => $root);
            $code == 0 or fail($stderr);
            my %observed;
            my @records = quality_fastq("$stem.1.hq.fq");
            for my $record (@records) {
                my ($rname, $seq, $qual, $count) = @$record;
                $observed{$seq} += $count;
                exists $winners{$seq} or die "KeyError: '$seq'\n";
                $qual eq $winners{$seq} or fail("('$rname', 'Selected source quality differs')");
            }
            counter_eq(\%observed, \%counts) or fail("($identity, 'Full processed sequence/count mismatch')");
            @records == keys %counts or fail('Exact repeats must collapse into one subcluster');
            !-e "$stem.diff" or fail('Quality flag must not enable binary output');
            !glob_count("$root/$name.subclusters*.fq") or fail('Duplicate FASTQ export');
            !-e "$stem.2.hq.fq" or fail('Single-end output has no mate file');
            map_total("$stem.map") == @observations or fail('Sample map counts differ');
            my $reads_total = 0;
            $reads_total += $_ for values %observed;
            print "PASS: $identity% reassign=$reassign threads=$threads cap=$cap: "
                . scalar(@records) . " exact variants, $reads_total reads, exact selected qualities\n";
        }
        # CLI precedence: disabling retained qualities keeps normal representative HQ output.
        my $stem = "$root/disabled";
        my @args = ($binary, '-i_fastq', $reads, '-map', $mapping, '-options', $config,
                    '-o_dereplicate', "$stem.fna", '-derepIdentity', '97', '-derepStoreQuals', '0',
                    '-threads', '1', '-threadIO', '0', '-log', "$stem.log");
        my ($code, undef, $stderr) = run_text(\@args, cwd => $root);
        $code == 0 or fail($stderr);
        -e "$stem.1.hq.fq" or fail('Normal HQ output must still exist without quality retention');
        !glob_count("$root/disabled.subclusters*.fq") or fail();
        !grep({ index($_->[0], '.sub') >= 0 } quality_fastq("$stem.1.hq.fq"))
            or fail('Disabled retention must emit parent representatives');
        my ($help_text) = run_checked([$binary, '-help_flags'], merge => 0);
        index($help_text, '-derepStoreQuals') >= 0 or fail();
        1;
    };
    my $error = $@;
    remove_tree($root);
    die $error unless $ok;
    print "Single-end retained-quality FASTQ pipeline checks passed\n";
}

eval { main($ARGV[0] // './sdm'); 1 } or do { print STDERR $@; exit 1; };
