#!/usr/bin/env perl
# Prefix dereplication integration tests; run with /path/to/sdm.
#
# Fixtures and outputs live in a temporary directory. Expected clusters are
# computed by a deliberately simple pairwise reference, independent of the C++
# sorted-prefix implementation.
# Usage: perl tests/test_prefix_derep.pl /path/to/sdm
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Path qw(rmtree);
use PyRandom;
use SdmTest qw(read_text write_text make_tempdir);
use ThoroughAudit qw(fastq mapping records run RC fail repr);

$| = 1;

# Sequence => size annotation of each record (a later duplicate sequence wins, like a dict).
sub cluster_counts {
    my ($path) = @_;
    my %counts;
    for my $record (records($path)) {
        my ($name, $seq) = @$record;
        $name =~ /;size=(\d+);/
            or die "AttributeError: 'NoneType' object has no attribute 'group' ($name)\n";
        $counts{$seq} = int $1;
    }
    return \%counts;
}

sub reference {
    my ($reads) = @_;
    my %seen;
    my @unique = grep { !$seen{$_}++ } @$reads;
    my @anchors = sort { $a cmp $b } grep {
        my $s = $_;
        !grep { $_ ne $s && index($_, $s) == 0 } @unique
    } @unique;
    my %expected = map { $_ => 0 } @anchors;
    for my $sequence (@$reads) {
        my ($anchor) = grep { index($_, $sequence) == 0 } @anchors;
        die "StopIteration ($sequence)\n" unless defined $anchor;
        ++$expected{$anchor};
    }
    return \%expected;
}

sub options {
    my ($d, $minimum, $truncate) = @_;
    my $path = "$d/options.txt";
    write_text($path, "minSeqLength\t$minimum\nTruncateSequenceLength\t$truncate\n"
                      . "maxSeqLength\t1000\nminAvgQuality\t0\nQualWindowThreshhold\t0\n"
                      . "TrimWindowThreshhold\t0\nmaxAccumulatedError\t-1\nBinErrorModelAlpha\t-1\n"
                      . "maxAmbiguousNT\t0\nmaxHomonucleotide\t0\ntrimHomonucleotide\t0\n");
    return ('-options', $path);
}

sub arguments {
    my ($d) = @_;
    return ('-o_dereplicate', "$d/derep.fq", '-derep_format', 'fq', '-min_derep_copies', '1');
}

# Python == of two dicts with numeric values.
sub same_counts {
    my ($a, $b) = @_;
    return 0 unless scalar(keys %$a) == scalar(keys %$b);
    for my $key (keys %$a) { return 0 unless exists $b->{$key} && $a->{$key} == $b->{$key}; }
    return 1;
}

# Python list equality of two array references holding numbers.
sub same_numbers {
    my ($a, $b) = @_;
    return 0 unless @$a == @$b;
    for my $i (0 .. $#$a) { return 0 unless $a->[$i] == $b->[$i]; }
    return 1;
}

# Python list slice $list[$start:$end] (non-negative bounds; $end undef = to the end).
sub slice {
    my ($list, $start, $end) = @_;
    $end = @$list if !defined $end || $end > @$list;
    return [] if $start >= $end;
    return [@$list[$start .. $end - 1]];
}

sub randomized {
    my ($d, $threads, $cap) = @_;
    my $rng = PyRandom->new(461);
    my $common = $rng->choices('ACGT', 50);
    my @templates = map { $common . $rng->choices('ACGT', 70) } 1 .. 12;
    my @prefixes = map { my $s = $_; map { substr($s, 0, $_) } 40, 50, 60, 80, 110, 120 } @templates;
    my @reads = (@prefixes) x 9;
    $rng->shuffle(\@reads);
    fastq("$d/in.fq.gz", [map { [$_, 40] } @reads]); mapping($d);
    my @args = arguments($d);
    push @args, options($d, 40, 80) if $cap;
    my $console = run($d, \@args, threads => $threads);
    my $expected = reference([map { $cap ? substr($_, 0, 80) : $_ } @reads]);
    my $observed = cluster_counts("$d/derep.fq");
    same_counts($observed, $expected) or fail(repr($observed, $expected));
    index($console, '100% prefix') >= 0 or fail($console);
    my $sum = 0;
    $sum += $_ for values %$observed;
    $sum == @reads or fail();
    # An explicit compatibility override retains length-matched keys.
    run($d, [@args, '-derepPrefix', '0', '-derepSrchLen', '-1'], threads => $threads);
    scalar(keys %{ cluster_counts("$d/derep.fq") }) > scalar(keys %$expected) or fail();
}

sub merged_clustering_cap {
    my ($d, $threads) = @_;
    my $rng = PyRandom->new(91);
    my $shared = $rng->choices('ACGT', 120);
    my @inserts = map { $shared . $rng->choices('ACGT', 40) } 1 .. 2;
    # Identical R1 clustering sequences, distinct full merged products.
    fastq("$d/in.1.fq.gz", [map { [substr($_, 0, 100), 40] } @inserts], 1);
    fastq("$d/in.2.fq.gz", [map { [RC(substr($_, 60)), 40] } @inserts], 2);
    mapping($d, 1);
    my @args = (arguments($d), options($d, 80, 80),
                '-merge_pairs_derep', '1', '-merge_pairs_filter', '1', '-derepSrchLen', '-1');
    my $console = run($d, \@args, paired => 2, threads => $threads);
    index($console, 'exact length (search cap 80)') >= 0 or fail($console);
    my @merged = records("$d/derep.merg.fq");
    @merged == 1 && index($merged[0][0], ';size=2;') >= 0 or fail(repr(\@merged));
    grep({ $_ eq $merged[0][1] } @inserts) or fail('full merged representative must remain available');
    my @hq = records("$d/derep.1.hq.fq");
    @hq == 1 && length($hq[0][1]) == 100 or fail(repr(\@hq));
    # Legacy full-key mode demonstrates the duplicate downstream prefixes.
    run($d, [@args, '-derepPrefix', '0'], paired => 2, threads => $threads);
    my @legacy = records("$d/derep.merg.fq");
    my %prefixes = map { substr($_->[1], 0, 80) => 1 } @legacy;
    @legacy == 2 && scalar(keys %prefixes) == 1 or fail(repr(\@legacy));
}

sub merged_prefix_recovery {
    my ($d) = @_;
    my $rng = PyRandom->new(612);
    my $sequence = $rng->choices('ACGT', 160);
    fastq("$d/in.1.fq.gz", [[substr($sequence, 0, 100), 40], [substr($sequence, 0, 60), 20]], 1);
    fastq("$d/in.2.fq.gz", [[RC(substr($sequence, 60)), 40], [RC(substr($sequence, 20, 100)), 40]], 2);
    mapping($d, 1);
    my @args = (arguments($d), options($d, 50, -1), '-merge_pairs_derep', '1', '-merge_pairs_filter', '1');
    my $path = "$d/options.txt";
    (my $text = read_text($path)) =~ s/minAvgQuality\t0/minAvgQuality\t27/g;
    write_text($path, $text);
    my $console = run($d, \@args, paired => 2);
    my @merged = records("$d/derep.merg.fq");
    @merged == 1 && $merged[0][1] eq $sequence && index($merged[0][0], ';size=2;') >= 0
        or fail(repr(\@merged));
    index($console, '1 non-passing reads recovered') >= 0 or fail($console);
    same_numbers(slice($merged[0][2], 0, 20), [(30) x 20]) or fail(repr(\@merged));
    same_numbers(slice($merged[0][2], 120), [(40) x 40])
        or fail('uncovered tails must retain their original quality');
}

sub main {
    my $root = make_tempdir('sdm-prefix-pipeline-');
    my $ok = eval {
        for my $threads (1, 4) {
            for my $cap (0, 1) {
                my $d = "$root/random_${threads}_" . ($cap ? 'True' : 'False');
                mkdir $d or die "Cannot create $d: $!\n";
                randomized($d, $threads, $cap);
            }
            my $d = "$root/merged_$threads"; mkdir $d or die "Cannot create $d: $!\n";
            merged_clustering_cap($d, $threads);
        }
        my $d = "$root/merged_recovery"; mkdir $d or die "Cannot create $d: $!\n";
        merged_prefix_recovery($d);
        $d = "$root/invalid"; mkdir $d or die "Cannot create $d: $!\n";
        fastq("$d/in.fq.gz", [['ACGT' x 20, 40]]); mapping($d);
        my $console = run($d, [arguments($d), '-derepPrefix', 'invalid'], valid => 0);
        index($console, '-derepPrefix must be auto, 0, or 1') >= 0 or fail($console);
        1;
    };
    if (!$ok) {
        print "Fixtures retained at $root\n";
        die $@;
    }
    rmtree($root);
    print "Prefix dereplication pipeline regressions passed\n";
}

eval { main(); 1 } or do { print STDERR $@; exit 1; };
