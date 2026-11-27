#!/usr/bin/env perl
# Output files do not depend on the number of threads: synthetic paired reads of two samples (and
# reads without a barcode) spanning many read blocks, filtered with a primary and a second quality
# tier, demultiplexed (with merged pairs), written without barcode match, and dereplicated (so that
# withheld second-tier sets are published by the dereplicator), at -threads 1, 2, 4 and 6 and twice
# at 4; with a -DemultiBPperSR cap reached part way, with output files split (-maxReadsPerOutput) and
# with a limit of written reads (-XfirstReadsWritten), each at 1, 4 and 6. Every output file must be
# byte-identical across the runs, gzip (BGZF) outputs included.
#
# Run: perl tests/test_thread_order.pl /path/to/sdm
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Find qw(find);
use File::Path qw(remove_tree);
use SdmTest qw(:all);

$| = 1;

sub fail { die 'AssertionError' . (@_ && length $_[0] ? ": $_[0]" : '') . "\n" }

# Deterministic pseudo-random numbers (a 32-bit LCG), the same on every platform.
my $state = 12345;
sub rnd { my ($n) = @_; $state = ($state * 1103515245 + 12345) % 2147483648; return int($state / 2147483648 * $n); }

sub random_bases { my ($n) = @_; return join('', map { substr('ACGT', rnd(4), 1) } 1 .. $n); }

# A quality string: mostly high, with a share of reads (mid) in the second tier only, and some failing.
sub quality_string {
    my ($n, $kind) = @_;
    my ($low, $span) = $kind eq 'high' ? (32, 8) : $kind eq 'mid' ? (21, 6) : (8, 8);
    return join('', map { chr(33 + $low + rnd($span)) } 1 .. $n);
}

# Every file below $dir, by its path relative to it.
sub files_of {
    my ($dir) = @_;
    my %files;
    find({ no_chdir => 1, wanted => sub { $files{substr($_, length($dir) + 1)} = 1 if -f $_ } }, $dir);
    return sort keys %files;
}

sub main {
    my $binary = resolve_path($ARGV[0] // './sdm');
    my $root = make_tempdir('sdm-thread-order-');
    my ($forward, $reverse) = ('AGGTCAGTACCGTAAC', 'TCCAGATGCTACGTCA');
    my @samples = (['s1', 'GACTGA', 'CTGTAC'], ['s2', 'TTGCAG', 'AGCTTC']);
    # Inserts of a few hundred variants, so that dereplication groups many copies; reads are long enough
    # for their pairs to merge (the mates overlap).
    my @inserts = map { random_bases(90 + rnd(40)) } 1 .. 300;
    my $pairs = 16000; # ~17 blocks of 960 pairs (150 bp reads)
    my (@r1, @r2);
    for my $i (0 .. $pairs - 1) {
        my $insert = $inserts[rnd(scalar @inserts)];
        $insert = substr($insert, 0, 20) . random_bases(1) . substr($insert, 21) if rnd(5) == 0; # a variant
        my ($bc1, $bc2) = ($samples[$i % 2][1], $samples[$i % 2][2]);
        ($bc1, $bc2) = ('ACACAC', 'GTGTGT') if $i % 97 == 0; # no barcode match
        my $raw1 = $bc1 . $forward . $insert . reverse_complement($reverse) . reverse_complement($bc2);
        my $raw2 = $bc2 . $reverse . reverse_complement($insert) . reverse_complement($forward) . reverse_complement($bc1);
        my $draw = rnd(10);
        my $kind = $draw < 6 ? 'high' : $draw < 9 ? 'mid' : 'low';
        push @r1, "\@pair_$i/1\n$raw1\n+\n" . quality_string(length $raw1, $kind) . "\n";
        push @r2, "\@pair_$i/2\n$raw2\n+\n" . quality_string(length $raw2, $kind eq 'low' ? 'mid' : $kind) . "\n";
    }
    write_gzip("$root/input.1.fastq.gz", join('', @r1));
    write_gzip("$root/input.2.fastq.gz", join('', @r2));
    my $mapping = "$root/input.map";
    write_text($mapping, "#SampleID\tBarcodeSequence\tBarcode2ndPair\tLinkerPrimerSequence\tReversePrimer\tfastqFile\n"
        . join('', map { "$_->[0]\t$_->[1]\t$_->[2]\t$forward\t$reverse\tinput.1.fastq.gz,input.2.fastq.gz\n" } @samples));
    my $options = "$root/options.txt";
    write_text($options, "minSeqLength\t80\nmaxSeqLength\t1000\nminAvgQuality\t30\n*minAvgQuality\t20\n"
        . "maxAccumulatedError\t-1\nBinErrorModelAlpha\t-1\nmaxAmbiguousNT\t0\nmaxPrimerErrs\t1\nmaxBarcodeErrs\t0\n"
        . "QualWindowWidth\t10\nQualWindowThreshhold\t0\nTrimWindowWidth\t10\nTrimWindowThreshhold\t0\n"
        . "RejectSeqWithoutFwdPrim\tT\nRejectSeqWithoutRevPrim\tF\nCheckForMixedPairs\tF\nCheckForReversedSeqs\tF\n");

    my $run = sub {
        my ($name, $threads, @extra) = @_;
        my $out = "$root/$name";
        mkdir $out or die "Cannot create $out: $!\n";
        mkdir "$out/demulti" or die "Cannot create $out/demulti: $!\n";
        my @command = ($binary, '-i_path', $root, '-map', $mapping, '-options', $options, '-paired', '2',
            '-i_qual_offset', '33', '-threads', $threads,
            '-o_fastq', "$out/out.1.fq.gz,$out/out.2.fq.gz", '-o_fastq2', "$out/mid.1.fq,$out/mid.2.fq",
            '-o_fastq_noBC', "$out/nobc.1.fq,$out/nobc.2.fq",
            '-o_demultiplex', "$out/demulti", '-merge_pairs_demulti', '1',
            '-o_dereplicate', "$out/derep.fna", '-min_derep_copies', '2', '-derepSrchLen', '-1',
            '-sample_sep', '___', '-log', "$out/filter.log", @extra);
        my ($code, $stdout) = run_cmd(\@command, cwd => $root, timeout => 300);
        write_text("$root/$name.console", $stdout);
        $code == 0 or fail("$name: exit $code\n$stdout");
        return $out;
    };

    my $ok = eval {
        my $reference = $run->('t1', 1);
        my @files = grep { !/\.log\d*\z/ && !/\.txt\z/ } files_of($reference); # logs and reports hold times and paths
        for my $needed ('out.1.fq.gz', 'mid.1.fq', 'nobc.1.fq', 'derep.fna', 'demulti/s1.merg.fq') {
            grep({ $_ eq $needed } @files) or fail("t1 wrote no $needed: @files");
        }
        my @mid = fastq_sequences("$reference/mid.1.fq");
        @mid > 100 or fail('too few second-tier reads (' . scalar(@mid) . ') to test their order');
        my $compare = sub {
            my ($name, $threads, $reference, $files, @extra) = @_;
            my $out = $run->($name, $threads, @extra);
            my @theirs = grep { !/\.log\d*\z/ && !/\.txt\z/ } files_of($out);
            "@theirs" eq "@$files" or fail("$name wrote other files: @theirs vs @$files");
            for my $file (@$files) {
                read_bytes("$out/$file") eq read_bytes("$reference/$file")
                    or fail("$file differs between -threads 1 and -threads $threads ($name)");
            }
            print "PASS $name: " . scalar(@$files) . " output files as with -threads 1\n";
        };
        for my $case (['t2', 2], ['t4', 4], ['t6', 6], ['t4again', 4]) {
            $compare->(@$case, $reference, \@files);
        }
        # A per-run cap on demultiplexed bases, reached part way: which reads fit is decided in input order.
        my @cap = ('-DemultiBPperSR', 600000);
        my $capped = $run->('cap1', 1, @cap);
        my @cappedFiles = grep { !/\.log\d*\z/ && !/\.txt\z/ } files_of($capped);
        my @all = fastq_sequences("$reference/demulti/s1.merg.fq");
        my @kept = fastq_sequences("$capped/demulti/s1.merg.fq");
        @kept > 0 && @kept < @all or fail('the -DemultiBPperSR cap was not reached part way: ' . scalar(@kept) . ' of ' . scalar(@all));
        for my $case (['cap4', 4], ['cap6', 6]) {
            $compare->(@$case, $capped, \@cappedFiles, @cap);
        }
        # Output files split every 1,500 record groups, and a limit of 5,000 written record groups: which
        # reads go into which file, and which are written at all, follow the input order.
        my %rotated = (rot1 => ['-maxReadsPerOutput', 1500], lim1 => ['-XfirstReadsWritten', 5000]);
        for my $first ('rot1', 'lim1') {
            my @option = @{ $rotated{$first} };
            my $single = $run->($first, 1, @option);
            my @singleFiles = grep { !/\.log\d*\z/ && !/\.txt\z/ } files_of($single);
            my $prefix = substr($first, 0, 3);
            if ($prefix eq 'rot') {
                my @split = grep { /\Aout\.1\.\d+\.fq\.gz\z/ } @singleFiles; # out.1.fq.gz, then out.1.1.fq.gz, ...
                @split >= 3 or fail("-maxReadsPerOutput split out.1.fq.gz into too few files: @singleFiles");
                grep({ $_ eq 'nobc.1.fq' } @singleFiles) or fail("-maxReadsPerOutput lost the no-barcode output: @singleFiles");
            } else {
                my $written = () = read_gzip("$single/out.1.fq.gz") =~ /^\+$/mg;
                $written > 0 && $written <= 5000 or fail("-XfirstReadsWritten 5000 wrote $written primary pairs");
            }
            for my $threads (4, 6) {
                $compare->("$prefix$threads", $threads, $single, \@singleFiles, @option);
            }
        }
        1;
    };
    if (!$ok) {
        print STDERR "Inputs and outputs retained in $root\n";
        die $@;
    }
    remove_tree($root);
    print "Thread-independent output passed\n";
}

eval { main(); 1 } or do { print STDERR $@; exit 1; };
