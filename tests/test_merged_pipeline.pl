#!/usr/bin/env perl
# Exercise merged demultiplexing/dereplication with paired gzip reads.
#
# Run: perl tests/test_merged_pipeline.pl /path/to/sdm
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Path qw(remove_tree);
use SdmTest qw(:all);

$| = 1;

sub fail { die 'AssertionError' . (@_ && length $_[0] ? ": $_[0]" : '') . "\n" }

# Python-like rendering of (nested) lists for failure messages.
sub repr {
    my ($value) = @_;
    return 'None' unless defined $value;
    return '[' . join(', ', map { repr($_) } @$value) . ']' if ref $value eq 'ARRAY';
    (my $text = $value) =~ s/([\\'])/\\$1/g;
    $text =~ s/\n/\\n/g;
    $text =~ s/\t/\\t/g;
    return "'$text'";
}

sub same_list {
    my ($x, $y) = @_;
    return 0 unless @$x == @$y;
    for my $i (0 .. $#$x) { return 0 unless $x->[$i] eq $y->[$i]; }
    return 1;
}

# run_cmd (SdmTest) with a timeout in seconds: the command is killed and the run dies.
sub run_timeout {
    my ($seconds, $command, %options) = @_;
    return run_cmd($command, %options, timeout => $seconds);
}

sub main {
    my $binary = resolve_path($ARGV[0] // './sdm');
    my $root = make_tempdir('sdm-merged-pipeline-');
    my $insert = 'ACGTTGCAAGTCGATCGGATCTAGCTAACGGTTCAGTACCGATGCTAGGCTAACGTAGCTTGACCGTACAGGTTCGATACCTGA';
    my ($forward, $reverse) = ('AGGTCAGTACCGTAAC', 'TCCAGATGCTACGTCA');
    my ($barcode1, $barcode2) = ('GACTGA', 'CTGTAC');
    my $raw1 = $barcode1 . $forward . $insert . reverse_complement($reverse) . reverse_complement($barcode2) . 'GATCTAGTCGAT';
    my $raw2 = $barcode2 . $reverse . reverse_complement($insert) . reverse_complement($forward)
        . reverse_complement($barcode1) . 'CGTAGTCATGCA';
    my $copies = 300;
    for ([1, $raw1], [2, $raw2]) {
        my ($mate, $sequence) = @$_;
        write_gzip("$root/input.$mate.fastq.gz",
            join('', map { "\@pair_$_/$mate\n$sequence\n+\n" . ('I' x length $sequence) . "\n" } 0 .. $copies - 1));
    }
    my $mapping = "$root/input.map";
    write_text($mapping, "#SampleID\tBarcodeSequence\tBarcode2ndPair\tLinkerPrimerSequence\tReversePrimer\tfastqFile\n"
        . "sample\t$barcode1\t$barcode2\t$forward\t$reverse\tinput.1.fastq.gz,input.2.fastq.gz\n");
    my @cases = (['remove', 0, 0, -1, 50], ['cap', 0, 0, 70, 50],
                 ['keep_primers', 0, 1, -1, 50], ['keep_both', 1, 1, -1, 50],
                 ['short_merge', 0, 0, -1, 100], ['cap_short_merge', 0, 0, 70, 100],
                 ['cap_fasta', 0, 0, 70, 50]);
    my $ok = eval {
        for my $threads (4, 12) {
            for my $case (@cases) {
                my ($name, $keep_barcode, $keep_primer, $truncate, $minimum) = @$case;
                my $derep_format = $name =~ /_fasta\z/ ? 'fa' : 'fq';
                my $folder = "$root/${name}_$threads";
                mkdir $folder or die "Cannot create $folder: $!\n";
                my $demulti = "$folder/demulti";
                mkdir $demulti or die "Cannot create $demulti: $!\n";
                my $opts = "$folder/options.txt";
                my @settings = (minSeqLength => $minimum, maxSeqLength => 1000,
                                TruncateSequenceLength => $truncate, minAvgQuality => 20,
                                QualWindowWidth => 10, QualWindowThreshhold => 0,
                                TrimWindowWidth => 10, TrimWindowThreshhold => 0,
                                maxAccumulatedError => -1, BinErrorModelAlpha => -1,
                                maxAmbiguousNT => 0, maxHomonucleotide => 0,
                                keepBarcodeSeq => $keep_barcode, keepPrimerSeq => $keep_primer,
                                maxPrimerErrs => 0, maxBarcodeErrs => 0,
                                RejectSeqWithoutFwdPrim => 'T', RejectSeqWithoutRevPrim => 'T',
                                AmpliconShortPE => 'F', CheckForMixedPairs => 'F', CheckForReversedSeqs => 'F');
                write_text($opts, join('', map { "$settings[2 * $_]\t$settings[2 * $_ + 1]\n" } 0 .. @settings / 2 - 1));
                my @command = ($binary, '-i_path', $root, '-map', $mapping,
                               '-options', $opts, '-paired', '2', '-i_qual_offset', '33',
                               '-threads', $threads, '-o_fastq', "$folder/out.1.fq,$folder/out.2.fq",
                               '-o_demultiplex', $demulti, '-merge_pairs_demulti', '1',
                               '-o_dereplicate', "$folder/derep.fna", '-derep_format', $derep_format,
                               '-merge_pairs_derep', '1', '-min_derep_copies', '1',
                               '-derepSrchLen', '-1', '-sample_sep', '___', '-log', "$folder/filter.log");
                my ($code, $stdout, $stderr) = run_timeout(60, \@command, cwd => $root, merge => 0);
                write_text("$folder/console.log", $stdout . $stderr);
                $code == 0 or fail("$name: exit $code\n$stderr");
                my @merged = fastq_sequences("$demulti/sample.merg.fq");
                my @derep = $derep_format eq 'fq' ? fastq_sequences("$folder/derep.merg.fna")
                          : map { $_->[1] } fasta_records("$folder/derep.merg.fna");
                if ($name eq 'short_merge' || $name eq 'cap_short_merge') {
                    !@merged && !@derep or fail('merged product below minSeqLength was emitted');
                } else {
                    my $expected = $insert;
                    $expected = $forward . $expected . reverse_complement($reverse) if $keep_primer;
                    $expected = $barcode1 . $expected . reverse_complement($barcode2) if $keep_barcode;
                    same_list(\@merged, [($expected) x $copies])
                        or fail("$name: incorrect demultiplexed merge: " . repr([@merged ? $merged[0] : ()]));
                    same_list(\@derep, [$expected]) or fail("$name: incorrect dereplicated merge: " . repr(\@derep));
                    my ($header) = splitlines(read_text("$folder/derep.merg.fna"));
                    defined $header or die "IndexError: list index out of range\n";
                    index($header, ";size=$copies;") >= 0 or fail("$name: incorrect abundance: $header");
                }
                if ($truncate > 0) {
                    for my $output ("$folder/out.1.fq", "$folder/out.2.fq") {
                        !grep({ length $_ > $truncate } fastq_sequences($output)) or fail("$output: length cap bypassed");
                    }
                    for my $output ("$folder/derep.1.hq.fq", "$folder/derep.2.hq.fq") {
                        !grep({ length $_ <= $truncate } fastq_sequences($output)) or fail("$output: HQ overlap was truncated");
                    }
                }
                print "PASS $name: $threads workers\n";
            }
        }
        1;
    };
    if (!$ok) {
        print STDERR "Regression inputs and logs retained in $root\n";
        die $@;
    }
    remove_tree($root);
    print "Merged paired-gzip pipeline regressions passed\n";
}

eval { main(); 1 } or do { print STDERR $@; exit 1; };
