#!/usr/bin/env perl
# Regressions for subgroup counts, merged qualities, options and output failures.
#
# Usage: perl tests/test_thorough_audit.pl /path/to/sdm
# All fixtures are synthetic and use gzip input. /dev/full cases run on Linux.
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Path qw(rmtree);
use SdmTest qw(read_text write_text make_tempdir);
use ThoroughAudit qw($REFERENCE RC fastq records run mapping fail repr);

$| = 1;

sub derep_args {
    my ($d, %options) = @_;
    my $filename = $options{filename} // 'derep.fq';
    my @args = ('-o_dereplicate', "$d/$filename", '-derep_format', 'fq',
                '-derepSrchLen', '20', '-min_derep_copies', '1', '-suppressOutput', '3');
    push @args, '-merge_pairs_derep', '1', '-merge_pairs_filter', '1' if $options{merged};
    return @args;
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

sub merged_quality {
    my ($d, %options) = @_;
    my $reverse = $options{reverse} // 0;
    my $threads = $options{threads} // 4;
    my $merge_key = $options{merge_key} // 1;
    my @quals = $reverse ? (40, 20) : (20, 40);
    fastq("$d/in.1.fq.gz", [map { [substr($REFERENCE, 0, 40), $_] } @quals], 1);
    fastq("$d/in.2.fq.gz", [map { [RC(substr($REFERENCE, 10)), $_] } @quals], 2);
    mapping($d, 1);
    my @args = derep_args($d, merged => 1);
    push @args, '-noSearchWithMerge', '1' unless $merge_key;
    run($d, \@args, paired => 2, threads => $threads);
    my @output = records("$d/derep.merg.fq");
    @output == 1 && index($output[0][0], ';size=2;') >= 0 or fail(repr(\@output));
    $output[0][1] eq $REFERENCE or fail(repr(\@output));
    # Outside the overlap, consensus qualities equal the input qualities.
    same_numbers(slice($output[0][2], 0, 10), [(30) x 10])
        && same_numbers(slice($output[0][2], 40), [(30) x 90]) or fail(repr(\@output));
}

sub subgroup_counts {
    my ($d, $threads) = @_;
    my $unmergeable = 'TTCGTTGAGGTGAGGATAGTGACCTATCCATTTTTACGGGACATCGCATTCGGAAAGTGAGTGAACTACCTGCATTACATGATTTTTAGTTCGATATTAGTTTCTCCTACTAACGGTTGAC';
    fastq("$d/in.1.fq.gz", [([substr($REFERENCE, 0, 40), 40]) x 11], 1);
    fastq("$d/in.2.fq.gz", [([$unmergeable, 40]) x 10, [RC(substr($REFERENCE, 10)), 40]], 2);
    mapping($d, 1);
    run($d, [derep_args($d, merged => 1)], paired => 2, threads => $threads);
    my @output = (records("$d/derep.fq"), records("$d/derep.merg.fq"));
    @output == 1 && index($output[0][0], ';size=11;') >= 0 or fail(repr(\@output));
    index(read_text("$d/derep.map"), "\t0:11") >= 0 or fail();
}

# LotuS3 issue #32: two pairs share R1, but R2 of the second differs at reference position
# $pos (15: overlap, inside the search cap, and R2's quality wins; 100: R2-only tail with an
# uncapped search). A merged key differing from R1 must not write that R1 twice.
sub r2_disagrees {
    my ($d, %options) = @_;
    my $pos = $options{pos};
    my $variant = substr($REFERENCE, 10);
    (my $base = substr($variant, $pos - 10, 1)) =~ tr/ACGT/CGTA/;
    substr($variant, $pos - 10, 1) = $base;
    fastq("$d/in.1.fq.gz", [[substr($REFERENCE, 0, 40), 40], [substr($REFERENCE, 0, 40), 20]], 1);
    fastq("$d/in.2.fq.gz", [[RC(substr($REFERENCE, 10)), 40], [RC($variant), 40]], 2);
    mapping($d, 1);
    my @args = derep_args($d, merged => $options{merged});
    $args[$_ + 1] = $options{cap} for grep { $args[$_] eq '-derepSrchLen' } 0 .. $#args;
    my $console = run($d, \@args, paired => 2);
    my $sources = $console =~ /Dereplication key sources: ([\d,]+) merged/ ? $1 : fail($console);
    if ($options{merged}) {
        # Merged output keeps consensus keys: two distinct merged dereplicates.
        my @output = records("$d/derep.merg.fq");
        @output == 2 && $output[0][1] ne $output[1][1] && $sources eq '2' or fail($sources, repr(\@output));
        return;
    }
    my @output = records("$d/derep.fq");
    @output == 1 && index($output[0][0], ';size=2;') >= 0 && $output[0][1] eq substr($REFERENCE, 0, 40)
        && $sources eq '0' or fail($sources, repr(\@output));
    index(read_text("$d/derep.map"), "\t0:2") >= 0 or fail(read_text("$d/derep.map"));
}

sub minimum_and_cap {
    my ($d, $reversed_order) = @_;
    fastq("$d/in.fq.gz", [['ACGT' x 40, 40]]);
    mapping($d);
    my @settings = ("minSeqLength\t100\n", "TruncateSequenceLength\t70\n");
    write_text("$d/options.txt", join '', $reversed_order ? reverse(@settings) : @settings);
    run($d, ['-options', "$d/options.txt"]);
    my @output = records("$d/out.fq");
    @output == 1 && $output[0][1] eq substr('ACGT' x 40, 0, 70) or fail(repr(\@output));
    index(read_text("$d/filter.log"), 'Sequence length below 70.00 bp') >= 0 or fail();
}

sub start_trim {
    my ($d) = @_;
    fastq("$d/in.fq.gz", [['ACGT' x 40, 40]]);
    # Omit -map for no-map mode, where TrimStartNTs applies.
    write_text("$d/options.txt", "minSeqLength\t100\nTruncateSequenceLength\t-1\nTrimStartNTs\t70\n");
    run($d, ['-i_fastq', "$d/in.fq.gz", '-options', "$d/options.txt"]);
    records("$d/out.fq") == 0 or fail();
}

sub option_precedence {
    my ($d, $mode) = @_;
    fastq("$d/in.fq.gz", [['ACGT' x 25, 40], ['ACGT' x 5 . 'TGCA' x 20, 40]]);
    mapping($d);
    my $settings = "minSeqLength\t100\nTruncateSequenceLength\t-1\n";
    $settings .= "derepSrchLen\t30\n" if $mode eq 'both' || $mode eq 'file';
    write_text("$d/options.txt", $settings);
    my @args = derep_args($d);
    my ($i) = grep { $args[$_] eq '-derepSrchLen' } 0 .. $#args;
    splice(@args, $i, 2) if $mode eq 'file' || $mode eq 'default';
    $args[$i + 1] = '-1' if $mode eq 'negative';
    run($d, [@args, '-options', "$d/options.txt"]);
    my @output = records("$d/derep.fq");
    @output == ($mode eq 'cli' || $mode eq 'both' ? 1 : 2) or fail(repr(\@output));
}

sub finalization {
    my ($d, $target) = @_;
    return unless -e '/dev/full';
    fastq("$d/in.fq.gz", [(['ACGT' x 20, 40]) x 2]);
    mapping($d);
    my $path = "$d/" . ($target eq 'map' ? 'derep.map.tmp' : 'derep.fq');
    symlink('/dev/full', $path) or die "symlink $path: $!\n";
    my $console = run($d, [derep_args($d)], valid => 0);
    index($console, 'finalize output file') >= 0 or fail($console);
    if ($target eq 'map') {
        my $output = "$d/derep.map";
        -f $output && !-l $output or fail();
        index(read_text($output), "\t0:2") >= 0 or fail(read_text($output));
    }
}

sub extensionless {
    my ($d) = @_;
    fastq("$d/in.fq.gz", [(['ACGT' x 20, 40]) x 2]);
    mapping($d);
    run($d, [derep_args($d, filename => 'derep')]);
    records("$d/derep") == 1 or fail();
    -f "$d/derep.map" or fail();
    -f "$d/derep.1.hq.fq" or fail();
}

sub goldenaxe {
    my ($d, $mode) = @_;
    my @forwards = ('AGGTCAGTACCGTAAC', 'CATGTCGACATAGTCA');
    my $reverse = 'TCCAGATGCTACGTCA';
    my @barcodes = ('GACTGA', 'CTCGTG');
    my @rows = ("#SampleID\tfastqFile\tBarcodeSequence\tLinkerPrimerSequence\tReversePrimer");
    my @combined;
    for my $i (0 .. 1) {
        my $bc = $mode eq 'multifile' ? '' : $barcodes[$i];
        my $sequence = $bc . $forwards[$i] . 'ACGT' x 30 . RC($reverse);
        my $file = $mode eq 'multifile' ? "in$i.fq.gz" : 'in.fq.gz';
        push @rows, join("\t", chr(65 + $i), $file, $bc, $forwards[$i], $reverse);
        if ($mode eq 'multifile') {
            fastq("$d/$file", [[$sequence, 40]]);
        }
        else {
            push @combined, [$sequence, 40];
        }
    }
    fastq("$d/in.fq.gz", \@combined) if @combined;
    write_text("$d/map.tsv", join("\n", @rows) . "\n");
    write_text("$d/options.txt", "minSeqLength\t100\nTruncateSequenceLength\t-1\n");
    my @args = ('-options', "$d/options.txt", '-GoldenAxe', '1',
                '-GoldenAxeMinAmpli', '-1', '-GoldenAxeMaxAmpli', '-1');
    push @args, derep_args($d) if $mode eq 'multifile';
    run($d, \@args);
    if ($mode eq 'multifile') {
        my $text = read_text("$d/derep.map");
        index($text, "#SMPLS\t0:A\t1:B") >= 0 && index($text, "\t0:1") >= 0 && index($text, "\t1:1") >= 0
            or fail($text);
    }
    else {
        records("$d/out.fq") == 2 or fail();
    }
}

sub main {
    my @cases = (['subgroups_4', sub { subgroup_counts($_[0], 4) }],
                 ['subgroups_12', sub { subgroup_counts($_[0], 12) }],
                 ['merged_qualities_4', sub { merged_quality($_[0]) }],
                 ['merged_qualities_12', sub { merged_quality($_[0], reverse => 1, threads => 12) }],
                 ['merged_r1_key', sub { merged_quality($_[0], merge_key => 0) }],
                 ['r2_overlap_base_r1_key', sub { r2_disagrees($_[0], pos => 15, cap => 20) }],
                 ['r2_tail_uncapped_r1_key', sub { r2_disagrees($_[0], pos => 100, cap => -1) }],
                 ['r2_overlap_base_merged_key', sub { r2_disagrees($_[0], pos => 15, cap => 20, merged => 1) }],
                 ['minimum_then_cap', sub { minimum_and_cap($_[0], 0) }],
                 ['cap_then_minimum', sub { minimum_and_cap($_[0], 1) }],
                 ['start_trim', \&start_trim], ['close_failure', sub { finalization($_[0], 'reads') }],
                 ['map_failure', sub { finalization($_[0], 'map') }],
                 ['no_extension', \&extensionless], ['dotted.directory', \&extensionless],
                 ['goldenaxe_multifile', sub { goldenaxe($_[0], 'multifile') }],
                 ['goldenaxe_primers', sub { goldenaxe($_[0], 'primers') }]);
    for my $mode ('cli', 'both', 'file', 'default', 'negative') {
        push @cases, ["precedence_$mode", sub { option_precedence($_[0], $mode) }];
    }
    # Like tempfile.TemporaryDirectory: removed whether or not the cases pass.
    my $root = make_tempdir('sdm-thorough-regressions-');
    my $ok = eval {
        for my $case (@cases) {
            my ($name, $test) = @$case;
            my $d = "$root/$name";
            mkdir $d or die "Cannot create $d: $!\n";
            $test->($d);
            print "PASS $name\n";
        }
        1;
    };
    my $error = $@;
    rmtree($root);
    die $error unless $ok;
    printf "Passed %d thorough audit pipeline cases\n", scalar @cases;
}

eval { main(); 1 } or do { print STDERR $@; exit 1; };
