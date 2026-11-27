#!/usr/bin/env perl
# Check full merged seed output in the requested OTU FASTA and FASTQ.
#
# Run: perl tests/test_seed_extension.pl /path/to/sdm
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Path qw(remove_tree);
use PyRandom;
use SdmTest qw(:all);

$| = 1;

sub fail { die 'AssertionError' . (@_ && length $_[0] ? ": $_[0]" : '') . "\n" }

# Python-like rendering of (nested) lists for failure messages.
sub repr {
    my ($value) = @_;
    return 'None' unless defined $value;
    return '[' . join(', ', map { repr($_) } @$value) . ']' if ref $value eq 'ARRAY';
    return $value if $value =~ /\A-?\d+\z/;
    (my $text = $value) =~ s/([\\'])/\\$1/g;
    $text =~ s/\n/\\n/g;
    $text =~ s/\t/\\t/g;
    return "'$text'";
}

# Deep equality of (nested) array references and strings.
sub same {
    my ($x, $y) = @_;
    return !defined $y unless defined $x;
    return 0 unless defined $y;
    if (ref $x eq 'ARRAY') {
        return 0 unless ref $y eq 'ARRAY' && @$x == @$y;
        for my $i (0 .. $#$x) { return 0 unless same($x->[$i], $y->[$i]); }
        return 1;
    }
    return !ref $y && $x eq $y;
}

sub options_text {
    my @settings = @_;
    return join('', map { "$settings[2 * $_]\t$settings[2 * $_ + 1]\n" } 0 .. @settings / 2 - 1);
}

# First line of a text file (dies like an IndexError on an empty file).
sub first_line {
    my ($path) = @_;
    my ($line) = splitlines(read_text($path));
    defined $line or die "IndexError: list index out of range ($path)\n";
    return $line;
}

# run_cmd (SdmTest) with a timeout in seconds: the command is killed and the run dies.
sub run_timeout {
    my ($seconds, $command, %options) = @_;
    return run_cmd($command, %options, timeout => $seconds);
}

sub run_case {
    my ($binary, $root, $name, $output_format, %args) = @_;
    my $cap = $args{cap} // -1;
    my $stringent = $args{stringent} // 0;
    my $assignments = $args{assignments} // 1;
    my $merge = $args{merge} // 1;
    my $folder = "$root/$name";
    mkdir $folder or die "Cannot create $folder: $!\n";
    my $rng = PyRandom->new(73521);
    my $consensus = join('', map { $rng->choice('ACGT') } 1 .. 180);
    for ([1, substr($consensus, 0, 120)], [2, reverse_complement(substr($consensus, 60))]) {
        my ($mate, $sequence) = @$_;
        write_gzip("$folder/input.$mate.fq.gz", "\@pair/$mate\n$sequence\n+\n" . ('I' x length $sequence) . "\n");
    }
    write_text("$folder/fallback.fna", ">OTU_1\n" . substr($consensus, 0, 120) . "\n");
    write_text("$folder/assign.paf",
        $assignments ? "pair/1\t120\t0\t120\t+\tOTU_1\t120\t0\t120\t120\t120\t60\n" : '');
    write_text("$folder/options.txt", options_text(
        minSeqLength => 50, maxSeqLength => 1000, TruncateSequenceLength => $cap,
        minAvgQuality => $stringent ? 45 : 0,
        QualWindowWidth => 10, QualWindowThreshhold => $stringent ? 45 : 0,
        TrimWindowWidth => 10, TrimWindowThreshhold => $stringent ? 45 : 0,
        maxAccumulatedError => $stringent ? '0.005' : -1,
        BinErrorModelAlpha => -1, maxAmbiguousNT => 0, maxHomonucleotide => 0,
        RejectSeqWithoutFwdPrim => 'T', RejectSeqWithoutRevPrim => 'T'));
    my @command = ($binary, '-i_fastq', "$folder/input.1.fq.gz,$folder/input.2.fq.gz",
                   '-paired', '2', '-optimalRead2Cluster', "$folder/assign.paf",
                   '-OTU_fallback', "$folder/fallback.fna", '-options', "$folder/options.txt",
                   '-merge_pairs_seed', $merge ? '1' : '0', '-i_qual_offset', '33',
                   '-o_qual_offset', '33', '-sample_sep', '___', '-log', "$folder/log.txt",
                   '-threads', '4', '-oneLineFastaFormat', '1', '-5PR1cut', '100', '-5PR2cut', '100');
    my $write_qualities = $output_format eq 'paired_fasta' || $stringent;
    if ($output_format eq 'fastq') {
        push @command, '-o_fastq', "$folder/OTU.1.fq,$folder/OTU.2.fq";
    } else {
        my $paths = "$folder/OTU.fna";
        my $quals = "$folder/OTU.qual";
        if ($output_format eq 'paired_fasta') {
            $paths .= ",$folder/OTU.2.fna";
            $quals .= ",$folder/OTU.2.qual";
        }
        push @command, '-o_fna', $paths;
        push @command, '-o_qual', $quals if $write_qualities;
    }
    my ($code, $stdout, $stderr) = run_timeout(60, \@command, cwd => $folder, merge => 0);
    write_text("$folder/console.log", $stdout . $stderr);
    $code == 0 or fail("$name: exit $code\n$stderr");
    my $expected = $merge && $assignments ? $consensus : substr($consensus, 0, 120);
    if ($output_format eq 'fastq') {
        same([fastq_sequences("$folder/OTU.merg.fq")], [$expected]) or fail($name);
        index(read_text("$folder/OTU.merg.fq"), "\@OTU_1\n") == 0 or fail($name);
        for my $suffix ('1', '2', '1.singl', '2.singl') {
            read_text("$folder/OTU.$suffix.fq") eq '' or fail($name);
        }
    } else {
        my @records = fasta_records("$folder/OTU.fna");
        same(\@records, [['>OTU_1', $expected]])
            or fail("$name: expected " . length($expected) . ' bases in OTU.fna, got ' . repr(\@records));
        if ($write_qualities) {
            my @qualities = fasta_records("$folder/OTU.qual");
            @qualities == 1 && $qualities[0][0] eq '>OTU_1' or fail($name);
            my @values = split ' ', $qualities[0][1];
            @values == length $expected or fail($name);
        }
        if ($output_format eq 'paired_fasta') {
            read_text("$folder/OTU.2.fna") eq '' or fail($name);
            read_text("$folder/OTU.2.qual") eq '' or fail($name);
        }
    }
    print "PASS $name\n";
}

# A 200-base clustering cap must not destroy the overlap in HQ mates.
sub run_derep_to_seed {
    my ($binary, $root, $threads, $merge_derep) = @_;
    my $folder_name = "derep_to_seed_${threads}_merge" . ($merge_derep ? 1 : 0);
    my $folder = "$root/$folder_name";
    mkdir $folder or die "Cannot create $folder: $!\n";
    # A representative amplicon from the reported regression. Two 300-base
    # reads overlap; their 200-base prefixes cannot reconstruct this sequence.
    my $consensus =
        'AGAGTTTGATCCTGGCTCAGGACGAACGCTGGCGGCGTGCTTAACACATGCAAGTCGAACGGAAAGGCCCTGCTTTTGT'
      . 'GGGGTGCTCGAGTGGCGAACGGGTGAGTAACACGTGAGTAACCTGCCCTTGACTTTGGGATAACTTCAGGAAACTGGGG'
      . 'CTAATACCGGATAGGAGCTCCTGCTGCATGGTGGGGGTTGGAAAGTTTCGGCGGTTGGGGATGGACTCGCGGCTTATCA'
      . 'GCTTGTTGGTGGGGTAGTGGCTTACCAAGGCTTTGACGGGTAGCCGGCCTGAGAGGGTGACCGGCCACATTGGGACTGA'
      . 'GATACGGCCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGGAAGCCTGATGCAGCAACGCCGCG'
      . 'TGCGGGATGACGGCCTTCGGGTTGTAAACCGCTTTCGCCTGTGACGAAGCGTGAGTGACGGTAATGGGTAAAGAAGCACC'
      . 'GGCTAACTACGTGCCAGCAGCCGCGGTAA';
    400 < length $consensus && length $consensus < 600 or fail();
    my @mates = (substr($consensus, 0, 300), reverse_complement(substr($consensus, -300)));
    for my $mate (1, 2) {
        my $sequence = $mates[$mate - 1];
        write_gzip("$folder/raw.$mate.fq.gz",
            join('', map { "\@read$_/$mate\n$sequence\n+\n" . ('G' x length $sequence) . "\n" } 0 .. 299));
    }
    write_text("$folder/map.tsv", "#SampleID\tfastqFile\nS\traw.1.fq.gz,raw.2.fq.gz\n");
    write_text("$folder/options.txt",
        "minSeqLength\t200\nmaxSeqLength\t1000\nTruncateSequenceLength\t200\n"
      . "minAvgQuality\t20\nQualWindowThreshhold\t0\nTrimWindowThreshhold\t25\n"
      . "TrimWindowWidth\t20\nmaxAccumulatedError\t0.95\nBinErrorModelAlpha\t-1\n"
      . "maxAmbiguousNT\t0\nmaxHomonucleotide\t0\nkeepPrimerSeq\t1\n");
    my @common = ('-paired', '2', '-sample_sep', '___', '-i_qual_offset', '33',
                  '-o_qual_offset', '33', '-options', "$folder/options.txt");
    my $execute = sub {
        my ($command, $label) = @_;
        my ($code, $stdout, $stderr) = run_timeout(60, [$binary, @common, @$command], cwd => $folder, merge => 0);
        write_text("$folder/$label.log", $stdout . $stderr);
        $code == 0 or fail($stderr);
    };
    $execute->(['-i_path', $folder, '-map', "$folder/map.tsv", '-threads', $threads,
                '-o_dereplicate', "$folder/derep.fna", '-min_derep_copies', '1',
                '-merge_pairs_derep', $merge_derep ? 1 : 0, '-derep_format', 'fa',
                '-o_fastq', "$folder/filtered.1.fq,$folder/filtered.2.fq",
                '-log', "$folder/filter.stats"], 'derep');
    my @clustered = fasta_records("$folder/" . ($merge_derep ? 'derep.merg.fna' : 'derep.fna'));
    @clustered == 1 && $clustered[0][1] eq ($merge_derep ? $consensus : substr($consensus, 0, 200))
        or fail(repr(\@clustered));
    for my $mate (1, 2) {
        my $expected = $mates[$mate - 1];
        same([fastq_sequences("$folder/filtered.$mate.fq")], [(substr($expected, 0, 200)) x 300]) or fail();
        my @hq = fastq_sequences("$folder/derep.$mate.hq.fq");
        same(\@hq, [$expected])
            or fail("HQ R$mate: expected 300 bases, got " . repr([map { length $_ } @hq]));
    }
    my $seed_id = substr(first_line("$folder/derep.1.hq.fq"), 1);
    write_text("$folder/tmp_otu.fa", ">$seed_id\n$clustered[0][1]\n");
    write_text("$folder/finalOTU.uc", "$seed_id\totu1\t*\n");
    write_text("$folder/finalOTU.ADD.paf", '');
    write_text("$folder/finalOTU.REST.paf", '');
    $execute->(['-i_fastq', "$folder/derep.1.hq.fq,$folder/derep.2.hq.fq",
                '-o_fastq', "$folder/otu_seeds.1.fq,$folder/otu_seeds.2.fq",
                '-uparseVer', '12', '-optimalRead2Cluster', "$folder/finalOTU.uc",
                '-derep_map', "$folder/derep.map", '-merge_pairs_seed', '1',
                '-mergedPairs', '0', '-OTU_fallback', "$folder/tmp_otu.fa",
                '-ucAdditionalCounts', "$folder/finalOTU.ADD.paf",
                '-ucAdditionalCounts1', "$folder/finalOTU.REST.paf",
                '-otu_matrix', "$folder/OTU.txt", '-id', '97', '-minQueryCov', '0.8',
                '-count_chimeras', 'T', '-log', "$folder/seed.stats"], 'seed');
    same([fastq_sequences("$folder/otu_seeds.merg.fq")], [$consensus]) or fail();
    for my $suffix ('1', '2', '1.singl', '2.singl') {
        read_text("$folder/otu_seeds.$suffix.fq") eq '' or fail($suffix);
    }
    my @matrix = splitlines(read_text("$folder/OTU.txt"));
    my $header = substr(first_line("$folder/otu_seeds.merg.fq"), 1);
    @matrix > 1 or die "IndexError: list index out of range ($folder/OTU.txt)\n";
    $matrix[1] eq "$header\t300" or fail(repr(\@matrix));
    print "PASS $folder_name: " . length($clustered[0][1]) . '-base clustering, 300-base HQ mates, '
        . length($consensus) . "-base seed\n";
}

sub main {
    my $binary = resolve_path($ARGV[0] // './sdm');
    my $root = make_tempdir('sdm-seed-extension-');
    my $ok = eval {
        for my $threads (4, 12) {
            for my $merge_derep (0, 1) {
                run_derep_to_seed($binary, $root, $threads, $merge_derep);
            }
        }
        # The paired-FASTA case previously succeeded but wrote just 120-base R1
        # even though the log reported a 180-base merged representative.
        for my $fmt ('paired_fasta', 'fasta', 'fastq') {
            for my $stringent (0, 1) {
                for my $cap (-1, 150) {
                    run_case($binary, $root, "${fmt}_strict${stringent}_cap$cap",
                             $fmt, cap => $cap, stringent => $stringent);
                }
            }
        }
        run_case($binary, $root, 'fallback_in_main_fasta', 'fasta', cap => 60, assignments => 0);
        run_case($binary, $root, 'merging_disabled', 'fasta', cap => 60, merge => 0);
        1;
    };
    if (!$ok) {
        print STDERR "Regression inputs and logs retained in $root\n";
        die $@;
    }
    remove_tree($root);
    print "Seed-extension output regressions passed (18 cases)\n";
}

eval { main(); 1 } or do { print STDERR $@; exit 1; };
