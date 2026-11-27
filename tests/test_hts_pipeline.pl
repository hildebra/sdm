#!/usr/bin/env perl
# End-to-end HTS regressions. Run via make test; fixtures stay in /tmp.
#
# Usage: perl tests/test_hts_pipeline.pl /path/to/sdm /path/to/TestHtsInput
# (needs an HTS-enabled sdm build; TestHtsInput converts SAM to BAM/CRAM).
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Path qw(remove_tree);
use SdmTest qw(:all);

$| = 1;

my $SDM = resolve_path($ARGV[0] // './sdm');
my $CONVERTER = resolve_path($ARGV[1] // '.build/hts-1/TestHtsInput');
my $HEADER = "\@HD\tVN:1.6\tSO:queryname\n\@SQ\tSN:chr1\tLN:1000\n";
my $SEQ = 'ACGTCAGTACGATCGATGCATGCTACGTAGCTAGTCAGTC';
my $QUAL = 'FGHI' x int(length($SEQ) / 4);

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

# Set equality of two lists of strings.
sub same_set {
    my ($x, $y) = @_;
    my %x = map { $_ => 1 } @$x;
    my %y = map { $_ => 1 } @$y;
    return 0 unless keys %x == keys %y;
    for (keys %x) { return 0 unless $y{$_}; }
    return 1;
}

# run_cmd (SdmTest) with a timeout in seconds: the command is killed and the run dies.
sub run_timeout {
    my ($seconds, $command, %options) = @_;
    return run_cmd($command, %options, timeout => $seconds);
}

# One SAM line; options: flag (0), seq, qual, tag ('').
sub record {
    my ($name, %opt) = @_;
    my $flag = $opt{flag} // 0;
    my $seq = $opt{seq} // $SEQ;
    my $qual = $opt{qual} // $QUAL;
    my $tag = $opt{tag} // '';
    return "$name\t$flag\tchr1\t1\t60\t" . length($seq) . "M\t*\t0\t0\t$seq\t$qual$tag\n";
}

# Sorted [first header word, sequence, quality] records of a FASTQ file ([] if missing).
sub reads {
    my ($path) = @_;
    return [] unless -e $path;
    my @lines = splitlines(read_text($path));
    @lines % 4 == 0 or fail(repr([$path, \@lines]));
    my @records;
    for (my $i = 0; $i < @lines; $i += 4) {
        my ($id) = split ' ', $lines[$i];
        defined $id or die "IndexError: list index out of range ($path)\n";
        push @records, [$id, $lines[$i + 1], $lines[$i + 3]];
    }
    return [sort { $a->[0] cmp $b->[0] || $a->[1] cmp $b->[1] || $a->[2] cmp $b->[2] } @records];
}

# Runs sdm in $root/$name; options: source, paired (1), extra ([]), valid (1),
# quality ('auto'), threads (4), demultiplex (0). Returns ([reads per mate], output).
sub run {
    my ($root, $name, %opt) = @_;
    my $paired = $opt{paired} // 1;
    my $valid = $opt{valid} // 1;
    my $quality = $opt{quality} // 'auto';
    my $threads = $opt{threads} // 4;
    my $directory = "$root/$name";
    mkdir $directory or die "Cannot create $directory: $!\n";
    my $options = "$directory/options.txt";
    my %versions = ('33' => '1', '64' => '2');
    write_text($options, "minSeqLength\t2\nmaxSeqLength\t1000\nminAvgQuality\t0\n"
        . "maxAmbiguousNT\t10\nkeepBarcodeSeq\t0\nfastqVersion\t" . ($versions{$quality} // $quality) . "\n");
    my @outputs = map { "$directory/out.$_.fq" } 1 .. $paired;
    my @command = ($SDM, '-options', $options, '-threads', $threads,
                   '-iniBlockSize', '1', '-o_fastq', join(',', @outputs),
                   '-log', "$directory/run.log");
    push @command, '-i', $opt{source} if defined $opt{source};
    push @command, @{ $opt{extra} // [] };
    if ($opt{demultiplex}) {
        mkdir "$directory/demux" or die "Cannot create $directory/demux: $!\n";
        push @command, '-o_demultiplex', "$directory/demux/";
    }
    my ($code, $output) = run_timeout(90, \@command, cwd => $directory, merge => 1);
    write_text("$directory/console.log", $output);
    ($code == 0 ? 1 : 0) == ($valid ? 1 : 0) or fail('(' . repr(\@command) . ", $code, " . repr($output) . ')');
    return ([map { reads($_) } @outputs], $output);
}

sub convert {
    my ($source, $target, $fmt, $reference) = @_;
    run_checked([$CONVERTER, '--convert', $source, $target, $fmt, defined $reference ? ($reference) : ()], merge => 0);
}

sub test_mapping {
    my ($root) = @_;
    # The dedicated alignment column can contain every HTS format in one run.
    my @files = (['A', 'a.sam'], ['B', 'b.bam'], ['C', 'c.cram'], ['D', 'd.fq']);
    for my $file (@files) {
        my ($sample, $filename) = @$file;
        my $sam = "$root/${sample}_mapping.sam";
        write_text($sam, $HEADER . record($sample));
        my $target = "$root/$filename";
        if ($filename =~ /\.sam\z/) {
            write_text($target, read_text($sam));
        } elsif ($filename =~ /\.fq\z/) {
            write_text($target, "\@$sample\n$SEQ\n+\n$QUAL\n");
        } else {
            my ($suffix) = $filename =~ /\.([^.]*)\z/;
            convert($sam, $target, $suffix);
        }
    }
    my $mapping;
    for my $order (['fastqFile', 'alignmentFile'], ['alignmentFile', 'fastqFile']) {
        $mapping = "$root/mixed.tsv";
        my @lines = ("#SampleID\t" . join("\t", @$order));
        for my $file (reverse @files) {
            my ($sample, $filename) = @$file;
            my %fields = (fastqFile => $sample eq 'D' ? $filename : '',
                          alignmentFile => $sample ne 'D' ? $filename : '');
            push @lines, "$sample\t" . join("\t", map { $fields{$_} } @$order);
        }
        write_text($mapping, join("\n", @lines) . "\n");
        my ($actual) = run($root, "mixed_$order->[0]", quality => '33', demultiplex => 1,
                           extra => ['-i_path', $root, '-map', $mapping]);
        same($actual->[0], [map { ["\@$_->[0]__$_->[0]", $SEQ, $QUAL] } @files]) or fail(repr($actual));
        for my $file (@files) {
            my $sample = $file->[0];
            my $output = "$root/mixed_$order->[0]/demux/$sample.fq";
            same(reads($output), [["\@$sample", $SEQ, $QUAL]]) or fail(repr([$output, reads($output)]));
        }
    }

    # Dedicated column alone, extensionless BAM, and blank optional file cells.
    write_text("$root/extensionless", read_bytes("$root/b.bam"));
    $mapping = "$root/alignment_only.tsv";
    write_text($mapping, "#SampleID\talignmentFile\tfnaFile\tqualFile\tMIDfqFile\n"
        . "A\ta.sam\t\t\t\nB\textensionless\t\t\t\nC\tc.cram\t\t\t\n");
    my ($actual) = run($root, 'alignment_only', extra => ['-i_path', $root, '-map', $mapping]);
    same($actual->[0], [map { ["\@${_}__$_", $SEQ, $QUAL] } qw(A B C)]) or fail(repr($actual));

    write_text($mapping, "#SampleID\talignmentFile\tfnaFile\nA\ta.sam\t\n");
    ($actual) = run($root, 'empty_fasta_column', extra => ['-i_path', $root, '-map', $mapping]);
    same($actual->[0], [['@A__A', $SEQ, $QUAL]]) or fail(repr($actual));

    write_text($mapping, "#SampleID\talignmentFile\tfastqFile\n"
        . "F\t\tinput.1.fq,input.2.fq\nA\tpairs.bam\t\n");
    ($actual) = run($root, 'mixed_pairs', paired => 2, quality => '33',
                    extra => ['-i_path', $root, '-map', $mapping]);
    for my $mate (1 .. @$actual) {
        my $output = $actual->[$mate - 1];
        # Existing per-file assignment prefixes R1; R2 retains its read header.
        my @expected = sort { $a->[0] cmp $b->[0] || $a->[1] cmp $b->[1] || $a->[2] cmp $b->[2] }
            map { my $sample = $_; map { [$mate == 1 ? sprintf('@%s__r%04d/1', $sample, $_) : sprintf('@r%04d/2', $_),
                                          $SEQ, $QUAL] } 0 .. 139 } ('F', 'A');
        same($output, \@expected)
            or fail(repr([$mate, [@$output[0 .. ($#$output < 1 ? $#$output : 1)]], scalar @$output]));
    }

    for my $fmt ('sam', 'bam', 'cram') {
        write_text($mapping, "#SampleID\talignmentFile\nA\tpairs.$fmt\n");
        ($actual) = run($root, "mapped_pairs_$fmt", paired => 2, quality => '64',
                        extra => ['-i_path', $root, '-map', $mapping]);
        !grep({ @$_ != 140 } @$actual) or fail(repr($actual));
        !grep({ $_->[1] ne $SEQ || $_->[2] ne $QUAL } map { @$_ } @$actual) or fail(repr($actual));
    }
    write_text($mapping, "#SampleID\talignmentFile\nA\texternal.cram\n");
    ($actual) = run($root, 'mapped_reference', paired => 2,
                    extra => ['-i_path', $root, '-map', $mapping, '-cramRef', "$root/reference.fa"]);
    !grep({ @$_ != 140 } @$actual) or fail(repr($actual));

    # One alignment input shared by two barcode mapping rows retains grouping.
    my $tagged = "$root/mapped_tags.sam";
    write_text($tagged, $HEADER . record('a', tag => "\tBC:Z:ACGT") . record('b', tag => "\tBC:Z:TTTT"));
    write_text($mapping, "#SampleID\talignmentFile\tBarcodeSequence\n"
        . "A\tmapped_tags.sam\tACGT\nB\tmapped_tags.sam\tTTTT\n");
    ($actual) = run($root, 'mapped_tags', extra => ['-i_path', $root, '-map', $mapping, '-htsBarcode', 'BC']);
    @{ $actual->[0] } == 2 && same_set([map { substr($_->[0], 0, 2) } @{ $actual->[0] }], ['@A', '@B'])
        or fail(repr($actual));

    # Short relative input directories must be resolved just like absolute ones.
    write_text($mapping, "#SampleID\talignmentFile\nA\ta.sam\n");
    ($actual) = run($root, 'mapped_relative', extra => ['-i_path', '..', '-map', $mapping]);
    same($actual->[0], [['@A__A', $SEQ, $QUAL]]) or fail(repr($actual));

    my @invalid = (
        ['both', "#SampleID\tfastqFile\talignmentFile\nA\td.fq\ta.sam\n", 'exactly one'],
        ['missing', "#SampleID\tfastqFile\talignmentFile\nA\t\t\n", 'exactly one'],
        ['missing_after_valid', "#SampleID\talignmentFile\nA\ta.sam\nB\t\n", 'exactly one'],
        ['wrong_format', "#SampleID\talignmentFile\nA\td.fq\n", 'requires SAM/BAM/CRAM'],
        ['two_files', "#SampleID\talignmentFile\nA\ta.sam,b.bam\n", 'accepts one'],
        ['mid', "#SampleID\talignmentFile\tMIDfqFile\nA\ta.sam\td.fq\n", 'cannot be combined'],
        ['quality', "#SampleID\talignmentFile\tqualFile\nA\ta.sam\treads.qual\n", 'qualFile'],
        ['fasta', "#SampleID\talignmentFile\tfnaFile\nA\ta.sam\treads.fa\n", 'fnaFile'],
        ['duplicate_header', "#SampleID\talignmentFile\talignmentFile\nA\ta.sam\tb.bam\n", 'ambiguous entries'],
    );
    for my $case (@invalid) {
        my ($name, $text, $error) = @$case;
        write_text($mapping, $text);
        my ($result, $log) = run($root, "invalid_map_$name", valid => 0,
                                 extra => ['-i_path', $root, '-map', $mapping]);
        index($log, $error) >= 0 && same($result, [[]]) or fail(repr([$name, $result, $log]));
    }
}

sub tests {
    my ($root) = @_;
    my $sam = "$root/pairs.sam";
    write_text($sam, $HEADER . join('', map {
        my $name = sprintf('r%04d', $_);
        record($name, flag => 145, seq => reverse_complement($SEQ), qual => scalar reverse($QUAL))
            . record($name, flag => 65)
    } 0 .. 139));
    my @expected = map { my $mate = $_; [map { [sprintf('@r%04d/%d', $_, $mate), $SEQ, $QUAL] } 0 .. 139] } 1, 2;
    for my $fmt ('sam', 'bam', 'cram') {
        my $source = $fmt eq 'sam' ? $sam : "$root/pairs.$fmt";
        convert($sam, $source, $fmt) if $fmt ne 'sam';
        my ($actual) = run($root, "pairs_$fmt", source => $source, paired => 2, quality => '64');
        same($actual, \@expected) or fail(repr([$fmt, [@$actual ? $actual->[0] : ()]]));
        my ($limited) = run($root, "limit_$fmt", source => $source, paired => 2, extra => ['-XfirstReadsRead', '6']);
        same($limited, [map { [@$_[0 .. 2]] } @expected]) or fail(repr([$fmt, $limited]));
    }
    my $reference = "$root/reference.fa";
    write_text($reference, ">chr1\n" . ('A' x 1000) . "\n");
    write_text("$root/reference.fa.fai", "chr1\t1000\t6\t1000\t1001\n");
    my $external_cram = "$root/external.cram";
    convert($sam, $external_cram, 'cram', $reference);
    my ($actual) = run($root, 'external_reference', source => $external_cram, paired => 2,
                       extra => ['-cramRef', $reference]);
    same($actual, \@expected) or fail();
    # Equivalent FASTQ runs through the existing reader to detect HTS-only drift.
    my @fqs = ("$root/input.1.fq", "$root/input.2.fq");
    for my $mate (1, 2) {
        write_text($fqs[$mate - 1], join('', map { sprintf("\@r%04d/%d\n%s\n+\n%s\n", $_, $mate, $SEQ, $QUAL) } 0 .. 139));
    }
    ($actual) = run($root, 'fastq', source => join(',', @fqs), paired => 2, quality => '33');
    same($actual, \@expected) or fail(repr([map {
        my ($a, $e) = ($actual->[$_], $expected[$_]);
        [scalar @$a, scalar @$e, [@$a[0 .. ($#$a < 1 ? $#$a : 1)]], [@$e[0 .. 1]]]
    } 0 .. ($#$actual < $#expected ? $#$actual : $#expected)]));
    ($actual) = run($root, 'only_r2', source => "$root/pairs.bam", extra => ['-onlyPair', '2']);
    same($actual->[0], $expected[1]) or fail();

    for my $dual (0, 1) {
        my $label = $dual ? 'True' : 'False';  # str(bool) in the former Python names
        my $mapping = "$root/barcode_$label.tsv";
        write_text($mapping, "#SampleID\tBarcodeSequence" . ($dual ? "\tBarcode2ndPair" : '')
            . "\nA\tACGT" . ($dual ? "\tTGCA" : '')
            . ($dual ? "\nB\tACGT" : "\nB\tTTTT") . ($dual ? "\tCCCC" : '') . "\n");
        my $tagged = "$root/tagged_$label.sam";
        my ($bc_a, $bc_b) = $dual ? ('ACGT-TGCA', 'ACGT-CCCC') : ('ACGT', 'TTTT');
        write_text($tagged, $HEADER . record('a', flag => 65, tag => "\tBC:Z:$bc_a") . record('a', flag => 129)
            . record('b', flag => 65) . record('b', flag => 129, tag => "\tBC:Z:$bc_b")
            . record('c', flag => 65, tag => "\tBC:Z:GGGG") . record('c', flag => 129));
        for my $fmt ('sam', 'bam', 'cram') {
            my $source = $fmt eq 'sam' ? $tagged : "$root/tagged_$label.$fmt";
            convert($tagged, $source, $fmt) if $fmt ne 'sam';
            ($actual) = run($root, "tags_${label}_$fmt", source => $source, paired => 2,
                            extra => ['-map', $mapping, '-htsBarcode', 'BC'], demultiplex => 1);
            for my $mate (1 .. @$actual) {
                my $output = $actual->[$mate - 1];
                @$output == 2 or fail(repr([$label, $fmt, $actual]));
                !grep({ $_->[1] ne $SEQ || $_->[2] ne $QUAL } @$output) or fail(repr($actual));
                grep({ $_->[0] =~ /\A\@A/ && $_->[0] =~ /a\/$mate\z/ } @$output) or fail(repr($actual));
                grep({ $_->[0] =~ /\A\@B/ && $_->[0] =~ /b\/$mate\z/ } @$output) or fail(repr($actual));
                for my $sample ('A', 'B') {
                    my $split = reads("$root/tags_${label}_$fmt/demux/$sample.$mate.fq");
                    @$split == 1 && $split->[0][0] eq '@' . lc($sample) . "/$mate"
                        && $split->[0][1] eq $SEQ && $split->[0][2] eq $QUAL or fail(repr($split));
                }
            }
        }
        # Dual-index BC tags can also identify singleton records.
        write_text($tagged, $HEADER . record('single', tag => "\tBC:Z:$bc_a"));
        ($actual) = run($root, "tags_single_$label", source => $tagged,
                        extra => ['-map', $mapping, '-htsBarcode', 'BC']);
        @{ $actual->[0] } == 1 && $actual->[0][0][1] eq $SEQ && $actual->[0][0][2] eq $QUAL or fail(repr($actual));
    }

    # Inline barcode mode remains the default and physically removes the barcode.
    my $mapping = "$root/inline.tsv";
    write_text($mapping, "#SampleID\tBarcodeSequence\nA\tAAAA\nB\tCCCC\n");
    my $inline = "$root/inline.sam";
    write_text($inline, $HEADER . record('inline', seq => "AAAA$SEQ", qual => "IIII$QUAL", tag => "\tBC:Z:CCCC"));
    ($actual) = run($root, 'inline', source => $inline, extra => ['-map', $mapping]);
    @{ $actual->[0] } == 1 && $actual->[0][0][0] =~ /\A\@A/ && $actual->[0][0][1] eq $SEQ && $actual->[0][0][2] eq $QUAL
        or fail(repr($actual));

    # Keep compatibility with alignment paths in the legacy fastqFile column.
    for my $sample ('A', 'B') {
        my $source = "$root/$sample.sam";
        write_text($source, $HEADER . record($sample));
        convert($source, "$root/$sample.bam", 'bam');
    }
    for my $column ('fastqFile') {
        $mapping = "$root/$column.tsv";
        write_text($mapping, "#SampleID\t$column\nA\tA.bam\nB\tB.bam\n");
        ($actual) = run($root, "files_$column", extra => ['-i_path', "$root/", '-map', $mapping]);
        @{ $actual->[0] } == 2 && !grep({ $_->[1] ne $SEQ } @{ $actual->[0] }) or fail(repr($actual));
        same_set([map { substr($_->[0], 0, 2) } @{ $actual->[0] }], ['@A', '@B']) or fail(repr($actual));
    }

    test_mapping($root);

    my $bad = "$root/bad.sam";
    (my $coordinate = $HEADER) =~ s/queryname/coordinate/g;
    write_text($bad, $coordinate . record('a', flag => 65) . record('a', flag => 129));
    my (undef, $log) = run($root, 'bad_sort', source => $bad, paired => 2, valid => 0);
    index($log, 'query-name sorted') >= 0 or fail();
    write_text($bad, $HEADER . record('a', qual => '*'));
    (undef, $log) = run($root, 'bad_quality', source => $bad, valid => 0, extra => ['-ignore_IO_errors', '1']);
    index($log, 'Missing or out-of-range QUAL') >= 0 or fail();
    # Explicit input aliases also route through the common format detector.
    ($actual) = run($root, 'explicit', extra => ['-i_bam', "$root/A.bam"]);
    same($actual->[0], [['@A', $SEQ, $QUAL]]) or fail();
}

eval {
    length($QUAL) == length($SEQ) or fail();
    my $tmp = make_tempdir('sdm-hts-pipeline-');
    my $ok = eval { tests($tmp); 1 };
    my $error = $@;
    remove_tree($tmp);
    die $error unless $ok;
    print "All HTS pipeline tests passed\n";
    1;
} or do { print STDERR $@; exit 1; };
