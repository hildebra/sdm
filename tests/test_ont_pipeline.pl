#!/usr/bin/env perl
# Deterministic single-end ONT integration tests; pass the SDM executable path.
#
# Synthetic adapter/barcode/spacer/primer layouts, not a kit certification.
# Uses the existing pipeline test reader/runner; fixtures are retained on failure.
# Usage: perl tests/test_ont_pipeline.pl /path/to/sdm
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Path qw(rmtree);
use Time::HiRes qw(clock_gettime CLOCK_MONOTONIC);
use PyRandom;
use SdmTest qw(read_text write_text splitlines write_gzip make_tempdir);
use ThoroughAudit qw($SDM records run RC run_process fail repr);

$| = 1;

my $RNG = PyRandom->new(351);
sub random_dna { my ($n) = @_; return $RNG->choices('ACGT', $n); }
my @BARS = ('ACGTCAGTGCTAGACG', 'TGCATCGACAGTTCGA');
my ($FWD, $REV) = ('GATCTGACCGTACGTA', 'CTAGGCTACGACTGAC');
my $BODY = random_dna(420);
my $SECOND = random_dna(420);

# FASTQ of [sequence, quality string] reads; gzipped when the name ends in .gz.
sub write_fastq {
    my ($path, $reads) = @_;
    my $text = '';
    my $i = 0;
    for my $read (@$reads) {
        $text .= "\@r$i\n$read->[0]\n+\n$read->[1]\n";
        ++$i;
    }
    if ($path =~ m{[^/]\.gz\z}) { write_gzip($path, $text); }
    else { write_text($path, $text); }
}

sub with_quality {
    my ($seq) = @_;
    return [$seq, join '', map { chr(33 + 25 + $_ % 15) } 0 .. length($seq) - 1];
}

sub reverse_read {
    my ($read) = @_;
    return [RC($read->[0]), scalar reverse $read->[1]];
}

# Returns (read, quality string of the body inside the read).
# Options: body ($BODY), rear (undef), adapter (37), spacer (45), primers (1).
sub layout {
    my ($barcode, %options) = @_;
    my $body = exists $options{body} ? $options{body} : $BODY;
    my $rear = $options{rear};
    my $adapter = $options{adapter} // 37;
    my $spacer = $options{spacer} // 45;
    my $primers = $options{primers} // 1;
    my $front = random_dna($adapter);
    my $left = $front . $barcode . random_dna($spacer);
    my $right = '';
    if (defined $rear && length $rear) {
        my $outer = random_dna(31);
        $right = $outer . RC($rear) . random_dna(23);
    }
    my $seq = $left . ($primers ? $FWD : '') . $body . ($primers ? RC($REV) : '') . $right;
    my $read = with_quality($seq);
    my $begin = length($left) + ($primers ? length($FWD) : 0);
    return ($read, substr($read->[1], $begin, length $body));
}

# Options: errors (1), primers (1).
sub options {
    my ($d, %options) = @_;
    my $errors = $options{errors} // 1;
    my $primers = $options{primers} // 1;
    my @settings = (minSeqLength => 2, maxSeqLength => 20000, minAvgQuality => 0,
                    QualWindowThreshhold => 0, TrimWindowThreshhold => 0,
                    maxAccumulatedError => -1, BinErrorModelAlpha => -1,
                    maxAmbiguousNT => 0, maxHomonucleotide => 0, trimHomonucleotide => 0,
                    TruncateSequenceLength => -1, maxBarcodeErrs => $errors, maxPrimerErrs => 0,
                    keepBarcodeSeq => 0, keepPrimerSeq => 0,
                    RejectSeqWithoutFwdPrim => $primers ? 'T' : 'F',
                    RejectSeqWithoutRevPrim => $primers ? 'T' : 'F');
    my $text = '';
    for (my $i = 0; $i < @settings; $i += 2) { $text .= "$settings[$i]\t$settings[$i + 1]\n"; }
    write_text("$d/options.txt", $text);
}

# Options: barcodes (\@BARS; undef for none), primers (1), files (undef), groups (0).
sub mapping {
    my ($d, %options) = @_;
    my $barcodes = exists $options{barcodes} ? $options{barcodes} : \@BARS;
    my $primers = $options{primers} // 1;
    my $files = $options{files};
    my $groups = $options{groups};
    my @columns = ('#SampleID', defined $barcodes ? ('BarcodeSequence') : ());
    push @columns, 'LinkerPrimerSequence', 'ReversePrimer' if $primers;
    push @columns, 'fastqFile';
    push @columns, 'SequencingRun', 'CombineSamples' if $groups;
    my @rows;
    for my $i (0 .. (defined $barcodes ? @$barcodes : @$files) - 1) {
        my @row = ("S$i", defined $barcodes ? ($barcodes->[$i]) : ());
        push @row, $FWD, $REV if $primers;
        push @row, $files && @$files ? $files->[$i] : 'in.fq.gz';
        push @row, "run$i", "group$i" if $groups;
        push @rows, join("\t", @row);
    }
    write_text("$d/map.tsv", join("\t", @columns) . "\n" . join("\n", @rows) . "\n");
}

sub args {
    my ($d, $extra) = @_;
    return ['-ontMode', '1', '-sample_sep', '___', '-options', "$d/options.txt", @{ $extra // [] }];
}

sub counters {
    my ($d) = @_;
    my $text = read_text("$d/filter.log");
    my %result;
    for my $name ('assigned', 'unassigned', 'ambiguous', 'conflicting ends') {
        $text =~ /ONT \Q$name\E:\s+([\d,]+)/
            or die "AttributeError: 'NoneType' object has no attribute 'group' (ONT $name)\n";
        (my $value = $1) =~ s/,//g;
        $result{$name} = int $value;
    }
    return \%result;
}

sub counters_are {
    my ($observed, %expected) = @_;
    return 0 unless scalar(keys %$observed) == scalar(keys %expected);
    for my $key (keys %expected) {
        return 0 unless exists $observed->{$key} && $observed->{$key} == $expected{$key};
    }
    return 1;
}

# Python == of two lists of strings.
sub same_strings {
    my ($a, $b) = @_;
    return 0 unless @$a == @$b;
    for my $i (0 .. $#$a) { return 0 unless $a->[$i] eq $b->[$i]; }
    return 1;
}

# Python == of two record lists ([name, sequence, [qualities]]).
sub same_records {
    my ($a, $b) = @_;
    return 0 unless @$a == @$b;
    for my $i (0 .. $#$a) {
        my ($x, $y) = ($a->[$i], $b->[$i]);
        return 0 unless $x->[0] eq $y->[0] && $x->[1] eq $y->[1] && @{ $x->[2] } == @{ $y->[2] };
        for my $j (0 .. $#{ $x->[2] }) { return 0 unless $x->[2][$j] == $y->[2][$j]; }
    }
    return 1;
}

# Python ordering of lists of strings (element-wise, then shorter first).
sub list_cmp {
    my ($a, $b) = @_;
    for my $i (0 .. ($#$a < $#$b ? $#$a : $#$b)) {
        my $c = $a->[$i] cmp $b->[$i];
        return $c if $c;
    }
    return @$a <=> @$b;
}

sub sequences { return map { $_->[1] } @_; }

sub matching {
    my ($d, $threads) = @_;
    my (@expected, @reads);
    # Exact, internal substitution, insertion and deletion, both read directions.
    my $bc = $BARS[0];
    my @variants = ($bc, substr($bc, 0, 6) . (substr($bc, 6, 1) ne 'A' ? 'A' : 'C') . substr($bc, 7),
                    substr($bc, 0, 7) . 'T' . substr($bc, 7), substr($bc, 0, 7) . substr($bc, 8));
    for my $i (0 .. $#variants) {
        for my $reverse (0, 1) {
            my ($read, $qual) = layout($variants[$i], rear => $bc, adapter => 17 + $i * 11, spacer => 32 + $i * 9);
            push @reads, $reverse ? reverse_read($read) : $read;
            push @expected, ['S0', $BODY, $qual];
        }
    }
    # Rear-only barcode must also identify a read in either orientation.
    for my $reverse (0, 1) {
        my ($read, $qual) = layout('', rear => $BARS[1], adapter => 0, spacer => 18);
        push @reads, $reverse ? reverse_read($read) : $read;
        push @expected, ['S1', $BODY, $qual];
    }
    write_fastq("$d/in.fq.gz", \@reads);
    mapping($d); options($d);
    run($d, args($d), threads => $threads);
    my @output = records("$d/out.fq");
    my @observed = sort { list_cmp($a, $b) }
        map { [substr((split /___/, $_->[0], -1)[0] // '', 1), $_->[1], join('', map { chr($_ + 33) } @{ $_->[2] })] } @output;
    my @sorted = sort { list_cmp($a, $b) } @expected;
    my $same = @observed == @sorted;
    for my $i (0 .. $#observed) { $same &&= same_strings($observed[$i], $sorted[$i]); }
    $same or fail(repr(\@observed, \@sorted));
    counters_are(counters($d), assigned => 10, unassigned => 0, ambiguous => 0, 'conflicting ends' => 0)
        or fail(repr(counters($d)));
}

sub rejection {
    my ($d, $ends) = @_;
    my $bc = $BARS[0];
    my @reads = ((layout($bc, rear => $bc))[0], (layout($bc))[0],
                 (layout($bc, rear => $BARS[1]))[0],
                 (layout('G' x length $bc))[0], (layout('G' x length($bc), rear => $bc))[0]);
    write_fastq("$d/in.fq.gz", \@reads);
    mapping($d); options($d);
    run($d, args($d, ['-ontBarcodeEnds', $ends]));
    my $assigned = $ends eq 'either' ? 3 : 1;
    records("$d/out.fq") == $assigned or fail();
    counters_are(counters($d), assigned => $assigned, unassigned => 4 - $assigned, ambiguous => 0,
                 'conflicting ends' => 1) or fail(repr(counters($d)));
}

sub ties {
    my ($d, $exact) = @_;
    my $bc = $BARS[0];
    my ($bars, $read);
    if ($exact) {
        # Two different exact sample barcodes in one end window.
        ($bars, $read) = (\@BARS, (layout($BARS[0] . 'TT' . $BARS[1]))[0]);
    }
    else {
        $bars = [$bc, substr($bc, 0, 6) . 'C' . substr($bc, 7)];
        $read = (layout(substr($bc, 0, 6) . 'A' . substr($bc, 7)))[0];
    }
    write_fastq("$d/in.fq.gz", [$read, reverse_read($read)]);
    mapping($d, barcodes => $bars); options($d);
    run($d, args($d));
    records("$d/out.fq") == 0 or fail();
    counters($d)->{ambiguous} == 2 or fail(repr(counters($d)));
}

sub boundaries {
    my ($d, $offset, $window, $accepted, $short) = @_;
    my $body = $short ? 'TTAAG' : $BODY;
    my $seq = 'G' x $offset . $BARS[0] . $body;
    write_fastq("$d/in.fq.gz", [with_quality($seq), reverse_read(with_quality($seq))]);
    mapping($d, primers => 0); options($d, errors => 0, primers => 0);
    run($d, args($d, ['-barcodeSearchWindow', "$window"]));
    my @output = records("$d/out.fq");
    same_strings([sort { $a cmp $b } sequences(@output)], $accepted ? [sort { $a cmp $b } $body, RC($body)] : []) or fail(repr(\@output));
    counters($d)->{assigned} == ($accepted ? 2 : 0) or fail(repr(counters($d)));
}

sub already_trimmed {
    my ($d, $threads, $per_file, $primer_bearing) = @_;
    $primer_bearing = $primer_bearing ? 1 : 0;  # defaults False, not the helpers' default
    if ($per_file) {
        my @reads = ([(with_quality($BODY)) x 3], [(with_quality($BODY)) x 2, with_quality($SECOND)]);
        my @files = ('first.fq.gz', 'second.fq');
        write_fastq("$d/$files[$_]", $reads[$_]) for 0 .. 1;
        mapping($d, barcodes => undef, primers => 0, files => \@files, groups => 1);
    }
    else {
        my @rs = ((with_quality($BARS[0] . $BODY)) x 3, (with_quality($BARS[1] . $BODY)) x 2,
                  with_quality($BARS[1] . $SECOND));
        if ($primer_bearing) {
            my $first = (layout($BARS[0], rear => $BARS[0]))[0];
            my $second = reverse_read((layout($BARS[1], rear => $BARS[1]))[0]);
            my $third = (layout($BARS[1], body => $SECOND))[0];
            @rs = (($first) x 3, ($second) x 2, $third);
        }
        write_fastq("$d/in.fq.gz", \@rs);
        mapping($d, primers => $primer_bearing);
    }
    options($d, errors => 0, primers => $primer_bearing);
    my @extra = ('-o_dereplicate', "$d/derep.fas", '-derep_format', 'fa', '-min_derep_copies', '1',
                 '-o_demultiplex', "$d/", '-DemultiBPperSR', '0');
    run($d, args($d, \@extra), threads => $threads);
    my %counts;
    ++$counts{$_} for sequences(records("$d/out.fq"));
    my %want = ($BODY => 5, $SECOND => 1);
    scalar(keys %counts) == scalar(keys %want) && !grep { ($counts{$_} // 0) != $want{$_} } keys %want or fail(repr(\%counts));
    my $prefix = 'S';  # Existing per-sample filenames; headers/map carry CombineSamples.
    for my $pair ([0, 3], [1, 3]) {
        my ($sample, $count) = @$pair;
        records("$d/$prefix$sample.fq") == $count or fail();
    }
    my @derep = splitlines(read_text("$d/derep.fas"));
    my %derepSeqs = map { $derep[$_] => 1 } grep { $_ % 2 } 0 .. $#derep;
    @derep == 4 && scalar(keys %derepSeqs) == 2 && $derepSeqs{$BODY} && $derepSeqs{$SECOND} or fail(repr(\@derep));
    my @hq = records("$d/derep.1.hq.fq");
    my %hqSeqs = map { $_ => 1 } sequences(@hq);
    @hq == 2 && scalar(keys %hqSeqs) == 2 && $hqSeqs{$BODY} && $hqSeqs{$SECOND} or fail(repr(\@hq));
    my @table = splitlines(read_text("$d/derep.map"));
    my %rows;
    for my $line (@table[1 .. $#table]) {
        my @fields = $line eq '' ? ('') : split /\t/, $line, -1;
        my $id = $fields[0] eq '' ? '' : (split /;/, $fields[0], -1)[0];
        $rows{$id} = [@fields[1 .. $#fields]];
    }
    for (my $i = 0; $i < @derep; $i += 2) {
        my $id = substr($derep[$i], 1);
        my $key = $id eq '' ? '' : (split /;/, $id, -1)[0];
        my $expect = $derep[$i + 1] eq $BODY ? ['0:3', '1:2'] : ['1:1'];
        die "KeyError: '$key'\n" unless exists $rows{$key};
        same_strings([sort @{ $rows{$key} }], $expect) or fail(repr(\%rows, $expect));
    }
    counters($d)->{assigned} == 6 or fail(repr(counters($d)));
    # Pass the emitted map and HQ representatives through the existing matrix path.
    my @seed_ids = map { substr($_->[0], 1) } @hq;
    write_text("$d/assign.uc", join '', map { "$seed_ids[$_]\totu" . ($_ + 1) . "\t*\n" } 0 .. $#seed_ids);
    (my $fallback = join '', map { ">$_->[0]\n$_->[1]\n" } @hq) =~ s/>\@/>/g;
    write_text("$d/fallback.fa", $fallback);
    my @command = ($SDM, '-i_fastq', "$d/derep.1.hq.fq", '-paired', '1', '-i_qual_offset', '33',
                   '-o_fna', "$d/seeds.fa", '-uparseVer', '12', '-optimalRead2Cluster', "$d/assign.uc",
                   '-derep_map', "$d/derep.map", '-OTU_fallback', "$d/fallback.fa",
                   '-otu_matrix', "$d/matrix.tsv", '-log', "$d/matrix.log");
    my ($code, $stdout, $stderr) = run_process(\@command, merge => 0, timeout => 60);
    write_text("$d/matrix.console", $stdout . $stderr);
    $code == 0 or fail($stdout . $stderr);
    my @matrix = splitlines(read_text("$d/matrix.tsv"));
    my @cells = sort { list_cmp($a, $b) }
        map { my @f = $_ eq '' ? ('') : split /\t/, $_, -1; [@f[1 .. $#f]] } @matrix[1 .. $#matrix];
    @cells == 2 && same_strings($cells[0], ['0', '1']) && same_strings($cells[1], ['3', '2'])
        or fail(repr(\@matrix));
}

sub per_file_primers {
    my ($d) = @_;
    my $first = (layout('', adapter => 23, spacer => 55))[0];
    my $second = reverse_read((layout('', adapter => 31, spacer => 52))[0]);
    write_fastq("$d/sample.fq", [$first, $second]);
    mapping($d, barcodes => undef, files => ['sample.fq']); options($d);
    run($d, args($d, ['-ontBarcodeEnds', 'both']));  # No barcode requirements in per-file mode.
    same_strings([sequences(records("$d/out.fq"))], [$BODY, $BODY]) or fail();
    counters($d)->{assigned} == 2 or fail();
}

sub runtime {
    my ($d) = @_;
    my ($read) = layout(substr($BARS[0], 0, 7) . 'T' . substr($BARS[0], 7), rear => $BARS[0]);
    write_fastq("$d/in.fq.gz", [($read, reverse_read($read)) x 2000]);
    mapping($d, barcodes => [@BARS, map { random_dna(24) } 1 .. 22]); options($d);
    my $start = clock_gettime(CLOCK_MONOTONIC); run($d, args($d), threads => 4);
    my $elapsed = clock_gettime(CLOCK_MONOTONIC) - $start;
    records("$d/out.fq") == 4000 or fail();
    printf "ONT runtime sanity: 4,000 reads with barcode indels, 24-barcode panel, %.2fs\n", $elapsed;
}

sub primer_controls {
    my ($d) = @_;
    my ($read) = layout($BARS[0], rear => $BARS[0]);
    write_fastq("$d/in.fq.gz", [$read, reverse_read($read)]);
    mapping($d); options($d);
    my $path = "$d/options.txt";
    (my $text = read_text($path)) =~ s/keepPrimerSeq\t0/keepPrimerSeq\t1/g;
    write_text($path, $text);
    run($d, args($d));
    same_strings([sequences(records("$d/out.fq"))], [($FWD . $BODY . RC($REV)) x 2]) or fail();
    # A required but absent primer is an existing primer rejection, after assignment.
    write_fastq("$d/in.fq.gz", [with_quality($BARS[0] . $BODY)]);
    options($d);
    run($d, args($d));
    records("$d/out.fq") == 0 && counters($d)->{assigned} == 1 or fail();
    read_text("$d/filter.log") =~ /Forward primer detected[^\n]*0 / or fail();
    # Reverse-only primer columns use the same trim/orientation machinery.
    ($read) = layout($BARS[0]);
    (my $trimmed = $read->[0]) =~ s/\Q$FWD\E//g;
    $read = with_quality($trimmed);
    write_fastq("$d/in.fq.gz", [$read, reverse_read($read)]);
    write_text("$d/map.tsv", "#SampleID\tBarcodeSequence\tReversePrimer\tfastqFile\n"
                             . "S0\t$BARS[0]\t$REV\tin.fq.gz\n");
    run($d, args($d));
    # Without a forward primer the unspecified front spacer remains.
    my @output = records("$d/out.fq");
    @output == 2 && $output[0][1] eq $output[1][1]
        && length($output[0][1]) >= length($BODY)
        && substr($output[0][1], -length($BODY)) eq $BODY or fail();
}

sub extra_edges {
    my ($d) = @_;
    # Two internal substitutions are beyond budget 1 and accepted at budget 2.
    my $bc = $BARS[0];
    my $changed = substr($bc, 0, 4) . 'A' . substr($bc, 5, 5) . 'A' . substr($bc, 11);
    my $read = (layout($changed))[0];
    write_fastq("$d/in.fq.gz", [$read, reverse_read($read)]);
    mapping($d); options($d);
    run($d, args($d));
    counters($d)->{unassigned} == 2 or fail();
    options($d, errors => 2);
    run($d, args($d));
    records("$d/out.fq") == 2 or fail();
    # Missing ends and reads shorter than a barcode cannot satisfy both.
    write_fastq("$d/in.fq.gz", [with_quality('ACGT'), with_quality($BARS[0] . 'TTAAG')]);
    mapping($d, primers => 0); options($d, errors => 0, primers => 0);
    run($d, args($d, ['-ontBarcodeEnds', 'both']));
    counters($d)->{unassigned} == 2 or fail();
    # A palindromic barcode seen from both ends is only one physical occurrence.
    write_fastq("$d/in.fq.gz", [with_quality('ACGTACGTTTAAG')]);
    mapping($d, barcodes => ['ACGTACGT'], primers => 0);
    run($d, args($d, ['-ontBarcodeEnds', 'both']));
    counters($d)->{ambiguous} == 1 && records("$d/out.fq") == 0 or fail();
    # Inconsistent primer strand evidence is rejected without choosing a rescue.
    write_fastq("$d/in.fq.gz", [with_quality($BARS[0] . $FWD . $BODY . RC($FWD))]);
    mapping($d); options($d);
    run($d, args($d));
    counters($d)->{ambiguous} == 1 or fail();
    # Mixed primer cells: an empty first sample must not disable another sample.
    write_fastq("$d/in.fq.gz", [(layout($BARS[1]))[0]]);
    my $path = "$d/map.tsv";
    my $primerCells = "$FWD\t$REV";
    (my $text = read_text($path)) =~ s/\Q$primerCells\E/\t/;
    write_text($path, $text);
    run($d, args($d));
    same_strings([sequences(records("$d/out.fq"))], [$BODY]) or fail();
}

sub disabled_mode {
    my ($d) = @_;
    my $bc = $BARS[0];
    my $substitution = substr($bc, 0, 6) . 'A' . substr($bc, 7);
    my $insertion = substr($bc, 0, 7) . 'T' . substr($bc, 7);
    my @reads = map { with_quality($_ . $BODY) } ($bc, $substitution, $insertion, 'G' x 60 . $bc);
    write_fastq("$d/in.fq.gz", \@reads);
    mapping($d, primers => 0); options($d, primers => 0);
    run($d, ['-options', "$d/options.txt"]);
    my @default = records("$d/out.fq");
    run($d, ['-options', "$d/options.txt", '-ontMode', '0']);
    same_records([records("$d/out.fq")], \@default) && @default == 2 or fail();
    !grep { $_ ne $BODY } sequences(@default) or fail();
    index(read_text("$d/filter.log"), 'ONT assigned') < 0 or fail();
    run($d, args($d));
    records("$d/out.fq") == 4 or fail();
}

sub invalid {
    my ($d) = @_;
    write_fastq("$d/in.fq.gz", [with_quality($BARS[0] . $BODY)]);
    mapping($d, primers => 0); options($d, primers => 0);
    my @cases = ([['-ontMode', 'bad'], '-ontMode'], [['-ontBarcodeEnds', 'bad'], '-ontBarcodeEnds'],
                 [['-paired', '2'], 'single-end'], [['-onlyPair', '1'], 'single-end'],
                 [['-i_MID_fastq', 'missing.fq'], 'single-end'], [['-GoldenAxe', '1'], 'single-end']);
    push @cases, map { [['-barcodeSearchWindow', $_], '-barcodeSearchWindow'] }
        '0', '-1', '1.5', 'x', '10001', '9999999999999999999999999';
    for my $case (@cases) {
        my ($extra, $message) = @$case;
        my $console = run($d, args($d, $extra), valid => 0);
        index($console, $message) >= 0 or fail($console);
    }
    for my $value ('-1', '4', '1x') {
        options($d, errors => $value, primers => 0);
        index(run($d, args($d), valid => 0), 'maxBarcodeErrs') >= 0 or fail();
    }
    options($d, primers => 0);
    for my $column ('Barcode2ndPair', 'MIDfqFile', 'alignmentFile', 'SampleIDinHead') {
        mapping($d, primers => 0);
        my $path = "$d/map.tsv"; my @lines = splitlines(read_text($path));
        write_text($path, $lines[0] . "\t" . $column . "\n" . join("\n", map { "$_\t" } @lines[1 .. $#lines]) . "\n");
        index(run($d, args($d), valid => 0), 'ONT') >= 0 or fail();
    }
}

sub main {
    my $root = make_tempdir('sdm-ont-pipeline-');
    my @cases = map { ["matching_$_", \&matching, [$_]] } 1, 4;
    push @cases, map { ["rejection_$_", \&rejection, [$_]] } 'either', 'both';
    push @cases, ['ties', \&ties, []], ['exact_ties', \&ties, [1]],
                 ['last_start', \&boundaries, [19, 20, 1]], ['outside', \&boundaries, [20, 20, 0]],
                 ['one_base_window', \&boundaries, [0, 1, 1]], ['short', \&boundaries, [0, 200, 1, 1]],
                 ['per_file_primers', \&per_file_primers, []];
    for my $t (1, 4) {
        push @cases, ["counts_${t}_$_->[0]", \&already_trimmed, [$t, $_->[1]]] for ['False', 0], ['True', 1];
    }
    push @cases, map { ["primer_counts_$_", \&already_trimmed, [$_, 0, 1]] } 1, 4;
    push @cases, ['primer_controls', \&primer_controls, []], ['extra_edges', \&extra_edges, []],
                 ['disabled_mode', \&disabled_mode, []], ['invalid', \&invalid, []], ['runtime', \&runtime, []];
    my $ok = eval {
        for my $case (@cases) {
            my ($name, $test, $values) = @$case;
            my $d = "$root/$name"; mkdir $d or die "Cannot create $d: $!\n"; $test->($d, @$values);
            print "PASS $name\n";
        }
        1;
    };
    if (!$ok) {
        print "Fixtures retained at $root\n";
        die $@;
    }
    rmtree($root);
    print "ONT pipeline regressions passed\n";
}

eval { main(); 1 } or do { print STDERR $@; exit 1; };
