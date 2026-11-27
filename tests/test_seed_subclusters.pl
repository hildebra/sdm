#!/usr/bin/env perl
# Preprocess real multi-sample reads, then extend seeds from exact FASTQ exports.
#
# Run: perl tests/test_seed_subclusters.pl /path/to/sdm [legacy-binary]
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Basename qw(basename);
use File::Path qw(rmtree);
use File::Spec;
use List::Util qw(min);
use POSIX ();
use PyRandom;
use SdmTest qw(read_text read_bytes write_text splitlines reverse_complement quality_fastq make_tempdir resolve_path run_cmd);

$| = 1;

sub fail { die 'AssertionError' . (@_ ? ": $_[0]" : '') . "\n" }

# dict[key], dying like a KeyError when it is missing.
sub get {
    my ($hash, $key) = @_;
    die "KeyError: '$key'\n" unless exists $hash->{$key};
    return $hash->{$key};
}

# Python int() of a decimal string.
sub py_int {
    my ($text) = @_;
    $text = '' unless defined $text;
    die "ValueError: invalid literal for int() with base 10: '$text'\n"
        unless $text =~ /\A\s*([+-]?[0-9]+(?:_[0-9]+)*)\s*\z/;
    (my $digits = $1) =~ tr/_//d;
    return 0 + $digits;
}

# round() (half to even) to an integer.
sub py_round {
    my ($value) = @_;
    my $floor = POSIX::floor($value);
    my $fraction = $value - $floor;
    return int($fraction > 0.5 ? $floor + 1 : $fraction < 0.5 ? $floor : $floor % 2 ? $floor + 1 : $floor);
}

# dict == dict for flat hashes (keys and values must match).
sub dict_equal {
    my ($x, $y) = @_;
    return 0 unless keys %$x == keys %$y;
    for my $key (keys %$x) { return 0 unless exists $y->{$key} && $x->{$key} eq $y->{$key}; }
    return 1;
}

# Counter == Counter (Python >= 3.10): missing and zero counts are equal.
sub counter_equal {
    my ($x, $y) = @_;
    my %keys = map { $_ => 1 } keys %$x, keys %$y;
    for my $key (keys %keys) { return 0 unless ($x->{$key} // 0) == ($y->{$key} // 0); }
    return 1;
}

# text.split(separator)[0]
sub before { my ($text, $separator) = @_; my $i = index($text, $separator); return $i < 0 ? $text : substr($text, 0, $i); }

# Path.suffix of a file name.
sub suffix {
    my ($name) = @_;
    my $i = rindex($name, '.');
    return 0 < $i && $i < length($name) - 1 ? substr($name, $i) : '';
}

# Names in a directory (Path.iterdir()), sorted.
sub entries {
    my ($folder) = @_;
    opendir(my $dir, $folder) or die "Cannot list $folder: $!\n";
    my @names = sort grep { $_ ne '.' && $_ ne '..' } readdir $dir;
    closedir $dir;
    return @names;
}

sub set_setting {
    my ($settings, $key, $value) = @_;
    for my $entry (@$settings) {
        if ($entry->[0] eq $key) { $entry->[1] = $value; return; }
    }
    push @$settings, [$key, $value];
}

sub options_text { my ($settings) = @_; return join '', map { "$_->[0]\t$_->[1]\n" } @$settings; }

# subprocess.run(command, capture_output=True, text=True, timeout=..., cwd=...); see SdmTest::run_cmd.
sub run_capture {
    my ($command, %options) = @_;
    return run_cmd($command, merge => 0, %options);
}

sub run {
    my ($binary, $folder, $label, $args, $error) = @_;
    my ($code, $stdout, $stderr) = run_capture([$binary, @$args], cwd => $folder, timeout => 60);
    write_text("$folder/$label.console", $stdout . $stderr);
    if (!defined $error) {
        $code == 0 or fail("$label: $stderr");
    } else {
        ($code != 0 && index($stderr, $error) >= 0) or fail("$label: $stderr");
    }
    return ($code, $stdout, $stderr);
}

sub fq_records {
    my ($path) = @_;
    my @lines = splitlines(read_text($path));
    @lines % 4 == 0 or fail($path);
    my @records;
    for (my $i = 0; $i < @lines; $i += 4) {
        push @records, [length $lines[$i] > 1 ? substr($lines[$i], 1) : '', $lines[$i + 1], $lines[$i + 3]];
    }
    return @records;
}

sub write_fq {
    my ($path, $records) = @_;
    write_text($path, join '', map { "\@$_->[0]\n$_->[1]\n+\n$_->[2]\n" } @$records);
}

sub parent_id {
    my ($name) = @_;
    my $id = before($name, ';size=');
    my $i = rindex($id, '.sub');
    return $i < 0 ? $id : substr($id, 0, $i);
}

sub paf {
    my ($query, $target, $identity, $coverage) = @_;
    $identity //= 100;
    $coverage //= 1;
    my $length = py_round(200 * $coverage);
    return "$query\t200\t0\t$length\t+\t$target\t200\t0\t$length\t" . py_round($length * $identity / 100)
        . "\t$length\t60\n";
}

sub uc_line {
    my ($query, $target, $identity, $kind) = @_;
    $identity //= 100;
    $kind //= 'H';
    return "$kind\t0\t200\t$identity\t+\t0\t0\t*\t$query\t$target\n";
}

sub fixture {
    my ($binary, $root, $paired, $identity, %options) = @_;
    my $cap = $options{cap} // 100;
    my $physical_tags = $options{physical_tags} // 0;
    my $folder = "$root/" . ($paired ? 'paired' : 'single') . "-$identity-cap$cap"
        . ($physical_tags ? '-tags-trimmed' : '');
    mkdir $folder or die "FileExistsError: [Errno 17] File exists: '$folder'\n";
    my $rng = PyRandom->new(9814);
    my @labels = ('A' .. 'F');
    my %templates;
    $templates{$_} = $rng->choices('ACGT', 350) for @labels;
    my %seqs;
    for my $label (@labels) {
        my $sequence = $templates{$label};
        $seqs{$label} = $paired ? [substr($sequence, 0, 200), reverse_complement(substr($sequence, -200))]
            : [substr($sequence, 0, 200)];
    }
    my @variant = @{ $seqs{A} };
    my $changing_mate = $paired ? 1 : 0;
    my @mutated = split //, $variant[$changing_mate];
    # Past the search cap, and outside the paired overlap; 100% prefix parents
    # still contain two exact full-length variants.
    # Text export orders variants by sequence. Keep the better seed later so
    # this still tests replacement after the first candidate was evaluated.
    my ($position) = grep { $mutated[$_] ne 'T' } 120 .. 149;
    die "StopIteration\n" unless defined $position;
    $mutated[$position] = 'T';
    $variant[$changing_mate] = join '', @mutated;
    $seqs{a} = \@variant;
    my @seq_labels = (@labels, 'a');
    # Two samples, a 3-fragment parent with 2 exact variants, another parent,
    # a below-cutoff parent, chimera, unassigned fallback, and count-only recovery.
    my @observations = (
        [['A', 35], ['a', 45], ['B', 39], ['B', 39], ['D', 40], ['D', 40], ['E', 38], ['F', 40]],
        [['A', 35], ['B', 39], ['C', 42], ['D', 40], ['D', 40], ['E', 38], ['F', 40]],
    );
    my %raw_expected;
    my @primers = ('AGGTCAGTACCGTAAC', 'TCCAGATGCTACGTCA');
    my @barcodes = (['GACTGA', 'CTGTAC'], ['TACCTG', 'AGTCGA']);
    my $mapping = "#SampleID\tfastqFile"
        . ($physical_tags ? "\tBarcodeSequence\tBarcode2ndPair\tLinkerPrimerSequence\tReversePrimer" : '') . "\n";
    for my $sample (0 .. $#observations) {
        my $reads = $observations[$sample];
        my @paths;
        for my $mate (0 .. ($paired ? 1 : 0)) {
            my $path = "$folder/S$sample." . ($mate + 1) . '.fq';
            my @records;
            for my $i (0 .. $#$reads) {
                my ($label, $q) = @{ $reads->[$i] };
                # Include names ending in .subN to check only the generated suffix is removed.
                my $name = "S${sample}r$i.sub9" . ($paired ? '/' . ($mate + 1) : '');
                my $quality = join '', map { chr(33 + $q + $_ % 3) } 0 .. 199;
                my $prefix = 'ACGTA' . ($physical_tags ? $barcodes[$sample][$mate] . $primers[$mate] : '');
                # Q12 tail must survive logical quality trimming.
                $quality = substr($quality, 0, -20) . ('-' x 20) if $physical_tags;
                push @records, [$name, $prefix . $seqs{$label}[$mate], ('I' x length $prefix) . $quality];
                $raw_expected{ join "\0", @{ $seqs{$label} } }++ if $mate == 0;
            }
            write_fq($path, \@records);
            push @paths, $path;
        }
        $mapping .= "S$sample\t" . join(',', map { basename($_) } @paths);
        $mapping .= "\t" . join("\t", @{ $barcodes[$sample] }, @primers) if $physical_tags;
        $mapping .= "\n";
    }
    write_text("$folder/samples.tsv", $mapping);
    my $settings = [[minSeqLength => 50], [maxSeqLength => 1000], [TruncateSequenceLength => -1],
        [minAvgQuality => 0], [QualWindowThreshhold => 0], [TrimWindowThreshhold => 0],
        [maxAccumulatedError => -1], [BinErrorModelAlpha => -1], [maxAmbiguousNT => 0],
        [maxHomonucleotide => 0], [trimHomonucleotide => 0], [fastqVersion => 1],
        [keepPrimerSeq => 1]];
    if ($physical_tags) {
        set_setting($settings, @$_) for [TruncateSequenceLength => 100], [keepPrimerSeq => 0], [keepBarcodeSeq => 0],
            [TrimWindowThreshhold => 25], [TrimWindowWidth => 10];
    }
    write_text("$folder/pre.options", options_text($settings));
    my @common = ('-paired', $paired ? 2 : 1, '-i_qual_offset', 33, '-o_qual_offset', 33,
        '-sample_sep', '___', '-threads', 1, '-threadIO', 0);
    my @mates = 1 .. ($paired ? 2 : 1);
    run($binary, $folder, 'preprocess', [@common, '-i_path', $folder, '-map', "$folder/samples.tsv",
        '-options', "$folder/pre.options", '-o_dereplicate', "$folder/derep.fna",
        '-o_fastq', join(',', map { "$folder/filtered.$_.fq" } @mates),
        '-derepStoreQuals', 1, '-derepStoreDiffs', 0, '-derepIdentity', $identity,
        '-derepSrchLen', $cap, '-min_derep_copies', 2, '-5PR1cut', 5, '-5PR2cut', 5,
        '-derep_reserve', 1, '-log', "$folder/pre.log"]);
    !-e "$folder/derep.diff" or fail();
    my @paths = map { "$folder/derep.$_.hq.fq" } @mates;
    my @records = map { [quality_fastq($_)] } @paths;
    my (%actual, %variants, @variant_order);
    my $rows = min(map { scalar @$_ } @records);
    for my $i (0 .. $rows - 1) {
        my @row = map { $_->[$i] } @records;
        my %names = map { ($_->[0] => 1) } @row;
        keys %names == 1 or fail();
        $actual{ join "\0", map { $_->[1] } @row } += $row[0][3];
        my $parent = parent_id($row[0][0]);
        push @variant_order, $parent unless exists $variants{$parent};
        push @{ $variants{$parent} }, \@row;
    }
    counter_equal(\%actual, \%raw_expected) or fail('(observed pair counts differ from the raw input)');
    my @map_lines = splitlines(read_text("$folder/derep.map"));
    my %sample_names;
    my @columns = split /\t/, $map_lines[0], -1;
    for my $entry (@columns[1 .. $#columns]) {
        my @parts = split /:/, $entry, -1;
        die "IndexError: list index out of range\n" unless @parts > 1;
        $sample_names{ py_int($parts[0]) } = $parts[1];
    }
    my (%parents, %counts);
    for my $line (@map_lines[1 .. $#map_lines]) {
        my ($header, @entries) = split /\t/, $line, -1;
        $header //= '';
        my $key = before($header, ';size=');
        my %count;
        for my $entry (grep { index($_, ':') >= 0 } @entries) {
            my @parts = split /:/, $entry, -1;
            die "ValueError: too many values to unpack ($entry)\n" unless @parts == 2;
            $count{ get(\%sample_names, py_int($parts[0])) } = py_int($parts[1]);
        }
        $counts{$key} = \%count;
        for my $label (@seq_labels) {
            my $wanted = join "\0", @{ $seqs{$label} };
            $parents{$label} = $header
                if grep { join("\0", map { $_->[1] } @$_) eq $wanted } @{ $variants{$key} // [] };
        }
    }
    my $total = 0;
    $total += $_ for map { values %$_ } values %counts;
    $total == 15 or fail();
    # R2-only variants share the ordinary R1 dereplicate at every identity.
    if ($paired || $cap == 100) {
        get(\%parents, 'A') eq get(\%parents, 'a') or fail();
        my $a = $variants{ before($parents{A}, ';size=') } // [];
        (@$a == 2 && $a->[0][0][3] == 2 && $a->[1][0][3] == 1) or fail();
        join("\0", map { $_->[1] } @{ $a->[1] }) eq join("\0", @{ $seqs{a} }) or fail('Better variant must be later');
    } else {
        get(\%parents, 'A') ne get(\%parents, 'a') or fail();
    }
    index(read_text("$folder/derep.fna.rest"), get(\%parents, 'C')) >= 0 or fail('Below-cutoff parent missing');
    set_setting($settings, TruncateSequenceLength => 60);
    set_setting($settings, TrimWindowThreshhold => 50);
    set_setting($settings, maxAccumulatedError => '0.001');
    write_text("$folder/seed.options", options_text($settings));
    return { folder => $folder, paired => $paired, identity => $identity, cap => $cap, common => \@common,
        paths => \@paths, variants => \%variants, variant_order => \@variant_order, parents => \%parents,
        counts => \%counts, sequences => \%seqs };
}

sub seed {
    my ($binary, $f, %o) = @_;
    my $fmt = $o{fmt} // 'paf';
    my $merge = $o{merge} ? 1 : 0;
    my $reordered = $o{reordered} ? 1 : 0;
    my $chimeras = exists $o{chimeras} ? ($o{chimeras} ? 1 : 0) : 1;
    my $reference = $o{reference} ? 1 : 0;
    my $error = $o{error};
    my ($folder, $parents, $seqs) = @$f{qw(folder parents sequences)};
    my $name = $o{tag} || "$fmt-merge$merge-reorder$reordered-chim$chimeras";
    my $out = "$folder/$name";
    mkdir $out or -d $out or die "Cannot create $out: $!\n";
    # Existing parent representatives are mapper targets, exactly as in LotuS.
    my ($target_a, $target_b, $target_e) = map { before(get($parents, $_), ';size=') } qw(A B E);
    write_text("$out/fallback.fna", join '', map { ">$_->[0]\n" . substr($seqs->{ $_->[1] }[0], 0, 100) . "\n" }
        [$target_a, 'A'], [$target_b, 'B'], [$target_e, 'E']);
    my @assignments = ([get($parents, 'A'), $target_a], [get($parents, 'B'), $target_b]);
    push @assignments, [get($parents, 'a'), $target_a] if get($parents, 'a') ne get($parents, 'A');
    @assignments = reverse @assignments if $reordered;
    my @flags;
    my $suffix = $fmt eq 'paf' ? '.paf' : '.uc';
    my $text;
    if ($fmt eq 'paf') {
        $text = join '', map { paf(@$_) } @assignments;
        # A repeated parent and rejected hits must not count again or select E.
        $text .= paf(@{ $assignments[0] }) . paf(get($parents, 'E'), $target_a, 90)
            . paf(get($parents, 'E'), $target_a, 100, .5);
    } elsif ($fmt eq 'uc' || $fmt eq 'vsearch') {
        $text = join '', map { uc_line(@$_) } @assignments;
        @flags = ('-uparseVer', $fmt eq 'vsearch' ? 'vsearch' : '7');
    } elsif ($fmt eq 'uparse8') {
        $text = join '', map { "$_->[0]\tmatch\t100\t*\t$_->[1]\n" } @assignments;
        $text .= get($parents, 'D') . "\tchimera\t100\t*\t$target_a(1-100)+$target_b(101-200)\n";
        @flags = ('-uparseVer', '8');
    } elsif ($fmt eq 'uparse9' || $fmt eq 'uparse12') {
        $text = join '', map { "$_->[0]\tmatch\tdqt=0;top=$_->[1];size=1;(100%);\n" } @assignments;
        $text .= get($parents, 'E') . "\tperfect_chimera\t*\n";
        @flags = ('-uparseVer', $fmt eq 'uparse9' ? '9' : '12');
    } elsif ($fmt eq 'cdhit') {
        $text = '';
        for my $i (0 .. $#assignments) {
            my $q = $assignments[$i][0];
            # CD-HIT represents each cluster with a parent ID. One non-rep line
            # ahead of its rep also exercises the parser's queued-line path.
            $text .= ">Cluster $i\n0\t200nt, >$q... at +/100%\n1\t200nt, >$q... *\n";
        }
        @flags = ('-uparseVer', 'cdhit');
    } elsif ($fmt eq 'empty') {
        $text = '';
    } else {
        fail($fmt);
    }
    my $mapping = "$out/assign$suffix";
    write_text($mapping, $text);
    # Medium-quality counts come from headers; .rest/reference recovery uses the
    # remaining parent sample vectors. Duplicate REST/primary hits add nothing.
    write_text("$out/add.paf", paf('S0___medium0', $target_a) . paf('S1___medium1', $target_b));
    my $rest = paf(get($parents, 'C'), $target_a) x 2 . paf(get($parents, 'A'), $target_a);
    if ($reference) {
        write_text("$out/ref.fna", ">reference_F\n" . substr($seqs->{F}[0], 0, 100) . "\n");
        write_text("$out/ref.paf", paf(get($parents, 'F'), 'reference_F') x 2);
        write_text("$out/ref-add.paf", paf('S1___medium_ref', 'reference_F'));
        write_text("$out/ref-rest.paf", paf(get($parents, 'F'), 'reference_F'));
        push @flags, '-OTU_fallback_refclust', "$out/ref.fna",
            '-optimalRead2Cluster_ref', "$out/ref.paf",
            '-ucAdditionalCounts_refclust', "$out/ref-add.paf",
            '-ucAdditionalCounts_refclust1', "$out/ref-rest.paf";
    } else {
        $rest .= paf(get($parents, 'F'), $target_b);
    }
    write_text("$out/rest.paf", $rest);
    my @outputs = map { "$out/seed.$_.fq" } 1 .. ($f->{paired} ? 2 : 1);
    my @args = (@{ $f->{common} }, @flags, '-i_fastq', join(',', @{ $f->{paths} }),
        '-options', "$folder/seed.options", '-seedSubclusters', 1,
        '-optimalRead2Cluster', $mapping, '-OTU_fallback', "$out/fallback.fna",
        '-derep_map', "$folder/derep.map", '-o_fastq', join(',', @outputs),
        '-merge_pairs_seed', $merge, '-otu_matrix', "$out/matrix.tsv",
        '-ucAdditionalCounts', "$out/add.paf", '-ucAdditionalCounts1', "$out/rest.paf",
        '-count_chimeras', ($chimeras ? 'T' : 'F'), '-id', $f->{identity},
        '-5PR1cut', 70, '-5PR2cut', 70, '-log', "$out/seed.log", @{ $o{extra} // [] });
    run($binary, $folder, $name, \@args, $error);
    return if $error;
    my @lines = splitlines(read_text("$out/matrix.tsv"));
    my @head = split /\t/, $lines[0], -1;
    my @samples = @head[1 .. $#head];
    my %matrices;
    for my $line (@lines[1 .. $#lines]) {
        my @fields = split /\t/, $line, -1;
        my %row;
        $row{ $samples[$_] } = py_int($fields[$_ + 1]) for 0 .. min(scalar @samples, @fields - 1) - 1;
        $matrices{ $fields[0] // '' } = \%row;
    }
    # Associate renamed OTUs with their distinguishable output sequences.
    my @selected = $merge ? fq_records("$out/seed.merg.fq") : fq_records($outputs[0]);
    push @selected, fq_records("$out/seed.1.singl.fq") if $f->{paired};
    my %by_label;
    for my $record (@selected) {
        my ($otu, $sequence, $quality) = @$record;
        my @matches = grep { index($sequence, substr($seqs->{$_}[0], 0, 90)) == 0 } qw(A B E);
        @matches == 1 or fail("('$otu', '$sequence', [" . join(', ', map { "'$_'" } @matches) . '])');
        (my $id = $otu) =~ s/\.1\z//;
        $by_label{ $matches[0] } = [$id, $sequence, $quality];
    }
    join(',', sort keys %by_label) eq 'A,B,E' or fail("('$fmt', " . join(', ', sort keys %by_label) . ')');
    my %expected_a = (S0 => 3, S1 => 2);
    my %expected_b = $reference ? (S0 => 2, S1 => 2) : (S0 => 3, S1 => 3);
    if ($fmt eq 'uparse8' && $chimeras) {
        # D has two observations per sample, split equally over A and B.
        $expected_a{$_} += 1 for qw(S0 S1);
        $expected_b{$_} += 1 for qw(S0 S1);
    }
    if ($fmt eq 'empty') {
        # A can still be counted through REST; B has only recovered F + medium.
        %expected_b = (S0 => 1, S1 => 2);
    }
    for my $check (['A', \%expected_a], ['B', \%expected_b], ['E', { S0 => 0, S1 => 0 }]) {
        my ($label, $counts) = @$check;
        my $row = get(\%matrices, $by_label{$label}[0]);
        dict_equal($row, $counts) or fail("('$fmt', '$label', {" . join(', ', map { "'$_': $row->{$_}" } sort keys %$row)
            . '}, {' . join(', ', map { "'$_': $counts->{$_}" } sort keys %$counts) . '})');
    }
    if ($reference) {
        my %used = map { ($_->[0] => 1) } values %by_label;
        my @ref_rows = grep { !$used{$_} } keys %matrices;
        @ref_rows == 1 or fail();
        dict_equal($matrices{ $ref_rows[0] }, { S0 => 1, S1 => 2 }) or fail('Reference count recovery changed');
    }
    if ($fmt ne 'empty') {
        my $expected_seq = $seqs->{a}[0];
        if ($merge) {
            # The R2-only mutation lies outside R1; both full mates contribute.
            $expected_seq = substr($seqs->{a}[0], 0, 150) . reverse_complement($seqs->{a}[1]);
        }
        $by_label{A}[1] eq $expected_seq
            or fail("('$fmt', $merge, " . length($by_label{A}[1]) . ", '$expected_seq', '$by_label{A}[1]')");
        if (!$merge) {
            my $wanted = join "\0", @{ $seqs->{a} };
            my $winner;
            WINNER: for my $parent (@{ $f->{variant_order} }) {
                for my $row (@{ $f->{variants}{$parent} }) {
                    if (join("\0", map { $_->[1] } @$row) eq $wanted) { $winner = $row; last WINNER; }
                }
            }
            die "StopIteration\n" unless defined $winner;
            $by_label{A}[2] eq $winner->[0][2] or fail('R1 qualities no longer match selected observation');
            if ($f->{paired}) {
                my %mate;
                for my $record (fq_records($outputs[1])) {
                    (my $id = $record->[0]) =~ s/\.2\z//;
                    $mate{$id} = [$record->[1], $record->[2]];
                }
                my $pair = get(\%mate, $by_label{A}[0]);
                ($pair->[0] eq $winner->[1][1] && $pair->[1] eq $winner->[1][2])
                    or fail('R2 or its quality vector was split from R1');
            }
        }
        my $log = read_text("$out/seed.log");
        if ($f->{paired}) {
            index($log, 'seed candidates had a paired-read overlap') >= 0 or fail();
        }
    }
    $by_label{E}[1] eq substr($seqs->{E}[0], 0, 100) or fail('Unmapped fallback changed');
    print 'PASS ' . basename($folder) . "/$name: sample vectors, selected variants and qualities\n";
    return ($out, \@args);
}

# Default/explicit 0 must retain HQ output; optionally compare a saved binary.
sub legacy_equivalence {
    my ($binary, $baseline, $f, $seed_args) = @_;
    my $folder = $f->{folder};
    my $out = "$folder/legacy";
    mkdir $out or die "FileExistsError: [Errno 17] File exists: '$out'\n";
    my (@keys, %options);
    my $set = sub {
        my ($key, $value) = @_;
        push @keys, $key unless exists $options{$key};
        $options{$key} = $value;
    };
    my $remove = sub {
        my ($key) = @_;
        die "KeyError: '$key'\n" unless exists $options{$key};
        delete $options{$key};
        @keys = grep { $_ ne $key } @keys;
    };
    for (my $i = 0; $i + 1 < @$seed_args; $i += 2) { $set->($seed_args->[$i], $seed_args->[$i + 1]); }
    $remove->('-seedSubclusters');
    # Quality retention now writes reconstructed variants to the normal HQ
    # paths. Generate ordinary representative HQ input separately to verify
    # that the default/zero seed reader remains compatible with that format.
    my $stem = "$out/derep";
    my @mates = 1 .. ($f->{paired} ? 2 : 1);
    run($binary, $folder, 'legacy-preprocess', [@{ $f->{common} },
        '-i_path', $folder, '-map', "$folder/samples.tsv",
        '-options', "$folder/pre.options", '-o_dereplicate', "$stem.fna",
        '-o_fastq', join(',', map { "$out/filtered.$_.fq" } @mates),
        '-derepStoreQuals', 0, '-derepStoreDiffs', 0, '-derepIdentity', $f->{identity},
        '-derepSrchLen', $f->{cap}, '-min_derep_copies', 2, '-5PR1cut', 5, '-5PR2cut', 5,
        '-derep_reserve', 1, '-log', "$out/pre.log"]);
    $set->('-derep_map', "$stem.map");
    $set->('-i_fastq', join(',', map { "$stem.$_.hq.fq" } @mates));
    $set->('-o_fastq', join(',', map { "$out/seed.$_.fq" } @mates));
    $set->('-otu_matrix', "$out/matrix.tsv");
    $set->('-log', "$out/seed.log");
    my $execute = sub {
        my ($executable, $label) = @_;
        run($executable, $folder, $label, [map { ($_, $options{$_}) } @keys]);
        return { map { ($_ => read_bytes("$out/$_")) } grep { suffix($_) eq '.fq' || $_ eq 'matrix.tsv' } entries($out) };
    };
    my $default = $execute->($binary, 'legacy-default');
    $set->('-seedSubclusters', 0);
    dict_equal($execute->($binary, 'legacy-explicit-zero'), $default) or fail();
    if ($baseline) {
        $remove->('-seedSubclusters');
        dict_equal($execute->($baseline, 'legacy-before-change'), $default) or fail('Legacy HQ output changed');
    }
    print 'PASS ' . basename($folder) . ': legacy HQ default/0' . ($baseline ? '/pre-change output identical' : '') . "\n";
}

# Parent map order, mapper order, and FASTQ group order are independent.
sub reordered_exports {
    my ($binary, $f) = @_;
    my $folder = $f->{folder};
    my @lines = splitlines(read_text("$folder/derep.map"));
    my $shuffled_map = "$folder/reordered.map";
    write_text($shuffled_map, join("\n", $lines[0], reverse @lines[1 .. $#lines]) . "\n");
    my @paths;
    for my $mate (0 .. $#{ $f->{paths} }) {
        my (%groups, @order);
        for my $record (fq_records($f->{paths}[$mate])) {
            my $parent = parent_id($record->[0]);
            push @order, $parent unless exists $groups{$parent};
            push @{ $groups{$parent} }, $record;
        }
        my $path = "$folder/reordered." . ($mate + 1) . '.fq';
        write_fq($path, [map { @{ $groups{$_} } } reverse @order]);
        push @paths, $path;
    }
    seed($binary, $f, tag => 'independent-orders', reordered => 1,
        extra => ['-i_fastq', join(',', @paths), '-derep_map', $shuffled_map]);
}

sub invalid_cases {
    my ($binary, $f) = @_;
    my $base = "$f->{folder}/invalid";
    mkdir $base or die "FileExistsError: [Errno 17] File exists: '$base'\n";
    my @original = map { [fq_records($_)] } @{ $f->{paths} };
    my @mate2 = @{ $original[1] };
    my @cases = (
        ['missing-last-mate', [@mate2[0 .. $#mate2 - 1]], 'ended at different records'],
        ['extra-mate', [@mate2, $mate2[-1]], 'ended at different records'],
        ['reordered-mates', [$mate2[1], $mate2[0], @mate2[2 .. $#mate2]], 'headers do not match'],
        ['wrong-count', [[before($mate2[0][0], ';size=') . ';size=99;', @{ $mate2[0] }[1, 2]], @mate2[1 .. $#mate2]],
            'headers do not match'],
        ['short-quality', [[$mate2[0][0], $mate2[0][1], substr($mate2[0][2], 0, -1)], @mate2[1 .. $#mate2]],
            'length mismatch'],
        ['empty-mate', [], 'Could not read complete subcluster'],
    );
    my @paths = ("$base/r1.fq", "$base/r2.fq");
    for my $case (@cases) {
        my ($name, $records, $error) = @$case;
        write_fq($paths[0], $original[0]);
        write_fq($paths[1], $records);
        seed($binary, $f, tag => $name, extra => ['-i_fastq', join(',', @paths)], error => $error);
        print "PASS rejects $name\n";
    }
    seed($binary, $f, tag => 'missing-mate-file', extra => ['-i_fastq', "$base/r1.fq,$base/absent.fq"],
        error => 'Could not find file');
    seed($binary, $f, tag => 'invalid-flag', extra => ['-seedSubclusters', 2], error => '-seedSubclusters must be 0 or 1');
    seed($binary, $f, tag => 'missing-map', extra => ['-derep_map', ''], error => 'requires the parent -derep_map');
    # Damage both mates equally: pair synchronization alone cannot find this.
    for my $case (
        ['missing-variant', [map { [grep { index($_->[0], '.sub2;') < 0 } @$_] } @original], 'Incomplete subclusters'],
        ['duplicate-variant', [map { [$_->[0], @$_] } @original], 'Invalid subcluster order'],
        ['unknown-parent', [map { [['unknown.sub1;size=2;', @{ $_->[0] }[1, 2]], @$_[1 .. $#$_]] } @original],
            'No derep.map parent'],
    ) {
        my ($name, $rows, $error) = @$case;
        write_fq($paths[$_], $rows->[$_]) for 0 .. min($#paths, $#$rows);
        seed($binary, $f, tag => $name, extra => ['-i_fastq', join(',', @paths)], error => $error);
        print "PASS rejects $name\n";
    }
}

sub main {
    my $binary = resolve_path(File::Spec->canonpath(@ARGV > 0 ? $ARGV[0] : './sdm'));
    my $baseline = @ARGV > 1 ? resolve_path(File::Spec->canonpath($ARGV[1])) : undef;
    my $root = make_tempdir('sdm-seed-subclusters-');
    my $ok = eval {
        local $SIG{INT} = sub { die "KeyboardInterrupt\n" };
        my ($code, $help_text) = run_capture([$binary, '-help_flags']);
        die "subprocess.CalledProcessError: Command '$binary -help_flags' returned non-zero exit status $code.\n"
            if $code != 0;
        (index($help_text, '-seedSubclusters <0|1>') >= 0 && index($help_text, '(default: 0)') >= 0) or fail();
        for my $identity (95, 97.5, 100) {
            for my $paired (0, 1) {
                my $f = fixture($binary, $root, $paired, $identity);
                my (undef, $args) = seed($binary, $f);
                legacy_equivalence($binary, $baseline, $f, $args);
                seed($binary, $f, reordered => 1);
                seed($binary, $f, merge => 1, reordered => 1) if $paired;
                if ($identity == 97.5) {
                    seed($binary, $f, fmt => $_, reordered => 1) for qw(uc vsearch uparse8 uparse9 uparse12 cdhit empty);
                    seed($binary, $f, fmt => 'uparse8', chimeras => 0);
                    seed($binary, $f, reference => 1, tag => 'reference-count-recovery');
                    reordered_exports($binary, $f);
                    invalid_cases($binary, $f) if $paired;
                }
            }
        }
        for my $identity (95, 97.5, 100) {
            for my $paired (0, 1) {
                my $f = fixture($binary, $root, $paired, $identity, cap => -1);
                seed($binary, $f, reordered => 1);
            }
        }
        # Actual barcodes/primers and fixed 5' cuts are removed once; logical
        # truncation and low-quality tails must not shorten either HQ workflow.
        for my $identity (97, 100) {
            my $f = fixture($binary, $root, 1, $identity, physical_tags => 1);
            my (undef, $args) = seed($binary, $f);
            legacy_equivalence($binary, undef, $f, $args);
            seed($binary, $f, merge => 1);
        }
        1;
    };
    if (!$ok) {
        my $error = $@;
        print STDERR "Regression inputs and logs retained in $root\n", $error;
        exit 1;
    }
    rmtree($root);
    print "Native reconstructed seed-extension regressions passed\n";
}

main();
