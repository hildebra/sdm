#!/usr/bin/env perl
# End-to-end regressions for the 2026-09 audit fixes (sdm 3.55-3.60) and later fixes; pass the sdm executable.
#
# Each case builds a small synthetic input with the truth encoded in read names, runs sdm and
# checks outputs. Usage: perl tests/test_regressions_cli.pl ./sdm [case-name ...]
# Prints PASS/FAIL per case and exits 1 if any case fails. Fixtures of failed cases are kept.
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Path qw(remove_tree);
use List::Util qw(min);
use DerepAudit qw(audit);
use PyRandom;
use SdmTest qw(read_text read_bytes write_text splitlines reverse_complement write_gzip make_tempdir resolve_path run_cmd);

$| = 1;

my $SDM = resolve_path(@ARGV ? $ARGV[0] : './sdm');
my @ONLY = do { my %seen; grep { !$seen{$_}++ } @ARGV[1 .. $#ARGV] };
my ($FWD, $REV) = ('GTGCCAGCAGCCGCGGTAA', 'GGACTACCAGGGTATCTAAT');
my @CASES;

sub case {
    my ($name, $code) = @_;
    push @CASES, [$name, $code];
}

# ---------------------------------------------------------------- Python semantics

# assert $ok, $message: dies like an AssertionError (an empty message prints none).
sub check {
    my ($ok, $message) = @_;
    return if $ok;
    die defined $message && $message ne '' ? "AssertionError: $message\n" : "AssertionError\n";
}

# repr() of a str.
sub pystr {
    my ($s) = @_;
    my $quote = index($s, "'") >= 0 && index($s, '"') < 0 ? '"' : "'";
    (my $r = $s) =~ s/\\/\\\\/g;
    $r =~ s/\Q$quote\E/\\$quote/g;
    $r =~ s/\n/\\n/g;
    $r =~ s/\r/\\r/g;
    $r =~ s/\t/\\t/g;
    $r =~ s/([\x00-\x1f\x7f])/sprintf('\\x%02x', ord $1)/ge;
    return "$quote$r$quote";
}

# repr() of a list of command arguments (whole numbers were ints in Python).
sub args_repr {
    return '[' . join(', ', map { /\A-?\d+\z/ ? $_ : pystr($_) } @_) . ']';
}

sub strs_repr { return '[' . join(', ', map { pystr($_) } @_) . ']'; }

sub tail {
    my ($text, $n) = @_;
    return length($text) > $n ? substr($text, -$n) : $text;
}

sub starts_with { return substr($_[0], 0, length $_[1]) eq $_[1]; }
sub ends_with { return length($_[0]) >= length($_[1]) && substr($_[0], -length($_[1])) eq $_[1]; }

# str.split(sep): every field is kept, '' gives [''].
sub psplit {
    my ($s, $sep) = @_;
    my @fields = split /\Q$sep\E/, $s, -1;
    return @fields ? @fields : ('');
}

# list[index] with negative indices and IndexError.
sub field {
    my ($list, $index) = @_;
    $index += @$list if $index < 0;
    die "IndexError: list index out of range\n" if $index < 0 || $index >= @$list;
    return $list->[$index];
}

# s.split(sep)[0]
sub before {
    my ($s, $sep) = @_;
    my $at = index($s, $sep);
    return $at < 0 ? $s : substr($s, 0, $at);
}

# s.split()[0]
sub ws_first {
    my @fields = split ' ', $_[0];
    die "IndexError: list index out of range\n" unless @fields;
    return $fields[0];
}

# re.search(pattern, s).group(1)
sub group1 {
    my ($pattern, $s) = @_;
    die "AttributeError: 'NoneType' object has no attribute 'group'\n" unless $s =~ $pattern;
    return $1;
}

# int(text.replace(',', '')) for a match of [\d,]+.
sub to_int {
    (my $digits = $_[0]) =~ s/,//g;
    die "ValueError: invalid literal for int() with base 10: " . pystr($digits) . "\n" unless $digits =~ /\A\d+\z/;
    return int $digits;
}

sub same_list {
    my ($x, $y) = @_;
    return 0 unless @$x == @$y;
    for my $i (0 .. $#$x) { return 0 unless $x->[$i] eq $y->[$i]; }
    return 1;
}

# collections.Counter as [counts, first-seen order].
sub counter {
    my (%counts, @order);
    for (@_) { push @order, $_ unless exists $counts{$_}; ++$counts{$_}; }
    return [\%counts, \@order];
}

sub counter_eq {
    my ($counter, $want) = @_;
    my $counts = $counter->[0];
    return 0 unless keys %$counts == keys %$want;
    for (keys %$want) { return 0 unless ($counts->{$_} // 0) == $want->{$_}; }
    return 1;
}

sub counter_repr {
    my ($counter) = @_;
    my ($counts, $order) = @$counter;
    return 'Counter()' unless @$order;
    my @keys = sort { $counts->{$b} <=> $counts->{$a} } @$order; # stable, like most_common()
    return 'Counter({' . join(', ', map { pystr($_) . ": $counts->{$_}" } @keys) . '})';
}

# Entries of $dir whose names match $regex (Path.glob of a single-level pattern), sorted.
sub glob_match {
    my ($dir, $regex) = @_;
    opendir(my $dh, $dir) or die "Cannot list $dir: $!\n";
    my @names = sort grep { $_ ne '.' && $_ ne '..' && $_ =~ $regex } readdir $dh;
    closedir $dh;
    return map { "$dir/$_" } @names;
}

# run_cmd (SdmTest) with a timeout in seconds: the command is killed and the run dies.
sub run_timeout {
    my ($seconds, $command, %options) = @_;
    return run_cmd($command, %options, timeout => $seconds);
}

# ---------------------------------------------------------------- fixtures and runs

sub rc { return reverse_complement($_[0]); }

sub rng { return PyRandom->new($_[0]); }

sub dna {
    my ($r, $n) = @_;
    return $r->choices('ACGT', $n);
}

sub fq { return join '', map { "\@$_->[0]\n$_->[1]\n+\n$_->[2]\n" } @_; }

# FASTQ records [name without '@', sequence, quality]; a missing file gives none.
sub read_fq {
    my ($path) = @_;
    return [] unless -e $path;
    my @lines = splitlines(read_text($path));
    my @records;
    for (my $i = 0; $i < @lines; $i += 4) {
        die "IndexError: list index out of range\n" if $i + 3 > $#lines;
        push @records, [length $lines[$i] ? substr($lines[$i], 1) : '', $lines[$i + 1], $lines[$i + 3]];
    }
    return \@records;
}

# FASTA records [name without '>', sequence].
sub read_fa {
    my ($path) = @_;
    my @records;
    for my $line (splitlines(read_text($path))) {
        if (starts_with($line, '>')) { push @records, [substr($line, 1), '']; }
        elsif (@records) { $records[-1][1] .= $line; }
    }
    return \@records;
}

# Runs sdm in $d (default log $d/run.log); returns (exit code, stdout . stderr).
# $expect_rc undef accepts any exit code.
sub run_expect {
    my ($d, $expect_rc, @args) = @_;
    my %env;
    $env{ASAN_OPTIONS} = 'detect_leaks=0:halt_on_error=1' unless exists $ENV{ASAN_OPTIONS};
    $env{UBSAN_OPTIONS} = 'halt_on_error=1:print_stacktrace=1' unless exists $ENV{UBSAN_OPTIONS};
    my @cmd = ($SDM, @args);
    push @cmd, '-log', "$d/run.log" unless grep { $_ eq '-log' } @cmd;
    my ($code, $stdout, $stderr) = run_timeout(120, \@cmd, cwd => $d, env => \%env, merge => 0);
    my $out = $stdout . $stderr;
    write_text("$d/command.txt", join(' ', @cmd) . "\n");
    write_text("$d/console.txt", $out);
    check(index($out, 'AddressSanitizer') < 0 && index($out, 'runtime error:') < 0, "sanitizer report:\n" . tail($out, 3000));
    check(index($out, 'terminate called') < 0, "sdm aborted:\n" . tail($out, 2000));
    if (defined $expect_rc) {
        check($code == $expect_rc, "exit code $code, expected $expect_rc\n" . tail($out, 2000));
    }
    return ($code, $out);
}

sub run { my ($d, @args) = @_; return run_expect($d, 0, @args); }

sub opts {
    my ($d, $text, $name, $crlf) = @_;
    my $path = "$d/" . ($name // 'opts.txt');
    my $body = $text;
    $body =~ s/\n/\r\n/g if $crlf;
    write_text($path, $body);
    return $path;
}

sub good_reads {
    my (%o) = @_;
    my ($n, $length, $prefix) = ($o{n} // 50, $o{length} // 150, $o{prefix} // 'read_r');
    my $r = rng($o{seed} // 1);
    my @reads;
    for my $i (0 .. $n - 1) {
        my $seq = dna($r, $length);
        my $qual = join '', map { chr(33 + $r->randint(30, 40)) } 1 .. $length;
        push @reads, ["$prefix$i", $seq, $qual];
    }
    return @reads;
}

# ---------------------------------------------------------------- input handling

case(max_seq_length_negative_means_no_limit => sub {
    my ($d) = @_;
    write_text("$d/in.fq", fq(good_reads()));
    run($d, '-i', 'in.fq', '-o_fastq', 'o.fq', '-options', opts($d, "minSeqLength\t30\nmaxSeqLength\t-1\n"));
    check(@{ read_fq("$d/o.fq") } == 50, 'maxSeqLength -1 must not reject reads');
});

case(malformed_fastq_clean_error => sub {
    my ($d) = @_;
    my @reads = good_reads(n => 10);
    write_text("$d/in.fq", fq(@reads[0 .. 4], ['bad', 'ACGTACGT', 'IIII'], @reads[5 .. $#reads]));
    my (undef, $out) = run_expect($d, 1, '-i', 'in.fq', '-o_fastq', 'o.fq');
    check(index($out, 'Error: FASTQ sequence/quality length mismatch for @bad') >= 0, tail($out, 500));
});

case(ignore_io_errors_skips_only_bad_record => sub {
    my ($d) = @_;
    my @reads = good_reads(n => 50);
    write_text("$d/in.fq", fq(@reads[0 .. 4], ['bad', 'ACGTACGT', 'IIII'], @reads[5 .. $#reads]));
    my (undef, $out) = run($d, '-i', 'in.fq', '-o_fastq', 'o.fq', '-ignore_IO_errors', 1);
    check(@{ read_fq("$d/o.fq") } == 50, 'all good reads after the malformed one must be kept');
    check(index($out, 'discarding malformed record') >= 0);
});

case(ignore_io_errors_paired_stays_synchronized => sub {
    my ($d) = @_;
    my @reads = good_reads(n => 50);
    my @r1 = map { ["$_->[0]/1", $_->[1], $_->[2]] } @reads;
    my @r2 = map { ["$_->[0]/2", rc($_->[1]), $_->[2]] } @reads;
    $r2[10] = [$r2[10][0], $r2[10][1], substr($r2[10][2], 0, 40)];
    write_text("$d/in.1.fq", fq(@r1)); write_text("$d/in.2.fq", fq(@r2));
    run($d, '-paired', 2, '-i', 'in.1.fq,in.2.fq', '-o_fastq', 'o.1.fq,o.2.fq', '-ignore_IO_errors', 1,
        '-options', opts($d, "minSeqLength\t30\n"));
    my ($one, $two) = (read_fq("$d/o.1.fq"), read_fq("$d/o.2.fq"));
    check(@$one == @$two && @$two == 49, '(' . scalar(@$one) . ', ' . scalar(@$two) . ')');
    my $synchronized = 1;
    for my $i (0 .. min($#$one, $#$two)) {
        if (before($one->[$i][0], '/') ne before($two->[$i][0], '/')) { $synchronized = 0; last; }
    }
    check($synchronized, 'mates out of sync');
    check(!(grep { starts_with($_->[0], 'read_r10/') } @$one), 'the bad pair must be dropped');
});

case(empty_inputs_report_input_empty => sub {
    my ($d) = @_;
    write_text("$d/e.fq", ''); write_text("$d/e2.fq", '');
    write_gzip("$d/e.fq.gz", '');
    for my $args (['-i', 'e.fq'], ['-i', 'e.fq.gz'], ['-i_fastq', 'e.fq'], ['-paired', 2, '-i', 'e.fq,e2.fq']) {
        my $out_arg = (grep { $_ eq '-paired' } @$args) ? 'o.1.fq,o.2.fq' : 'o.fq';
        my (undef, $out) = run_expect($d, 1, @$args, '-o_fastq', $out_arg);
        check(index($out, 'Input empty') >= 0, '(' . args_repr(@$args) . ', ' . pystr(tail($out, 400)) . ')');
    }
    write_text("$d/good.fq", fq(good_reads(n => 5)));
    write_text("$d/map.tsv", "#SampleID\tfastqFile\nS1\te.fq\nS2\tgood.fq\n");
    run($d, '-i_path', $d, '-map', 'map.tsv', '-o_fastq', 'o.fq'); # one empty sample is only skipped
});

case(empty_fasta_record_keeps_next_record => sub {
    my ($d) = @_;
    my $r = rng(3);
    my $s2 = dna($r, 40);
    my $s3 = dna($r, 40);
    write_text("$d/in.fa", ">r1\n>r2\n$s2\n>r3\n$s3\n");
    run($d, '-i_fna', 'in.fa', '-o_fna', 'o.fna');
    my (%got, @order);
    for my $record (@{ read_fa("$d/o.fna") }) {
        push @order, $record->[0] unless exists $got{ $record->[0] };
        $got{ $record->[0] } = $record->[1];
    }
    check(defined $got{r2} && $got{r2} eq $s2 && defined $got{r3} && $got{r3} eq $s3,
          '{' . join(', ', map { pystr($_) . ': ' . pystr($got{$_}) } @order) . '}');
});

case(crlf_options_file_is_parsed => sub {
    my ($d) = @_;
    my $r = rng(4);
    my @reads;
    push @reads, ["p$_", $FWD . dna($r, 150), 'I' x 169] for 0 .. 19;
    push @reads, ["n$_", dna($r, 169), 'I' x 169] for 0 .. 19;
    write_text("$d/in.fq", fq(@reads));
    write_text("$d/map.tsv", "#SampleID\tfastqFile\tForwardPrimer\nS1\tin.fq\t$FWD\n");
    my $o = opts($d, "minSeqLength\t100\nRejectSeqWithoutFwdPrim\tT\n", undef, 1);
    run($d, '-i_path', $d, '-map', 'map.tsv', '-options', $o, '-o_fastq', 'o.fq', '-sample_sep', '___');
    my @names = map { ws_first(field([psplit($_->[0], '___')], 1)) } @{ read_fq("$d/o.fq") };
    check(@names == 20 && !(grep { !starts_with($_, 'p') } @names), '"T\\r" must still mean T');
});

case(second_tier_does_not_inherit_fwd_primer_requirement => sub {
    # As up to 3.54 (and since 3.67): with a second tier but no *RejectSeqWithoutFwdPrim, reads
    # lacking the forward primer become mid-quality instead of failing.
    my ($d) = @_;
    my $r = rng(4);
    my @reads;
    push @reads, ["p$_", $FWD . dna($r, 150), 'I' x 169] for 0 .. 19;
    push @reads, ["n$_", dna($r, 169), 'I' x 169] for 0 .. 19;
    write_text("$d/in.fq", fq(@reads));
    write_text("$d/map.tsv", "#SampleID\tfastqFile\tForwardPrimer\nS1\tin.fq\t$FWD\n");
    my $count = sub {
        my ($file) = @_;
        return [0, 0] unless -e $file;
        my @names = map { ws_first(field([psplit($_->[0], '___')], 1)) } @{ read_fq($file) };
        return [scalar(grep { starts_with($_, 'p') } @names), scalar(grep { starts_with($_, 'n') } @names)];
    };
    for my $alt (['', [20, 0], [0, 20]], ["*RejectSeqWithoutFwdPrim\tT\n", [20, 0], [0, 0]]) {
        my ($extra, $want_main, $want_add) = @$alt;
        my $out = "$d/run" . ($extra ? 'alt' : 'plain');
        mkdir($out) or die "Cannot create $out: $!\n";
        my $o = opts($out, "minSeqLength\t100\n*minSeqLength\t80\nRejectSeqWithoutFwdPrim\tT\n$extra");
        run($out, '-i_path', $d, '-map', "$d/map.tsv", '-options', $o, '-o_fastq', 'main.fq', '-o_fastq2', 'add.fq',
            '-sample_sep', '___');
        my ($main, $add) = ($count->("$out/main.fq"), $count->("$out/add.fq"));
        check("@$main" eq "@$want_main" && "@$add" eq "@$want_add",
              ($extra ? 'with' : 'without') . " *RejectSeqWithoutFwdPrim: main @$main, add @$add (p n)");
    }
});

# ---------------------------------------------------------------- read selection and outputs

case(specific_reads_writes_selected_and_excluded => sub {
    my ($d) = @_;
    write_text("$d/in.fq", fq(good_reads()));
    write_text("$d/ids.txt", "read_r1\nread_r5\nread_r7\n");
    run($d, '-i', 'in.fq', '-o_fastq', 'sel.fq', '-specificReads', 'ids.txt', '-excludeFile', 'excl.fq');
    my @selected = glob_match($d, qr/\Asel\.fq.*\.fastq\z/s);
    check(scalar @selected, 'no selected-reads file');
    check(same_list([sort map { $_->[0] } @{ read_fq($selected[0]) }], ['read_r1', 'read_r5', 'read_r7']));
    check(@{ read_fq("$d/excl.fq") } == 47);
});

case(mocat_fix_matches_illumina_stems => sub {
    my ($d) = @_;
    my $r = rng(5);
    my @reads = map { ['M00123:45:000000000-ABCDE:1:1101:' . (1000 + $_) . ':' . (2000 + $_) . ' 1:N:0:1', dna($r, 100), 'I' x 100] }
        0 .. 19;
    write_text("$d/in.fq", fq(@reads));
    write_text("$d/ids.txt", "M00123:000000000-ABCDE:1:1101:1003\nM00123:000000000-ABCDE:1:1101:1007\n");
    run($d, '-i', 'in.fq', '-o_fastq', 'm.fq', '-specificReads', 'ids.txt', '-mocatFix', 1);
    my $total = 0;
    $total += @{ read_fq($_) } for glob_match($d, qr/\Am\.fq.*\.fastq\z/s);
    check($total == 2);
    unlink($_) or die "Cannot remove $_: $!\n" for glob_match($d, qr/\Am\.fq/s);
    run($d, '-i', 'in.fq', '-o_fastq', 'm.fq', '-specificReads', 'ids.txt', '-mocatFix', 0);
    $total = 0;
    $total += @{ read_fq($_) } for glob_match($d, qr/\Am\.fq.*\.fastq\z/s);
    check($total == 0, '-mocatFix 0 must disable the fix');
});

case(default_log_goes_next_to_output => sub {
    my ($d) = @_;
    write_text("$d/in.fq", fq(good_reads(n => 5)));
    mkdir("$d/sub") or die "Cannot create $d/sub: $!\n";
    run_timeout(60, [$SDM, '-i', 'in.fq', '-o_fastq', './sub/outf'], cwd => $d, merge => 0);
    if (!-e "$d/sub/outf.log") {
        opendir(my $dh, "$d/sub") or die "Cannot list $d/sub: $!\n";
        my @names = sort grep { $_ ne '.' && $_ ne '..' } readdir $dh;
        closedir $dh;
        check(0, strs_repr(@names));
    }
    check(!-e "$d/.log", 'log must not be written as ./.log');
});

case(no_barcode_output_single_path => sub {
    my ($d) = @_;
    my $r = rng(6);
    my $bc = 'ACGTACGTAC';
    my @reads;
    push @reads, ["b$_", $bc . dna($r, 150), 'I' x 160] for 0 .. 19;
    push @reads, ["n$_", 'GGCCAATTGG' . dna($r, 150), 'I' x 160] for 0 .. 9;
    write_text("$d/in.fq", fq(@reads));
    write_text("$d/map.tsv", "#SampleID\tBarcodeSequence\nS1\t$bc\n");
    run($d, '-i_fastq', 'in.fq', '-map', 'map.tsv', '-options', opts($d, "minSeqLength\t50\n"),
        '-o_fastq', 'o.fq', '-o_fastq_noBC', 'nobc.fq');
    my $nobc = read_fq("$d/nobc.fq");
    check(@$nobc == 10 && !(grep { !starts_with($_->[0], 'n') } @$nobc), scalar @$nobc);
});

case(paired_single_additional_output_is_an_error => sub {
    my ($d) = @_;
    my @reads = good_reads(n => 10);
    write_text("$d/in.1.fq", fq(map { ["$_->[0]/1", $_->[1], $_->[2]] } @reads));
    write_text("$d/in.2.fq", fq(map { ["$_->[0]/2", $_->[1], $_->[2]] } @reads));
    my (undef, $out) = run_expect($d, 57, '-paired', 2, '-i', 'in.1.fq,in.2.fq', '-o_fastq', 'o.1.fq,o.2.fq',
        '-o_fastq2', 'add.fq', '-options', opts($d, "minSeqLength\t30\n"));
    check(index($out, 'requires paired additional output file') >= 0);
});

case(paired_input_without_map_or_options_writes_pairs => sub {
    my ($d) = @_;
    my @reads = good_reads(n => 50);
    write_text("$d/in.1.fq", fq(map { ["$_->[0]/1", $_->[1], $_->[2]] } @reads));
    write_text("$d/in.2.fq", fq(map { ["$_->[0]/2", rc($_->[1]), $_->[2]] } @reads));
    for my $extra (['-paired', 2], []) {
        unlink($_) or die "Cannot remove $_: $!\n" for glob_match($d, qr/\Ao\./s);
        run($d, @$extra, '-i', 'in.1.fq,in.2.fq', '-o_fastq', 'o.1.fq,o.2.fq');
        my $n1 = @{ read_fq("$d/o.1.fq") };
        my $n2 = @{ read_fq("$d/o.2.fq") };
        check($n1 == $n2 && $n2 == 50, args_repr(@$extra));
        check(!@{ read_fq("$d/o.1.singl.fq") } && !@{ read_fq("$d/o.2.singl.fq") }, 'pairs went to singletons');
    }
});

case(one_file_per_sample_headers_have_no_junk_tag => sub {
    my ($d) = @_;
    write_text("$d/a.fq", fq(good_reads(n => 5, prefix => 'a')));
    write_text("$d/b.fq", fq(good_reads(n => 5, prefix => 'b', seed => 2)));
    write_text("$d/map.tsv", "#SampleID\tfastqFile\nSA\ta.fq\nSB\tb.fq\n");
    run($d, '-i_path', $d, '-map', 'map.tsv', '-options', opts($d, "minSeqLength\t30\n"), '-o_fastq', 'o.fq',
        '-sample_sep', '___');
    my @heads = map { $_->[0] } @{ read_fq("$d/o.fq") };
    check(@heads == 10 && !(grep { index($_, 'new_bc=FileName') >= 0 } @heads),
          strs_repr(@heads[0 .. min(1, $#heads)]));
    my $labelled = 1;
    for my $h (@heads) {
        my @fields = psplit($h, '___');
        my $want = starts_with(field(\@fields, 1), 'a') ? 'SA' : 'SB';
        if ($fields[0] ne $want) { $labelled = 0; last; }
    }
    check($labelled);
});

# ---------------------------------------------------------------- filtering semantics

case(barcode_failures_are_not_rescued => sub {
    my ($d) = @_;
    my $r = rng(7);
    my $bc = 'ACGTACGTAC';
    my @cats = (['bchi', $bc, 38], ['bcmid', $bc, 25], ['nobcmid', 'GGCCAATTGG', 25], ['nobchi', 'GGCCAATTGG', 38]);
    my @reads;
    for my $cat (@cats) {
        my ($c, $p, $q) = @$cat;
        push @reads, ["${c}_$_", $p . dna($r, 150), chr(33 + $q) x 160] for 0 .. 19;
    }
    write_text("$d/in.fq", fq(@reads));
    write_text("$d/map.tsv", "#SampleID\tBarcodeSequence\nS1\t$bc\n");
    my $o = opts($d, "minSeqLength\t100\nminAvgQuality\t30\n*minAvgQuality\t20\nmaxAmbiguousNT\t0\n");
    run($d, '-i_fastq', 'in.fq', '-map', 'map.tsv', '-options', $o, '-o_fastq', 'main.fq', '-o_fastq2', 'add.fq',
        '-i_qual_offset', 33);
    my $count = sub { counter(map { group1(qr/(bchi|bcmid|nobcmid|nobchi)_/, $_->[0]) } @{ read_fq($_[0]) }) };
    check(counter_eq($count->("$d/main.fq"), { bchi => 20 }), counter_repr($count->("$d/main.fq")));
    check(counter_eq($count->("$d/add.fq"), { bcmid => 20 }), 'barcode-less reads must not reach the additional output');
});

case(alternative_ambiguity_threshold_is_inclusive => sub {
    my ($d) = @_;
    my $r = rng(8);
    my @reads;
    for my $n_amb (0, 1, 2) {
        for my $i (0 .. 9) {
            my @s = split //, dna($r, 150);
            $s[20 + 40 * $_] = 'N' for 0 .. $n_amb - 1;
            push @reads, ["amb${n_amb}_$i", join('', @s), 'I' x 150];
        }
    }
    write_text("$d/in.fq", fq(@reads));
    run($d, '-i', 'in.fq', '-options', opts($d, "minSeqLength\t30\nmaxAmbiguousNT\t0\n*maxAmbiguousNT\t1\n"),
        '-o_fastq', 'main.fq', '-o_fastq2', 'add.fq');
    my $main = counter(map { before($_->[0], '_') } @{ read_fq("$d/main.fq") });
    my $add = counter(map { before($_->[0], '_') } @{ read_fq("$d/add.fq") });
    check(counter_eq($main, { amb0 => 10 }) && counter_eq($add, { amb1 => 10 }),
          '(' . counter_repr($main) . ', ' . counter_repr($add) . ')');
});

case(min_derep_copies_rules => sub {
    my ($d) = @_;
    my $r = rng(9);
    my @keys = qw(A B C D E F G);
    # X:Y = X copies in total over >= Y samples (sdm <= 3.54 and >= 3.67)
    my %counts = (A => [5, 5, 0, 0, 0], B => [9, 0, 0, 0, 0], C => [3, 3, 3, 3, 0], D => [2, 2, 2, 2, 2], E => [1, 1, 1, 0, 0],
                  F => [3, 1, 0, 0, 0], G => [1, 1, 0, 0, 0]);
    my %seqs;
    $seqs{$_} = dna($r, 150) for @keys;
    my $maptext = "#SampleID\tfastqFile\n";
    for my $s (0 .. 4) {
        my @recs;
        for my $k (@keys) {
            push @recs, ["S${s}_${k}_$_", $seqs{$k}, 'I' x 150] for 0 .. $counts{$k}[$s] - 1;
        }
        write_text("$d/S$s.fq", fq(@recs));
        $maptext .= "S$s\tS$s.fq\n";
    }
    write_text("$d/map.tsv", $maptext);
    my $o = opts($d, "minSeqLength\t100\nmaxSeqLength\t1000\nminAvgQuality\t20\nmaxAmbiguousNT\t0\n");
    my @expected = (['8', 'ABCD'], ['8:1', 'ABCD'], ['3:4', 'CD'], ['3:3', 'CDE'], ['4:2', 'ACDF'], ['11:5', ''],
                    ['8:1,4:2,3:3', 'ABCDEF'], ['8:1;3:4', 'ABCD']);
    for my $index (0 .. $#expected) {
        my ($rule, $want) = @{ $expected[$index] };
        my $out = "$d/rule$index";
        mkdir($out) or die "Cannot create $out: $!\n";
        run($out, '-i_path', $d, '-map', "$d/map.tsv", '-options', $o, '-o_fastq', 'o.fq', '-o_dereplicate', 'derep.fna',
            '-min_derep_copies', $rule, '-sample_sep', '___');
        (my $joined = read_text("$out/derep.fna")) =~ s/\n//g;
        my $got = join '', sort grep { index($joined, $seqs{$_}) >= 0 } @keys;
        check($got eq $want, "rule $rule: passing $got, expected $want");
    }
});

case(min_derep_copies_auto => sub {
    my ($d) = @_;
    my $r = rng(11);
    my $o = opts($d, "minSeqLength\t100\nmaxSeqLength\t1000\nminAvgQuality\t20\nmaxAmbiguousNT\t0\n");
    # (reads per sample of A..E, expected rule, passing): fewer than 100 parents, so the tail counts as 0.005 and
    # X = 6 sqrt(reads a sample / 10,000) * 2: 3 samples of 15 reads -> 2:1; one sample of 1,000 reads -> X 3.8, 4:1,2:2
    my @runs = ([[[6, 4, 2, 1, 0], [4, 3, 0, 0, 1], [5, 2, 0, 0, 0]], '2:1', 'ABC'],
                [[[600, 392, 4, 3, 1]], '4:1,2:2', 'ABC']);
    for my $index (0 .. $#runs) {
        my ($samples, $rule, $want) = @{ $runs[$index] };
        my $out = "$d/run$index";
        mkdir($out) or die "Cannot create $out: $!\n";
        my %seqs = map { $_ => dna($r, 150) } qw(A B C D E);
        my $maptext = "#SampleID\tfastqFile\n";
        for my $s (0 .. $#$samples) {
            my @recs;
            for my $k (0 .. 4) {
                my $key = (qw(A B C D E))[$k];
                push @recs, ["S${s}_${key}_$_", $seqs{$key}, 'I' x 150] for 0 .. $samples->[$s][$k] - 1;
            }
            write_text("$out/S$s.fq", fq(@recs));
            $maptext .= "S$s\tS$s.fq\n";
        }
        write_text("$out/map.tsv", $maptext);
        my (undef, $console) = run($out, '-i_path', $out, '-map', "$out/map.tsv", '-options', $o, '-o_fastq', 'o.fq',
            '-o_dereplicate', 'derep.fna', '-min_derep_copies', 'auto', '-sample_sep', '___');
        check(index($console, "Dereplication rule auto $rule: ") >= 0, "run $index: rule $rule not logged:\n" . tail($console, 1500));
        check(index(read_text("$out/run.dereplication.log"), "auto $rule: ") >= 0,
              "run $index: rule $rule not in the dereplication log");
        (my $joined = read_text("$out/derep.fna")) =~ s/\n//g;
        my $got = join '', sort grep { index($joined, $seqs{$_}) >= 0 } keys %seqs;
        check($got eq $want, "run $index (auto $rule): passing $got, expected $want");
    }
});

# ---------------------------------------------------------------- orientation detection

sub mixed_orientation_fixture {
    my ($d, $n_per_sample) = @_;
    $n_per_sample //= 500;
    my $r = rng(10);
    my @templates = map { dna($r, 253) } 1 .. 12;
    my ($maptext, $swapped) = ("#SampleID\tfastqFile\tForwardPrimer\tReversePrimer\n", 0);
    for my $s (0 .. 1) {
        my (@a, @b);
        for my $n (0 .. $n_per_sample - 1) {
            my $t = $r->randrange(scalar @templates);
            my $frag = $FWD . $templates[$t] . rc($REV);
            my $sw = $r->random() < 0.5 ? 1 : 0;
            $swapped += $sw;
            my ($x, $y) = $sw ? (substr(rc($frag), 0, 250), substr($frag, 0, 250))
                              : (substr($frag, 0, 250), substr(rc($frag), 0, 250));
            push @a, ["m${s}_${n}_T${t}_O$sw/1", $x, 'I' x 250];
            push @b, ["m${s}_${n}_T${t}_O$sw/2", $y, 'I' x 250];
        }
        write_text("$d/S$s.1.fq", fq(@a)); write_text("$d/S$s.2.fq", fq(@b));
        $maptext .= "S$s\tS$s.1.fq,S$s.2.fq\t$FWD\t$REV\n";
    }
    write_text("$d/map.tsv", $maptext);
    return (\@templates, $swapped);
}

case(mixed_orientation_pairs_are_swapped => sub {
    my ($d) = @_;
    my ($templates, $swapped) = mixed_orientation_fixture($d);
    my $base = "minSeqLength\t150\nminAvgQuality\t20\nmaxPrimerErrs\t1\nRejectSeqWithoutFwdPrim\tT\nRejectSeqWithoutRevPrim\tT\n";
    run($d, '-i_path', $d, '-map', 'map.tsv', '-options', opts($d, $base . "CheckForMixedPairs\tT\n"), '-paired', 2,
        '-o_fastq', 'o.1.fq,o.2.fq', '-o_dereplicate', 'derep.fna', '-merge_pairs_derep', 1, '-min_derep_copies', 1,
        '-threads', 2, '-log', 'mixed.log', '-sample_sep', '___');
    my ($one, $two) = (read_fq("$d/o.1.fq"), read_fq("$d/o.2.fq"));
    check(@$one == @$two && @$two == 1000, '(' . scalar(@$one) . ', ' . scalar(@$two) . ')');
    my $fragment = sub { (my $f = field([psplit($_[0], '___')], -1)) =~ s{/[12].*}{}g; $f }; # R1 carries the sample prefix
    for my $i (0 .. min($#$one, $#$two)) {
        my ($h1, $s1) = @{ $one->[$i] };
        my ($h2, $s2) = @{ $two->[$i] };
        my $t = field($templates, int(group1(qr/_T(\d+)_/, $h1)));
        check($fragment->($h1) eq $fragment->($h2), '(' . pystr($h1) . ', ' . pystr($h2) . ')');
        check(ends_with(ws_first($h1), '/1') && ends_with(ws_first($h2), '/2'),
              'mate tags after swap: ' . pystr($h1) . ' ' . pystr($h2));
        check(starts_with($t, $s1) && starts_with(rc($t), $s2), 'R1 must be normalized to the forward orientation');
    }
    my $m = read_text("$d/mixed.log") =~ /Read pairs swapped:\s+([\d,]+)/ ? $1 : undef;
    check(defined $m && to_int($m) == $swapped, '(' . (defined $m ? pystr($m) : 'None') . ", $swapped)");
    my @merged = map { $_->[1] } @{ read_fa("$d/derep.merg.fna") };
    my %template_set = map { $_ => 1 } @$templates;
    check(same_list([sort @merged], [sort keys %template_set]) || !(grep { !$template_set{$_} } @merged),
          'orientation duplicates in derep');
    # Without the option the reverse-orientation half fails the primer requirement.
    unlink($_) or die "Cannot remove $_: $!\n" for glob_match($d, qr/\Ao\./s);
    run($d, '-i_path', $d, '-map', 'map.tsv', '-options', opts($d, $base, 'plain.txt'), '-paired', 2,
        '-o_fastq', 'o.1.fq,o.2.fq', '-sample_sep', '___');
    check(@{ read_fq("$d/o.1.fq") } == 1000 - $swapped);
});

case(reversed_single_reads_are_reverse_complemented => sub {
    my ($d) = @_;
    my $r = rng(11);
    my @templates = map { dna($r, 253) } 1 .. 10;
    my (@reads, $nrev);
    $nrev = 0;
    for my $n (0 .. 399) {
        my $t = $r->randrange(10);
        my $frag = $FWD . $templates[$t] . rc($REV);
        my $rev = $r->random() < 0.5 ? 1 : 0;
        $nrev += $rev;
        my $s = $rev ? rc($frag) : $frag;
        push @reads, ["r${n}_T$t", $s, 'I' x length($s)];
    }
    write_text("$d/in.fq", fq(@reads));
    write_text("$d/map.tsv", "#SampleID\tfastqFile\tForwardPrimer\tReversePrimer\nS1\tin.fq\t$FWD\t$REV\n");
    my $o = opts($d, "minSeqLength\t150\nminAvgQuality\t20\nmaxPrimerErrs\t1\nRejectSeqWithoutFwdPrim\tT\n"
                   . "RejectSeqWithoutRevPrim\tT\nAmpliconShortPE\tT\nCheckForReversedSeqs\tT\n");
    run($d, '-i_path', $d, '-map', 'map.tsv', '-options', $o, '-paired', 1, '-o_fastq', 'o.fq', '-log', 'rev.log',
        '-sample_sep', '___');
    my $out = read_fq("$d/o.fq");
    check(@$out == 400, scalar @$out);
    my $oriented = 1;
    for my $record (@$out) {
        my ($h, $s) = @$record;
        if ($s ne field(\@templates, int(group1(qr/_T(\d+)/, $h)))) { $oriented = 0; last; }
    }
    check($oriented, 'wrong orientation/trim');
    my $m = read_text("$d/rev.log") =~ /Reads reverse-complemented:\s+([\d,]+)/ ? $1 : undef;
    check(defined $m && to_int($m) == $nrev, '(' . (defined $m ? pystr($m) : 'None') . ", $nrev)");
});

case(illumina_mate_tags_follow_output_position => sub {
    my ($d) = @_;
    my $r = rng(13);
    my @templates = map { dna($r, 253) } 1 .. 4;
    my (@a, @b);
    for my $n (0 .. 39) {
        my $frag = $FWD . $templates[$n % 4] . rc($REV);
        my ($x, $y) = $n % 2 ? (substr(rc($frag), 0, 250), substr($frag, 0, 250))
                             : (substr($frag, 0, 250), substr(rc($frag), 0, 250));
        push @a, ["M1:1:FC:1:1101:$n:9 1:N:0:ACGT+TTGA", $x, 'I' x 250];
        push @b, ["M1:1:FC:1:1101:$n:9 2:N:0:ACGT+TTGA", $y, 'I' x 250];
    }
    write_text("$d/in.1.fq", fq(@a)); write_text("$d/in.2.fq", fq(@b));
    write_text("$d/map.tsv", "#SampleID\tfastqFile\tForwardPrimer\tReversePrimer\nS1\tin.1.fq,in.2.fq\t$FWD\t$REV\n");
    my $base = "minSeqLength\t100\nRejectSeqWithoutFwdPrim\tT\nRejectSeqWithoutRevPrim\tT\nCheckForMixedPairs\tT\n";
    for my $fmt (0, 1) {
        my $o = opts($d, $base . "PEheaderPairFmt\t$fmt\n", "o$fmt.txt");
        for my $mode_input (['nomap', ['-i', 'in.1.fq,in.2.fq']], ['map', ['-i_path', $d, '-map', 'map.tsv']]) {
            my ($mode, $inp) = @$mode_input;
            my $out = "$mode$fmt";
            run($d, @$inp, '-options', $o, '-paired', 2, '-o_fastq', "$out.1.fq,$out.2.fq", '-sample_sep', '___');
            my @h1 = map { $_->[0] } @{ read_fq("$d/$out.1.fq") };
            my @h2 = map { $_->[0] } @{ read_fq("$d/$out.2.fq") };
            check(@h1 == @h2 && @h2 == 40, '(' . pystr($out) . ', ' . scalar(@h1) . ', ' . scalar(@h2) . ')');
            for my $i (0 .. min($#h1, $#h2)) {
                my ($x, $y) = ($h1[$i], $h2[$i]);
                if ($fmt == 1) {
                    check(ends_with(ws_first($x), '/1') && ends_with(ws_first($y), '/2'),
                          '(' . join(', ', map { pystr($_) } $out, $x, $y) . ')');
                    if ($mode eq 'map') {
                        check(starts_with($x, 'S1___'), "$out: sample label lost: " . pystr($x));
                    }
                } else {
                    check(index($y, ' 2:N:0:ACGT+TTGA') >= 0, '(' . pystr($out) . ', ' . pystr($y) . ')');
                    if ($mode eq 'nomap') {
                        check(index($x, ' 1:N:0:ACGT+TTGA') >= 0, '(' . pystr($out) . ', ' . pystr($x) . ')');
                    }
                }
            }
        }
    }
});

# ---------------------------------------------------------------- dereplication ground truth

case(paired_derep_ground_truth_and_hq_headers => sub {
    my ($d) = @_;
    my $r = rng(12);
    my @templates = map { dna($r, 253) } 1 .. 15;
    my $maptext = "#SampleID\tfastqFile\tForwardPrimer\tReversePrimer\n";
    for my $s (0 .. 2) {
        my (@a, @b);
        for my $n (0 .. 699) {
            my $t = $n % 10 ? $r->randrange(15) : $n % 15;
            my $frag = $FWD . $templates[$t] . rc($REV);
            my @x = split //, substr($frag, 0, 250);
            my @y = split //, substr(rc($frag), 0, 250);
            if ($n % 7 == 0) { # sparse single-base errors create rare variants
                $y[150] = $y[150] ne 'A' ? 'A' : 'C';
            }
            push @a, ["p${s}_${n}_T$t/1", join('', @x), 'I' x 250];
            push @b, ["p${s}_${n}_T$t/2", join('', @y), 'I' x 250];
        }
        write_text("$d/S$s.1.fq", fq(@a)); write_text("$d/S$s.2.fq", fq(@b));
        $maptext .= "S$s\tS$s.1.fq,S$s.2.fq\t$FWD\t$REV\n";
    }
    write_text("$d/map.tsv", $maptext);
    my $o = opts($d, "minSeqLength\t150\nminAvgQuality\t20\nmaxPrimerErrs\t1\nRejectSeqWithoutFwdPrim\tT\n"
                   . "RejectSeqWithoutRevPrim\tT\n");
    my %results;
    for my $threads (1, 4) {
        my $out = "$d/t$threads";
        mkdir($out) or die "Cannot create $out: $!\n";
        run($out, '-i_path', $d, '-map', "$d/map.tsv", '-options', $o, '-paired', 2, '-o_fastq', 'o.1.fq,o.2.fq',
            '-o_dereplicate', 'derep.fna', '-merge_pairs_derep', 1, '-min_derep_copies', '8:1,4:2,3:3',
            '-threads', $threads, '-sample_sep', '___');
        my $report = audit("$out/derep.fna");
        check($report->{map_total} == 2100, $report->{map_total});
        my %merged = map { $_->[1] => 1 } @{ read_fa("$out/derep.merg.fna") };
        check(!(grep { !$merged{$_} } @templates), 'every template must pass as a merged unique');
        my ($hq1, $hq2) = (read_fq("$out/derep.1.hq.fq"), read_fq("$out/derep.2.hq.fq"));
        check(@$hq1 == @$hq2 && @$hq2 > 0);
        for my $i (0 .. min($#$hq1, $#$hq2)) {
            my ($h1, $h2) = ($hq1->[$i][0], $hq2->[$i][0]);
            (my $base1 = $h1) =~ s/;size=\d+;$//;
            my $stem = length($base1) > 2 ? substr($base1, 0, length($base1) - 2) : '';
            check($h2 eq "$stem/2", 'reconstructed R2 header ' . pystr($h2) . ' vs R1 ' . pystr($h1));
        }
        $results{$threads} = [sort { $a->[0] cmp $b->[0] || $a->[1] cmp $b->[1] }
                              map { [field([psplit($_->[0], ';size=')], 1), $_->[1]] } @{ read_fa("$out/derep.merg.fna") }];
    }
    my ($first, $second) = ($results{1}, $results{4});
    my $same = @$first == @$second;
    for my $i (0 .. ($same ? $#$first : -1)) {
        if ($first->[$i][0] ne $second->[$i][0] || $first->[$i][1] ne $second->[$i][1]) { $same = 0; last; }
    }
    check($same, 'passing merged uniques differ between 1 and 4 threads');
});

case(multithreaded_derep_is_deterministic => sub {
    # Failed reads join an exact key only if a passing copy was admitted before
    # them, and the first observation seeds the representative. Many small
    # blocks and failing first copies make both depend on block order, so
    # every thread count must reproduce the single-threaded outputs exactly.
    my ($d) = @_;
    my $r = rng(24);
    my @templates = map { dna($r, 150) } 1 .. 40;
    my $maptext = "#SampleID\tfastqFile\n";
    for my $s (0 .. 1) {
        my (@recs, %seen);
        for my $n (0 .. 1499) {
            my $t = $r->randrange(scalar @templates);
            my @seq = split //, $templates[$t];
            if ($r->random() < 0.2) {
                my $base = $seq[0] ne 'A' ? 'A' : 'C'; # Python evaluates the value before the index
                $seq[$r->randrange(120)] = $base;
            }
            my $seq = join '', @seq;
            my $fail = (!$seen{$seq} || $r->random() < 0.3) ? 1 : 0; # first copy of every key fails
            $seen{$seq} = 1;
            my $qual = join '', map { chr(33 + ($fail ? $r->randint(8, 12) : $r->randint(30, 40))) } 1 .. length($seq);
            push @recs, ["S${s}_${n}_T${t}_" . ($fail ? 'F' : 'P'), $seq, $qual];
        }
        write_text("$d/S$s.fq", fq(@recs));
        $maptext .= "S$s\tS$s.fq\n";
    }
    write_text("$d/map.tsv", $maptext);
    my $o = opts($d, "minSeqLength\t100\nmaxSeqLength\t1000\nminAvgQuality\t25\nmaxAmbiguousNT\t0\n"
                   . "TruncateSequenceLength\t120\n");
    my @names = ('derep.fna', 'derep.fna.rest', 'derep.map', 'derep.1.hq.fq');
    my %outputs;
    for my $run (['t1', 1], ['t4', 4], ['t8', 8], ['t8b', 8]) {
        my ($label, $threads) = @$run;
        my $out = "$d/$label";
        mkdir($out) or die "Cannot create $out: $!\n";
        run($out, '-i_path', $d, '-map', "$d/map.tsv", '-options', $o, '-o_fastq', 'o.fq', '-o_dereplicate', 'derep.fna',
            '-min_derep_copies', 1, '-threads', $threads, '-iniBlockSize', 2, '-sample_sep', '___');
        $outputs{$label} = { map { $_ => read_bytes("$out/$_") } @names };
    }
    check(($outputs{t1}{'derep.map'} =~ tr/\n//) > 40, 'fixture must produce dereplicated keys');
    for my $label ('t4', 't8', 't8b') {
        for my $name (@names) {
            check($outputs{$label}{$name} eq $outputs{t1}{$name}, "$name differs between 1 and $label threads");
        }
    }
});

case(documented_ont_example => sub {
    # The runnable example in docs/ont.md, with the outputs that page promises.
    my ($d) = @_;
    my $fx = "$FindBin::RealBin/fixtures/ont";
    mkdir("$d/samples") or die "Cannot create $d/samples: $!\n";
    run($d, '-i_path', $fx, '-map', "$fx/map.tsv", '-options', "$fx/options.txt", '-paired', 1, '-ontMode', 1,
        '-barcodeSearchWindow', 200, '-ontBarcodeEnds', 'either', '-threads', 4, '-i_qual_offset', 33,
        '-sample_sep', '___', '-o_fastq', 'full.fq', '-o_demultiplex', "$d/samples/", '-DemultiBPperSR', 0,
        '-o_dereplicate', 'derep.fas', '-derep_format', 'fa', '-min_derep_copies', 1);
    check(@{ read_fq("$d/full.fq") } == 6);
    my @per_sample = map { scalar @{ read_fq("$d/samples/S$_.fq") } } 0, 1;
    check($per_sample[0] == 3 && $per_sample[1] == 3);
    check(@{ read_fa("$d/derep.fas") } == 2 && @{ read_fq("$d/derep.1.hq.fq") } == 2);
    my @lines = splitlines(read_text("$d/derep.map"));
    my @counts = sort map {
        my $tab = index($_, "\t");
        die "IndexError: list index out of range\n" if $tab < 0;
        substr($_, $tab + 1);
    } @lines[1 .. $#lines];
    check(same_list(\@counts, ["0:3\t1:2", '1:1']), strs_repr(@counts));
});

my @BARCODES = ('ACGTCAGT', 'TGCATCGA');

case(mixed_orientation_barcodes_are_all_assigned => sub {
    # 3.64: 2 of 3 reads carry reverse-complemented barcodes, so neither orientation reaches
    # the 8:1 majority; reads after the decision (5,000 barcodes) were dropped when sdm
    # fixed the forward orientation. Every read must reach its sample, at 4 threads.
    my ($d) = @_;
    my $r = rng(31);
    my @templates = map { dna($r, 120) } 1 .. 20;
    my @reads;
    for my $n (0 .. 6999) {
        my ($s, $reverse) = ($n % 2, $n % 3 != 2);
        my $barcode = $reverse ? rc($BARCODES[$s]) : $BARCODES[$s];
        my $seq = $barcode . $FWD . $templates[$r->randrange(20)];
        push @reads, ["m${n}_S${s}_O" . ($reverse ? 1 : 0), $seq, 'I' x length $seq];
    }
    write_text("$d/in.fq", fq(@reads));
    write_text("$d/map.tsv", "#SampleID\tBarcodeSequence\tLinkerPrimerSequence\n" .
        join('', map { "S$_\t$BARCODES[$_]\t$FWD\n" } 0, 1));
    run($d, '-i_fastq', 'in.fq', '-map', 'map.tsv', '-options', opts($d, "minSeqLength\t50\nminAvgQuality\t20\n"),
        '-paired', 1, '-threads', 4, '-o_fastq', 'o.fq', '-log', 'mixed.log', '-sample_sep', '___');
    my $out = read_fq("$d/o.fq");
    check(@$out == 7000, scalar(@$out) . ' of 7000 reads written');
    my @wrong = grep { $_->[0] !~ /^S(\d)___m\d+_S\1_/ } @$out;
    check(!@wrong, scalar(@wrong) . ' reads in the wrong sample, e.g. ' . (@wrong ? $wrong[0][0] : ''));
    check(read_text("$d/mixed.log") =~ /Barcodes in mixed orientation \(both searched\)/, 'log reports mixed orientation');
});

case(technical_adapter_is_removed => sub {
    # 3.64: TechnicalAdapter was never applied (the check expected pair -1, callers pass 0).
    # With keepBarcodeSeq the read keeps its barcode, so the removal is visible.
    my ($d) = @_;
    my $r = rng(32);
    my %input;
    my @reads;
    for my $n (0 .. 39) {
        my ($s, $adapter) = ($n % 2, $n % 4 < 2 ? 'TCAG' : '');
        my $seq = $adapter . $BARCODES[$s] . dna($r, 100);
        push @reads, ["t${n}_S${s}_A" . length($adapter), $seq, 'I' x length $seq];
        $input{ $reads[-1][0] } = $seq;
    }
    write_text("$d/in.fq", fq(@reads));
    write_text("$d/map.tsv", "#SampleID\tBarcodeSequence\n" . join('', map { "S$_\t$BARCODES[$_]\n" } 0, 1));
    for my $adapter (1, 0) {
        my $o = opts($d, "minSeqLength\t50\nminAvgQuality\t20\nkeepBarcodeSeq\t1\n" . ($adapter ? "TechnicalAdapter\ttcag\n" : ''),
            "opts$adapter.txt");
        run($d, '-i_fastq', 'in.fq', '-map', 'map.tsv', '-options', $o, '-paired', 1, '-o_fastq', "o$adapter.fq",
            '-log', "adapter$adapter.log", '-sample_sep', '___');
        my $out = read_fq("$d/o$adapter.fq");
        check(@$out == 40, scalar(@$out) . ' of 40 reads written');
        for my $record (@$out) {
            my ($s, $id, $cut) = $record->[0] =~ /^S(\d)___(t\d+_S\1_A(\d))/
                or check(0, "unassigned or misassigned: $record->[0]");
            my $expected = $adapter ? substr($input{$id}, $cut) : $input{$id};
            check($record->[1] eq $expected, "$id: " . pystr($record->[1]) . ' instead of ' . pystr($expected));
        }
        my ($removed) = read_text("$d/adapter$adapter.log") =~ /Adapter removed:\s+([\d,]+)/;
        check(!$adapter || (defined $removed && to_int($removed) == 20), 'log counts 20 removed adapters: ' . ($removed // 'none'));
    }
});

case(binomial_filter_both_pairs => sub {
    # BinErrorModelAlpha checks read 1; -binomialFilterBothPairs 1 also read 2.
    my ($d) = @_;
    my $r = rng(33);
    my (@first, @second);
    for my $n (0 .. 29) {
        push @first, ["p$n/1", dna($r, 150), 'I' x 150];
        push @second, ["p$n/2", dna($r, 150), $n % 3 ? 'I' x 150 : '+' x 150]; # every third R2 at Q10
    }
    write_text("$d/r1.fq", fq(@first));
    write_text("$d/r2.fq", fq(@second));
    my $o = opts($d, "minSeqLength\t50\nminAvgQuality\t0\nQualWindowThreshhold\t0\nTrimWindowThreshhold\t0\n" .
        "maxAccumulatedError\t-1\nBinErrorModelAlpha\t0.05\nBinErrorModelMaxExpError\t2.5\n");
    for my $both (0, 1) {
        run($d, '-i_fastq', 'r1.fq,r2.fq', '-options', $o, '-paired', 2, '-binomialFilterBothPairs', $both,
            '-o_fastq', "o$both.1.fq,o$both.2.fq", '-log', "binomial$both.log");
        my @pairs = sort { $a <=> $b } map { $_->[0] =~ /^p(\d+)\// ? $1 : -1 } @{ read_fq("$d/o$both.1.fq") };
        my @kept = grep { !$both || $_ % 3 } 0 .. 29;
        check(same_list(\@pairs, \@kept), "binomialFilterBothPairs $both kept pairs " . join(',', @pairs));
        my ($read1, $read2) = read_text("$d/binomial$both.log") =~
            /Binomial estimated errors > 2\.50:\s+([\d,]+) \([\d.]+%\)\s+([\d,]+)/;
        check(defined $read2 && to_int($read1) == 0 && to_int($read2) == ($both ? 10 : 0),
            'log counts binomial failures per read: ' . ($read1 // 'none') . ', ' . ($read2 // 'none'));
    }
});

sub main {
    my %only = map { $_ => 1 } @ONLY;
    my @selected = grep { !@ONLY || $only{ $_->[0] } } @CASES;
    if (@ONLY && @selected != @ONLY) {
        my %known = map { $_->[0] => 1 } @CASES;
        print 'Unknown case(s): ', join(', ', grep { !$known{$_} } @ONLY), "\n";
        return 2;
    }
    my $root = make_tempdir('sdm-cli-regressions-');
    my @failed;
    for my $case (@selected) {
        my ($name, $fn) = @$case;
        my $d = "$root/$name";
        mkdir($d) or die "Cannot create $d: $!\n";
        if (eval { $fn->($d); 1 }) {
            print "PASS $name\n";
            remove_tree($d, { error => \my $ignored });
        } else { # report every failure, keep going
            push @failed, $name;
            (my $detail = $@ // '') =~ s/\A\s+|\s+\z//g;
            print "FAIL $name: " . substr($detail, 0, 1500) . "\n     fixture: $d\n";
        }
    }
    if (@failed) {
        print scalar(@failed) . ' of ' . scalar(@selected) . ' CLI regression case(s) failed: ' . join(', ', @failed) . "\n";
        return 1;
    }
    remove_tree($root, { error => \my $ignored });
    print 'All ' . scalar(@selected) . " CLI regression cases passed\n";
    return 0;
}

exit main();
