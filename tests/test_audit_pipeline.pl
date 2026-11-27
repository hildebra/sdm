#!/usr/bin/env perl
# End-to-end regressions for output accounting and optional merge statistics.
#
# Usage: perl tests/test_audit_pipeline.pl /path/to/sdm
# The same cases can run against an ASan/UBSan build; inputs and outputs are temporary.
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Path qw(remove_tree);
use POSIX ();
use PyRandom;
use SdmTest qw(read_text read_bytes write_text splitlines reverse_complement write_gzip make_tempdir resolve_path run_cmd);

$| = 1;

my $SDM = resolve_path($ARGV[0] // './sdm');
my $RNG = PyRandom->new(73521);
my $REFERENCE = join '', map { $RNG->choice('ACGT') } 1 .. 130;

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

sub strs_repr { return '[' . join(', ', map { pystr($_) } @_) . ']'; }

# repr() of a list of (header, sequence, quality) tuples.
sub records_repr {
    my ($records) = @_;
    return '[' . join(', ', map { '(' . join(', ', map { pystr($_) } @$_) . ')' } @$records) . ']';
}

# repr() of a float (shortest round-trip form); an int sum without float terms stays an int.
sub number_repr {
    my ($value, $is_float) = @_;
    return "$value" unless $is_float;
    return 'nan' if $value != $value;
    return $value > 0 ? 'inf' : '-inf' if $value * 0 != 0;
    return '0.0' if $value == 0;
    my $digits = 1;
    ++$digits while $digits < 17 && sprintf('%.*e', $digits - 1, $value) != $value;
    my $magnitude = POSIX::floor(log(abs $value) / log(10));
    ++$magnitude if abs($value) >= 10**($magnitude + 1);
    --$magnitude if abs($value) < 10**$magnitude;
    if ($magnitude >= -4 && $magnitude < 16) {
        my $decimals = $digits - 1 - $magnitude;
        return sprintf('%.*f', $decimals < 1 ? 1 : $decimals, $value);
    }
    (my $text = sprintf('%.*e', $digits - 1, $value)) =~ s/e([+-])0*(\d\d)/e$1$2/;
    return $text;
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

# s.split()[0]
sub ws_first {
    my @fields = split ' ', $_[0];
    die "IndexError: list index out of range\n" unless @fields;
    return $fields[0];
}

# float(text), with Python's accepted spellings and ValueError.
sub pyfloat {
    my ($text) = @_;
    (my $s = $text) =~ s/\A\s+|\s+\z//g;
    if ($s =~ /\A[+-]?(?:\d(?:_?\d)*(?:\.(?:\d(?:_?\d)*)?)?|\.\d(?:_?\d)*)(?:[eE][+-]?\d(?:_?\d)*)?\z/) {
        $s =~ tr/_//d;
        return 0 + $s;
    }
    return 0 + $s if $s =~ /\A[+-]?(?:nan|inf|infinity)\z/i;
    die 'ValueError: could not convert string to float: ' . pystr($text) . "\n";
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

# ---------------------------------------------------------------- fixtures and runs

sub fastq {
    my ($path, $sequence, $count, %options) = @_;
    my ($prefix, $mate) = ($options{prefix} // 'read', $options{mate});
    my $text = join '', map { "\@${prefix}_$_" . ($mate ? "/$mate" : '') . "\n$sequence\n+\n" . ('I' x length $sequence) . "\n" }
        0 .. $count - 1;
    write_gzip($path, $text);
}

# Four-line FASTQ records [header, sequence, quality]; a missing file gives none.
sub records {
    my ($path) = @_;
    return [] unless -e $path;
    my @lines = splitlines(read_text($path));
    check(@lines % 4 == 0, $path);
    my @result;
    for (my $i = 0; $i < @lines; $i += 4) {
        check(starts_with($lines[$i], '@') && $lines[$i + 2] eq '+', $path);
        check(length($lines[$i + 1]) == length($lines[$i + 3]), $path);
        push @result, [@lines[$i, $i + 1, $i + 3]];
    }
    return \@result;
}

sub normalized_id {
    my ($record) = @_;
    (my $id = ws_first($record->[0])) =~ s/\A\@+//;
    $id = field([psplit($id, '___')], -1);
    $id = substr($id, 0, -2) if ends_with($id, '/1');
    $id = substr($id, 0, -2) if ends_with($id, '/2');
    return $id;
}

# Runs sdm (output, log and common options first, then @$extra); returns the merged output.
sub run {
    my ($directory, $extra, %options) = @_;
    my ($paired, $threads, $valid) = ($options{paired} // 1, $options{threads} // 4, $options{valid} // 1);
    my $output = $paired == 1 ? "$directory/out.fq" : "$directory/out.1.fq,$directory/out.2.fq";
    my @command = ($SDM, '-o_fastq', $output, '-paired', "$paired",
                   '-threads', "$threads", '-i_qual_offset', '33', '-sample_sep', '___',
                   '-log', "$directory/filter.log", @$extra);
    my %environment;
    $environment{ASAN_OPTIONS} = 'detect_leaks=1:halt_on_error=1' unless exists $ENV{ASAN_OPTIONS};
    $environment{UBSAN_OPTIONS} = 'halt_on_error=1:print_stacktrace=1' unless exists $ENV{UBSAN_OPTIONS};
    my ($code, $stdout) = run_timeout(120, \@command, env => \%environment, merge => 1);
    write_text("$directory/command.log", $stdout);
    check(($code == 0 ? 1 : 0) == ($valid ? 1 : 0),
          '(' . strs_repr(@command) . ", $code, " . pystr(length($stdout) > 8000 ? substr($stdout, -8000) : $stdout) . ')');
    check(index($stdout, 'ERROR: AddressSanitizer') < 0 && index($stdout, 'runtime error:') < 0, $stdout);
    return $stdout;
}

# Sum of float(row[i]) over the non-empty columns 2, 3, 5 and 6; returns (sum, any float added).
sub observation_sum {
    my ($rows) = @_;
    my ($sum, $any) = (0, 0);
    for my $row (@$rows) {
        for my $i (2, 3, 5, 6) {
            my $value = field($row, $i);
            next if $value eq '';
            $sum += pyfloat($value);
            $any = 1;
        }
    }
    return ($sum, $any);
}

# Tab-separated rows after the header line.
sub table_rows {
    my ($path) = @_;
    my @lines = splitlines(read_text($path));
    return [map { [psplit($_, "\t")] } @lines[1 .. $#lines]];
}

sub rotation {
    my ($directory, $paired, $threads) = @_;
    my @rows = ("#SampleID\tfastqFile");
    for my $sample ('A', 'B') {
        my @paths;
        for my $mate (1 .. $paired) {
            fastq("$directory/$sample.$mate.fq.gz", 'ACGT', 4, prefix => $sample, mate => $paired == 2 ? $mate : undef);
            push @paths, "$sample.$mate.fq.gz";
        }
        push @rows, "$sample\t" . join(',', @paths);
    }
    my $mapping = "$directory/map.tsv";
    write_text($mapping, join("\n", @rows) . "\n");
    run($directory, ['-map', $mapping, '-i_path', "$directory/",
                     '-maxReadsPerOutput', '3'], paired => $paired, threads => $threads);
    my @all_records;
    my @expected = (3, 3, 2);
    for my $generation (0 .. $#expected) {
        my $expected = $expected[$generation];
        my $suffix = $generation == 0 ? '' : ".$generation";
        my $first = records("$directory/" . ($paired == 1 ? "out$suffix.fq" : "out.1$suffix.fq"));
        check(@$first == $expected, "($generation, $expected, " . records_repr($first) . ')');
        if ($paired == 2) {
            my $second = records("$directory/out.2$suffix.fq");
            check(same_list([map { normalized_id($_) } @$first], [map { normalized_id($_) } @$second]));
        }
        push @all_records, @$first;
    }
    check(same_list([sort map { normalized_id($_) } @all_records], [map { my $s = $_; map { "${s}_$_" } 0 .. 3 } 'A', 'B']));
}

sub demultiplex {
    my ($directory, $paired, $limit, $expected, $merged, $threads) = @_;
    $threads //= 12;
    my @paths;
    for my $mate (1 .. $paired) {
        my $sequence = $merged ? ($mate == 1 ? substr($REFERENCE, 0, 40) : reverse_complement(substr($REFERENCE, 10))) : 'ACGT';
        fastq("$directory/input.$mate.fq.gz", $sequence, 20, mate => $paired == 2 ? $mate : undef);
        push @paths, "input.$mate.fq.gz";
    }
    my $mapping = "$directory/map.tsv";
    write_text($mapping, "#SampleID\tfastqFile\nA\t" . join(',', @paths) . "\n");
    my @extra = ('-map', $mapping, '-i_path', "$directory/",
                 '-o_demultiplex', "$directory/", '-suppressOutput', '3',
                 '-DemultiBPperSR', "$limit");
    push @extra, '-merge_pairs_demulti', '1' if $merged;
    run($directory, \@extra, paired => $paired, threads => $threads);
    if ($merged) {
        my $output = records("$directory/A.merg.fq");
        check(@$output == $expected && !(grep { $_->[1] ne $REFERENCE } @$output), records_repr($output));
        check(!@{ records("$directory/A.1.fq") } && !@{ records("$directory/A.2.fq") });
    } else {
        my $first = records("$directory/" . ($paired == 1 ? 'A.fq' : 'A.1.fq'));
        check(@$first == $expected, records_repr($first));
        if ($paired == 2) {
            my $second = records("$directory/A.2.fq");
            check(same_list([map { normalized_id($_) } @$first], [map { normalized_id($_) } @$second]));
        }
    }
}

sub statistics {
    my ($directory, $derep, $threads) = @_;
    my @paths;
    for my $mate_sequence ([1, substr($REFERENCE, 0, 40)], [2, reverse_complement(substr($REFERENCE, 10))]) {
        my ($mate, $sequence) = @$mate_sequence;
        fastq("$directory/input.$mate.fq.gz", $sequence, 20, mate => $mate);
        push @paths, "input.$mate.fq.gz";
    }
    my $mapping = "$directory/map.tsv";
    write_text($mapping, "#SampleID\tfastqFile\nA\t" . join(',', @paths) . "\n");
    my ($merge_path, $qual_path) = ("$directory/requested_merge.tsv", "$directory/requested_quality.tsv");
    my @extra = ('-map', $mapping, '-i_path', "$directory/",
                 '-merg_readpos', $merge_path, '-qual_readpos', $qual_path);
    if ($derep) {
        push @extra, '-o_dereplicate', "$directory/derep.fq", '-derep_format', 'fq',
                     '-merge_pairs_derep', '1', '-merge_pairs_filter', '1',
                     '-min_derep_copies', '1', '-derepSrchLen', '20';
    } else {
        push @extra, '-o_demultiplex', "$directory/", '-merge_pairs_demulti', '1';
    }
    run($directory, \@extra, paired => 2, threads => $threads);
    if (!(-e $merge_path && -e $qual_path)) {
        opendir(my $dh, $directory) or die "Cannot list $directory: $!\n";
        my @entries = grep { $_ ne '.' && $_ ne '..' } readdir $dh;
        closedir $dh;
        check(0, '[' . join(', ', map { 'PosixPath(' . pystr("$directory/$_") . ')' } @entries) . ']');
    }
    my $merge_rows = table_rows($merge_path);
    my ($observations, $is_float) = observation_sum($merge_rows);
    check($observations == 20 * 30, number_repr($observations, $is_float));
    my $empty = 1;
    for my $row (@$merge_rows) {
        if (field($row, 1) ne '' || field($row, 2) ne '' || field($row, 3) ne '') { $empty = 0; last; }
    }
    check($empty, '[' . join(', ', map { strs_repr(@$_) } @$merge_rows) . ']');
    my $quality_rows = table_rows($qual_path);
    check(@$quality_rows == 120);
    my $all_40 = 1;
    ROW: for my $row (@$quality_rows) {
        for my $value (@$row[1 .. $#$row]) {
            next if $value eq '';
            if (pyfloat($value) != 40) { $all_40 = 0; last ROW; }
        }
    }
    check($all_40);
    if ($derep) {
        my $merged = records("$directory/derep.merg.fq");
        check(@$merged == 1 && $merged->[0][1] eq $REFERENCE && index($merged->[0][0], 'size=20;') >= 0, records_repr($merged));
    }
}

sub statistics_run_reset {
    my ($directory) = @_;
    my @rows = ("#SampleID\tfastqFile\tSequencingRun");
    my @runs = (['SR1', 5], ['SR2', 7]);
    for my $run (@runs) {
        my ($run_id, $count) = @$run;
        my @paths;
        for my $mate_sequence ([1, substr($REFERENCE, 0, 40)], [2, reverse_complement(substr($REFERENCE, 10))]) {
            my ($mate, $sequence) = @$mate_sequence;
            fastq("$directory/$run_id.$mate.fq.gz", $sequence, $count, prefix => $run_id, mate => $mate);
            push @paths, "$run_id.$mate.fq.gz";
        }
        push @rows, "$run_id\t" . join(',', @paths) . "\t$run_id";
    }
    my $mapping = "$directory/map.tsv";
    write_text($mapping, join("\n", @rows) . "\n");
    run($directory, ['-map', $mapping, '-i_path', "$directory/",
                     '-o_dereplicate', "$directory/derep.fq", '-derep_format', 'fq',
                     '-derepPerSR', '1', '-merge_pairs_derep', '1', '-merge_pairs_filter', '1',
                     '-derepSrchLen', '20', '-min_derep_copies', '1',
                     '-merg_readpos', "$directory/merge.tsv",
                     '-qual_readpos', "$directory/quality.tsv"], paired => 2, threads => 12);
    for my $run (@runs) {
        my ($run_id, $count) = @$run;
        my ($observations, $is_float) = observation_sum(table_rows("$directory/merge.$run_id.tsv"));
        check($observations == $count * 30, '(' . pystr($run_id) . ', ' . number_repr($observations, $is_float) . ')');
        check(-e "$directory/quality.$run_id.tsv");
    }
}

sub preflight {
    my ($directory) = @_;
    my $previous = "$directory/derep.fq";
    my $sentinel = "PREVIOUS DEREPLICATION RESULT\n";
    write_text($previous, $sentinel);
    run($directory, ['-i_fastq', "$directory/missing.fq", '-o_dereplicate', $previous,
                     '-derep_format', 'fq'], valid => 0);
    check(read_bytes($previous) eq $sentinel);
}

sub invalid_option {
    my ($directory, $option, $value) = @_;
    my $input_path = "$directory/input.fq.gz";
    fastq($input_path, 'ACGT', 1);
    my $stdout = run($directory, ['-i_fastq', $input_path, $option, $value], valid => 0);
    check(index($stdout, $option) >= 0 && index($stdout, 'nonnegative whole number') >= 0, $stdout);
}

sub main {
    # Invalid-input subprocesses must not leave platform-dependent core dumps
    # (setrlimit(RLIMIT_CORE, (0, 0)); skipped where syscall.ph is unavailable).
    eval {
        require 'syscall.ph';
        my $limit = pack('L!L!', 0, 0);
        syscall(&SYS_setrlimit, 4, $limit); # 4 = RLIMIT_CORE on Linux
    };
    my @cases = (['preflight', \&preflight, []], ['statistics_run_reset', \&statistics_run_reset, []]);
    for my $p (1, 2) { push @cases, ["rotation_${p}_$_", \&rotation, [$p, $_]] for 1, 4, 12; }
    for ([1, '8e0', 2], [1, 0, 20], [1, 8, 2], [1, 9, 2], [2, 0, 20], [2, 16, 2], [2, 17, 2], [2, 7, 0]) {
        my ($p, $limit, $expected) = @$_;
        push @cases, ["demulti_${p}_$limit", \&demultiplex, [$p, $limit, $expected]];
    }
    push @cases, ["merged_quota_$_->[0]", \&demultiplex, [2, $_->[0], $_->[1], 1]] for [0, 20], [260, 2], [259, 1];
    for my $d (0, 1) {
        push @cases, ['statistics_' . ($d ? 'True' : 'False') . "_$_", \&statistics, [$d, $_]] for 4, 12;
    }
    my @invalid = (
        ['-DemultiBPperSR', '-1'], ['-DemultiBPperSR', 'nan'], ['-DemultiBPperSR', 'inf'],
        ['-DemultiBPperSR', '1.5'], ['-DemultiBPperSR', '4294967296'], ['-DemultiBPperSR', '4junk'],
        ['-maxReadsPerOutput', '-1'], ['-maxReadsPerOutput', '18446744073709551616'],
        ['-maxReadsPerOutput', '3junk'], ['-XfirstReadsWritten', '-1'], ['-XfirstReadsRead', '-1']);
    push @cases, ["invalid_$_", \&invalid_option, $invalid[$_]] for 0 .. $#invalid;
    my $temp = make_tempdir('sdm-audit-pipeline-');
    my $ok = eval {
        for my $case (@cases) {
            my ($name, $function, $args) = @$case;
            my $directory = "$temp/$name";
            mkdir($directory) or die "Cannot create $directory: $!\n";
            $function->($directory, @$args);
            print "PASS $name\n";
        }
        1;
    };
    my $error = $@;
    remove_tree($temp, { error => \my $ignored }); # TemporaryDirectory: removed on failure too
    if (!$ok) {
        print STDERR $error;
        return 1;
    }
    print 'Passed ' . scalar(@cases) . " audit pipeline cases\n";
    return 0;
}

exit main();
