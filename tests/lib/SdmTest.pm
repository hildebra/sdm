package SdmTest;
# Shared helpers for sdm's Perl test suites (tests/*.pl, run by tests/run_tests.pl).
use strict;
use warnings;

use Cwd qw(abs_path getcwd);
use Exporter qw(import);
use File::Temp qw(tempdir tempfile);
use IO::Compress::Gzip qw(gzip $GzipError);
use IO::Uncompress::Gunzip qw(gunzip $GunzipError);
use POSIX ();

our @EXPORT_OK = qw(
    read_text write_text read_bytes splitlines reverse_complement
    fastq_sequences fasta_records quality_fastq
    write_gzip read_gzip make_tempdir resolve_path run_cmd run_checked
);
our %EXPORT_TAGS = (all => \@EXPORT_OK);

# File content with universal newlines (\r\n and \r read as \n), like Path.read_text().
sub read_text {
    my ($path) = @_;
    my $data = read_bytes($path);
    $data =~ s/\r\n?/\n/g;
    return $data;
}

sub read_bytes {
    my ($path) = @_;
    open(my $fh, '<:raw', $path) or die "Cannot read $path: $!\n";
    local $/;
    my $data = <$fh>;
    close $fh;
    return $data // '';
}

sub write_text {
    my ($path, $text) = @_;
    open(my $fh, '>:raw', $path) or die "Cannot write $path: $!\n";
    print {$fh} $text;
    close $fh or die "Cannot write $path: $!\n";
}

# Lines without terminators; a final terminator adds no empty line (str.splitlines()).
sub splitlines {
    my ($text) = @_;
    return () if !defined $text || $text eq '';
    my @lines = split /\r\n|\n|\r/, $text, -1;
    pop @lines if $text =~ /(?:\r\n|\n|\r)\z/;
    return @lines;
}

# Reverse complement of A/C/G/T; other characters are kept and reversed.
sub reverse_complement {
    my ($sequence) = @_;
    (my $complement = $sequence) =~ tr/ACGT/TGCA/;
    return scalar reverse $complement;
}

# Sequences of a strict four-line FASTQ file.
sub fastq_sequences {
    my ($path) = @_;
    my @lines = splitlines(read_text($path));
    die "Malformed FASTQ (line count): $path\n" if @lines % 4;
    my @sequences;
    for (my $i = 0; $i < @lines; $i += 4) {
        die "Malformed FASTQ record: $path\n" unless $lines[$i] =~ /^@/ && $lines[$i + 2] eq '+';
        die "Sequence/quality length differ: $path\n" unless length $lines[$i + 1] == length $lines[$i + 3];
        push @sequences, $lines[$i + 1];
    }
    return @sequences;
}

# FASTA records as [header line including '>', sequence], wrapped lines joined.
sub fasta_records {
    my ($path) = @_;
    my @records;
    for my $line (splitlines(read_text($path))) {
        if ($line =~ /^>/) { push @records, [$line, '']; }
        elsif ($line ne '') { $records[-1][1] .= $line; }
    }
    return @records;
}

# Dereplicated FASTQ records as [name without '@', sequence, quality, ';size=' count].
# With $allow_unannotated, a record without a size annotation gets an undefined count.
sub quality_fastq {
    my ($path, $allow_unannotated) = @_;
    my @lines = splitlines(read_text($path));
    die "Malformed FASTQ (line count): $path\n" if @lines % 4;
    my @records;
    for (my $i = 0; $i < @lines; $i += 4) {
        my ($name, $sequence, $plus, $quality) = @lines[$i .. $i + 3];
        die "Malformed FASTQ record: $name\n"
            unless $name =~ /^@/ && $plus eq '+' && length $sequence == length $quality;
        my $count;
        if (!($allow_unannotated && index($name, ';size=') < 0)) {
            my $annotations = () = $name =~ /;size=/g;
            die "Expected one size annotation: $name\n" unless $annotations == 1;
            ($count) = $name =~ /;size=([^;]*)/;
            $count = int($count);
        }
        push @records, [substr($name, 1), $sequence, $quality, $count];
    }
    return @records;
}

sub write_gzip {
    my ($path, $text) = @_;
    gzip(\$text => $path) or die "gzip $path failed: $GzipError\n";
}

sub read_gzip {
    my ($path) = @_;
    my $text;
    gunzip($path => \$text, MultiStream => 1) or die "gunzip $path failed: $GunzipError\n";
    return $text // '';
}

# A new directory below $TMPDIR (default /tmp), e.g. /tmp/sdm-merged-pipeline-Ab12Cd34.
sub make_tempdir {
    my ($prefix) = @_;
    return tempdir("${prefix}XXXXXXXX", TMPDIR => 1, CLEANUP => 0);
}

sub resolve_path {
    my ($path) = @_;
    return abs_path($path) // $path;
}

# Runs a command list (stdin /dev/null), like subprocess.run(text=True): output is read with
# universal newlines. Options: cwd, env (overrides; undef deletes), merge (stderr into stdout,
# default 1), timeout (seconds; the command is killed and run_cmd dies, like TimeoutExpired).
# Returns (exit code, stdout, stderr); a signal gives -signal, a failed exec 127.
sub run_cmd {
    my ($command, %options) = @_;
    my $merge = $options{merge} // 1;
    my ($outFh, $outPath) = tempfile('sdm-test-out-XXXXXXXX', TMPDIR => 1, UNLINK => 1);
    my ($errFh, $errPath) = tempfile('sdm-test-err-XXXXXXXX', TMPDIR => 1, UNLINK => 1);
    my $pid = fork() // die "fork failed: $!\n";
    if (!$pid) {
        open(STDIN, '<', '/dev/null');
        open(STDOUT, '>&', $outFh) or POSIX::_exit(126);
        open(STDERR, '>&', $merge ? $outFh : $errFh) or POSIX::_exit(126);
        if (defined $options{cwd}) { chdir $options{cwd} or POSIX::_exit(126); }
        while (my ($key, $value) = each %{ $options{env} // {} }) {
            if (defined $value) { $ENV{$key} = $value; } else { delete $ENV{$key}; }
        }
        { no warnings q(exec); exec { $command->[0] } @$command; }
        print STDERR "Cannot execute $command->[0]: $!\n";
        POSIX::_exit(127);
    }
    my ($expired, $status) = (0, 0);
    {
        local $SIG{ALRM} = sub { $expired = 1; kill 'KILL', $pid; };
        alarm $options{timeout} if $options{timeout};
        my $reaped;
        do { $reaped = waitpid($pid, 0); } while ($reaped == -1 && $!{EINTR});
        $status = $?;
        alarm 0;
    }
    close $outFh;
    close $errFh;
    die "TimeoutExpired: Command '@$command' timed out after $options{timeout} seconds\n" if $expired;
    my $code = $status & 127 ? -($status & 127) : $status >> 8;
    my ($out, $err) = (read_bytes($outPath), $merge ? '' : read_bytes($errPath));
    s/\r\n?/\n/g for $out, $err;
    return ($code, $out, $err);
}

# run_cmd that dies with the command's output unless it exits with 0.
sub run_checked {
    my ($command, %options) = @_;
    my ($code, $out, $err) = run_cmd($command, %options);
    die "Command failed ($code): @$command\n$out$err" if $code != 0;
    return wantarray ? ($out, $err) : $out;
}

1;
