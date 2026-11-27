package ThoroughAudit;
# Helpers of tests/test_thorough_audit.pl that test_ont_pipeline.pl and test_prefix_derep.pl
# share (formerly imported from test_thorough_audit.py). Loading the module does what that
# import did: $SDM is the resolved first command-line argument (default ./sdm) and $REFERENCE
# is drawn from random.Random(73521). The importing suites use their own generators.
use strict;
use warnings;

use Data::Dumper ();
use Exporter qw(import);
use PyRandom;
use SdmTest qw(read_text write_text splitlines write_gzip resolve_path);

our @EXPORT_OK = qw($SDM $RNG $REFERENCE RC fastq records run mapping run_process fail repr);

our $SDM = resolve_path(@ARGV ? $ARGV[0] : './sdm');
our $RNG = PyRandom->new(73521);
our $REFERENCE = join '', map { $RNG->choice('ACGT') } 1 .. 130;

sub RC {
    my ($seq) = @_;
    (my $complement = $seq) =~ tr/ACGT/TGCA/;
    return scalar reverse $complement;
}

# A failed Python assert: dies with the message.
sub fail {
    die 'AssertionError: ' . join(' ', map { $_ // 'None' } @_) . "\n";
}

# One-line dump of a data structure for assertion messages.
sub repr {
    local $Data::Dumper::Terse = 1;
    local $Data::Dumper::Indent = 0;
    local $Data::Dumper::Sortkeys = 1;
    return join ', ', map { Data::Dumper::Dumper($_) } @_;
}

# Gzipped FASTQ of [sequence, quality value] reads named r0, r1, ... (with /mate if given).
sub fastq {
    my ($path, $reads, $mate) = @_;
    my $text = '';
    my $i = 0;
    for my $read (@$reads) {
        my ($sequence, $quality) = @$read;
        my $name = "r$i" . ($mate ? "/$mate" : '');
        $text .= "\@$name\n$sequence\n+\n" . (chr(33 + $quality) x length($sequence)) . "\n";
        ++$i;
    }
    write_gzip($path, $text);
}

# FASTQ records as [header line, sequence, [quality values]]; none if the file is missing.
# In scalar context: the number of records.
sub records {
    my ($path) = @_;
    my @result;
    return @result unless -e $path;
    my @lines = splitlines(read_text($path));
    fail($path) unless @lines % 4 == 0;
    for (my $i = 0; $i < @lines; $i += 4) {
        fail($path) unless $lines[$i] =~ /^@/ && $lines[$i + 2] eq '+';
        fail($path) unless length $lines[$i + 1] == length $lines[$i + 3];
        push @result, [$lines[$i], $lines[$i + 1], [map { ord($_) - 33 } split //, $lines[$i + 3]]];
    }
    return @result;
}

# Python json.dumps of a string (ensure_ascii).
sub _json_string {
    my ($text) = @_;
    utf8::decode($text);
    my %escapes = ('"' => '\\"', '\\' => '\\\\', "\n" => '\\n', "\r" => '\\r', "\t" => '\\t',
                   "\b" => '\\b', "\f" => '\\f');
    $text =~ s{([\\"]|[^\x20-\x7e])}{
        my $c = $1;
        if (exists $escapes{$c}) { $escapes{$c} }
        elsif (ord($c) > 0xffff) {
            my $v = ord($c) - 0x10000;
            sprintf('\\u%04x\\u%04x', 0xd800 + ($v >> 10), 0xdc00 + ($v & 0x3ff));
        }
        else { sprintf('\\u%04x', ord $c) }
    }ge;
    return qq("$text");
}

# Python json.dumps(list_of_strings, indent=2).
sub _json_list {
    my ($list) = @_;
    return '[]' unless @$list;
    return "[\n" . join(",\n", map { '  ' . _json_string($_) } @$list) . "\n]";
}

# subprocess.run(command, timeout=...) with text output; see SdmTest::run_cmd (stderr merged
# into stdout unless merge => 0).
sub run_process {
    my ($command, %options) = @_;
    return SdmTest::run_cmd($command, %options);
}

# Runs sdm on fixture directory $d; returns the console text (stdout and stderr).
# Options: paired (1), threads (4), valid (whether sdm must succeed, 1).
sub run {
    my ($d, $extra, %options) = @_;
    my $paired = $options{paired} // 1;
    my $threads = $options{threads} // 4;
    my $valid = $options{valid} // 1;
    my $output = $paired == 1 ? "$d/out.fq" : "$d/out.1.fq,$d/out.2.fq";
    my @args = ($SDM, '-paired', "$paired", '-threads', "$threads", '-i_qual_offset', '33',
                '-o_fastq', $output, '-log', "$d/filter.log", map { "$_" } @{ $extra // [] });
    push @args, '-i_path', "$d/", '-map', "$d/map.tsv" if -e "$d/map.tsv";
    my %env;
    $env{ASAN_OPTIONS} = 'detect_leaks=1:halt_on_error=1' unless exists $ENV{ASAN_OPTIONS};
    $env{UBSAN_OPTIONS} = 'halt_on_error=1:print_stacktrace=1' unless exists $ENV{UBSAN_OPTIONS};
    my ($code, $stdout) = run_process(\@args, timeout => 90, env => \%env);
    write_text("$d/command.json", _json_list(\@args));
    write_text("$d/console.log", $stdout);
    fail(repr(\@args), $code, length $stdout > 8000 ? substr($stdout, -8000) : $stdout)
        unless ($code == 0) == !!$valid;
    fail($stdout) if index($stdout, 'ERROR: AddressSanitizer') >= 0 || index($stdout, 'runtime error:') >= 0;
    return $stdout;
}

sub mapping {
    my ($d, $paired) = @_;
    my $files = $paired ? 'in.1.fq.gz,in.2.fq.gz' : 'in.fq.gz';
    write_text("$d/map.tsv", "#SampleID\tfastqFile\nS\t$files\n");
}

1;
