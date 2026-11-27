package DerepParityFixture;
# The shared 1,000-pair mixed-quality fixture of the dereplication parity suites
# (former test_derep_behavior_parity.create_fixture, also used by
# test_storage_only_parity), plus the helpers both Perl ports share: Python-style
# assertions, int()/'{:,}' conversions, equality of plain data, options files,
# json.dumps-compatible output and subprocess.run(text=True, timeout=...).
use strict;
use warnings;

use Exporter qw(import);
use PyRandom;
use SdmTest qw(write_text splitlines reverse_complement);

our @EXPORT_OK = qw(
    create_fixture other_base tail_from
    copy_settings set_setting options_text
    fail py_int comma_int commify py_equal counter_equal
    json_dumps json_str json_obj json_bool
    run_timeout
);
our %EXPORT_TAGS = (all => \@EXPORT_OK);

sub fail { die 'AssertionError' . (@_ ? ": $_[0]" : '') . "\n" }

# First of A/C/G/T that differs from $base (next(b for b in 'ACGT' if b != base)).
sub other_base {
    my ($base) = @_;
    for my $candidate (qw(A C G T)) { return $candidate if $candidate ne $base; }
}

# $text[$start:] for a non-negative start (empty past the end).
sub tail_from {
    my ($text, $start) = @_;
    return length $text > $start ? substr($text, $start) : '';
}

# Options are an ordered list of [key, value] (Python dicts keep insertion order).
sub copy_settings { my ($settings) = @_; return [map { [@$_] } @$settings]; }

sub set_setting {
    my ($settings, %values) = @_;
    die "set_setting takes one key\n" unless keys %values == 1;
    my ($key, $value) = %values;
    for my $entry (@$settings) {
        if ($entry->[0] eq $key) { $entry->[1] = $value; return; }
    }
    push @$settings, [$key, $value];
}

sub options_text { my ($settings) = @_; return join '', map { "$_->[0]\t$_->[1]\n" } @$settings; }

# Python int() of a decimal string.
sub py_int {
    my ($text) = @_;
    $text = '' unless defined $text;
    die "ValueError: invalid literal for int() with base 10: '$text'\n"
        unless $text =~ /\A\s*([+-]?[0-9]+(?:_[0-9]+)*)\s*\z/;
    (my $digits = $1) =~ tr/_//d;
    return 0 + $digits;
}

# int(text.replace(',', '')).
sub comma_int { my ($text) = @_; $text =~ tr/,//d; return py_int($text); }

# f'{n:,}'.
sub commify {
    my ($number) = @_;
    my $sign = $number < 0 ? '-' : '';
    my $digits = abs $number;
    1 while $digits =~ s/^(\d+)(\d{3})/$1,$2/;
    return "$sign$digits";
}

# Python == on plain data: undef (None), scalars, array and hash references.
sub py_equal {
    my ($x, $y) = @_;
    return !defined $y if !defined $x;
    return 0 if !defined $y;
    my ($kind, $other) = (ref $x, ref $y);
    return 0 if $kind ne $other;
    if ($kind eq 'HASH') {
        return 0 if keys %$x != keys %$y;
        for my $key (keys %$x) { return 0 unless exists $y->{$key} && py_equal($x->{$key}, $y->{$key}); }
        return 1;
    }
    if ($kind eq 'ARRAY') {
        return 0 if @$x != @$y;
        for my $i (0 .. $#$x) { return 0 unless py_equal($x->[$i], $y->[$i]); }
        return 1;
    }
    return $x eq $y;
}

# Counter == Counter (Python >= 3.10): missing and zero counts are equal.
sub counter_equal {
    my ($x, $y) = @_;
    my %keys = map { $_ => 1 } keys %$x, keys %$y;
    for my $key (keys %keys) { return 0 unless ($x->{$key} // 0) == ($y->{$key} // 0); }
    return 1;
}

# json.dumps: objects are json_obj(key => value, ...) in insertion order (plain hash
# references are written with sorted keys), json_str() forces a string, json_bool()
# gives true/false, undef is null, other scalars are integers when they look like
# one and strings otherwise. $indent undef gives the compact ', ' / ': ' form.
sub json_obj { return bless [@_], 'DerepParityFixture::JsonObject'; }
sub json_str { my $copy = "$_[0]"; return bless \$copy, 'DerepParityFixture::JsonString'; }
sub json_bool { my $copy = $_[0] ? 1 : 0; return bless \$copy, 'DerepParityFixture::JsonBool'; }

my %ESCAPES = ('"' => '\\"', '\\' => '\\\\', "\n" => '\\n', "\r" => '\\r', "\t" => '\\t', "\x08" => '\\b',
    "\x0c" => '\\f');

sub _json_string {
    my ($text) = @_;
    $text =~ s/([\\"\n\r\t\x08\x0c])/$ESCAPES{$1}/g;
    $text =~ s/([^\x20-\x7e])/sprintf('\\u%04x', ord $1)/ge;
    return qq("$text");
}

sub _json {
    my ($value, $indent, $level) = @_;
    return 'null' unless defined $value;
    my $kind = ref $value;
    return $$value ? 'true' : 'false' if $kind eq 'DerepParityFixture::JsonBool';
    return _json_string($$value) if $kind eq 'DerepParityFixture::JsonString';
    if ($kind eq 'ARRAY' || $kind eq 'HASH' || $kind eq 'DerepParityFixture::JsonObject') {
        my @items;
        if ($kind eq 'ARRAY') {
            @items = map { _json($_, $indent, $level + 1) } @$value;
        } else {
            my @pairs = $kind eq 'HASH' ? map { ($_, $value->{$_}) } sort keys %$value : @$value;
            for (my $i = 0; $i < @pairs; $i += 2) {
                push @items, _json_string($pairs[$i]) . ': ' . _json($pairs[$i + 1], $indent, $level + 1);
            }
        }
        my ($open, $close) = $kind eq 'ARRAY' ? ('[', ']') : ('{', '}');
        return "$open$close" unless @items;
        return $open . join(', ', @items) . $close unless defined $indent;
        my $inner = "\n" . (' ' x ($indent * ($level + 1)));
        return $open . $inner . join(",$inner", @items) . "\n" . (' ' x ($indent * $level)) . $close;
    }
    die "json_dumps: unsupported reference $kind\n" if $kind;
    return $value if $value =~ /\A-?(?:0|[1-9][0-9]*)\z/;
    return _json_string($value);
}

sub json_dumps { my ($value, $indent) = @_; return _json($value, $indent, 0); }

# subprocess.run(command, capture_output=True, text=True, timeout=..., cwd=...); see SdmTest::run_cmd.
sub run_timeout {
    my ($command, %options) = @_;
    return SdmTest::run_cmd($command, merge => 0, %options);
}

# Writes S0/S1 paired FASTQ files and input.map below $root (1,000 read pairs).
# Returns (settings as [[key, value], ...], [R1 set, R2 set] of "sequence\0quality",
# set of "R1 sequence\0R1 quality\0R2 sequence\0R2 quality"); R2 without its 20 bp cut.
sub create_fixture {
    my ($root, $complete_mates, $consensus_errors) = @_;
    my $rng = PyRandom->new(2026091501);
    # Each family has an independent 300 bp insert, sampled by overlapping 230 bp mates.
    my $settings = [[minSeqLength => 200], [maxSeqLength => 1000], [TruncateSequenceLength => -1],
        [minAvgQuality => 27], [QualWindowThreshhold => 0], [TrimWindowThreshhold => 0], [maxAccumulatedError => -1],
        [BinErrorModelAlpha => -1], [maxAmbiguousNT => 0], [maxHomonucleotide => 0], [trimHomonucleotide => 0],
        [fastqVersion => 1]];
    my $maptext = "#SampleID\tfastqFile\n";
    my @raw_mates = ({}, {});
    my %raw_pairs;
    for my $sample (0, 1) {
        my %templates;
        $templates{$_} = $rng->choices('ACGT', 300) for qw(pass r1only r2onlynew r1first failfirst prefix zero split);
        my @specs = (['pass', 'both', 40, 40, 40, 230], ['r1only', 'r1only', 60, 40, 10, 230],
            ['pass', 'r2only', 40, 10, 40, 230], ['pass', 'r1only', 40, 40, 10, 230], ['pass', 'neither', 30, 10, 10, 230],
            ['r2onlynew', 'r2only', 20, 10, 40, 230], ['r1first', 'r1only', 30, 40, 10, 230],
            ['r1first', 'both', 30, 45, 45, 230],
            ['failfirst', 'neither', 30, 10, 10, 230], ['failfirst', 'both', 30, 45, 45, 230],
            ['split', 'a', 30, 40, 40, 230], ['split', 'b', 30, 40, 40, 230],
            ['prefix', 'long', 30, 40, 40, 230], ['prefix', 'short', 30, 40, 40, 200],
            ['zero', 'empty_r2', 20, 40, 40, 230]);
        my @records = ([], []);
        my $n = 0;
        for my $spec (@specs) {
            my ($family, $kind, $copies, $q1, $q2, $length) = @$spec;
            my $sequence = $templates{$family};
            if ($family eq 'split' && $kind eq 'b') {
                $sequence = substr($sequence, 0, 270) . other_base(substr($sequence, 270, 1)) . substr($sequence, 271);
            }
            my $first = substr($sequence, 0, $length);
            my $second = ($family ne 'zero' || $complete_mates) ? reverse_complement(substr($sequence, -230)) : '';
            my $error_position;
            if ($consensus_errors && $family eq 'split') {
                $error_position = $kind eq 'a' ? 120 : 140;
                $first = substr($first, 0, $error_position) . other_base(substr($first, $error_position, 1))
                    . substr($first, $error_position + 1);
            }
            for my $copy (0 .. $copies - 1) {
                my @mates = ([$first, $q1], [('ACGT' x 5) . $second, $q2]);
                for my $mate (0, 1) {
                    my ($seq, $q) = @{ $mates[$mate] };
                    my $quality = chr(33 + $q) x length $seq;
                    if ($mate == 0 && defined $error_position) {
                        # Q20 mismatch, Q40 correct mate.
                        $quality = substr($quality, 0, $error_position) . '5' . substr($quality, $error_position + 1);
                    }
                    push @{ $records[$mate] }, "\@S${sample}_f${family}_${kind}_$copy/" . ($mate + 1)
                        . "\n$seq\n+\n$quality\n";
                }
                ++$n;
            }
        }
        for my $i (0 .. 9) {
            my $sequence = $rng->choices('ACGT', 300);
            if ($i < 2) {
                $sequence = $templates{pass};
                my $p = 31 + $i;
                $sequence = substr($sequence, 0, $p) . other_base(substr($sequence, $p, 1)) . substr($sequence, $p + 1);
            }
            my @mates = (substr($sequence, 0, 230), ('ACGT' x 5) . reverse_complement(substr($sequence, -230)));
            for my $mate (0, 1) {
                my $seq = $mates[$mate];
                push @{ $records[$mate] }, "\@S${sample}_fsingleton${i}_both_0/" . ($mate + 1) . "\n$seq\n+\n"
                    . ('I' x length $seq) . "\n";
            }
            ++$n;
        }
        fail($n) unless $n == 500;
        my $pairs = @{ $records[0] } < @{ $records[1] } ? @{ $records[0] } : @{ $records[1] };
        for my $i (0 .. $pairs - 1) {
            my @first = splitlines($records[0][$i]);
            my @second = splitlines($records[1][$i]);
            my $a = "$first[1]\0$first[3]";
            my $b = tail_from($second[1], 20) . "\0" . tail_from($second[3], 20);
            $raw_mates[0]{$a} = 1;
            $raw_mates[1]{$b} = 1;
            $raw_pairs{"$a\0$b"} = 1;
        }
        write_text("$root/S$sample.$_.fq", join('', @{ $records[$_ - 1] })) for 1, 2;
        $maptext .= "S$sample\tS$sample.1.fq,S$sample.2.fq\n";
    }
    write_text("$root/input.map", $maptext);
    return ($settings, \@raw_mates, \%raw_pairs);
}

1;
