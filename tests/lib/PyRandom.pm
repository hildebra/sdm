package PyRandom;
# Mersenne Twister MT19937 with CPython's random.Random integer seeding and the
# sampling methods the suites use (random, randrange, randint, choice, choices,
# shuffle). A given seed yields the same fixtures as the former Python suites.
use strict;
use warnings;

use constant { N => 624, M => 397 };

sub new {
    my ($class, $seed) = @_;
    my $self = bless { mt => [], mti => N + 1 }, $class;
    $self->seed($seed // 0);
    return $self;
}

sub _init_genrand {
    my ($self, $s) = @_;
    my $mt = $self->{mt};
    $mt->[0] = $s & 0xffffffff;
    for my $i (1 .. N - 1) {
        my $prev = $mt->[$i - 1] ^ ($mt->[$i - 1] >> 30);
        $mt->[$i] = (1812433253 * $prev + $i) & 0xffffffff;
    }
    $self->{mti} = N;
}

# CPython seeds an int with init_by_array over its 32-bit words, low word first.
sub seed {
    my ($self, $seed) = @_;
    my $n = abs(int($seed));
    my @key;
    do { push @key, $n & 0xffffffff; $n = int($n / 4294967296); } while ($n > 0);
    $self->_init_genrand(19650218);
    my $mt = $self->{mt};
    my ($i, $j) = (1, 0);
    for (my $k = N > @key ? N : scalar @key; $k > 0; --$k) {
        my $prev = $mt->[$i - 1] ^ ($mt->[$i - 1] >> 30);
        $mt->[$i] = (($mt->[$i] ^ ($prev * 1664525)) + $key[$j] + $j) & 0xffffffff;
        ++$i; ++$j;
        if ($i >= N) { $mt->[0] = $mt->[N - 1]; $i = 1; }
        $j = 0 if $j >= @key;
    }
    for (my $k = N - 1; $k > 0; --$k) {
        my $prev = $mt->[$i - 1] ^ ($mt->[$i - 1] >> 30);
        $mt->[$i] = (($mt->[$i] ^ ($prev * 1566083941)) - $i) & 0xffffffff;
        ++$i;
        if ($i >= N) { $mt->[0] = $mt->[N - 1]; $i = 1; }
    }
    $mt->[0] = 0x80000000;
}

sub genrand_uint32 {
    my ($self) = @_;
    my $mt = $self->{mt};
    if ($self->{mti} >= N) {
        my $kk;
        for ($kk = 0; $kk < N - M; ++$kk) {
            my $y = ($mt->[$kk] & 0x80000000) | ($mt->[$kk + 1] & 0x7fffffff);
            $mt->[$kk] = $mt->[$kk + M] ^ ($y >> 1) ^ ($y & 1 ? 0x9908b0df : 0);
        }
        for (; $kk < N - 1; ++$kk) {
            my $y = ($mt->[$kk] & 0x80000000) | ($mt->[$kk + 1] & 0x7fffffff);
            $mt->[$kk] = $mt->[$kk + M - N] ^ ($y >> 1) ^ ($y & 1 ? 0x9908b0df : 0);
        }
        my $y = ($mt->[N - 1] & 0x80000000) | ($mt->[0] & 0x7fffffff);
        $mt->[N - 1] = $mt->[M - 1] ^ ($y >> 1) ^ ($y & 1 ? 0x9908b0df : 0);
        $self->{mti} = 0;
    }
    my $y = $mt->[$self->{mti}++];
    $y ^= $y >> 11;
    $y ^= ($y << 7) & 0x9d2c5680;
    $y ^= ($y << 15) & 0xefc60000;
    $y ^= $y >> 18;
    return $y & 0xffffffff;
}

# random.random(): 53-bit float in [0, 1).
sub random {
    my ($self) = @_;
    my $a = $self->genrand_uint32() >> 5;
    my $b = $self->genrand_uint32() >> 6;
    return ($a * 67108864.0 + $b) * (1.0 / 9007199254740992.0);
}

sub getrandbits {
    my ($self, $k) = @_;
    return 0 if $k == 0;
    die "getrandbits: only up to 32 bits supported\n" if $k > 32;
    return $self->genrand_uint32() >> (32 - $k);
}

sub _randbelow {
    my ($self, $n) = @_;
    my $k = 0;
    for (my $v = $n; $v > 0; $v >>= 1) { ++$k; }  # n.bit_length()
    my $r = $self->getrandbits($k);
    $r = $self->getrandbits($k) while $r >= $n;
    return $r;
}

# randrange(stop) or randrange(start, stop); step 1 only.
sub randrange {
    my ($self, $start, $stop) = @_;
    if (!defined $stop) {
        die "empty range for randrange($start)\n" unless $start > 0;
        return $self->_randbelow($start);
    }
    my $width = $stop - $start;
    die "empty range for randrange($start, $stop)\n" unless $width > 0;
    return $start + $self->_randbelow($width);
}

sub randint {
    my ($self, $a, $b) = @_;
    return $self->randrange($a, $b + 1);
}

# choice(sequence): an array reference or a string (one character).
sub choice {
    my ($self, $seq) = @_;
    if (ref $seq) {
        die "choice from an empty sequence\n" unless @$seq;
        return $seq->[$self->_randbelow(scalar @$seq)];
    }
    die "choice from an empty sequence\n" unless length $seq;
    return substr($seq, $self->_randbelow(length $seq), 1);
}

# choices(population, k): unweighted; a string population returns a string,
# an array reference a list.
sub choices {
    my ($self, $population, $k) = @_;
    $k //= 1;
    if (ref $population) {
        my $n = @$population;
        return map { $population->[int($self->random() * $n)] } 1 .. $k;
    }
    my $n = length $population;
    my $out = '';
    $out .= substr($population, int($self->random() * $n), 1) for 1 .. $k;
    return $out;
}

# shuffle(array reference), in place.
sub shuffle {
    my ($self, $list) = @_;
    for (my $i = $#$list; $i >= 1; --$i) {
        my $j = $self->_randbelow($i + 1);
        @$list[$i, $j] = @$list[$j, $i];
    }
    return $list;
}

1;
