package DerepAudit;
# Reconcile finalized SDM map, main, merged and rest counts (derepPerSR=0).
use strict;
use warnings;

use Exporter qw(import);

our @EXPORT_OK = qw(audit audit_records);

# FASTA (including wrapped sequences) or SDM four-line FASTQ as [name, length].
sub audit_records {
    my ($path) = @_;
    open(my $in, '<', $path) or die "Cannot read $path: $!\n";
    my @records;
    my $first = <$in>;
    if (!defined $first) { close $in; return @records; }
    if ($first =~ /^>/) {
        (my $name = substr($first, 1)) =~ s/\s+\z//;
        my $length = 0;
        while (my $line = <$in>) {
            if ($line =~ /^>/) {
                push @records, [$name, $length];
                ($name = substr($line, 1)) =~ s/\s+\z//;
                $length = 0;
            } else {
                (my $bases = $line) =~ s/^\s+|\s+\z//g;
                $length += length $bases;
            }
        }
        push @records, [$name, $length];
    } elsif ($first =~ /^@/) {
        my $name = $first;
        while (defined $name && $name ne '') {
            my ($seq, $plus, $qual) = map { scalar <$in> } 1 .. 3;
            die "Malformed FASTQ: $path\n"
                unless $name =~ /^@/ && defined $plus && $plus =~ /^\+/ && defined $qual && $qual ne '';
            s/\s+\z// for $seq, $qual;
            die "Quality length: $path\n" unless length $seq == length $qual;
            (my $id = substr($name, 1)) =~ s/\s+\z//;
            push @records, [$id, length $seq];
            $name = <$in>;
        }
    } else {
        die "Expected FASTA or FASTQ: $path\n";
    }
    close $in;
    return @records;
}

sub _sum { my $total = 0; $total += $_ for @_; return $total; }

# Counter equality: absent and zero counts are equal.
sub _same_counts {
    my ($a, $b) = @_;
    my %keys = map { $_ => 1 } keys %$a, keys %$b;
    for my $key (keys %keys) { return 0 if ($a->{$key} // 0) != ($b->{$key} // 0); }
    return 1;
}

# Audit the literal -o_dereplicate path; returns a hash reference (see the CLI).
sub audit {
    my ($main) = @_;
    (my $stem = $main) =~ s{\.[^./]*\z}{};
    my ($suffix) = $main =~ m{(\.[^./]*)\z};
    $suffix //= '';
    my (%parents, %sampleNames, %total);
    open(my $map, '<', "$stem.map") or die "Cannot read $stem.map: $!\n";
    while (my $line = <$map>) {
        (my $trimmed = $line) =~ s/\s+\z//;
        my @fields = split /\t/, $trimmed, -1;
        if (@fields && $fields[0] eq '#SMPLS') {
            for my $entry (@fields[1 .. $#fields]) {
                my ($key, $value) = split /:/, $entry, 2;
                $sampleNames{int $key} = $value;
            }
        } elsif ($line !~ /^#/ && $line =~ /\S/) {
            my $name = $fields[0];
            die "Duplicate map ID: $name\n" if exists $parents{$name};
            my %values;
            for my $entry (@fields[1 .. $#fields]) {
                next if index($entry, ':') < 0;
                my ($key, $count) = split /:/, $entry, 2;
                die "$entry\n" unless int($count) >= 0 && exists $sampleNames{int $key};
                $values{ $sampleNames{int $key} } += int $count;
            }
            $parents{$name} = \%values;
            $total{$_} += $values{$_} for keys %values;
        }
    }
    close $map;
    my @files = (['main', $main], ['merged', "$stem.merg$suffix"], ['rest', "$main.rest"]);
    my (%partitions, %seen);
    for my $file (@files) {
        my ($label, $path) = @$file;
        my (%counts, %lengths);
        my $number = 0;
        if (-e $path) {
            for my $record (audit_records($path)) {
                my ($name, $length) = @$record;
                die "Unknown/duplicate output parent: $name\n" if !exists $parents{$name} || $seen{$name};
                $seen{$name} = 1;
                my $abundance = _sum(values %{ $parents{$name} });
                if ($name =~ /;size=([^;]*)/) { die "$name\n" unless int($1) == $abundance; }
                $counts{$_} += $parents{$name}{$_} for keys %{ $parents{$name} };
                $lengths{$length}++;
                ++$number;
            }
        }
        $partitions{$label} = { records => $number, counts => _sum(values %counts), samples => \%counts,
            lengths => \%lengths };
    }
    my $absent = grep { !$seen{$_} } keys %parents;
    die "$absent map parents absent from passing/rest outputs\n" if $absent;
    my %reconciled;
    for my $part (values %partitions) { $reconciled{$_} += $part->{samples}{$_} for keys %{ $part->{samples} }; }
    die "Per-sample map != passing + rest\n" unless _same_counts(\%reconciled, \%total);
    return { main => $main, map_total => _sum(values %total), samples => \%total, parents => scalar keys %parents,
        passing => $partitions{main}{counts} + $partitions{merged}{counts}, rest => $partitions{rest}{counts},
        outputs => \%partitions };
}

1;
