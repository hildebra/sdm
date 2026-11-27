package DiffQuality;
# Helpers of the diffDNA quality suites that other scripts import:
# retained_fastq_paths (former test_diff_quality_pipeline.retained_fastq_paths)
# and fasta (former test_paired_diff_quality_pipeline.fasta). The FASTQ reader
# test_diff_quality_pipeline.fastq is SdmTest::quality_fastq.
use strict;
use warnings;

use Exporter qw(import);
use SdmTest qw(read_text splitlines);

our @EXPORT_OK = qw(retained_fastq_paths fasta);
our %EXPORT_TAGS = (all => \@EXPORT_OK);

# Benchmark compatibility with saved pre-update binaries in fresh fixtures.
# Production contract tests use the HQ paths explicitly; only comparisons
# against older binaries may read the former separate variant export.
sub retained_fastq_paths {
    my ($stem, $paired) = @_;
    my @old = map { "$stem$_" } ($paired ? ('.subclusters.1.fq', '.subclusters.2.fq') : ('.subclusters.fq'));
    return @old unless grep { !-e $_ } @old;
    return map { "$stem$_" } ($paired ? ('.1.hq.fq', '.2.hq.fq') : ('.1.hq.fq'));
}

# Two-line FASTA records as [name without '>', sequence].
sub fasta {
    my ($path) = @_;
    my @lines = splitlines(read_text($path));
    die "AssertionError: odd FASTA line count in $path\n" if @lines % 2;
    my @records;
    for (my $i = 0; $i < @lines; $i += 2) {
        (my $name = $lines[$i]) =~ s/^.//s;
        push @records, [$name, $lines[$i + 1]];
    }
    return @records;
}

1;
