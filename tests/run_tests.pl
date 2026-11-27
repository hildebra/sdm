#!/usr/bin/env perl
# Run the sdm test suites, continue past failures, and print a summary.
#
# Usage (from the repository root; `make test` does this for you):
#   perl tests/run_tests.pl --sdm ./sdm --bin-dir .build/portable-1 [--hts] [--quick] [suite ...]
#   perl tests/run_tests.pl --list
#
# Each suite runs in its own process with a timeout. Full output is written to
# <log-dir>/<suite>.log; failing suites also print their last lines. Exit status is
# 0 when every selected suite passed, 1 otherwise (2 for unknown suite names).
use strict;
use warnings;
use Cwd qw(abs_path);
use File::Basename qw(dirname);
use File::Path qw(make_path);
use Getopt::Long qw(GetOptions);
use POSIX qw(:sys_wait_h);
use Time::HiRes qw(time sleep);

my $REPO = dirname(dirname(abs_path(__FILE__)));
# Scratch files some C++ tests write below tests/; removed after each run.
my @GENERATED = ('tests/tmp4.txt', 'tests/tmp_crlf.txt', 'tests/tmp_gz.txt.gz', 'tests/tmp_nonl.txt',
    'tests/tmp_small.txt', 'tests/tmp_small2.txt', 'TestInputHelpers_tmp_crlf_split.txt');
my @GENERATED_GLOBS = ('tests/reg_fasta_tier.*');

my %opt = (sdm => './sdm', 'bin-dir' => '.build/portable-1', timeout => 1800);
GetOptions(\%opt, 'sdm=s', 'bin-dir=s', 'hts', 'quick', 'timeout=i', 'log-dir=s', 'list', 'help')
    or die "Usage: $0 [--sdm PATH] [--bin-dir DIR] [--hts] [--quick] [--timeout S] [--log-dir DIR] [--list] [suite ...]\n";
if ($opt{help}) {
    print "Usage: $0 [--sdm PATH] [--bin-dir DIR] [--hts] [--quick] [--timeout S] [--log-dir DIR] [--list] [suite ...]\n";
    exit 0;
}
$opt{sdm} = abs_path("$REPO/$opt{sdm}") // "$REPO/$opt{sdm}" unless $opt{sdm} =~ m{^/};

# [name, command, slow]; C++ binaries come from --bin-dir.
sub suites {
    my $bin = $opt{'bin-dir'};
    my $sdm = $opt{sdm};
    my @result = map { [$_, ["$bin/$_"], 0] } qw(TestAuditFixes TestInputHelpers TestIfBufStream TestGzipInput
        TestBgzfOutput TestThreadedGzStream TestRegression TestSearch TestSeedOutputRouting TestCoarseDerep TestPartitionWorkPool);
    my $perl = sub { my ($script, $slow) = @_; (my $name = $script) =~ s/\.pl\z//; [$name, [$^X, "tests/$script", $sdm], $slow // 0] };
    push @result,
        $perl->('test_regressions_cli.pl'),
        $perl->('test_thread_order.pl'),
        $perl->('test_audit_pipeline.pl'),
        $perl->('test_thorough_audit.pl'),
        $perl->('test_merged_pipeline.pl'),
        $perl->('test_prefix_derep.pl'),
        $perl->('test_ont_pipeline.pl'),
        $perl->('test_diff_quality_pipeline.pl'),
        $perl->('test_paired_diff_quality_pipeline.pl'),
        $perl->('test_seed_extension.pl'),
        $perl->('test_seed_subclusters.pl', 1),
        $perl->('test_storage_only_parity.pl', 1),
        $perl->('test_derep_behavior_parity.pl', 1),
        ['test_derep_behavior_parity-fq', [$^X, 'tests/test_derep_behavior_parity.pl', $sdm, '--main-format', 'fq',
            '--complete-mates', '--consensus-errors', '--require-parity'], 1];
    if ($opt{hts}) {
        push @result, ['TestHtsInput', ["$bin/TestHtsInput"], 0],
            ['test_hts_pipeline', [$^X, 'tests/test_hts_pipeline.pl', $sdm, "$bin/TestHtsInput"], 0];
    }
    return @result;
}

sub cleanup {
    unlink "$REPO/$_" for @GENERATED;
    unlink glob("$REPO/$_") for @GENERATED_GLOBS;
}

# Runs one suite with its output in $log; returns (exit code or undef on timeout).
sub run_suite {
    my ($command, $log) = @_;
    my $pid = fork() // die "fork failed: $!\n";
    if (!$pid) {
        setpgrp(0, 0); # own process group, so a timeout also stops sdm children
        chdir $REPO or POSIX::_exit(126);
        open(STDIN, '<', '/dev/null');
        open(STDOUT, '>', $log) or POSIX::_exit(126);
        open(STDERR, '>&', \*STDOUT) or POSIX::_exit(126);
        { no warnings q(exec); exec { $command->[0] } @$command; }
        print STDERR "Cannot execute $command->[0]: $!\n";
        POSIX::_exit(127);
    }
    my $deadline = time() + $opt{timeout};
    while (1) {
        my $done = waitpid($pid, WNOHANG);
        if ($done == $pid) {
            my $status = $?;
            return $status & 127 ? -($status & 127) : $status >> 8;
        }
        if (time() > $deadline) {
            kill 'TERM', -$pid;
            sleep 2;
            kill 'KILL', -$pid;
            waitpid($pid, 0);
            return undef;
        }
        sleep 0.05;
    }
}

my @selected = suites();
if ($opt{list}) {
    for my $suite (@selected) {
        my ($name, $command, $slow) = @$suite;
        my @shown = $command->[0] eq $^X ? @$command[1 .. $#$command] : @$command;
        printf "%-40s %s %s\n", $name, $slow ? '(slow)' : '      ', join(' ', @shown);
    }
    exit 0;
}
if (@ARGV) {
    my %known = map { $_->[0] => 1 } @selected;
    my @unknown = sort grep { !$known{$_} } @ARGV;
    if (@unknown) {
        print 'Unknown suite(s): ' . join(', ', @unknown) . " (see --list)\n";
        exit 2;
    }
    my %wanted = map { $_ => 1 } @ARGV;
    @selected = grep { $wanted{ $_->[0] } } @selected;
} elsif ($opt{quick}) {
    @selected = grep { !$_->[2] } @selected;
}

my $logDir = $opt{'log-dir'} // "$REPO/$opt{'bin-dir'}/test-logs";
$logDir = "$REPO/$logDir" unless $logDir =~ m{^/};
make_path($logDir);
$| = 1;
printf "Running %d test suite(s) against %s; logs in %s\n", scalar @selected, $opt{sdm}, $logDir;
my @results;
for my $suite (@selected) {
    my ($name, $command) = @$suite;
    my $started = time();
    my $log = "$logDir/$name.log";
    my ($status, $detail);
    my $binary = $command->[0] =~ m{^/} ? $command->[0] : "$REPO/$command->[0]";
    if ($command->[0] ne $^X && !-e $binary) {
        ($status, $detail) = ('FAIL', "test binary missing: $command->[0] (build it with make)");
        if (open(my $fh, '>', $log)) { print {$fh} "$detail\n"; }
    } else {
        my $code = run_suite($command, $log);
        if (!defined $code) { ($status, $detail) = ('FAIL', "timed out after $opt{timeout}s"); }
        elsif ($code == 0) { ($status, $detail) = ('PASS', ''); }
        else { ($status, $detail) = ('FAIL', "exit code $code"); }
    }
    my $seconds = time() - $started;
    push @results, [$name, $status, $seconds, $detail];
    printf "%s %-40s %7.1fs  %s\n", $status, $name, $seconds, $detail;
    if ($status eq 'FAIL' && open(my $fh, '<', $log)) {
        my @lines = <$fh>;
        chomp @lines;
        my @tail = @lines > 25 ? @lines[-25 .. -1] : @lines;
        print map { "     | $_\n" } @tail;
    }
}
cleanup();

my @failed = grep { $_->[1] eq 'FAIL' } @results;
my $total = 0;
$total += $_->[2] for @results;
printf "\n%d passed, %d failed (%.0fs)\n", @results - @failed, scalar @failed, $total;
printf "  FAILED: %s (%s); log: %s\n", $_->[0], $_->[3], "$logDir/$_->[0].log" for @failed;
exit(@failed ? 1 : 0);
