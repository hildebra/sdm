#!/usr/bin/env perl
# Reconcile finalized SDM map, main, merged and rest counts (derepPerSR=0).
# Usage: perl tests/audit_derep_counts.pl /path/to/run/derep.fas > count-audit.json
# The argument is the literal -o_dereplicate path; prints the audit as JSON.
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use JSON::PP;
use DerepAudit qw(audit);

die "usage: $0 OUTPUT (literal -o_dereplicate path; derepPerSR=0)\n" unless @ARGV == 1;
print JSON::PP->new->pretty->canonical->encode(audit($ARGV[0]));
