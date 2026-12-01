/* sdm: simple demultiplexer
Copyright (C) 2013  Falk Hildebrand

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

 This program is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/


#ifndef _DNAconsts_h
#define _DNAconsts_h

//compile with multi  threading support
#define _THREADE //D

//do vector based DNA matching
#define _NEWMATCH

//sum up uc file to OTU abundance matrix in seed extension step
#define matrix_sum

//match barcodes based on maps
#define _fastBCmatch

//keep a base_map of dereplicated file
#define _MAPDEREPLICATE

//KHASH for faster / lower mem access
#define KHAS_H

//disable win warning about fopen
#define _CRT_SECURE_NO_WARNINGS 

//better mem leak reports
#define _CRTDBG_MAP_ALLOC


//#define ZSTR

//DEBUG mode: more output
#define DEB//UG

#ifdef _DEBUG
#define DBG_NEW new ( _NORMAL_BLOCK , __FILE__ , __LINE__ )
// Replace _NORMAL_BLOCK with _CLIENT_BLOCK if you want the
// allocations to be of _CLIENT_BLOCK type
#else
#define DBG_NEW new
#endif


#ifndef _CRT_SECURE_NO_DEPRECATE
#define _CRT_SECURE_NO_DEPRECATE
#endif

// Read and write gzip/BGZF and zstd (ISA-L, libzstd: InputFileStream.cpp, OutputFileStream.cpp).
#if defined(WIN32) || defined(_WIN32) || defined(__WIN32) && !defined(__CYGWIN__)
#include <stdlib.h>
#include <crtdbg.h>
#else
#define _gzipread
#endif



#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
//#include <string.h>
#include <string.h>
#include <map>
#include <stdlib.h>
#include <algorithm>
#include <assert.h>
#include <time.h>
#include <list>
#include <math.h>
#include <unordered_map>
#include <unordered_set>
#include <fcntl.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <memory>

//#include <future>
#ifdef KHASH
#include "include/khash.hh"
#endif

//#include "include/robin_set.h"
#include "include/robin_hood.h"

//#include "include/ssw_cpp.h"






//#include <future>

#ifdef _WIN32
//#include <boost/chrono/thread_clock.hpp>
#endif // _WIN32


//2.10: added -5PR1cut and -5PR2cut flags (cut beginning X nts)
//2.11: added ".1" ".2" end of fastq header pairs; removed a few warnings
//2.13: fixed mem leak in output
//2.14: new model of preallocating space for input strings
//2.16: new threading model (no more dynamic threadpool) (reversed to old model)
//2.17: fixed PB rev seq checks..
//2.18: fastq autoversion updated (more robust)
//3.00: PacBio GoldenAxe, LotuS3
//3.03: integrated safer deactivation of certain filters via "-1", GA round 2, streamlined findTag and detectBC functions
//3.04: GA v2
//3.05: fix for GA to report sample names and seed ext only to add samples with valid smpl name from demulti.add.fna
//3.06: -GoldenAxeMinAmpli / -GoldenAxeMaxAmpli added
//3.07: added -XfirstReadsWritten functionality
//3.08: added -XfirstReadsRead
//3.09: fixed empty file crash
//3.10: counter stats changed to atomic (issue #10)
//3.11: added an option trimHomonucleotide_ with a default of 12 (first trims homo-nt runs from 3' side of reads)
//3.12: 22.3.26: used copilot to remove a lot of raw pointers
//3.20: 23.3.26: completely changed InputStreamer with AI help
//3.21: 24.3.26: consistency checks in filter, threadsafe behaviour of IO, performance optimizations (with AI)
//3.23: 25.3.26: removed bug that led to too few seqs processed
//3.24: 26.3.26: performance optimizations to reduce object churn, threadpool implemented
//3.26: 29.3.26: reworked "betterDNA" functions, to put more emphasis on selcting merged reads. Also improved performance and stability of ReadMerger functions
//3.26: 29.3.26: getting closer to release candidate..
//3.27: 11.4.26: bugfixes..
//3.28: 15.4.26: faster output of .gz files..
//3.29: 16.4.26: multithreaded sharding for derep
//3.30: 20.5.26: Derep improvements on sorting logic
//3.31: 26.5.26: memory usage more than halved (unless dada2 is used)
//3.32: 27.5.26: mutext lockup in inputstreamer removed, further mem savings, fastq format detection more robust
//3.33: mutex lockups / IO problems resolved
//3.34: 29.5.26: added derepSrchLen parameter
//3.35: whoIsBetter scoring rework
//3.36: potential fix for missing writing out a derep file, tuned whoisBetter() weights
//3.37: 13.6.26: new optContainer class, which allows for more flexible command line argument parsing and option file handling. Also added support for additional output formats and improved error handling.
//3.38: 7.9.26: updated help text.
//3.39: 10.7.26: start logging common primer variants, through options PrimerVariantMaxMismatches, PrimerVariantMinCount, PrimerVariantMinPercent, PrimerVariantWarningPercent	
//3.40: 11.7.26: Clearer output of statistics 
//3.41: 20.7.26: correctness repair set: fixed primer/barcode bounds and exhaustive reverse-primer matching,
//      synchronized FASTA/QUAL and paired/MID input validation, safe gzip/output rotation and read limits,
//      merge seed/quality and inclusive identity-cutoff handling, mapping row accounting, GoldenAxe aggregation,
//      summary statistics, and 64-bit atomic output/read counters.
//3.42: 22.7.26: made paired/MID identifier synchronization mandatory, completed 64-bit dereplication and
//      cumulative read-counter propagation, and repaired logical quality medians, cache invalidation,
//      bounded error lookups, floating-point quality-window thresholds, logical-trim operations, atomic
//      R1/R2/MID acquisition, legacy mate-ID normalization, and malformed synchronized-input rejection.
//3.43: 22.7.26: enforced synchronized paired reads, completed 64-bit counters, and fixed quality/trim logic.

//3.44: 11.9.26: sharded dereplication; corrected counts, snapshots, and merged-read filtering/qualities.
//      Fixed length/option handling, output finalization, and GoldenAxe primer/sample indexing.

//3.45: 11.9.26: emit full selected merged seeds in the main OTU FASTA; avoid repeated seed quality trimming.
//3.46: restore full-length HQ intermediates and ignore TruncateSequenceLength for all seed-extension outputs.
//3.47: restore historical truncation scope: full merged outputs and legacy ordinary-read minimum adjustment.
//3.48: 12.9.26: automatic 100% prefix dereplication with a fixed-length fast path;
//      cap merged clustering keys for UPARSE while retaining full merged outputs and HQ mates.
//3.50: 12.9.26: development baseline for evaluating 99% identity clustering and seed filtering.
//3.51: bounded opt-in ONT barcode edit matching, primer orientation and assignment counters.
//      Streaming substitution dereplication with homopolymer-filtered seeds and optional diffDNA storage.
//3.52: 13.9.26: selected qualities for exact single/pair variants, shared fragment counts,
//      paired reassignment, synchronized subcluster FASTQ, and linked SDMDIFF3 pair export.
//3.54: 14.9.26: fixed coarse derep output, better load balance
//3.55: 24.9.26: audit fixes: maxSeqLength -1, -specificReads output, -ignore_IO_errors recovery,
//      empty FASTA records, clean error exits, barcode failures fail reads, bounded primer-variant
//      memory; min_derep_copies X:Y means X copies in each of Y samples (bare N = total copies);
//      paired reads without map or options file are written as pairs, not singletons.
//3.60: 24.9.26: derep memory: mates/merged reads stored as slim DerepRead objects, R2/merged headers
//      rebuilt from R1 at write time (-4..-13% peak RSS); mate tags (/1 /2, Illumina 1:N/2:N) follow
//      the output file after CheckForMixedPairs swaps; PEheaderPairFmt 1 keeps the sample label;
//      unit/regression tests consolidated in tests/, run with make test.
//3.61: 25.9.26: audit release (docs/io-audit.md, derep-audit.md, general-audit.md).
//      I/O: FASTQ offset detected over the probe block (HiFi no longer read as +64), failed writes
//      of demultiplexed/rotated outputs fail the run, .gzi index opt-in (-o_gzi 1).
//      Derep: failed/mid-quality reads counted in any input order (deferred, bounded tables);
//      mid-quality sets are counted or written to the mid-quality output, never both; merge
//      marks only on accepted consensus; coarse-cluster output uses the global index and the
//      nearest anchor. Selection: overlap errors used, errors per base, subgroups by abundance;
//      merges need 16 bp overlap (MergeMinOverlap), exact below 20 bp.
//      Filtering/seeds: second-tier length and window rescues, length re-check after 3' trim,
//      read-2 primer orientation, barcode orientation and fractional minSeqLength decided once
//      for all threads, best-offset barcode matching, TrimStartNTs also with a map, UPARSE
//      chimera parsing, integer OTU matrix, PAF coverage/secondaries, -dere_size_fmt 1 in seed
//      extension, cd-hit/.uc parsing fixes; thread pools no longer deadlock on worker submits.
//3.62: 9.10.26: no functional change. Speed audit 2 (docs/speed-audit-2.md): profiles of filtering and
//      dereplication, exact speedups prototyped (1.25-1.7x at 1 thread), SIMD/POPCNT assessment.
//3.63: 9.10.26: derep never writes a read that failed filtering as representative: an R1 rejected for
//      an N (counted via its merged key) could win as the most abundant merge-offset subgroup.
//3.64: 9.10.26: barcode orientation without an 8:1 majority (mixed libraries) keeps testing forward and
//      reverse-complemented barcodes (was fixed forward after 5,000 reads, losing later reversed ones);
//      a read matching both takes the one followed by its sample's primer. TechnicalAdapter is removed
//      again (was never applied). Test suites now in Perl (tests/*.pl, run_tests.pl) instead of Python.
//3.65: 13.10.26: derep output never repeats a sequence (LotuS3 issue #32, SWARM "identical sequences"):
//      paired derep keyed on the merged consensus but wrote R1, so an R2 base winning in the overlap,
//      or (uncapped) a different R2 tail, wrote the same R1 under a second key. Keys are now R1 unless
//      merged reads are written (-merge_pairs_derep); merges still choose subgroups and representatives.
//3.66: 16.10.26: gzip/zstd I/O ported from protal (docs/compression.md): ISA-L reads all gzip (BGZF blocks,
//      members and single-member gzip in pieces on several threads) and writes .gz as BGZF (the same bytes
//      on any -threads); zstd input and .zst/.zstd output. Input format by content, not name. A file that
//      ends early (truncated, BGZF without its end-of-file block) is read with a warning, corrupt data is
//      an error, as before. zlib and libdeflate dropped (also from the tests and build_static.sh's
//      HTSlib); static ISA-L/zstd via make deps (build_deps.sh). Output files are byte-identical for any
//      -threads: read blocks are published in input order (withheld mid-quality sets after their block's
//      reads, -DemultiBPperSR admission in input order), on one thread as on several; with
//      -maxReadsPerOutput and -XfirstReadsWritten too (records counted at publication, 17.10.26).
//      -maxReadsPerOutput with -o_fastq_noBC no longer crashes at the first file switch.
//3.67: 3.11.26: -min_derep_copies X:Y again means X copies in total, found in at least Y samples, as up to
//      3.54 (LotuS default 8:1,4:2,3:3: 3:3 passes 1+1+1); 3.55-3.66 required X copies in each of Y samples.
//      Minimum merge overlap back to 12 bp (16 since 3.61; still exact below 20 bp); new flag
//      -minReadMergeBP <n> sets it and overrides MergeMinOverlap in the options file.
//      Second tier without *RejectSeqWithoutFwdPrim again keeps reads lacking the forward primer as
//      mid-quality (3.61-3.66 inherited RejectSeqWithoutFwdPrim T and failed them).
//3.68: 27.11.26: -min_derep_copies auto: the rule from the run itself, once all reads are dereplicated:
//      X = 6 sqrt(reads a sample / 10,000) 0.01 / tail, rounded, 2 to 32, as X:1,ceil(X/2):2,ceil(3X/8):3 (tail: reads
//      of the 101st to 1000th most abundant parents, uniques no substitution from a more abundant one, per read of the
//      top 100; at least 0.005). Diverse runs get 2:1, simple deep ones (mocks) up to 32:1,16:2,12:3. Fitted in
//      LotuS3's seeding study for 97% OTUs; sdm's log and stderr name the rule and its numbers.
//3.69: 1.12.26: 97% coarse derep with retained qualities/differences is identical on any -threads >= 2 again:
//      the 64 partitions shared one 64 MiB budget for deferred failed reads, so which ones were kept (and
//      recovered into .map/.rest/HQ variants) depended on timing. Each partition now has its own share.
static const char* sdm_version = "3.69";
static const char* sdm_status = "beta";


//2.08: add -logLvsQ flag & report




using namespace std;


static int maxSAqualP = 109;
static const double SAqualP[110] = {1.000000e+00,7.943282e-01,6.309573e-01,5.011872e-01,3.981072e-01,3.162278e-01,2.511886e-01,1.995262e-01,1.584893e-01,1.258925e-01
,1.000000e-01,7.943282e-02,6.309573e-02,5.011872e-02,3.981072e-02,3.162278e-02,2.511886e-02,1.995262e-02,1.584893e-02,1.258925e-02
,1.000000e-02,7.943282e-03,6.309573e-03,5.011872e-03,3.981072e-03,3.162278e-03,2.511886e-03,1.995262e-03,1.584893e-03,1.258925e-03
,1.000000e-03,7.943282e-04,6.309573e-04,5.011872e-04,3.981072e-04,3.162278e-04,2.511886e-04,1.995262e-04,1.584893e-04,1.258925e-04
,1.000000e-04,7.943282e-05,6.309573e-05,5.011872e-05,3.981072e-05,3.162278e-05,2.511886e-05,1.995262e-05,1.584893e-05,1.258925e-05
,1.000000e-05,7.943282e-06,6.309573e-06,5.011872e-06,3.981072e-06,3.162278e-06,2.511886e-06,1.995262e-06,1.584893e-06,1.258925e-06
,1.000000e-06,7.943282e-07,6.309573e-07,5.011872e-07,3.981072e-07,3.162278e-07,2.511886e-07,1.995262e-07,1.584893e-07,1.258925e-07
,1.000000e-07, 1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 
,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 ,1.000000e-07 
, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07
, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07, 1.000000e-07 };

static const char DNA_SPACE[15] = {'A','C','G','T','N','R','Y','M','K','W','S','B','D','H','V'};
static const int DNA_MAX_IN_MEM = 5000;
static const unsigned int MAX_FILE_STREAMS = 500;
static const int RDBUFFER = 4096;
static size_t INPUT_BUFFER_SIZE = 80000;
static size_t OUTPUT_BUFFER_SIZE = 50000;

typedef unsigned int uint;
typedef unsigned long ulong;
typedef signed char qual_score; //used for quality scores in vectors

//seeding
static const float BestLengthRatio = 0.8f;
static const float RefLengthRatio = 0.85f;
static const qual_score MinQualDiff = 5;


bool canonicalDNA(char x);

void ini_DNAconstants();


// first base is [ACTG], second can be IUPAC
/*code	description
A	Adenine
C	Cytosine
G	Guanine
T	Thymine
U	Uracil
R	Purine (A or G)
Y	Pyrimidine (C, T, or U)
M	C or A
K	T, U, or G
W	T, U, or A
S	C or G
B	C, T, U, or G (not A)
D	A, T, U, or G (not C)
H	A, T, U, or C (not G)
V	A, C, or G (not T, not U)
N	Any base (A, C, G, T, or U)
*/



#endif
