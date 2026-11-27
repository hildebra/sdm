# Compressed input and output

[Back to the README](../README.md) · [Output files](output.md)

sdm reads and writes gzip with [ISA-L](https://github.com/intel/isa-l) (igzip) and zstd with
[libzstd](https://github.com/facebook/zstd). zlib and libdeflate are used neither by sdm nor by its
tests (whose reference gzip files `tests/GzipTestUtil.h` writes and reads with ISA-L's own API); HTSlib
still needs zlib for SAM/BAM/CRAM, and a system HTSlib may link libdeflate (`build_static.sh` builds
HTSlib without it). The code is ported from protal
([hildebra/protalFastHit](https://github.com/hildebra/protalFastHit), branch `audit-fixes`, 956e18b):
`ThreadedGzStream.h`, `ParallelGzip.{h,cpp}`, `GzipMember.h` and `Bgzf.h`, with protal's unit tests in
`tests/TestThreadedGzStream.cpp`. `sdm -v` names the library versions.

## Input

Sequence and quality input files (FASTA, FASTQ, `.qual`, the MID file) go through `openInputFile`
(`InputFileStream.cpp`). Their format is told from the first bytes, not the name:

| First bytes | Read as |
| --- | --- |
| gzip with a BGZF header (`bgzip`, sdm's `.gz` output) | BGZF, block by block |
| other gzip (sequencers' `.fq.gz`, `gzip`, `pigz`) | gzip members, one after the other |
| a zstd frame or skippable frame | zstd frames, one after the other (any window `zstd --long` writes) |
| anything else | plain text |

A compressed file is decompressed in a thread of its own, ahead of sdm's reader; with
`-threads 2` or more, also on several:

| Format | Threads per file (from the gzip capacity, `-threads` by default) |
| --- | --- |
| BGZF, zstd of several sized frames, gzip of many small members | half the threads, 2 to 8, decompressing whole blocks/frames/members |
| single-member gzip (sequencers' `.fq.gz`) | the file's own thread |

Measured on a 1.7 GB FASTQ (6 vCPUs, `.claude/archive/gz-port-2026-10/tools/read_rss.cpp`): BGZF inflates at
1.2, 2.2 and 3.5 GB/s on 1, 2 and 4 threads, zstd frames at 1.5, 3.0 and 5.2 GB/s, with a peak of 9 to 35 MB
per file on 1 to 8 threads. Single-member gzip inflates at 1.8 GB/s on one ISA-L thread, more than sdm takes
from one file; protal's `ParallelGzip`, which decodes such a file in pieces on several threads, is ported but
off by default here: on 2, 3 and 4 threads it was only 4, 7 and 25% faster for 150, 240 and 300 MB more memory
per file. `SDM_INFLATE_THREADS=<n>` in the environment gives every compressed input `n` threads, pieces
included (for comparisons); `SDM_READ_AHEAD=0` turns off asking the kernel to read input files ahead. The
output is the same bytes whatever the number of threads. A pipe (`<(zcat ...)`, `/dev/stdin`) is read on one
thread. Opening a gzip file with two or more threads looks for a second member within its first 16 MB (read
once, freed at once), to read files of many members by members.

**Damaged files**, as sdm 3.65 read them:

- A file that **ends early** is read up to the damage, with one warning on stderr,
  `Warning: damaged compressed input, continuing with the data read before the damage (<what>): <file>`:
  a gzip member, BGZF block or zstd frame cut off (`(truncated file?)`), a BGZF file without its
  end-of-file block (cut at a block boundary), or data after a whole gzip member or BGZF block that is
  no member or block (a damaged header, other data; zero padding is fine). What was read is the file's.
- **Corrupt compressed data** stops sdm with `Could not read input file <file>: <what>`: a wrong
  CRC-32 or length, invalid deflate or zstd data, a BGZF block that fails its CRC check. A gzip member's
  bytes are handed on before its CRC-32 is checked at its end, so the bytes read may be wrong.

The warnings are new in wording, not in effect: 3.65 warned for a truncated gzip file and a BGZF file
without its end-of-file block, ignored data after the last gzip member, and failed on corrupt data.

A `.gzi` index next to an input is not needed and not read: BGZF is read in parallel without it.

## Output

The output file's name selects the format (`openOutputFile`, `OutputFileStream.cpp`):

| Name | Written as |
| --- | --- |
| `*.gz`, `*.gzip` (also `-o_demultiplex_gz 1`) | BGZF: gzip members of at most 64 KB of content with their size (`BC` field), then the end-of-file block; any gzip reader reads it, htslib and sdm block by block |
| `*.zst`, `*.zstd` | zstd frames of 1 MiB of content each, level 3, each with its content size and checksum (as `pzstd` writes them); an empty output is one empty frame |
| anything else | uncompressed |

Blocks and frames are compressed on the gzip thread pool and written in order. BGZF is deflated
with ISA-L at level 1; a block that does not shrink is stored. On apong (paired MiSeq, 234 MB of
FASTQ written) the files are 4.7% larger than sdm 3.65's (libdeflate level 1), and a single-threaded
run writing `.gz` took 1.55 s instead of 2.12 s (plain FASTQ: 1.18 s); zstd output is 23% smaller
than either (1.70 s). ISA-L 2.31-2.32's level 1 hashes a
byte from the address of its stream state, which made a block's bytes depend on the thread that
compressed it; each thread's state is therefore placed at an address that hashes alike
(`bgzf::Deflater`, Linux), so **the output file is byte-identical for any `-threads`**.
Appending (`std::ios::app`) to a BGZF file removes its end-of-file block first; to a zstd file it
adds frames. `-o_gzi 1` writes a `.gzi` index next to every gzip output.

## Building

ISA-L and zstd are required (see the [README](../README.md#build-from-source)): Debian/Ubuntu
`libisal-dev libzstd-dev`, conda `isa-l zstd`. A static build needs `libisal.a` and `libzstd.a`;
`make deps` (`./build_deps.sh`) builds both from checksummed release tarballs (ISA-L 2.32.1,
zstd 1.5.7, and nasm 2.16.03 if the PATH has no nasm 2.14.01 or later) into `.deps/`, which the
Makefile then uses. `build_static.sh` does the same inside its micromamba env. Both libraries pick
their SSE/AVX2/AVX-512 code at run time, and `ParallelGzip`'s resolution loop is compiled for
plain x86-64 and x86-64-v3 (chosen at run time), so one static binary runs on any x86-64 CPU.
