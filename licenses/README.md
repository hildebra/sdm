# Dependency notices

These are unmodified upstream license texts from the HTSlib 1.24 release used to validate SDM's HTS support:

| Component | Version | License text | Upstream |
| --- | --- | --- | --- |
| HTSlib | 1.24 | [MIT/Expat and modified 3-clause BSD](HTSlib-LICENSE) | [HTSlib 1.24](https://github.com/samtools/htslib/tree/1.24) |
| htscodecs, included in that release | 1.6.7 | [BSD and public-domain/CC0 notices](htscodecs-LICENSE.md) | [htscodecs](https://github.com/samtools/htscodecs) |

Both identify Genome Research Limited as a copyright holder. The files retain the upstream copyright, permission conditions and disclaimers in full.

Every SDM build links ISA-L (gzip and BGZF input and output) and zstd (`.zst` input and output); `make deps` and `build_static.sh` build their static libraries from the release tarballs below:

| Component | Version | License text | Upstream |
| --- | --- | --- | --- |
| ISA-L (Intel Intelligent Storage Acceleration Library) | 2.32.1 | [BSD 3-clause](isa-l-LICENSE) | [isa-l v2.32.1](https://github.com/intel/isa-l/tree/v2.32.1) |
| Zstandard | 1.5.7 | [BSD](zstd-LICENSE) (zstd is dual-licensed BSD/GPLv2; SDM uses it under BSD) | [zstd v1.5.7](https://github.com/facebook/zstd/tree/v1.5.7) |

SDM itself uses neither zlib nor libdeflate (since 3.66, 2026-10-16), and `build_static.sh` builds HTSlib without libdeflate, so a static SDM contains no libdeflate; HTSlib's own zlib, bzip2 and liblzma remain in an HTS build.

SDM links against the HTSlib installation selected at build time; these notices do not pin or download that dependency. If you build with a different release, include its corresponding notices. Include the notices and any other required materials for the actual compression, networking and runtime libraries linked into your distribution too. These files are not an exhaustive license inventory for every possible static build.

SDM's own license is in [LICENSE](../LICENSE). See the [README redistribution notes](../README.md#license-and-support).
