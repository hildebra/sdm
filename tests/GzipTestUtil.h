#pragma once

// gzip written and read for the unit tests with ISA-L's own API (igzip_lib.h, crc.h), apart from sdm's
// reader and writer (ThreadedGzStream.h, OutputFileStream.cpp), so that the tests need no zlib.
//   Compress(text, level, fullHeader): one gzip member as gzip -<level> would write it: level 0 stored
//     blocks, 1-9 deflated at ISA-L's levels 0-3 (1: 0, 2-5: 1, 6-8: 2, 9: 3); fullHeader adds every
//     optional header field (an extra field, a name, a comment, a header CRC).
//   Decompress(bytes): every member inflated and checked (CRC-32, length), zero padding after the last
//     allowed; throws std::runtime_error on anything else.
#include <isa-l/crc.h>
#include <isa-l/igzip_lib.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace gzip_test {

inline void PutLe32(std::string& out, uint32_t v) {
    for (int i = 0; i < 4; i++) out.push_back(static_cast<char>((v >> (8 * i)) & 0xff));
}

inline uint32_t Crc32(void const* data, size_t size) {
    return crc32_gzip_refl(0, static_cast<unsigned char const*>(data), size);
}

// Raw deflate of text at ISA-L's level (0-3), the whole text in one stream. The level buffers are ISA-L's
// small ones (16 K tokens a block, as zlib's blocks of ~16 K symbols): ParallelGzip's tests need block
// starts every few tens of KB, which ISA-L's default buffers (64 K tokens) do not give.
inline std::string IsalDeflate(std::string_view text, unsigned level) {
    static constexpr uint32_t kLevelBuffer[4] = { 0, ISAL_DEF_LVL1_SMALL, ISAL_DEF_LVL2_SMALL, ISAL_DEF_LVL3_SMALL };
    auto stream = std::make_unique<isal_zstream>();
    isal_deflate_init(stream.get());
    std::vector<uint8_t> levelBuffer(kLevelBuffer[level]);
    stream->level = level;
    stream->level_buf = levelBuffer.empty() ? nullptr : levelBuffer.data();
    stream->level_buf_size = static_cast<uint32_t>(levelBuffer.size());
    stream->gzip_flag = IGZIP_DEFLATE;
    stream->flush = NO_FLUSH;
    stream->end_of_stream = 1;
    stream->next_in = reinterpret_cast<uint8_t*>(const_cast<char*>(text.data()));
    stream->avail_in = static_cast<uint32_t>(text.size());
    std::string out(text.size() + text.size() / 8 + 4096, '\0');
    size_t made = 0;
    while (stream->internal_state.state != ZSTATE_END) {
        if (made == out.size()) out.resize(out.size() * 2);
        stream->next_out = reinterpret_cast<uint8_t*>(out.data() + made);
        stream->avail_out = static_cast<uint32_t>(out.size() - made);
        if (isal_deflate(stream.get()) != COMP_OK) throw std::runtime_error("isal_deflate failed");
        made = out.size() - stream->avail_out;
    }
    out.resize(made);
    return out;
}

// Stored deflate blocks of text (as gzip -0 writes them).
inline std::string StoredDeflate(std::string_view text) {
    std::string out;
    size_t at = 0;
    do {
        size_t const n = std::min<size_t>(65535, text.size() - at);
        bool const last = at + n == text.size();
        out.push_back(last ? 1 : 0);
        out.push_back(static_cast<char>(n & 0xff));
        out.push_back(static_cast<char>(n >> 8));
        out.push_back(static_cast<char>(~n & 0xff));
        out.push_back(static_cast<char>((~n >> 8) & 0xff));
        out.append(text.data() + at, n);
        at += n;
    } while (at < text.size());
    return out;
}

inline std::string Compress(std::string_view text, int level = 6, bool fullHeader = false) {
    std::string out = { '\x1f', '\x8b', 8, 0, 0, 0, 0, 0, 0, 3 };  // no flags, no time, Unix
    if (fullHeader) {
        out[3] = 4 | 8 | 16 | 2;                                        // FEXTRA, FNAME, FCOMMENT, FHCRC
        out += std::string("\x08\x00" "XY\x04\x00\x01\x02\x03\x04", 10);  // XLEN 8: subfield XY of 4 bytes
        out += std::string("reads.fq", 9) + std::string("a comment", 10);  // each with its zero
        uint32_t const crc = Crc32(out.data(), out.size());
        out.push_back(static_cast<char>(crc & 0xff));
        out.push_back(static_cast<char>((crc >> 8) & 0xff));
    }
    unsigned const isal = level <= 1 ? 0 : level <= 5 ? 1 : level <= 8 ? 2 : 3;
    out += level == 0 ? StoredDeflate(text) : IsalDeflate(text, isal);
    PutLe32(out, Crc32(text.data(), text.size()));
    PutLe32(out, static_cast<uint32_t>(text.size()));
    return out;
}

inline std::string Decompress(std::string_view bytes) {
    std::string out;
    size_t at = 0;
    auto state = std::make_unique<inflate_state>();
    while (at < bytes.size()) {
        if (std::all_of(bytes.begin() + static_cast<std::ptrdiff_t>(at), bytes.end(), [](char c) { return c == 0; })) break;
        inflate_state& st = *state;
        isal_inflate_init(&st);
        st.crc_flag = ISAL_GZIP_NO_HDR_VER;
        isal_gzip_header header;
        isal_gzip_header_init(&header);
        st.next_in = reinterpret_cast<uint8_t*>(const_cast<char*>(bytes.data() + at));
        st.avail_in = static_cast<uint32_t>(bytes.size() - at);
        if (isal_read_gzip_header(&st, &header) != ISAL_DECOMP_OK) {
            throw std::runtime_error("no gzip member header at byte " + std::to_string(at));
        }
        while (st.block_state != ISAL_BLOCK_FINISH) {
            size_t const made = out.size();
            out.resize(made + (size_t{1} << 20));
            st.next_out = reinterpret_cast<uint8_t*>(out.data() + made);
            st.avail_out = static_cast<uint32_t>(out.size() - made);
            int const ret = isal_inflate(&st);
            out.resize(out.size() - st.avail_out);
            if (ret != ISAL_DECOMP_OK) throw std::runtime_error("corrupt gzip member (ISA-L error " + std::to_string(ret) + ")");
            if (st.block_state != ISAL_BLOCK_FINISH && st.avail_in == 0 && st.avail_out > 0) {
                throw std::runtime_error("truncated gzip member");
            }
        }
        at = bytes.size() - st.avail_in;
    }
    return out;
}

inline std::string ReadFile(std::filesystem::path const& path) {
    std::ifstream is(path, std::ios::binary);
    if (!is) throw std::runtime_error("cannot open " + path.string());
    return { std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>() };
}

inline std::string DecompressFile(std::filesystem::path const& path) { return Decompress(ReadFile(path)); }

inline void WriteFile(std::filesystem::path const& path, std::string const& bytes) {
    std::ofstream os(path, std::ios::binary | std::ios::trunc);
    os.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    if (!os) throw std::runtime_error("cannot write " + path.string());
}

}  // namespace gzip_test
