#include "Common.h"
#include "InputFileStream.h"
#include "InputStream.h"
#include "OutputFileStream.h"
#include "ThreadPool.h"

#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <zstd.h>

#include "GzipTestUtil.h"

// DNA_trans comes from DNAconsts.o (linked by the Makefile test rule).

namespace {

namespace fs = std::filesystem;

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

class CerrCapture {
public:
    CerrCapture() : previous_(std::cerr.rdbuf(buffer_.rdbuf())) {}
    ~CerrCapture() { std::cerr.rdbuf(previous_); }
    std::string str() const { return buffer_.str(); }

private:
    std::ostringstream buffer_;
    std::streambuf* previous_;
};

std::string makeFixture(size_t size) {
    std::string data(size, '\0');
    uint32_t state = 0x9e3779b9u;
    for (char& value : data) {
        state = state * 1664525u + 1013904223u;
        value = static_cast<char>(state >> 24);
    }
    return data;
}

std::vector<uint8_t> readBytes(const fs::path& path) {
    std::ifstream input(path, std::ios::binary);
    require(input.is_open(), "could not open " + path.string());
    input.seekg(0, std::ios::end);
    const std::streamoff size = input.tellg();
    require(size >= 0, "could not size " + path.string());
    input.seekg(0, std::ios::beg);
    std::vector<uint8_t> bytes(static_cast<size_t>(size));
    if (!bytes.empty()) {
        input.read(reinterpret_cast<char*>(bytes.data()), size);
        require(input.gcount() == size, "could not read " + path.string());
    }
    return bytes;
}

void writeBytes(const fs::path& path, const std::vector<uint8_t>& bytes) {
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    require(output.is_open(), "could not create " + path.string());
    if (!bytes.empty()) {
        output.write(
            reinterpret_cast<const char*>(bytes.data()),
            static_cast<std::streamsize>(bytes.size()));
    }
    require(output.good(), "could not write " + path.string());
}

void writePlain(const fs::path& path, const std::string& data) {
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    require(output.is_open(), "could not create " + path.string());
    output.write(data.data(), static_cast<std::streamsize>(data.size()));
    require(output.good(), "could not write " + path.string());
}

void writeGzip(const fs::path& path, const std::string& data) {
    gzip_test::WriteFile(path, gzip_test::Compress(data));
}

void writeBgzf(const fs::path& path, const std::string& data) {
    auto output = openOutputFile(
        path.string(), std::ios::out | std::ios::trunc, 4096, true);
    output->write(data.data(), static_cast<std::streamsize>(data.size()));
    finalizeOutputFile(output, path.string());
}

std::string readAll(std::unique_ptr<std::istream> input) {
    std::string result;
    std::array<char, 32768> buffer{};
    for (;;) {
        input->read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
        const std::streamsize count = input->gcount();
        if (count > 0) {
            result.append(buffer.data(), static_cast<size_t>(count));
        }
        if (input->eof()) {
            break;
        }
        if (!input->good()) {
            throw std::runtime_error("input stream failed without reaching EOF");
        }
    }
    return result;
}

void writeZstd(const fs::path& path, const std::string& data) {
    std::string out(ZSTD_compressBound(data.size()), '\0');
    const size_t written = ZSTD_compress(out.data(), out.size(), data.data(), data.size(), 3);
    require(!ZSTD_isError(written), "ZSTD_compress failed");
    out.resize(written);
    writePlain(path, out);
}

// What reading the file throws (empty if nothing), and the bytes read before it.
std::string readError(const fs::path& path, std::string& before, bool parallel = true) {
    before.clear();
    try {
        auto input = openInputFile(path.string(), std::ios::in, 4096, parallel);
        std::array<char, 32768> buffer{};
        for (;;) {
            input->read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
            before.append(buffer.data(), static_cast<size_t>(input->gcount()));
            if (input->eof()) {
                return "";
            }
        }
    }
    catch (const std::exception& error) {
        return error.what();
    }
}

void testOrdinaryGzip(const fs::path& directory) {
    const std::string data = makeFixture(150000);
    const fs::path path = directory / "ordinary.gzip";
    writeGzip(path, data);
    require(readAll(openInputFile(path.string())) == data,
        "ordinary gzip did not round-trip");
    require(!inputFileUsesParallelBgzf(*openInputFile(path.string())),
        "ordinary gzip is no BGZF");
}

// What reading the whole file gives, with what it wrote to stderr; fails on an error.
std::string readWarned(const fs::path& path, std::string& warning, bool parallel = true) {
    CerrCapture capture;
    std::string error;
    std::string text;
    error = readError(path, text, parallel);
    warning = capture.str();
    require(error.empty(), "reading " + path.string() + " failed: " + error);
    return text;
}

// A truncated file reads up to the cut with a warning naming the file (as sdm 3.65 read
// it): here all of its content, as only the trailer (CRC-32 and length) is cut off.
void testTruncatedGzipWarns(const fs::path& directory) {
    const std::string data = makeFixture(190000);
    const fs::path path = directory / "truncated.gz";
    writeGzip(path, data);
    std::vector<uint8_t> bytes = readBytes(path);
    require(bytes.size() > 8, "gzip fixture is too small");
    bytes.resize(bytes.size() - 8);
    writeBytes(path, bytes);

    for (const bool parallel : {true, false}) {
        std::string warning;
        require(readWarned(path, warning, parallel) == data, "truncated gzip did not give the data before the cut");
        require(warning.find("damaged compressed input") != std::string::npos &&
                warning.find("truncated file?") != std::string::npos &&
                warning.find(path.string()) != std::string::npos,
            "truncated gzip did not warn naming the file: " + warning);
    }

    // Cut in the middle: a prefix of the content, one warning.
    bytes.resize(bytes.size() / 2);
    writeBytes(path, bytes);
    std::string warning;
    const std::string prefix = readWarned(path, warning);
    require(!prefix.empty() && prefix.size() < data.size() && data.compare(0, prefix.size(), prefix) == 0,
        "a gzip file cut in half did not give a prefix of its content");
    require(warning.find("Warning:") == warning.rfind("Warning:"), "a cut gzip file warned more than once");
}

// What follows a gzip member must be a member: a damaged second header (or other data)
// ends the file there with a warning, after the first member's content.
void testDataAfterAMemberWarns(const fs::path& directory) {
    const std::string first = makeFixture(50000), second = makeFixture(30000);
    std::string damaged = gzip_test::Compress(second);
    damaged[1] = 'X';
    const fs::path path = directory / "damaged-second-header.gz";
    gzip_test::WriteFile(path, gzip_test::Compress(first) + damaged);
    std::string warning;
    require(readWarned(path, warning) == first, "the member before a damaged header was not read");
    require(warning.find("is no gzip member") != std::string::npos,
        "a damaged second member header did not warn: " + warning);
}

void testCorruptGzipStillFails(const fs::path& directory) {
    const std::string data = makeFixture(80000);
    const fs::path path = directory / "bad-crc.gz";
    writeGzip(path, data);
    std::vector<uint8_t> bytes = readBytes(path);
    require(bytes.size() > 8, "gzip fixture is too small");
    bytes[bytes.size() - 8] ^= 0x80;
    writeBytes(path, bytes);

    std::string before;
    const std::string error = readError(path, before);
    require(error.find("Could not read input file") != std::string::npos &&
            error.find(path.string()) != std::string::npos,
        "CRC-corrupt gzip should remain a hard data error naming the file: " + error);

    // Corrupt deflate data in the middle (bytes already read may be wrong): an error too.
    bytes[bytes.size() - 8] ^= 0x80;
    for (size_t i = bytes.size() / 2; i < bytes.size() / 2 + 16; ++i) {
        bytes[i] ^= 0x5a;
    }
    writeBytes(path, bytes);
    require(!readError(path, before).empty(), "corrupt deflate data should remain a hard data error");
}

// BGZF is inflated on several threads without an index; parallel=false reads it on
// one, and a .gzi next to it (stale or not) does not matter.
void testParallelBgzf(const fs::path& directory) {
    const std::string data = makeFixture(620000);
    const fs::path path = directory / "blocks.fastq.gz";
    writeBgzf(path, data);
    writeBytes(path.string() + ".gzi", std::vector<uint8_t>{1, 0, 0, 0, 0, 0, 0, 0});

    auto parallel = openInputFile(path.string(), std::ios::in, 4096, true);
    require(inputFileUsesParallelBgzf(*parallel),
        "BGZF did not select the parallel reader");
    require(readAll(std::move(parallel)) == data,
        "parallel BGZF did not preserve block order");

    auto sequential = openInputFile(path.string(), std::ios::in, 4096, false);
    require(!inputFileUsesParallelBgzf(*sequential),
        "parallel=false should read BGZF on one thread");
    require(readAll(std::move(sequential)) == data,
        "sequential BGZF did not round-trip");
}

// A BGZF file cut at a block boundary lacks its end-of-file block: all its blocks are
// read, with a warning, on one thread and on several.
void testMissingBgzfEofWarns(const fs::path& directory) {
    const std::string data = makeFixture(310000);
    const fs::path path = directory / "missing-eof.gz";
    writeBgzf(path, data);
    std::vector<uint8_t> bytes = readBytes(path);
    require(bytes.size() > 28, "BGZF fixture is too small");
    bytes.resize(bytes.size() - 28);
    writeBytes(path, bytes);

    for (const bool parallel : {true, false}) {
        std::string warning;
        require(readWarned(path, warning, parallel) == data, "BGZF without its end-of-file block lost data");
        require(warning.find("end-of-file block is missing") != std::string::npos,
            "BGZF without its end-of-file block did not warn: " + warning);
    }
}

// The format is told from the first bytes, not the name: zstd, gzip named as plain
// text, and plain text named .gz.
void testFormatByContent(const fs::path& directory) {
    const std::string data = "@r1\nACGT\n+\nIIII\n" + makeFixture(70000);
    const fs::path zstd = directory / "reads.fq.zst";
    writeZstd(zstd, data);
    require(readAll(openInputFile(zstd.string())) == data, "zstd input did not round-trip");
    const fs::path hidden = directory / "gzip-named.txt";
    writeGzip(hidden, data);
    require(readAll(openInputFile(hidden.string())) == data, "gzip named .txt was not inflated");
    const fs::path plain = directory / "plain-named.fq.gz";
    writePlain(plain, data);
    require(readAll(openInputFile(plain.string())) == data, "plain text named .gz was not read as it is");

    std::vector<uint8_t> cut = readBytes(zstd);
    cut.resize(cut.size() / 2);
    const fs::path cutPath = directory / "cut.fq.zst";
    writeBytes(cutPath, cut);
    std::string warning;
    const std::string prefix = readWarned(cutPath, warning);
    require(data.compare(0, prefix.size(), prefix) == 0 &&
            warning.find("the file ends inside zstd frame 1") != std::string::npos,
        "a cut zstd file did not read as a prefix with a warning: " + warning);

    bool missing = false;
    try {
        (void)openInputFile((directory / "no-such-file.fq.gz").string());
    }
    catch (const std::exception& e) {
        missing = std::string(e.what()).find("Could not open input file") != std::string::npos;
    }
    require(missing, "a missing input file did not fail to open");
}

void testExactBufferEof(const fs::path& directory) {
    const fs::path path = directory / "exact-buffer.txt";
    const std::string data = "0123456789abcdef";
    writePlain(path, data);
    ifbufstream input(path.string(), data.size(), false, false);
    std::string line;
    require(input.getlines(line), "exact-buffer input lost its final line");
    require(line == data, "exact-buffer input changed its final line");
    require(input.eof(), "exact-buffer input did not mark EOF after refill");
    require(!input.getlines(line), "exact-buffer input returned a phantom line");
}

void testGzipSuffixDetection(const fs::path& directory) {
    const fs::path path = directory / "reads.fastq.gzip";
    writeGzip(path, "@r1\nACGT\n+\nIIII\n");
    require(detectSeqFmt(path.string()) == "-i_fastq",
        ".fastq.gzip suffix was not recognized as FASTQ");
    const fs::path zstd = directory / "reads.fna.zst";
    writeZstd(zstd, ">r1\nACGT\n");
    require(detectSeqFmt(zstd.string()) == "-i_fna",
        ".fna.zst suffix was not recognized as FASTA");
    const fs::path unnamed = directory / "reads.zstd-content";
    writeZstd(unnamed, "@r1\nACGT\n+\nIIII\n");
    require(detectSeqFmt(unnamed.string()) == "-i_fastq",
        "zstd FASTQ without a suffix was not recognized by its content");
}

} // namespace

int main() {
    try {
        ThreadPool::configure_gzip(4);
        const fs::path directory =
            fs::temp_directory_path() / "sdm_gzip_input_tests";
        fs::create_directories(directory);

        testOrdinaryGzip(directory);
        testTruncatedGzipWarns(directory);
        testDataAfterAMemberWarns(directory);
        testCorruptGzipStillFails(directory);
        testParallelBgzf(directory);
        testMissingBgzfEofWarns(directory);
        testFormatByContent(directory);
        testExactBufferEof(directory);
        testGzipSuffixDetection(directory);

        std::cout << "Gzip input tests passed\n";
        return 0;
    }
    catch (const std::exception& error) {
        std::cerr << "Gzip input test failed: " << error.what() << '\n';
        return 1;
    }
}
