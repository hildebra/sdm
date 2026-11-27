#include <iostream>
#include <fstream>
#include <cassert>
#include <vector>
#include <string>
#include <functional>
#include "InputStream.h"

using namespace std;

#include "GzipTestUtil.h"

int writeFile(const string &path, const string &content) {
    ofstream f(path, ios::binary);
    if (!f) return 1;
    f.write(content.c_str(), (streamsize)content.size());
    f.close();
    return 0;
}

int test_gzip_read() {
    const string p = "tests/tmp_gz.txt.gz";
    string content = "gline1\ngline2\n";
    // write a gzip compressed file (ISA-L, GzipTestUtil.h)
    gzip_test::WriteFile(p, gzip_test::Compress(content));

    // open with ifbufstream; InputStream.h needs to be compiled with gzip read support for this to work
    ifbufstream is(p, 64, false, false);
    string s;
    if (!is.getlines(s)) { cerr<<"test_gzip_read: first getline failed\n"; return 1; }
    if (s != "gline1") { cerr<<"test_gzip_read: expected 'gline1' got '"<<s<<"'\n"; return 1; }
    if (!is.getlines(s)) { cerr<<"test_gzip_read: second getline failed\n"; return 1; }
    if (s != "gline2") { cerr<<"test_gzip_read: expected 'gline2' got '"<<s<<"'\n"; return 1; }
    return 0;
}

int test_small_file() {
    const string p = "tests/tmp_small.txt";
    string content = "line1\nline2\nline3\n";
    writeFile(p, content);

    ifbufstream is(p, 64, false, false);
    string s;
    if (!is.getlines(s)) { cerr<<"test_small_file: first getline failed\n"; return 1; }
    if (s != "line1") { cerr<<"test_small_file: expected 'line1' got '"<<s<<"'\n"; return 1; }
    if (!is.getlines(s)) { cerr<<"test_small_file: second getline failed\n"; return 1; }
    if (s != "line2") { cerr<<"test_small_file: expected 'line2' got '"<<s<<"'\n"; return 1; }
    if (!is.getlines(s)) { cerr<<"test_small_file: third getline failed\n"; return 1; }
    if (s != "line3") { cerr<<"test_small_file: expected 'line3' got '"<<s<<"'\n"; return 1; }
    if (is.getlines(s)) { cerr<<"test_small_file: expected EOF but got data\n"; return 1; }
    return 0;
}

int test_file_smaller_than_buffer() {
    const string p = "tests/tmp_small2.txt";
    string content = "onlyline\n";
    writeFile(p, content);
    ifbufstream is(p, 1024, false, false);
    string s;
    if (!is.getlines(s)) { cerr<<"test_file_smaller_than_buffer: getline failed\n"; return 1; }
    if (s != "onlyline") { cerr<<"test_file_smaller_than_buffer: expected 'onlyline' got '"<<s<<"'\n"; return 1; }
    if (is.getlines(s)) { cerr<<"test_file_smaller_than_buffer: expected EOF but got data\n"; return 1; }
    return 0;
}

int test_crlf_boundary() {
    const string p = "tests/tmp_crlf.txt";
    // craft content so that '\r' is last byte of buffer and '\n' is first of next
    // choose buffer size 10 for the stream; place '\r' at pos 9 and '\n' at pos 10
    string content = "012345678\r\nABC\n";
    writeFile(p, content);
    ifbufstream is(p, 10, true, false); // enable MC mode to use background reader
    string s;
    if (!is.getlines(s)) { cerr<<"test_crlf_boundary: first getline failed\n"; return 1; }
    if (s != "012345678") { cerr<<"test_crlf_boundary: expected '012345678' got '"<<s<<"'\n"; return 1; }
    if (!is.getlines(s)) { cerr<<"test_crlf_boundary: second getline failed\n"; return 1; }
    if (s != "ABC") { cerr<<"test_crlf_boundary: expected 'ABC' got '"<<s<<"'\n"; return 1; }
    return 0;
}

int test_eof_without_newline() {
    const string p = "tests/tmp_nonl.txt";
    string content = "line1\nlastline"; // no trailing newline
    writeFile(p, content);
    ifbufstream is(p, 16, false, false);
    string s;
    if (!is.getlines(s)) { cerr<<"test_eof_without_newline: first getline failed\n"; return 1; }
    if (s != "line1") { cerr<<"test_eof_without_newline: expected 'line1' got '"<<s<<"'\n"; return 1; }
    if (!is.getlines(s)) { cerr<<"test_eof_without_newline: second getline failed\n"; return 1; }
    if (s != "lastline") { cerr<<"test_eof_without_newline: expected 'lastline' got '"<<s<<"'\n"; return 1; }
    if (is.getlines(s)) { cerr<<"test_eof_without_newline: expected EOF but got data\n"; return 1; }
    return 0;
}

int test_get4lines() {
    const string p = "tests/tmp4.txt";
    string content = "a\nb\nc\nd\n";
    writeFile(p, content);
    ifbufstream is(p, 32, false, false);
    vector<string> in(4);
    if (!is.get4lines(in)) { cerr<<"test_get4lines: get4lines() failed\n"; return 1; }
    if (in[0] != "a" || in[1] != "b" || in[2] != "c" || in[3] != "d") { cerr<<"test_get4lines: mismatch\n"; return 1; }
    return 0;
}

int main() {
    vector<pair<string, function<int()>>> tests = {
        {"small_file", test_small_file},
        {"file_smaller_than_buffer", test_file_smaller_than_buffer},
        {"crlf_boundary", test_crlf_boundary},
        {"eof_without_newline", test_eof_without_newline},
        {"get4lines", test_get4lines}
    };
    tests.push_back({"gzip_read", test_gzip_read});
    // ifbufstream reads immutable sequencing files; live append/truncate behavior is outside its contract.

    int fails = 0;
    for (auto &t : tests) {
        cerr << "Running " << t.first << "...\n";
        int r = t.second();
        if (r != 0) { cerr << t.first << " FAILED\n"; fails++; }
        else cerr << t.first << " ok\n";
    }

    if (fails == 0) {
        cout << "All ifbufstream tests passed\n";
        return 0;
    }
    cerr << fails << " test(s) failed\n";
    return 1;
}
