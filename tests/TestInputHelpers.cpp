#include <iostream>
#include <stdexcept>
#include <fstream>
#include <cstdio>
#include <limits>
#include <sstream>
#include <utility>
#include <vector>

#include "Common.h"
#include "InputStream.h"

using namespace std;

int test_ifbufstream_crlf_split_boundary() {
    const char* path = "TestInputHelpers_tmp_crlf_split.txt";
    {
        ofstream out(path, ios::binary);
        out << "AAAAAAAAA\r\nBBBB\r\nCCCC"; // no trailing newline
    }

    ifbufstream in(path, 10, false, false); // force chunk boundary between '\r' and '\n'
    string l1, l2, l3;
    bool ok1 = in.getlines(l1);
    bool ok2 = in.getlines(l2);
    bool ok3 = in.getlines(l3);
    bool ok4 = in.getlines(l3);

    std::remove(path);

    if (!ok1 || !ok2 || !ok3 || ok4) {
        cerr << "test_ifbufstream_crlf_split_boundary: unexpected getline status\n";
        return 1;
    }
    if (l1 != "AAAAAAAAA" || l2 != "BBBB" || l3 != "CCCC") {
        cerr << "test_ifbufstream_crlf_split_boundary: expected AAAAAAAAA/BBBB/CCCC, got '"
             << l1 << "'/'" << l2 << "'/'" << l3 << "'\n";
        return 1;
    }
    return 0;
}

int test_ifbufstream_getlines_stops_on_header_after_crlf() {
    const char* path = "TestInputHelpers_tmp_getlines.txt";
    {
        ofstream out(path, ios::binary);
        out << "seq1\r\nseq2\r\n>next\r\n";
    }

    ifbufstream in(path, 10, false, false);
    string merged;
    bool ok = in.getlines(merged, true, true);
    std::remove(path);

    if (!ok) {
        cerr << "test_ifbufstream_getlines_stops_on_header_after_crlf: expected true\n";
        return 1;
    }
    if (merged != "seq1 seq2 ") {
        cerr << "test_ifbufstream_getlines_stops_on_header_after_crlf: unexpected merged string '" << merged << "'\n";
        return 1;
    }
    return 0;
}

int test_remove_paired_info_short() {
    string s = "A";
    remove_paired_info(s, 0);
    if (s != "A") {
        cerr << "test_remove_paired_info_short: expected 'A', got '" << s << "'\n";
        return 1;
    }
    return 0;
}

int test_header_stem_bad() {
    string h = "badheader";
    try {
        string out = header_stem(h);
        (void)out;
    } catch (const runtime_error &e) {
        return 0;
    } catch (...) {
        cerr << "test_header_stem_bad: unexpected exception type\n";
        return 1;
    }
    cerr << "test_header_stem_bad: expected exception, none thrown\n";
    return 1;
}

int test_remove_paired_info_suffixes() {
    int failures = 0;
    const vector<pair<string, string>> cases = {
        {"read/1", "read"}, {"read/2", "read"}, {"read.1", "read"}, {"read.2", "read"},
        {"read#1:0", "read"}, {"read#2:0", "read"}, {"read 1:N:0:ACGT", "read"},
        {"read/3", "read/3"}, {"read/12", "read/12"}, {"a/1/2", "a/1"}, {"", ""},
    };
    for (const auto& [input, expected] : cases) {
        string s = input;
        remove_paired_info(s);
        if (s != expected) {
            cerr << "test_remove_paired_info_suffixes: '" << input << "' gave '" << s << "', expected '" << expected << "'\n";
            ++failures;
        }
    }
    return failures;
}

int test_common_string_helpers() {
    int failures = 0;
    auto check = [&](bool ok, const char* message) {
        if (!ok) { cerr << "test_common_string_helpers: " << message << "\n"; ++failures; }
    };
    check(intwithcommas(0) == "0" && intwithcommas(999) == "999" && intwithcommas(1234567) == "1,234,567",
        "thousands separators");
    check(intwithcommas(-100) == "-100" && intwithcommas(-1000) == "-1,000" && intwithcommas(-123456) == "-123,456",
        "no separator directly after a minus sign");
    check(intwithcommas(std::numeric_limits<int64_t>::min()) == "-9,223,372,036,854,775,808" &&
        intwithcommas(std::numeric_limits<uint64_t>::max()) == "18,446,744,073,709,551,615", "64-bit extremes");
    check(splitByCommas("a,b,c") == vector<string>({"a", "b", "c"}) && splitByCommas("single") == vector<string>({"single"}),
        "comma lists");
    check(splitByCommas("a,,b") == vector<string>({"a", "", "b"}) && splitByCommas("a,") == vector<string>({"a", ""}),
        "empty fields are kept");
    check(splitByCommas("r1.fq,r2.fq;s1.fq", ';') == vector<string>({"r1.fq,r2.fq", "s1.fq"}), "custom separator");
    string padded = " \t value \r\n", blank = " \t\n", right = "  keep left \r\n";
    trim(padded);
    trim(blank);
    rtrim(right);
    check(padded == "value" && blank.empty() && right == "  keep left", "trim and rtrim");
    check(isGZfile("x.fq.gz") && isGZfile("X.FQ.GZ") && isGZfile(" 'x.gzip' ") && !isGZfile("x.fq") && !isGZfile("gz"),
        "gzip suffixes, case, quotes and whitespace");
    check(len_common_prefix_base("ACGT", "ACGA") == 3 && len_common_prefix_base("AC", "ACGT") == 2 &&
        len_common_prefix_base("", "A") == 0, "common prefix length");
    const char* digits = "  42abc";
    check(parseInt(&digits) == 42 && *digits == 'a', "parseInt skips spaces and stops after the digits");
    check(reverseTS2("AACGTN") == "NACGTT", "reverse complement");
    return failures;
}

int test_safe_getline_line_endings() {
    // Map and option readers loop until eof(), which only a read without characters sets.
    istringstream in(string("a\r\nb\rc\n\nd"));
    vector<string> lines;
    for (string line; !safeGetline(in, line).eof();) { lines.push_back(line); }
    if (lines != vector<string>({"a", "b", "c", "", "d"})) {
        cerr << "test_safe_getline_line_endings: LF, CRLF, CR and a final unterminated line\n";
        return 1;
    }
    return 0;
}

int main() {
    ini_DNAconstants();
    int failures = 0;
    failures += test_remove_paired_info_short();
    failures += test_remove_paired_info_suffixes();
    failures += test_common_string_helpers();
    failures += test_safe_getline_line_endings();
    failures += test_header_stem_bad();
    failures += test_ifbufstream_crlf_split_boundary();
    failures += test_ifbufstream_getlines_stops_on_header_after_crlf();

    if (failures == 0) {
        cout << "All tests passed\n";
        return 0;
    } else {
        cerr << failures << " test(s) failed\n";
        return 1;
    }
}
