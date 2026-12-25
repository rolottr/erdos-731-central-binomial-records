// Independent zero-dependency C++17 verifier for Erdős Problem #731 central binomial records.
// Uses base-p Kummer carry counting (independent of Python's Legendre valuation formula)
// to verify all 61 exact records up to 2^30, exact dyadic shells k=1..18 (all n < 262,144),
// all 30 shell argmax witnesses, and all 9 high-scale witnesses up to 10^18.

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using u64 = uint64_t;

struct PP { int q, p, e; };

static bool is_prime(int m) {
    if (m < 2) return false;
    for (int d = 2; d * d <= m; ++d) if (m % d == 0) return false;
    return true;
}

static std::vector<PP> build_pps(int lim) {
    std::vector<PP> out;
    for (int p = 2; p <= lim; ++p) {
        if (!is_prime(p)) continue;
        int q = p, e = 1;
        while (q <= lim) {
            out.push_back({q, p, e});
            if (q > lim / p) break;
            q *= p; ++e;
        }
    }
    std::sort(out.begin(), out.end(), [](const PP &a, const PP &b) { return a.q < b.q; });
    return out;
}

static int kummer_carries(u64 n, int p) {
    if (p == 2) return __builtin_popcountll(n);
    int carry = 0, cnt = 0;
    u64 x = n;
    while (x > 0) {
        int d = (int)(x % (u64)p);
        x /= (u64)p;
        int s = d + d + carry;
        if (s >= p) { carry = 1; ++cnt; }
        else carry = 0;
    }
    return cnt;
}

static int compute_M_kummer(u64 n, const std::vector<PP> &pps) {
    for (const auto &pp : pps) {
        if (pp.q == 2) continue;
        if (kummer_carries(n, pp.p) < pp.e) return pp.q;
    }
    return -1;
}

struct JsonVal {
    enum Type { J_NULL, J_INT, J_STR, J_ARR, J_OBJ } type = J_NULL;
    u64 iv = 0;
    std::string sv;
    std::vector<JsonVal> av;
    std::map<std::string, JsonVal> ov;
};

struct JsonParser {
    const std::string &s;
    size_t pos = 0;
    void skip_ws() {
        while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\n' || s[pos] == '\r' || s[pos] == '\t')) ++pos;
    }
    std::string parse_str() {
        skip_ws();
        ++pos;
        std::string out;
        while (pos < s.size() && s[pos] != '"') {
            if (s[pos] == '\\') { ++pos; if (pos < s.size()) out.push_back(s[pos++]); }
            else out.push_back(s[pos++]);
        }
        ++pos;
        return out;
    }
    JsonVal parse() {
        skip_ws();
        char c = s[pos];
        if (c == '"') { JsonVal v; v.type = JsonVal::J_STR; v.sv = parse_str(); return v; }
        if (c == '[') {
            ++pos; JsonVal v; v.type = JsonVal::J_ARR; skip_ws();
            if (s[pos] == ']') { ++pos; return v; }
            while (true) {
                v.av.push_back(parse()); skip_ws();
                if (s[pos] == ',') { ++pos; continue; }
                if (s[pos] == ']') { ++pos; break; }
                std::cerr << "JSON arr error\n"; std::exit(2);
            }
            return v;
        }
        if (c == '{') {
            ++pos; JsonVal v; v.type = JsonVal::J_OBJ; skip_ws();
            if (s[pos] == '}') { ++pos; return v; }
            while (true) {
                std::string k = parse_str(); skip_ws();
                if (s[pos] != ':') { std::cerr << "JSON obj error\n"; std::exit(2); }
                ++pos; v.ov[k] = parse(); skip_ws();
                if (s[pos] == ',') { ++pos; continue; }
                if (s[pos] == '}') { ++pos; break; }
                std::cerr << "JSON obj end error\n"; std::exit(2);
            }
            return v;
        }
        size_t start = pos;
        while (pos < s.size() && s[pos] >= '0' && s[pos] <= '9') ++pos;
        JsonVal v; v.type = JsonVal::J_INT; v.iv = std::stoull(s.substr(start, pos - start));
        return v;
    }
};

int main(int argc, char **argv) {
    std::string data_dir = (argc > 1) ? argv[1] : "data";
    std::ifstream in(data_dir + "/records_731.json");
    if (!in) { std::cerr << "Cannot open records_731.json\n"; return 2; }
    std::ostringstream ss; ss << in.rdbuf();
    std::string text = ss.str();
    JsonVal root = JsonParser{text, 0}.parse();

    auto pps = build_pps(5000);

    // 1. Verify all 61 records
    const auto &recs = root.ov.at("records").av;
    for (const auto &r : recs) {
        u64 n = r.ov.at("n").iv;
        int M = (int)r.ov.at("M").iv;
        int got = compute_M_kummer(n, pps);
        if (got != M) {
            std::cerr << "VIOLATION: record mismatch M(" << n << ") got " << got << " vs " << M << "\n";
            return 10;
        }
    }

    // 2. Verify all 30 shell argmaxes + full recomputation of shells k=1..18 (all n < 262,144)
    const auto &shells = root.ov.at("shells").av;
    for (const auto &sh : shells) {
        int k = (int)sh.ov.at("k").iv;
        u64 lo = sh.ov.at("lo").iv, hi = sh.ov.at("hi").iv;
        u64 amx = sh.ov.at("argmax_n").iv;
        int mx = (int)sh.ov.at("max_M").iv;
        if (compute_M_kummer(amx, pps) != mx) {
            std::cerr << "VIOLATION: shell k=" << k << " argmax mismatch\n"; return 10;
        }
        if (k <= 18) {
            u64 sm = 0, best_n = 0; int best_M = 0;
            for (u64 n = lo; n < hi; ++n) {
                int m = compute_M_kummer(n, pps);
                sm += (u64)m;
                if (m > best_M) { best_M = m; best_n = n; }
            }
            if (sm != sh.ov.at("sum_M").iv || best_M != mx || best_n != amx) {
                std::cerr << "VIOLATION: exact shell k=" << k << " recomputation mismatch\n"; return 10;
            }
        }
    }

    // 3. Verify all 9 high-scale witnesses
    const auto &hw = root.ov.at("high_scale_witnesses").av;
    for (const auto &w : hw) {
        u64 n = w.ov.at("n").iv;
        int M = (int)w.ov.at("M").iv;
        int got = compute_M_kummer(n, pps);
        if (got != M) {
            std::cerr << "VIOLATION: high witness M(" << n << ") got " << got << " vs " << M << "\n";
            return 10;
        }
        std::cout << "[C++ OK] scale<10^" << w.ov.at("scale_exp10").iv
                  << " M(" << n << ") = " << M << "\n";
    }

    std::cout << "CPP_VERDICT: ALL_CHECKS_PASSED records=" << recs.size()
              << " exact_shells_recomputed=1..18 high_witnesses=" << hw.size() << "\n";
    return 0;
}
