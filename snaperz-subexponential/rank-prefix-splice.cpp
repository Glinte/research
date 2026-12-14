// Compare the repeat scales before and after retaining both prefix masses.
#include "repeat_scale.h"

#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>

namespace {
using std::vector;
using snaperz::repetition::Result;

struct Records {
    vector<int> key, plain, absence, multi;
    std::map<std::array<int,4>,int> names;
    std::map<std::pair<int,int>,int> pairs;

    void add(int z, int m, int p, int q, int a, bool chi) {
        std::array<int,4> k{z,m,p,q};
        key.push_back(names.emplace(k, names.size()).first->second);
        plain.push_back(pairs.emplace(std::make_pair(z,m), pairs.size()).first->second);
        absence.push_back(a);
        multi.push_back(chi);
    }

    // Independent definition for short inputs, without maximal-run enumeration.
    int direct(const vector<int>& word) const {
        int n = word.size(), bound = 1;
        auto periodic = [](const vector<int>& v, int lo, int hi, int step) {
            for (int i = lo; i+step < hi; ++i)
                if (v[i] != v[i+step]) return false;
            return true;
        };
        for (int d = 1; (2*bound+1)*d < n; ++d)
            for (int lo = 0; lo+(2*bound+1)*d < n; ++lo) {
                int hi = lo+d;
                while (hi < n && word[hi-d] == word[hi]) ++hi;
                while (lo+(2*bound+1)*d < hi) {
                    bool ok = false;
                    for (int q = 1; q <= bound; ++q)
                        if (periodic(absence, lo+bound*d, hi-bound*d, q*d) ||
                            periodic(multi, lo+bound*d, hi-bound*d, q*d)) {
                            ok = true;
                            break;
                        }
                    if (ok) break;
                    ++bound;
                }
            }
        return bound;
    }
};

void measure(int n, bool check) {
    if (n < 2 || n > 255) throw std::invalid_argument("width outside 2..255");
    vector<vector<std::uint8_t>> x(n+1);
    vector<int> state(n);
    state[0] = n;
    do {
        if (x[0].size() == 3000000) throw std::runtime_error("lap cap exceeded");
        for (int j = 0; j < n; ++j) x[j].push_back(state[j]);
        for (int j = n-2; j >= 0; --j) {
            if (!state[j]) continue;
            if (state[j+1]) {
                ++state[j];
                --state[j+1];
            } else {
                state[j+1] = state[j]-1;
                state[j] = 1;
            }
        }
    } while (state[0] != n);
    int lap = x[0].size();
    x.back().resize(lap);
    vector<int> mass(lap);
    Result worst;
    int site = 0, plain = 1;
    for (int j = 1; j < n; ++j) {
        for (int t = 0; t < lap; ++t) mass[t] += x[j-1][t];
        Records data;
        for (int t = 0; t < lap;) {
            int begin = t;
            while (t < lap && !x[j][t]) ++t;
            if (t == lap) break;
            int g = t, a = 0, discharges = 0;
            while (t < lap && x[j][t]) {
                a += !x[j-1][t];
                discharges += !x[j+1][t];
                ++t;
            }
            int p = mass[begin], q = mass[t%lap];
            if (q-p != t-g-a-x[j][g]) throw std::logic_error("wrong mass change");
            data.add(g-begin, t-g, p, q, a, discharges > 1);
        }
        auto score = [&](const vector<int>& word) {
            auto result = snaperz::repetition::repeat_scale(word, data.absence, data.multi);
            if (check && data.direct(word) != result.scale)
                throw std::logic_error("inconsistent repeat scale");
            return result;
        };
        auto r = score(data.key);
        if (r.scale > worst.scale) {
            worst = r;
            site = j;
        }
        plain = std::max(plain, score(data.plain).scale);
    }
    std::cout << n << ' ' << lap << ' ' << plain << ' ' << worst.scale << ' '
              << site << ' ' << worst.a << ' ' << worst.b << ' ' << worst.shift
              << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    bool check = argc > 1 && std::string(argv[1]) == "--check";
    for (int i = 1+check; i < argc; ++i) measure(std::stoi(argv[i]), check);
}
