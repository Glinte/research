// Find nonwrapping packed edge readings in the temporal native code.
// g++ -O3 -std=c++17 rank-native-census.cpp -o /tmp/native-census
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int step = 24;
constexpr unsigned mask = (1u << step)-1;
using U = std::uint64_t;
struct Code {
    std::vector<unsigned char> dictionary = std::vector<unsigned char>(mask+1);

    Code() {
        const std::string words[4][2] = {
            {"000111100000000000000000", "000001100000000000000000"},
            {"101110000000001011111110", "101110000000011010111110"},
            {"011000000000000111111000", "011000101010100001111000"},
            {"100000000000001111100000", "100000000000000011100000"}
        };
        for (int r = 0; r < 4; ++r)
            for (int b = 0; b < 2; ++b)
                for (int c = 0; c < 2; ++c) {
                    const auto text = words[r][b]+words[r][c];
                    for (int i = 0; i < step; ++i) {
                        auto& entry = dictionary[std::stoul(text.substr(i, step), nullptr, 2)];
                        // Store the code row in the upper two bits and phase/bit below.
                        const int id = (r << 6) + 1 + 2*i + (i == 0 ? b : 0);
                        if (entry && entry != id) throw std::logic_error("ambiguous phase");
                        entry = id;
                    }
                }
    }
};

struct Trace {
    unsigned recent = 0;
    U consecutive = 0, changes = 0;
    int previous = -1;
    struct Frame {
        int row = -1, letter = 0, width = 0;
        U date = 0;
    };
    std::array<Frame,32> history;
};

struct Score {
    U count = 0, longest = 0, begin = 0, switches = 0;
    int edge = -1, width = 0, change_width = 0;

    void observe(int j, Trace& s, unsigned code, U t) {
        ++count;
        ++s.consecutive;
        const auto length = step-1+s.consecutive;
        if (longest < length) {
            longest = length;
            begin = t+1-length;
            edge = j;
        }
        const int low = code & 63;
        if (low <= 2) {
            if (s.previous >= 0 && low != s.previous) ++s.changes;
            s.previous = low;
            switches = std::max(switches, s.changes);
        }
    }
};

// Width of a row of aligned 24-tick symbols on consecutive physical edges.
void extend(Trace& s, const Trace& left, U t, int r, int bit, Score& score) {
    auto& h = s.history[t%32];
    h = {r, bit, 1, t};
    U lag = r ? 1 : 11;
    const auto& a = left.history[(t-lag)%32];
    if (a.date == t-lag && a.row == (r+3)%4 && a.letter == bit) h.width += a.width;
    score.width = std::max(score.width, h.width);
    if (t < step) return;
    const auto& b = s.history[(t-step)%32];
    if (b.date == t-step && b.row == r && b.letter != bit)
        score.change_width = std::max(score.change_width, std::min(h.width,b.width));
}

void census(int n, const Code& code) {
    if (n < 2) throw std::invalid_argument("width must be at least two");
    std::vector<int> x(n+2), y(n+2);
    std::vector<Trace> traces(n+1);
    std::array<Score, 4> scores = {};
    x[1] = n;
    U t = 0;
    do {
        for (int j = 1; j <= n; ++j) {
            y[j] = x[j] ? 1-(x[j-1] > 0) + x[j]*(x[j+1] > 0)
                        : std::max(0, x[j-1]-1);
            if (j == 1) continue;
            auto& s = traces[j];
            s.recent = ((s.recent << 1) | unsigned(x[j] && x[j-1])) & mask;
            const auto symbol = code.dictionary[s.recent];
            if (symbol && t >= step-1) {
                int r = symbol >> 6;
                scores[r].observe(j-1, s, symbol, t);
                if ((symbol & 63) <= 2)
                    extend(s, traces[j-1], t, r, symbol & 63, scores[r]);
            } else {
                s.previous = -1;
                s.consecutive = s.changes = 0;
            }
        }
        ++t;
        x.swap(y);
    } while (x[1] != n);
    for (int r = 0; r < 4; ++r) {
        const auto& s = scores[r];
        std::cout << n << ' ' << t << ' ' << r << ' ' << s.count << ' ' << s.longest
                  << ' ' << s.edge << ' ' << s.begin << ' ' << s.switches
                  << ' ' << s.width << ' ' << s.change_width << '\n';
    }
    std::cout << std::flush;
}

int main(int argc, char** argv) {
    Code code;
    std::cout << "width period row hits length edge start changes aligned changed\n";
    for (int i = 1; i < argc; ++i) census(std::stoi(argv[i]), code);
}
