// Simultaneous overflow erasure on E(B X) followed by 0..r singleton cells.
// g=1+r and L=s+D+2+r. See overflow-clock.md for the family parameters.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using U64 = std::uint64_t;
struct Family {
    int m, s, D;
    std::vector<int> initial;
};

Family select_family(int which) {
    switch (which) {
    case 0: return {3, 3, 2, {2,0,2,1,2,1,1}};                // 300
    case 1: return {5, 7, 3, {3,1,0,0,3,3,0,0,1,2,1,1,1}};    // 20300
    case 2: return {3, 4, 2, {1,3,0,3,0,1,1,1}};              // 210
    default: throw std::invalid_argument("invalid family");
    }
}

struct Group {
    int start;
    int width;
};

void run(Family f, int r, U64 cap) {
    auto x = f.initial;
    int m = x.size();
    x.resize(m+r, 1);
    std::vector<Group> groups;
    for (int j = 0; j <= r; ++j) groups.push_back({j, m+j});
    std::cout << "first last steps width offset exact\n";
    auto report = [&](int start, int end, U64 steps, int w, bool exact) {
        // steps + drops = C(y), W(x) = C(y)-2 for an exact run.
        // On a truncated run the same expression is a lower bound.
        int L = f.s+f.D+2;
        long long offset = 2*f.m+f.s+static_cast<long long>(steps)
                           +m-w-2-L;
        std::cout << L+start << ' ' << L+end << ' ' << steps << ' ' << w
                  << ' ' << offset << ' ' << exact << std::endl;
    };
    for (U64 t = 0; t < cap; ++t) {
        int n = groups.back().width, pos = 0, out = 0;
        int count = groups.size();
        for (int j = 0; j < count; ++j) {
            auto g = groups[j];
            while (pos < g.width-1) {
                int a = x[pos], b = x[pos+1];
                x[pos] = a == 1 ? b+1 : a-(a>=2);
                x[pos+1] = a == 1 ? 0 : b+(a>=2);
                ++pos;
            }
            int carry = x[pos];
            if (carry > 1) {
                if (out != 0) throw std::logic_error("overflow after a live cut");
                int last = (j+1 == count ? r : groups[j+1].start-1);
                report(g.start, last, t, g.width, true);
            } else {
                g.width -= carry;
                if (!out || g.width != groups[out-1].width) groups[out++] = g;
            }
        }
        groups.resize(out);
        if (!out) return;
        if (pos+1 != n) throw std::logic_error("incomplete sweep");
    }
    for (int j = 0; j < int(groups.size()); ++j) {
        int last = j+1 == int(groups.size()) ? r : groups[j+1].start-1;
        report(groups[j].start, last, cap, groups[j].width, false);
    }
}

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: overflow_window family extra-width step-cap\n";
        return 2;
    }
    int r = std::stoi(argv[2]);
    U64 cap = std::stoull(argv[3]);
    if (r < 0 || r > 10000000 || cap > (U64(1)<<60)) return 2;
    run(select_family(std::stoi(argv[1])), r, cap);
}
