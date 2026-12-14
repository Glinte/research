// Symbolic inverse sweeps at a period-six rank. See rank-periodic-left.md.
// g++ -O3 -std=c++17 rank_periodic_left.cpp -o /tmp/rank-left
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

constexpr int heights = 18;
using Row = std::array<int, heights + 1>;
constexpr int horizon[heights + 1] = {
    0, 2, 2, 2, 3, 3, 3, 6, 7, 8, 9, 10, 11, 16, 16, 22, 36, 51, 150
};

// Nonnegative entries are exact. A negative entry -a means a+2N.
// A decrement of 1+2N needs a support split before the next tick.
constexpr int both = -1000000;

int up(int x) { return x < 0 ? x-1 : x+1; }
int down(int x) { return x == -1 ? both : x < 0 ? x+1 : x-1; }

void inverse(Row& x, int wall) {
    for (int i = wall-1; i >= 0; --i) {
        if (!x[i]) continue;
        if (!x[i+1]) {
            x[i+1] = down(x[i]);
            x[i] = 1;
        } else {
            x[i] = up(x[i]);
            x[i+1] = down(x[i+1]);
        }
    }
}

struct Search {
    int h, blocks;
    std::map<int, int> counts{};
    int unresolved = 0;

    // Starting at a block boundary, undo one block on a concrete row.
    int block(Row& x) const {
        int mark = 0;
        for (int t = 5; t >= 0; --t) {
            inverse(x, h-(t >= 4));
            if (t == 3) mark = x[h] > 0;
            if (!valid(x, t, mark)) return -1;
        }
        return mark;
    }

    bool valid(const Row& x, int t, int mark) const {
        int d = (t == 0 || t >= 4) ? 1 : mark ? 0 : 2+(t == 2);
        if (d > h || !x[h-d]) return false;
        for (int i = h-d+1; i <= h; ++i)
            if (x[i]) return false;
        return true;
    }

    // A concrete return forces the entire run by injectivity.
    void check(Row x) {
        if (*std::min_element(x.begin(), x.end()) < 0) {
            ++unresolved;
            return;
        }
        Row start = x;
        std::string w;
        for (int i = 1; i <= 256; ++i) {
            int m = block(x);
            if (m < 0) break;
            w += char('0'+m);
            if (x != start) continue;
            for (int p = 1; p <= i; ++p) {
                if (i%p == 0 && w.compare(0, i-p, w, p, i-p) == 0) {
                    ++counts[p];
                    return;
                }
            }
        }
        ++unresolved;
    }

    // The first inverse block must be marked. Remember the distance
    // to the preceding mark in this traversal, saturated at three.
    void walk(Row x, int depth, int t, int gap, int mark) {
        inverse(x, h-(t >= 4));
        branch(x, depth, t, gap, mark, 0);
    }

    void branch(Row& x, int depth, int t, int gap, int mark, int first) {
        for (int i = first; i <= h; ++i) {
            if (x[i] != both) continue;
            x[i] = 0;
            branch(x, depth, t, gap, mark, i+1);
            x[i] = -2;
            branch(x, depth, t, gap, mark, i+1);
            x[i] = both;
            return;
        }
        if (t == 3) {
            mark = x[h] != 0;
            if ((!depth && !mark) || (mark && gap < 3)) return;
        }
        if (!valid(x, t, mark)) return;
        if (t) walk(x, depth, t-1, gap, mark);
        else if (depth+1 == blocks) check(x);
        else walk(x, depth+1, 5, mark ? 1 : std::min(gap+1, 3), 0);
    }

    // At time 6 the first h cells end with a nonempty pile and form
    // native pairs, preceded by a positive even head if h is odd.
    void initial(Row& x, int i) {
        if (i == h) {
            if (x[h-1]) walk(x, 0, 5, 3, 0);
            return;
        }
        if (i) {
            x[i] = 0;
            x[i+1] = 0;
            initial(x, i+2);
            x[i+1] = -2;
            initial(x, i+2);
        }
        x[i] = x[i+1] = -1;
        initial(x, i+2);
    }

    void run() {
        Row x{};
        if (h%2) x[0] = -2;
        initial(x, h%2);
        std::cout << h << " " << blocks << " " << unresolved;
        for (auto [p, n] : counts) std::cout << " " << p << "=" << n;
        std::cout << std::endl;
    }
};

int main(int argc, char** argv) {
    int top = argc > 1 ? std::stoi(argv[1]) : heights;
    if (top < 1 || top > heights)
        throw std::invalid_argument("height out of range");
    for (int h = 1; h <= top; ++h) {
        Search search{h, horizon[h]};
        search.run();
        if (search.unresolved) return 1;
    }
}
