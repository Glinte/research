// Count positive compositions of width k, first part one, disappearing by k+d.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <vector>

// Exact counters without an external multiprecision dependency.
class Count {
    static constexpr unsigned base = 1000000000;
    std::vector<std::uint32_t> limbs{0};

public:
    void add(unsigned amount = 1) {
        for (auto &limb : limbs) {
            limb += amount;
            if (limb < base) return;
            limb -= base;
            amount = 1;
        }
        limbs.push_back(1);
    }

    friend std::ostream &operator<<(std::ostream &out, const Count &count) {
        auto i = count.limbs.rbegin();
        out << *i;
        for (++i; i != count.limbs.rend(); ++i)
            out << std::setfill('0') << std::setw(9) << *i;
        return out;
    }
};

struct Search {
    int k, d;
    std::vector<int> q, work, example;
    enum Event : unsigned char { idle, drop, transfer };
    std::vector<std::vector<Event>> trace;
    Count nodes, hits, total;
    int least = -1;

    Search(int k, int d)
        : k(k), d(d), q(k, 1), work(k), trace(k+1, std::vector<Event>(k+d)) {}

    int clock(int width, int left, int previous) {
        const int extra = d-left;
        const int budget = k+d-width-extra;
        const int limit = std::min(k+d, 2*budget+1+extra);
        const auto &inputs = trace[width-1];
        auto &outputs = trace[width];

        // Only evolve the last queue. It gets at most width-1 prepends.
        int first = k-1, end = k;
        work[first] = q[width-1];
        int t = 0, idles = 0;
        while (first < end && t < limit) {
            Event input = t < previous ? inputs[t] : idle;
            if (input == drop) work[--first] = 1;
            else if (input == transfer) ++work[first];
            else ++idles;
            for (int j = first; j + 1 < end; ++j) {
                int a = work[j];
                if (a == 1) {
                    work[j] += work[j+1];
                    work[++j] = 0;
                } else if (a > 1) {
                    --work[j];
                    ++work[j+1];
                }
            }
            int &last = work[end-1];
            if (last == 1) {
                --end;
                outputs[t++] = drop;
            } else if (last > 1) {
                --last;
                outputs[t++] = transfer;
            } else {
                outputs[t++] = idle;
            }
            // Arrivals plus accumulated head resets cannot decrease.
            int head = first < end ? work[first] : 0;
            if (idles+head-q[width-1] > budget) return -1;
        }
        if (first < end) return -1;
        if (t < previous) std::copy(inputs.begin()+t, inputs.begin()+previous, outputs.begin()+t);
        return std::max(t, previous);
    }

    void visit(int width, int left, int previous) {
        nodes.add();
        int time = clock(width, left, previous);
        if (time < 0) return;
        if (width == k) {
            hits.add();
            total.add(k+d-time+1);
            if (least < 0 || time < least) {
                least = time;
                example = q;
            }
            return;
        }
        for (int extra = 0; extra <= left; ++extra) {
            q[width] = 1+extra;
            visit(width+1, left-extra, time);
        }
    }
};

bool parse(const char *text, int &value) {
    auto end = text + std::strlen(text);
    auto result = std::from_chars(text, end, value);
    return result.ec == std::errc{} && result.ptr == end;
}

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    int k, d;
    if (!parse(argv[1], k) || !parse(argv[2], d)) return 2;
    if (k < 1 || d < 0 || k > 10000 || d > 10000-k) return 2;
    Search search(k,d);
    search.visit(1,d,0);
    std::cout << k << ' ' << d << ' ' << search.nodes << ' '
              << search.hits << ' ' << search.total << ' ' << search.least;
    for (int a : search.example) std::cout << ' ' << a;
    std::cout << '\n';
}
