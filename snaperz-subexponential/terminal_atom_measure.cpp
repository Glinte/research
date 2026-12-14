// Count second-matching atoms and transitions using one literal inverse lap.
// See terminal-atoms.md. No sampling or unverified equality of hashes.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
using Word = std::vector<int>;
using Key = std::uint64_t;
using Names = std::unordered_map<std::string, int>;

int number(std::string_view input, int low, int high) {
    int value;
    const auto end = input.data()+input.size();
    auto result = std::from_chars(input.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end || value < low || value > high)
        throw std::invalid_argument("out of range or malformed argument");
    return value;
}

int name(Names& names, const std::string& word) {
    return names.emplace(word, int(names.size())).first->second;
}

void forward(Word& x, int first) {
    for (int i = first; i+1 < int(x.size()); ++i) {
        if (x[i] == 1) {
            x[i] += x[i+1];
            x[i+1] = 0;
        } else if (x[i] > 1) {
            --x[i];
            ++x[i+1];
        }
    }
}

void inverse(Word& x) {
    for (int i = int(x.size())-2; i >= 0; --i) {
        if (!x[i]) continue;
        if (!x[i+1]) {
            x[i+1] = x[i]-1;
            x[i] = 1;
        } else {
            ++x[i];
            --x[i+1];
        }
    }
}

// For y the row with the terminal bit clipped, y=z || P(inner).
int prefix(const Word& x, int h) {
    int debt = 0;
    for (int i = h-1; i >= 0; --i) {
        debt += 1-x[i];
        if (!debt) return i;
    }
    throw std::logic_error("missing last prime");
}

// The retained code is the head and the first k entries of U(V).
// Its deficit padding is determined by the retained mass and length.
std::string atom(const Word& x, int z, int q, int k, int& mass) {
    int h = int(x.size())-x.back();
    std::string key;
    key.push_back(char(x.back()));
    key.push_back(char(z-q));
    for (int j = q; j < z; ++j) key.push_back(char(x[j]));
    mass = x[z]-2;
    if (mass) {
        key.push_back(char(mass));
        Word v(x.begin()+z+2, x.begin()+h-1);
        if (k < 0) k = int(v.size());
        for (int j = 0; j < k; ++j) {
            key.push_back(char(v.at(j)));
            mass += v[j];
            forward(v, j+1);
        }
    }
    return key;
}

struct Counts {
    Names atoms, located;
    std::unordered_set<Key> pairs;
    int previous = -1, first = -1, moves = 0, full = 0;
    Word histogram, seen, frequency;

    explicit Counts(int n) : histogram(n+1), seen(n+1) {}

    void record(std::string key, int width, int left) {
        ++moves;
        if (width == int(histogram.size())-1) ++full;
        ++histogram[width];
        const int id = name(atoms, key);
        if (int(frequency.size()) == id) {
            ++seen[width];
            frequency.push_back(0);
        }
        ++frequency[id];
        key.push_back(char(left));
        const int next = name(located, key);
        if (previous != -1) pairs.insert((Key(next)<<32) | Key(previous));
        else first = next;
        previous = next;
    }

    void print(int n, int ticks, bool detail) {
        pairs.insert((Key(first)<<32) | Key(previous));
        std::cout << n << " period " << ticks << " vertices " << moves
                  << " full " << full << " atoms " << atoms.size()
                  << " located " << located.size() << " pairs " << pairs.size()
                  << " peak " << *std::max_element(frequency.begin(), frequency.end()) << '\n';
        if (detail) {
            for (int i = 2; i <= n; ++i) if (histogram[i])
                std::cout << i << " uses " << histogram[i] << " atoms " << seen[i] << '\n';
        }
    }
};

void measure(int n, int cap, bool detail) {
    Word x(n), last(n, -4*n);
    x[0] = n;
    Counts counts(n);
    int prior = 0, f_prior = n-1, largest = 0;
    bool external = false;
    for (int t = 1; t <= cap; ++t) {
        const int old = x.back();
        for (int i = 0; i < n; ++i) if (x[i]) last[i] = t-1;
        inverse(x);
        external |= x.back() != old;
        int h = n-x.back(), z = prefix(x, h);
        largest = std::max(largest, z);
        if (x[h-1] || x[z+1]) continue;
        int a = x[z]-2;
        if (z && last[z-1] >= t-a-1) continue;

        int deadline = t-prior+f_prior;
        int q = z;
        while (q && last[q-1] >= t-(deadline-q)) --q;
        int mass;
        auto key = atom(x, z, q, external ? -1 : largest-z, mass);
        counts.record(key, z-q+mass+2+x.back(), q);
        if (x[0] == n) {
            counts.print(n, t, detail);
            return;
        }
        prior = t;
        f_prior = z+a+1;
        external = false;
        largest = z;
    }
    throw std::runtime_error("cap reached before root return");
}
} // namespace

int main(int argc, char** argv) {
    try {
        bool detail = argc == 4 && std::string_view(argv[3]) == "--detail";
        if (argc != 3 && !detail)
            throw std::invalid_argument("usage: measure WIDTH TICK_CAP [--detail]");
        int n = number(argv[1], 2, 255);
        int cap = number(argv[2], 1, std::numeric_limits<int>::max()-4*n);
        measure(n, cap, detail);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
