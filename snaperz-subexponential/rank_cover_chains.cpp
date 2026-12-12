// Literal measurement of one descending rise chain per exterior-free interval.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using Time = std::uint64_t;

struct Chain {
    // Pointers to mapped values stay valid across a rehash.
    std::unordered_map<std::string, int> depths;
    std::vector<int*> recent;
    Time completed = 0;
    Time longest = 0;

    void endpoint(const std::vector<int>& x, int i, int j, int ceiling) {
        ++completed;
        longest = std::max(longest, completed);
        std::string name(j - i - 1, '\0');
        for (int k = i + 1; k < j; ++k)
            name[k - i - 1] = static_cast<char>(x[k] - x[k - 1]);
        int* entry = &depths[std::move(name)];
        const Time size = ceiling + 2;
        const auto slot = (completed - 1) % size;
        if (slot == recent.size())
            recent.push_back(entry);
        else
            recent[slot] = entry;
        for (int r = 1; r <= ceiling && 2 * Time(r) < completed; r *= 2) {
            // Chain point k-r-1 now has r+1 outgoing links and >=r incoming.
            int& best = *recent[(completed - r - 2) % size];
            best = std::max(best, r);
        }
    }
};

struct Scan {
    Time last = 0;
    int cut = 0;
};

void measure(int n, int b, int ceiling, Time cap) {
    const int stride = n + 1;
    std::vector<Chain> chains(stride * stride);
    std::vector<Scan> scans(stride * stride);
    std::vector<int> x(stride), free(stride);
    std::vector<bool> rose(stride);
    x[n] = n;
    Time tick = 0;
    do {
        ++tick;
        int count = 1;
        for (int k = 1; k < n; ++k) {
            const int gap = x[k] - x[k - 1];
            const bool advance = gap == 0 && x[k + 1] > x[k];
            x[k] += int(advance) - int(gap == 1);
            rose[k] = advance;
            if (gap >= 2)
                free[count++] = k;
        }
        free[count++] = n;
        for (int l = 0; l + 1 < count; ++l) {
            const int i = free[l];
            for (int u = count - 1; free[u] - i >= 2 * b; --u) {
                const int j = free[u], index = i * stride + j;
                auto& scan = scans[index];
                if (!scan.cut || scan.last != tick - 1) {
                    scan.cut = j - b;
                    chains[index].completed = 0;
                }
                scan.last = tick;
                if (rose[scan.cut] && --scan.cut < i + b) {
                    chains[index].endpoint(x, i, j, ceiling);
                    scan.cut = j - b;
                }
            }
        }
    } while (x[n - 1] && tick < cap);

    std::cout << (x[n - 1] ? "cap " : "lap ") << tick << '\n';
    std::cout << "start stop longest";
    for (int r = 1; r <= ceiling; r *= 2)
        std::cout << " r" << r;
    std::cout << '\n';
    for (int i = 0; i + 2 * b <= n; ++i) {
        for (int j = i + 2 * b; j <= n; ++j) {
            const auto& chain = chains[i * stride + j];
            std::cout << i << ' ' << j << ' ' << chain.longest;
            for (int r = 1; r <= ceiling; r *= 2) {
                std::size_t total = 0;
                for (const auto& entry : chain.depths)
                    total += entry.second >= r;
                std::cout << ' ' << total;
            }
            std::cout << '\n';
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4 && argc != 5)
            throw std::invalid_argument("usage: chains width margin max-r [tick-cap]");
        const int n = std::stoi(argv[1]), b = std::stoi(argv[2]);
        const int ceiling = std::stoi(argv[3]);
        const Time cap = argc == 5 ? std::stoull(argv[4]) : UINT64_MAX;
        if (n < 2 || n > 256 || b < 1 || b > n / 2 || ceiling < 1 ||
            ceiling > (1 << 29) || !cap)
            throw std::invalid_argument("invalid width, margin, depth or tick cap");
        measure(n, b, ceiling, cap);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
