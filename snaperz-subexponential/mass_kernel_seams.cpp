// Enumerate the finite inverse Fuss trajectories used by mass_kernel_seams.py.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::uint64_t;

// Positions w_j of ranks, 0 <= w_j <= 2j. Invert one output run
// at a time, keeping the previous output position for the next run test.
static void orbit(const std::string& word) {
    const int n = static_cast<int>(word.size());
    std::vector<int> w(n);
    std::vector<bool> unseen(n);
    int count = 0;
    for (int j = 0; j < n; ++j) {
        w[j] = 2*j - (word[j]-'0');
        if (j && w[j] == 2*j) {
            unseen[j] = true;
            ++count;
        }
    }

    Clock active = count ? 0 : 1, leak = 0, period = 0;
    std::string events;
    for (Clock g = 2; ; ++g) {
        if (!g) throw std::overflow_error("finite orbit clock overflow");
        int a = 0, previous = 0;
        bool saturated = true, returned = true;
        for (int c = 1; c <= n; ++c) {
            if (c < n && w[c] == previous) continue;
            previous = c < n ? w[c] : 2*n;
            const int z = previous - (c < n && previous <= w[a]+2*(c-a));
            for (int j = a+1; j <= c && j < n; ++j) {
                w[j] = j == c ? z : std::min(w[a]+2*(j-a), z);
                if (w[j] != 2*j) {
                    if (w[j] != w[j-1]) saturated = false;
                    if (count && unseen[j]) {
                        unseen[j] = false;
                        if (!--count) active = g;
                    }
                }
                if (w[j] != 2*j-(word[j]-'0')) returned = false;
            }
            a = c;
        }
        if (w.back() == 2*(n-1)) {
            // The first complete activation cannot take place on a leak.
            if (active == g) active = 0;
            leak = g;
            break;
        }
        if (returned) {
            period = g-1;
            break;
        }
        if (saturated) {
            events += " " + std::to_string(g) + " ";
            for (int j = 0; j < n; ++j)
                events += w[j] == 2*j ? '1' : '0';
        }
    }
    std::cout << word << ' ' << active << ' ' << leak << ' '
              << period << events << '\n';
}

static void enumerate(std::string& word, int k) {
    if (word.size() >= 2) orbit(word);
    if (static_cast<int>(word.size()) == k) return;
    for (char b : {'0', '1'}) {
        word.push_back(b);
        enumerate(word, k);
        word.pop_back();
    }
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const int k = std::stoi(argv[1]);
    if (k < 2) return 1;
    std::string word = "0";
    std::cout << k << '\n';
    enumerate(word, k);
}
