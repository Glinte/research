// Lower-bound every packed period at or above one width by eroding its
// all-one prefix. See carry-return-layers.md for the excluded offsets.
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

using Tick = std::int64_t;

template<class T>
static bool positive(std::string_view input, T &out) {
    const auto end = input.data() + input.size();
    const auto result = std::from_chars(input.data(), end, out);
    return result.ec == std::errc{} && result.ptr == end && out > 0;
}

int main(int argc, char **argv) {
    int b;
    Tick cap;
    if (argc != 3 || !positive(argv[1], b) || b < 5 || b > 1000000 ||
        !positive(argv[2], cap) ||
        cap > (std::numeric_limits<Tick>::max() - b - 2) / 2) {
        std::cerr << "usage: carry_return_layers width>=5 positive-tick-cap\n";
        return 2;
    }

    std::vector<int> row(b, 1);
    std::vector<unsigned char> excluded(b);
    int offset = 0, width = b;
    Tick ticks = 0, candidate = 2;
    // At sweep s, offset represents h=2s. A move of rank i excludes
    // h=2s+i-2. The largest displacement is b-2, so no live bits alias.
    auto move = [&](int rank) {
        int pos = offset + rank - 2;
        if (pos >= b) pos -= b;
        excluded[pos] = 1;
    };
    auto consume = [&]() {
        if (candidate >= 4 && !excluded[offset]) return false;
        excluded[offset] = 0;
        if (++offset == b) offset = 0;
        ++candidate;
        return true;
    };

    bool covered = true;
    while (width && ticks < cap && covered) {
        ++ticks;
        int a = row[0], left = 0;
        for (int j = 0; j + 1 < width; ++j) {
            const int next = row[j+1];
            if (!a) {
                row[j] = 0;
                a = next;
            } else if (a == 1) {
                for (int r = 2; r <= next + 1; ++r) move(left + r);
                row[j] = 1 + next;
                left += 1 + next;
                a = 0;
            } else {
                move(left + a);
                row[j] = a - 1;
                left += a - 1;
                a = next + 1;
            }
        }
        row[width-1] = a;
        if (a) --width;
        covered = consume() && consume();
    }
    // Pending exclusions from the higher ranks can extend beyond 2*ticks+1.
    if (covered) while (consume()) {}
    std::cout << "{\"width\":" << b << ",\"ticks\":" << ticks
              << ",\"remaining\":" << width << ",\"first_unexcluded\":" << candidate
              << ",\"period_minus_n_lower_bound\":" << candidate-1 << "}\n";
}
