// Measure a finite all-ones trajectory. wall_window.py repeats whole columns.
#include <charconv>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <vector>

using U = std::uint64_t;
using Width = std::uint32_t;

struct Gate {
    U pulls = 0, mass = 0, pushes = 0;
};

static bool parse(std::string_view s, Width& value) {
    auto end = s.data()+s.size();
    auto r = std::from_chars(s.data(), end, value);
    return r.ec == std::errc{} && r.ptr == end;
}

int main(int argc, char **argv) {
    Width n, steps;
    if (argc != 3 || !parse(argv[1], n) || !n || !parse(argv[2], steps)) {
        std::cerr << "usage: wall_window width steps\n";
        return 2;
    }
    std::vector<Width> x(n, 1);
    std::vector<Gate> gates(n);
    U visits = 0;
    for (Width t=0; t<steps; ++t) {
        Width carry = x[0];
        for (Width h=1; h<n; ++h) {
            Width z = x[h];
            if (carry == 1) {
                gates[h].pulls += z != 0;
                gates[h].mass += z;
                x[h-1] = z+1;
                carry = 0;
            } else if (carry) {
                ++gates[h].pushes;
                x[h-1] = carry-1;
                carry = z+1;
            } else {
                x[h-1] = 0;
                carry = z;
            }
        }
        visits += carry;
        x[n-1] = carry;
    }
    std::cout << visits << '\n';
    for (Width h=0; h<n; ++h) {
        const auto& g = gates[h];
        std::cout << x[h] << ' ' << g.pulls << ' ' << g.mass << ' ' << g.pushes << '\n';
    }
}
