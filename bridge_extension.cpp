// Test a specified canonical bridge at varying lengths without a period input.
// Both modes construct 780 section returns, then another 834 section returns.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using State = std::vector<int>;

void sweep(State& a, int begin) {
    for (int i = begin; i + 1 < static_cast<int>(a.size()); ++i) {
        if (a[i] == 1) { a[i] = a[i + 1] + 1; a[i + 1] = 0; }
        else if (a[i] > 1) { --a[i]; ++a[i + 1]; }
    }
}

bool section(const State& a) {
    for (int i = 0; i < 16; ++i) if (a[i] != 1) return false;
    return true;
}

void check(const State& a) {
    int mass = 0;
    for (int i = 0; i < static_cast<int>(a.size()); ++i) {
        if (a[i] < 0) throw std::runtime_error("negative coordinate");
        mass += a[i];
        if (mass < i + 1) throw std::runtime_error("invalid Catalan prefix");
    }
    if (mass != static_cast<int>(a.size()) || !section(a))
        throw std::runtime_error("invalid section state");
}

int section_return(State& a, bool literal) {
    const int r = static_cast<int>(a.size()) - 16;
    int weight = 0;
    if (literal) {
        do {
            sweep(a, 0);
            if (++weight > 466 + r) throw std::runtime_error("return bound exceeded");
        } while (!section(a));
    } else {
        for (int t = 0; t < 435; ++t) sweep(a, 16);
        const int c = a[16];
        if (c < 1 || c > r) throw std::runtime_error("invalid injection");
        a[16] = 0;
        for (int t = 0; t < 31; ++t) sweep(a, 17);
        for (int t = 0; t < c; ++t) { ++a[16]; sweep(a, 16); }
        weight = 466 + c;
    }
    check(a);
    return weight;
}

void emit_state(const State& a) {
    std::cout << '[';
    for (std::size_t i = 0; i < a.size(); ++i) std::cout << (i ? "," : "") << a[i];
    std::cout << ']';
}

int main(int argc, char** argv) {
    try {
        if (argc != 3 && argc != 4)
            throw std::runtime_error("usage: bridge_extension FIRST LAST [--literal]");
        const int first = std::stoi(argv[1]), last = std::stoi(argv[2]);
        const bool literal = argc == 4;
        if (first < 57 || last < first || last > 512 ||
            (literal && std::string(argv[3]) != "--literal"))
            throw std::runtime_error("require 57 <= FIRST <= LAST <= 512");
        for (int n = first; n <= last; ++n) {
            State a(n, 1);
            std::int64_t before = 0, middle = 0;
            for (int j = 0; j < 780; ++j) before += section_return(a, literal);
            const State checkpoint = a;
            for (int j = 0; j < 834; ++j) middle += section_return(a, literal);
            std::cout << "{\"length\":" << n << ",\"checkpoint_sweeps\":" << before
                      << ",\"bridge_sweeps\":" << middle << ",\"checkpoint\":";
            emit_state(checkpoint);
            std::cout << ",\"endpoint\":";
            emit_state(a);
            std::cout << "}\n";
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
