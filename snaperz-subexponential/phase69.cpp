// Exact finite evaluation of the recovered length-69 phase problem.
// Default: the proved 16-cell return formula. --literal: independently
// find every first return by full 69-cell sweeps. Both emit identical JSONL.
// No period or pulse-count value is used to stop either computation.
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>

using State = std::array<int, 69>;

void sweep(State& a, int begin, int end) {
    for (int i = begin; i + 1 < end; ++i) {
        int c = a[i];
        if (c == 1) { a[i] = a[i + 1] + 1; a[i + 1] = 0; }
        else if (c > 1) { --a[i]; ++a[i + 1]; }
    }
}

bool ones(const State& a, int begin, int end) {
    for (int i = begin; i < end; ++i) if (a[i] != 1) return false;
    return true;
}

void check_state(const State& a) {
    int mass = 0;
    for (int i = 0; i < 69; ++i) {
        if (a[i] < 0) throw std::runtime_error("negative coordinate");
        mass += a[i];
        if (mass < i + 1) throw std::runtime_error("invalid Catalan prefix");
    }
    if (mass != 69 || !ones(a, 0, 16))
        throw std::runtime_error("invalid section state");
}

long section_return(State& a, bool literal) {
    long weight = 0;
    if (literal) {
        do {
            sweep(a, 0, 69);
            if (++weight > 519) throw std::runtime_error("return bound exceeded");
        } while (!ones(a, 0, 16));
    } else {
        for (int t = 0; t < 435; ++t) sweep(a, 16, 69);
        int c = a[16];
        if (c < 1 || c > 53) throw std::runtime_error("invalid injection");
        a[16] = 0;
        for (int t = 0; t < 31; ++t) sweep(a, 17, 69);
        for (int t = 0; t < c; ++t) { ++a[16]; sweep(a, 16, 69); }
        weight = 466 + c;
    }
    check_state(a);
    return weight;
}

bool good56(const State& a) {
    for (int i = 0; i < 56; i += 2) {
        int u = a[i], v = a[i + 1];
        if (!(u == 0 ? v % 2 == 0 : (u % 2 == 1 && v % 2 == 1))) return false;
    }
    return true;
}

void emit(int phase, long time, int first_bad, const State& a) {
    std::cout << "{\"phase\":" << phase << ",\"sweeps\":" << time
              << ",\"first_bad_return\":" << first_bad << ",\"state\":[";
    for (int i = 0; i < 69; ++i) std::cout << (i ? "," : "") << a[i];
    std::cout << "]}\n";
}

int main(int argc, char** argv) {
    try {
        if (argc > 2 || (argc == 2 && std::string(argv[1]) != "--literal"))
            throw std::runtime_error("usage: phase69 [--literal]");
        bool literal = argc == 2;
        State start;
        start.fill(1);
        long time = 0;
        for (int j = 0; j < 780; ++j) time += section_return(start, literal);
        emit(-1, time, 0, start);

        State cy;
        cy.fill(1);
        for (int phase = 0; phase < 129; ++phase) {
            State a = start;
            for (int i = 56; i < 69; ++i) a[i] = cy[i];
            check_state(a);
            long weight = 0;
            int first_bad = 0;
            for (int j = 1; j <= 834; ++j) {
                weight += section_return(a, literal);
                if (!good56(a) && first_bad == 0) first_bad = j;
            }
            emit(phase, weight, first_bad, a);
            sweep(cy, 56, 69);
            if (ones(cy, 56, 69) != (phase == 128))
                throw std::runtime_error("unexpected 13-cell period");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
