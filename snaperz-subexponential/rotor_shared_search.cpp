// Exhaust all three-register/one-clock endpoint wirings at total mass 3.
// The template and its scope are specified in round50.md.
// Build: c++ -O3 -std=c++17 rotor_shared_search.cpp -o /tmp/rotor-shared-search

#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int B = 3;
constexpr int N = 3 * B + 1;
constexpr int CLOCK = N - 1;
constexpr std::uint32_t TOTAL = 1u << 24; // eight base-eight digits
using State = std::array<int, 3>;

struct Check { int initial; int expected; };

int encode(const State& state, int phase) {
    int result = phase << CLOCK;
    for (int i = 0; i < 3; ++i) result |= ((1 << state[i]) - 1) << (i * B);
    return result;
}

std::vector<Check> checks() {
    std::vector<Check> result;
    const std::array<State, 5> states = {{{3,0,0}, {2,1,0}, {1,1,1}, {1,2,0}, {2,0,1}}};
    for (const auto& state : states) {
        for (int gate = 0; gate < 2; ++gate) {
            State after = state;
            if (after[gate] == 1) {
                after[gate] += after[gate + 1];
                after[gate + 1] = 0;
            } else if (after[gate] >= 2) {
                --after[gate];
                ++after[gate + 1];
            }
            result.push_back({encode(state, gate), encode(after, 1 - gate)});
        }
    }
    return result;
}

struct Simulator {
    std::array<std::array<int, N>, 2> edges{};
    std::array<std::uint32_t, 1 << (N + 4)> seen{};
    std::uint32_t stamp = 0;

    void configure(std::uint32_t code) {
        const std::array<int, 8> entries = {0, 2, 3, 5, 6, 8, CLOCK, -1};
        for (int cell = 0; cell < 3; ++cell) {
            for (int i = 0; i < B; ++i) {
                const int v = cell * B + i;
                edges[0][v] = i ? v - 1 : entries[(code >> (6 * cell)) & 7u];
                edges[1][v] = i + 1 < B ? v + 1 : entries[(code >> (6 * cell + 3)) & 7u];
            }
        }
        edges[0][CLOCK] = entries[(code >> 18) & 7u];
        edges[1][CLOCK] = entries[(code >> 21) & 7u];
    }

    int invoke(int memory) {
        if (++stamp == 0) { seen.fill(0); stamp = 1; }
        int vertex = CLOCK;
        while (vertex >= 0) {
            const int key = (memory << 4) | vertex;
            if (seen[key] == stamp) return -1; // nontermination
            seen[key] = stamp;
            const int port = (memory >> vertex) & 1;
            memory ^= 1 << vertex;
            vertex = edges[port][vertex];
        }
        return memory;
    }
};

int main(int argc, char** argv) {
    const auto cases = checks();
    Simulator simulator;
    // Single-graph mode allows an independent Python replay of the native code.
    if (argc == 2) {
        const auto code = std::stoul(argv[1]);
        if (code >= TOTAL) throw std::invalid_argument("wiring code exceeds 24 bits");
        simulator.configure(static_cast<std::uint32_t>(code));
        std::cout << '[';
        for (std::size_t i = 0; i < cases.size(); ++i) {
            if (i) std::cout << ',';
            std::cout << simulator.invoke(cases[i].initial);
        }
        std::cout << "]\n";
        return 0;
    }
    std::array<std::uint64_t, 11> survivors{};
    std::vector<std::uint32_t> solutions;
    for (std::uint32_t code = 0; code < TOTAL; ++code) {
        simulator.configure(code);
        ++survivors[0];
        std::size_t passed = 0;
        while (passed < cases.size()
               && simulator.invoke(cases[passed].initial) == cases[passed].expected) {
            ++survivors[++passed];
        }
        if (passed == cases.size()) solutions.push_back(code);
    }
    std::cout << "{\n  \"bound\": 3,\n  \"register_switches\": 9,\n"
              << "  \"clock_switches\": 1,\n  \"auxiliary_switches\": 0,\n"
              << "  \"wirings\": " << TOTAL << ",\n  \"survivors_after_each_check\": [";
    for (std::size_t i = 0; i < survivors.size(); ++i) {
        if (i) std::cout << ", ";
        std::cout << survivors[i];
    }
    std::cout << "],\n  \"solutions\": [";
    for (std::size_t i = 0; i < solutions.size(); ++i) {
        if (i) std::cout << ", ";
        std::cout << solutions[i];
    }
    std::cout << "]\n}\n";
}
