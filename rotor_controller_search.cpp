// A bounded search with one persistent auxiliary switch in addition to
// the three cyclic path registers and the gate clock. Lazy assignment
// skips all completions of a partial wiring that already fails a check.

#include <array>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int B = 3, CLOCK = 9, AUX = 10, N = 11;
constexpr int PORTS = 10, CHOICES = 9;
using State = std::array<int, 3>;
const std::array<State, 10> states = {{{3,0,0}, {2,1,0}, {2,1,0}, {1,2,0},
    {1,1,1}, {2,0,1}, {2,0,1}, {1,1,1}, {1,2,0}, {3,0,0}}};
const std::array<int, 10> auxiliary = {0,0,0,0,0,1,1,1,1,0};

int encode(int t) {
    int memory = ((t & 1) << CLOCK) | (auxiliary[t] << AUX);
    for (int i = 0; i < 3; ++i) memory |= ((1 << states[t][i]) - 1) << (i * B);
    return memory;
}

struct Search {
    std::array<int, PORTS> routing;
    std::array<std::uint32_t, 1 << (N + 4)> seen{};
    std::array<std::uint64_t, PORTS + 1> powers{};
    std::array<std::uint64_t, 11> failures{};
    std::vector<std::array<int, PORTS>> examples;
    std::uint32_t stamp = 0;
    std::uint64_t nodes = 0, complete_solutions = 0;

    Search() {
        routing.fill(-1); powers[0] = 1;
        for (int i = 1; i <= PORTS; ++i) powers[i] = powers[i-1] * CHOICES;
    }

    // Return memory on exit, -1 for a loop, or -2-port for an unknown port.
    int invoke_memory(int memory) {
        const std::array<int, CHOICES> entries = {0,2,3,5,6,8,CLOCK,AUX,-1};
        if (++stamp == 0) { seen.fill(0); stamp = 1; }
        int vertex = CLOCK;
        while (vertex >= 0) {
            const int key = (memory << 4) | vertex;
            if (seen[key] == stamp) return -1;
            seen[key] = stamp;
            const int bit = (memory >> vertex) & 1;
            memory ^= 1 << vertex;
            int port = -1;
            if (vertex == CLOCK) port = 6 + bit;
            else if (vertex == AUX) port = 8 + bit;
            else {
                const int cell = vertex / B, offset = vertex % B;
                if (bit == 0 && offset == 0) port = 2 * cell;
                else if (bit == 1 && offset == B - 1) port = 2 * cell + 1;
            }
            if (port >= 0) {
                if (routing[port] < 0) return -2 - port;
                vertex = entries[routing[port]];
            } else vertex += bit ? 1 : -1;
        }
        return memory;
    }

    // Return the first unknown wiring port, or -1 on failure, -2 on success.
    int evaluate(int& failed_case) {
        for (int t = 0; t < 10; ++t) {
            failed_case = t;
            const int memory = invoke_memory(encode(t));
            if (memory < -1) return -2 - memory;
            if (memory != encode((t + 1) % 10)) return -1;
        }
        return -2;
    }

    void visit(int assigned) {
        ++nodes;
        int failed_case = 0;
        const int result = evaluate(failed_case);
        if (result == -1) {
            failures[failed_case] += powers[PORTS - assigned];
        } else if (result == -2) {
            complete_solutions += powers[PORTS - assigned];
            if (examples.size() < 10) examples.push_back(routing);
        } else {
            for (int dest = 0; dest < CHOICES; ++dest) {
                routing[result] = dest;
                visit(assigned + 1);
            }
            routing[result] = -1;
        }
    }
};

int main(int argc, char** argv) {
    Search search;
    int fixed = 0;
    if (argc == 2) {
        auto code = std::stoull(argv[1]);
        if (code >= search.powers[PORTS]) throw std::invalid_argument("wiring code too large");
        for (int i = 0; i < PORTS; ++i) { search.routing[i] = code % 9; code /= 9; }
        std::cout << '[';
        for (int t = 0; t < 10; ++t) {
            if (t) std::cout << ',';
            std::cout << search.invoke_memory(encode(t));
        }
        std::cout << "]\n";
        return 0;
    }
    if (argc == 3 && std::string(argv[1]) == "--prefix") {
        std::istringstream stream(argv[2]);
        std::string part;
        while (std::getline(stream, part, ',')) {
            const int value = std::stoi(part);
            if (fixed == PORTS || value < 0 || value >= CHOICES)
                throw std::invalid_argument("invalid fixed routing prefix");
            search.routing[fixed++] = value;
        }
    } else if (argc != 1) throw std::invalid_argument("expected code or --prefix labels");
    search.visit(fixed);
    std::cout << "{\n  \"bound\": 3,\n  \"register_switches\": 9,\n"
              << "  \"clock_switches\": 1,\n  \"auxiliary_switches\": 1,\n"
              << "  \"auxiliary_boundary_bits\": [0,0,0,0,0,1,1,1,1,0],\n"
              << "  \"wirings\": " << search.powers[PORTS - fixed]
              << ",\n  \"partial_assignments_examined\": " << search.nodes
              << ",\n  \"failures_by_first_failed_boundary\": [";
    for (int i = 0; i < 10; ++i) {
        if (i) std::cout << ", ";
        std::cout << search.failures[i];
    }
    std::cout << "],\n  \"solutions\": " << search.complete_solutions
              << ",\n  \"example_partial_wirings\": [";
    for (std::size_t i = 0; i < search.examples.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << '[';
        for (int j = 0; j < PORTS; ++j) {
            if (j) std::cout << ',';
            std::cout << search.examples[i][j];
        }
        std::cout << ']';
    }
    std::cout << "]\n}\n";
}
