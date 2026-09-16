// Exhaust the endpoint-wiring template with a continuous token, two gate
// milestones, and one scratch switch. Scratch values are never prescribed.
// Branch only when the actual walk first needs an unassigned outgoing port.

#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

constexpr int B = 3, Q0 = 9, Q1 = 10, AUX = 11, N = 12;
constexpr int PORTS = 12, CHOICES = 9, CHECKS = 40;
using State = std::array<int, 3>;
const std::array<State, 10> states = {{{3,0,0}, {2,1,0}, {2,1,0}, {1,2,0},
    {1,1,1}, {2,0,1}, {2,0,1}, {1,1,1}, {1,2,0}, {3,0,0}}};
const std::array<int, CHOICES> entries = {0,2,3,5,6,8,Q0,Q1,AUX};

int expected(int t) {
    int memory = ((((t + 1) / 2) & 1) << Q0) | (((t / 2) & 1) << Q1);
    for (int i = 0; i < 3; ++i) memory |= ((1 << states[t % 10][i]) - 1) << (i * B);
    return memory;
}

struct BudgetExpired {};

struct Search {
    std::array<int, PORTS> routing;
    std::array<std::uint8_t, 1 << (N + 4)> seen{};
    std::vector<std::pair<int, std::uint8_t>> trail;
    std::array<std::uint64_t, PORTS + 1> powers{};
    std::array<std::uint64_t, CHECKS> failures{};
    std::vector<std::array<int, PORTS>> examples;
    std::ofstream fifth_failures;
    std::uint64_t nodes = 0, steps = 0, solutions = 0;
    std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();
    double seconds_limit = 0, last_report = 0;

    Search() {
        routing.fill(-1); powers[0] = 1;
        for (int i = 1; i <= PORTS; ++i) powers[i] = powers[i-1] * CHOICES;
    }

    double elapsed() const {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    }

    std::uint64_t covered() const {
        auto total = solutions;
        for (auto count : failures) total += count;
        return total;
    }

    void restore(std::size_t size) {
        while (trail.size() > size) {
            auto [key, old] = trail.back();
            seen[key] = old;
            trail.pop_back();
        }
    }

    void visit(int assigned, int t, int vertex, int memory, bool departing) {
        ++nodes;
        if ((nodes & 65535) == 0) {
            const double elapsed_seconds = elapsed();
            if (elapsed_seconds - last_report >= 10) {
                std::cerr << "seconds=" << elapsed_seconds << " partial_nodes=" << nodes
                          << " covered=" << covered() << " solutions=" << solutions << '\n';
                last_report = elapsed_seconds;
            }
            if (seconds_limit > 0 && elapsed_seconds >= seconds_limit) throw BudgetExpired{};
        }
        const auto saved = trail.size();
        while (true) {
            if (!departing && (vertex == Q0 || vertex == Q1)) {
                if (vertex != Q0 + ((t + 1) & 1) || (memory & 2047) != expected(t + 1)) {
                    if (t == 4 && fifth_failures.is_open()) {
                        fifth_failures << '[';
                        for (int i = 0; i < PORTS; ++i) {
                            if (i) fifth_failures << ',';
                            fifth_failures << routing[i];
                        }
                        fifth_failures << "]\n";
                    }
                    failures[t] += powers[PORTS - assigned];
                    restore(saved);
                    return;
                }
                if (++t == CHECKS) {
                    solutions += powers[PORTS - assigned];
                    if (examples.size() < 10) examples.push_back(routing);
                    restore(saved);
                    return;
                }
            }
            departing = false;
            const int key = (memory << 4) | vertex;
            if (seen[key] == t + 1) {
                if (t == 4 && fifth_failures.is_open()) {
                    fifth_failures << '[';
                    for (int i = 0; i < PORTS; ++i) {
                        if (i) fifth_failures << ',';
                        fifth_failures << routing[i];
                    }
                    fifth_failures << "]\n";
                }
                failures[t] += powers[PORTS - assigned];
                restore(saved);
                return;
            }
            trail.emplace_back(key, seen[key]);
            seen[key] = static_cast<std::uint8_t>(t + 1);
            ++steps;
            const int bit = (memory >> vertex) & 1;
            memory ^= 1 << vertex;
            int port = -1;
            if (vertex >= Q0) port = 6 + 2 * (vertex - Q0) + bit;
            else {
                const int cell = vertex / B, offset = vertex % B;
                if (bit == 0 && offset == 0) port = 2 * cell;
                else if (bit == 1 && offset == B - 1) port = 2 * cell + 1;
            }
            if (port < 0) {
                vertex += bit ? 1 : -1;
            } else if (routing[port] >= 0) {
                vertex = entries[routing[port]];
            } else {
                for (int dest = 0; dest < CHOICES; ++dest) {
                    routing[port] = dest;
                    visit(assigned + 1, t, entries[dest], memory, false);
                }
                routing[port] = -1;
                restore(saved);
                return;
            }
        }
    }
};

int main(int argc, char** argv) {
    Search search;
    int fixed = 0;
    for (int arg = 1; arg < argc; ++arg) {
        const std::string option = argv[arg];
        if (arg + 1 == argc) throw std::invalid_argument("option needs a value");
        const std::string value = argv[++arg];
        if (option == "--seconds") {
            search.seconds_limit = std::stod(value);
            if (search.seconds_limit <= 0) throw std::invalid_argument("positive seconds required");
        } else if (option == "--export-fifth") {
            search.fifth_failures.open(value);
            if (!search.fifth_failures) throw std::invalid_argument("cannot open export file");
        } else if (option == "--prefix") {
            if (fixed) throw std::invalid_argument("only one wiring constraint allowed");
            std::istringstream stream(value);
            std::string part;
            while (std::getline(stream, part, ',')) {
                const int dest = std::stoi(part);
                if (fixed == PORTS || dest < 0 || dest >= CHOICES)
                    throw std::invalid_argument("invalid fixed prefix");
                search.routing[fixed++] = dest;
            }
        } else if (option == "--code") {
            if (fixed) throw std::invalid_argument("only one wiring constraint allowed");
            auto code = std::stoull(value);
            if (code >= search.powers[PORTS]) throw std::invalid_argument("code too large");
            for (int i = 0; i < PORTS; ++i) { search.routing[i] = code % CHOICES; code /= CHOICES; }
            fixed = PORTS;
        } else throw std::invalid_argument("expected --code, --prefix, --seconds, or --export-fifth");
    }
    bool completed = true;
    try { search.visit(fixed, 0, Q0, expected(0), true); }
    catch (BudgetExpired&) { completed = false; }
    const auto total = search.powers[PORTS - fixed];
    if (completed && search.covered() != total) throw std::logic_error("incomplete accounting");
    std::cout << "{\n  \"bound\": 3,\n  \"register_switches\": 9,\n"
              << "  \"milestone_switches\": 2,\n  \"auxiliary_switches\": 1,\n"
              << "  \"auxiliary_boundary_values\": \"unconstrained\",\n"
              << "  \"consecutive_gate_checks\": " << CHECKS
              << ",\n  \"completed\": " << (completed ? "true" : "false")
              << ",\n  \"wirings\": " << total
              << ",\n  \"covered_wirings\": " << search.covered()
              << ",\n  \"partial_assignments_examined\": " << search.nodes
              << ",\n  \"walk_steps\": " << search.steps
              << ",\n  \"elapsed_seconds\": " << search.elapsed()
              << ",\n  \"failures_by_first_failed_boundary\": [";
    for (int t = 0; t < CHECKS; ++t) {
        if (t) std::cout << ", ";
        std::cout << search.failures[t];
    }
    std::cout << "],\n  \"solutions\": " << search.solutions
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
