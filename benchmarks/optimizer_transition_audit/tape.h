// Retrospective MC observer/intervention, only used by single-CPU diagnostic builds.
#pragma once
#include "random.h"
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

namespace transition_audit {
struct phase_counts {
    unsigned mutation, acceptance;
    rng::result_type mutation_word, acceptance_word;
};

inline rng::result_type peek(rng generator) { return generator(); }

// Compute the exact distance between two real engine states without changing either.
inline unsigned distance(rng cursor, const rng& end) {
    unsigned count = 0;
    while (cursor != end) {
        VINA_CHECK(count < 100000);
        cursor();
        ++count;
    }
    return count;
}

class tape {
    std::string mode;
    std::vector<phase_counts> steps;
    std::ofstream output;
    rng cursor, origin;
    rng::result_type mutation_word, acceptance_word;
    unsigned mutation_draws = 0;
public:
    explicit tape(const rng& initial) : cursor(initial), origin(initial) {
        static unsigned worker = 0; // diagnostic harness launches one CPU, one ligand per process
        const char* prefix = std::getenv("FD_TRANSITION_TAPE");
        const char* operation = std::getenv("FD_TRANSITION_MODE");
        VINA_CHECK(prefix && operation);
        mode = operation;
        const std::string path = std::string(prefix) + "." + std::to_string(++worker);
        if (mode == "record") {
            output.open(path);
            VINA_CHECK(output.is_open());
        } else {
            VINA_CHECK(mode == "count" || mode == "schedule");
            std::ifstream input(path);
            phase_counts entry;
            while (input >> entry.mutation >> entry.acceptance >> entry.mutation_word >> entry.acceptance_word)
                steps.push_back(entry);
            VINA_CHECK(input.eof() && !steps.empty());
        }
    }
    bool active(unsigned step, bool native_budget_exhausted) const {
        return mode == "record" ? !native_budget_exhausted : step < steps.size();
    }
    void before_mutation(unsigned step, rng& generator) {
        if (mode == "schedule") {
            VINA_CHECK(peek(cursor) == steps[step].mutation_word);
            generator = cursor;
            cursor.discard(steps[step].mutation);
        } else if (mode == "record") {
            origin = generator;
            mutation_word = peek(origin);
        }
    }
    void before_acceptance(unsigned step, rng& generator) {
        if (mode == "schedule") {
            VINA_CHECK(peek(cursor) == steps[step].acceptance_word);
            generator = cursor;
            cursor.discard(steps[step].acceptance);
        } else if (mode == "record") {
            mutation_draws = distance(origin, generator);
            origin = generator;
            acceptance_word = peek(origin);
        }
    }
    void after_acceptance(const rng& generator) {
        if (mode == "record")
            output << mutation_draws << ' ' << distance(origin, generator) << ' '
                   << mutation_word << ' ' << acceptance_word << '\n';
    }
};
}
