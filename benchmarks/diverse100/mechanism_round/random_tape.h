// Diagnostic-only mt19937 raw-word record/playback for the single-worker benchmark.
// Different algorithms may consume these identical per-seed prefixes at different steps.
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
class rng : public boost::mt19937 {
    using base = boost::mt19937;
    result_type initial_;
    std::size_t offset_ = 0;
public:
    explicit rng(result_type seed_value = 5489u) : base(seed_value), initial_(seed_value) {}
    result_type operator()() {
        const auto word = base::operator()();
        const char* record = std::getenv("FD_TAPE_RECORD");
        const char* replay = std::getenv("FD_TAPE_REPLAY");
        if (record) {
            static std::map<result_type, std::unique_ptr<std::ofstream>> outputs;
            auto& stream = outputs[initial_];
            if (!stream) stream.reset(new std::ofstream(std::string(record) + "/" + std::to_string(initial_)));
            if (!(*stream << offset_ << ' ' << word << '\n')) throw std::runtime_error("tape write failed");
        }
        if (replay) {
            static std::map<result_type, std::vector<result_type>> inputs;
            auto& tape = inputs[initial_];
            if (tape.empty()) {
                std::ifstream file(std::string(replay) + "/" + std::to_string(initial_));
                std::size_t i;
                result_type w;
                while (file >> i >> w) {
                    if (i != tape.size()) throw std::runtime_error("non-contiguous random tape");
                    tape.push_back(w);
                }
            }
            if (offset_ >= tape.size() || tape[offset_] != word) throw std::runtime_error("random tape diverged");
            return tape[offset_++];
        }
        ++offset_;
        return word;
    }
};
