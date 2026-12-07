#include <array>
#include <atomic>
#include <stdexcept>
#include <string>

#include "core/parallel.h"

int main()
{
    parallel_for(0, 4, [](std::size_t) { throw std::runtime_error("empty loop ran"); });
    for (const std::size_t threads : {0u, 1u, 4u, 100u}) {
        std::array<std::atomic<int>, 32> visits{};
        parallel_for(visits.size(), threads, [&](std::size_t i) { ++visits[i]; });
        for (const auto& visit : visits) {
            if (visit != 1) {
                throw std::runtime_error("parallel_for lost or repeated an index");
            }
        }
        bool caught = false;
        std::atomic<int> active{0};
        try {
            parallel_for(visits.size(), threads, [&](std::size_t i) {
                ++active;
                --active;
                if (i == 3) {
                    throw std::runtime_error("worker failure");
                }
            });
        } catch (const std::runtime_error& error) {
            caught = std::string(error.what()) == "worker failure";
        }
        if (!caught || active != 0) {
            throw std::runtime_error("worker failure did not propagate after joining");
        }
    }
}
