#pragma once

#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

template <typename F> void parallel_for(std::size_t count, std::size_t threads, F&& f)
{
    if (count == 0) {
        return;
    }

    if (threads == 0) {
        threads = std::thread::hardware_concurrency();
    }
    if (threads > count) {
        threads = count;
    }

    if (threads <= 1) {
        for (std::size_t i = 0; i < count; ++i) {
            f(i);
        }
        return;
    }

    std::atomic<std::size_t> index{0};
    std::mutex error_mutex;
    std::exception_ptr error;

    auto worker = [&]() {
        try {
            for (;;) {
                const std::size_t i = index.fetch_add(1, std::memory_order_relaxed);
                if (i >= count) {
                    return;
                }
                f(i);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(error_mutex);
            if (!error) {
                error = std::current_exception();
            }
        }
    };

    std::vector<std::thread> workers;
    workers.reserve(threads - 1);
    try {
        for (std::size_t t = 1; t < threads; ++t) {
            workers.emplace_back(worker);
        }
    } catch (...) {
        // A joinable thread's destructor terminates the process. Stop assigning
        // work and join those already started before propagating creation failure.
        index.store(count, std::memory_order_relaxed);
        for (auto& worker_thread : workers) {
            worker_thread.join();
        }
        throw;
    }
    worker();
    for (auto& w : workers) {
        w.join();
    }

    if (error) {
        std::rethrow_exception(error);
    }
}
