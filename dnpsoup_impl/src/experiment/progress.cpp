#include "dnpsoup_core/experiment/progress.h"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <mutex>
#include <sstream>

namespace dnpsoup::progress {
  namespace {
    using Clock = std::chrono::steady_clock;

    std::mutex g_mu;  ///< guards the fields below that are not atomic, and printing
    std::atomic<bool> g_active{false};
    std::atomic<std::uint64_t> g_done{0};
    std::atomic<std::uint64_t> g_nan{0};
    std::atomic<Clock::rep> g_next_print{0};
    Clock::rep g_interval = 0;
    Clock::time_point g_start;
    std::string g_task;
    std::uint64_t g_total = 0;
    std::uint64_t g_points_total = 0;
    std::uint64_t g_points_done = 0;

    double intervalSeconds()
    {
      double seconds = 10.0;
      if(const char *env = std::getenv("DNPSOUP_PROGRESS_INTERVAL")) {
        char *end = nullptr;
        const double val = std::strtod(env, &end);
        if(end != env && val >= 0.0) seconds = val;
      }
      return seconds;
    }

    double elapsedSeconds()
    {
      return std::chrono::duration<double>(Clock::now() - g_start).count();
    }

    /// "12.3% | elapsed 0:42:10 | ETA ~7:01:00"; caller holds g_mu.
    std::string statusLocked()
    {
      const std::uint64_t done = g_done.load(std::memory_order_relaxed);
      const double elapsed = elapsedSeconds();
      std::ostringstream oss;
      oss.setf(std::ios::fixed);
      oss.precision(1);
      if(g_total > 0) {
        oss << 100.0 * static_cast<double>(done) / static_cast<double>(g_total) << "% | ";
      }
      oss << "elapsed " << formatDuration(elapsed);
      if(g_total > 0 && done > 0 && done < g_total) {
        const double eta = elapsed * static_cast<double>(g_total - done) / static_cast<double>(done);
        oss << " | ETA ~" << formatDuration(eta);
      }
      return oss.str();
    }
  } // anonymous namespace

  std::string formatDuration(double seconds)
  {
    if(seconds < 0.0) seconds = 0.0;
    const auto total = static_cast<unsigned long long>(seconds + 0.5);
    char buf[48];
    std::snprintf(buf, sizeof(buf), "%llu:%02llu:%02llu",
        total / 3600, (total / 60) % 60, total % 60);
    return buf;
  }

  Scope::Scope(const std::string &task, std::uint64_t total_units, std::uint64_t total_points)
    : m_owner(false), m_uncaught(std::uncaught_exceptions())
  {
    std::lock_guard<std::mutex> lk(g_mu);
    if(g_active.load(std::memory_order_relaxed)) return;
    m_owner = true;
    g_task = task;
    g_total = total_units;
    g_points_total = total_points;
    g_points_done = 0;
    g_done.store(0, std::memory_order_relaxed);
    g_nan.store(0, std::memory_order_relaxed);
    g_start = Clock::now();
    const double interval = intervalSeconds();
    g_interval = std::chrono::duration_cast<Clock::duration>(
        std::chrono::duration<double>(interval)).count();
    g_next_print.store(g_start.time_since_epoch().count() + g_interval, std::memory_order_relaxed);

    std::cout << "[" << g_task << "] " << g_total << " crystallite calculation(s)";
    if(g_points_total > 0) std::cout << " over " << g_points_total << " point(s)";
    if(g_interval > 0) std::cout << ", status every " << interval << " s";
    std::cout << "." << std::endl;
    g_active.store(true, std::memory_order_release);
  }

  Scope::~Scope()
  {
    if(!m_owner) return;
    std::lock_guard<std::mutex> lk(g_mu);
    g_active.store(false, std::memory_order_release);
    const double elapsed = elapsedSeconds();
    const bool failed = std::uncaught_exceptions() > m_uncaught;
    std::cout << "[" << g_task << "] " << (failed ? "stopped" : "done")
              << " after " << formatDuration(elapsed);
    if(failed) {
      std::cout << " (" << g_done.load() << "/" << g_total << " crystallite calculation(s))";
    }
    if(g_points_done > 0) {
      std::cout << ", " << g_points_done << " point(s), "
                << formatDuration(elapsed / static_cast<double>(g_points_done)) << " per point";
    }
    std::cout << ".";
    if(const auto n = g_nan.load(); n > 0) {
      std::cout << " " << n << " crystallite result(s) were NaN.";
    }
    std::cout << std::endl;
  }

  void tick(std::uint64_t units)
  {
    if(!g_active.load(std::memory_order_acquire)) return;
    g_done.fetch_add(units, std::memory_order_relaxed);
    if(g_interval <= 0) return;
    const auto now = Clock::now().time_since_epoch().count();
    auto next = g_next_print.load(std::memory_order_relaxed);
    if(now < next) return;
    // only the thread that moves the deadline prints
    if(!g_next_print.compare_exchange_strong(next, now + g_interval)) return;
    std::lock_guard<std::mutex> lk(g_mu);
    if(!g_active.load(std::memory_order_relaxed)) return;
    std::cout << "  " << g_done.load(std::memory_order_relaxed) << "/" << g_total
              << " | " << statusLocked() << std::endl;
  }

  void point(const std::string &msg)
  {
    std::lock_guard<std::mutex> lk(g_mu);
    if(!g_active.load(std::memory_order_relaxed)) {
      std::cout << msg << std::endl;
      return;
    }
    ++g_points_done;
    std::cout << "[point " << g_points_done;
    if(g_points_total > 0) std::cout << "/" << g_points_total;
    std::cout << "] " << msg << " | " << statusLocked() << std::endl;
    // a point line already shows the status: push the next periodic one back
    if(g_interval > 0) {
      g_next_print.store(Clock::now().time_since_epoch().count() + g_interval,
          std::memory_order_relaxed);
    }
  }

  void nan()
  {
    g_nan.fetch_add(1, std::memory_order_relaxed);
  }
} // namespace dnpsoup::progress
