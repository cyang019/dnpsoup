#ifndef DNPSOUP_PROGRESS_H
#define DNPSOUP_PROGRESS_H

#include <cstdint>
#include <string>

/// Light-weight progress reporting for long simulations.
///
/// A unit of work is one crystallite calculation (one orientation at one
/// sweep point). Workers only call tick(): one atomic add and one clock read.
/// At most once per interval, the thread whose tick crosses the interval
/// prints a status line with percentage, elapsed time and ETA.
///
/// The interval defaults to 10 s; set DNPSOUP_PROGRESS_INTERVAL (seconds) to
/// change it, or to 0 to turn the periodic status line off.
namespace dnpsoup::progress {
  /// Starts a report. Only the outermost Scope reports: a Scope opened while
  /// another is active (e.g. calcPowderIntensity inside calcFieldProfile)
  /// does nothing.
  class Scope {
  public:
    Scope(const std::string &task, std::uint64_t total_units,
          std::uint64_t total_points = 0);
    ~Scope();
    Scope(const Scope &) = delete;
    Scope& operator=(const Scope &) = delete;
  private:
    bool m_owner;
    int m_uncaught;
  };

  /// Marks units of work as done. Thread-safe and cheap.
  void tick(std::uint64_t units = 1);

  /// Prints one line for a finished sweep point, e.g.
  /// "[point 3/40] B0 = 9.392 T  enhancement = -12.3 | 7.5% | elapsed ...".
  void point(const std::string &msg);

  /// Counts a NaN crystallite result, reported in the summary.
  void nan();

  /// "h:mm:ss"
  std::string formatDuration(double seconds);
} // namespace dnpsoup::progress

#endif
