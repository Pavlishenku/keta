#pragma once
#include <functional>
#include <optional>
#include <string>

#include "keta/cancel.h"
#include "keta/core.h"

namespace keta {

class Cancelled : public Error {
 public:
  Cancelled() : Error("analysis cancelled") {}
};

struct SolveHooks {
  std::optional<CancelToken> cancel;
  std::function<void(double frac, const std::string& phase)> progress;

  void check() const {
    if (cancel && cancel->is_cancelled()) throw Cancelled();
  }
  void report(double frac, const std::string& phase) const {
    if (progress) progress(frac < 0 ? 0.0 : frac > 1 ? 1.0 : frac, phase);
  }
};

inline void hooks_check(const SolveHooks* h) {
  if (h) h->check();
}
inline void hooks_report(const SolveHooks* h, double frac, const std::string& phase) {
  if (h) h->report(frac, phase);
}

}
