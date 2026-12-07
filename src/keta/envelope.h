#pragma once
#include "keta/statics.h"

namespace keta {

struct StationSrc {
  std::array<unsigned, 6> forces{};
  std::array<unsigned, 3> defl{};
  std::array<unsigned, 3> rot{};
};
struct BarSrc {
  std::array<unsigned, 12> end{};
  std::vector<StationSrc> stations;
};
using ShellSrc = std::array<unsigned, 12>;

struct EnvelopeBound {
  CaseResult value;
  std::vector<std::array<unsigned, 6>> disp_src;
  std::vector<std::array<unsigned, 6>> reaction_src;
  std::vector<BarSrc> bar_src;
  std::vector<ShellSrc> shell_src;
};
struct Envelope {
  EnvelopeBound lo, hi;
};

Envelope envelope(const std::vector<const CaseResult*>& sources);

struct FactoredSource {
  const CaseResult* result = nullptr;
  double c_min = 1.0, c_max = 1.0;
};
Envelope envelope_factored(const std::vector<FactoredSource>& sources);

struct Privileged {
  enum class What { StationForce, Reaction, Displacement };
  What what = What::StationForce;
  Id bar = 0;
  std::size_t station = 0;
  int comp = 0;
  Id node = 0;
};
struct Concomitant {
  double max = 0, min = 0;
  std::size_t src_max = 0, src_min = 0;
  const CaseResult* state_max = nullptr;
  const CaseResult* state_min = nullptr;
};
Concomitant envelope_concomitant(const std::vector<const CaseResult*>& sources,
                                 const Privileged& p);

}
