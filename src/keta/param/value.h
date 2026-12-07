#pragma once
#include <array>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <variant>
#include <vector>

#include "keta/cable.h"
#include "keta/dynamics.h"
#include "keta/eigsolve.h"
#include "keta/envelope.h"
#include "keta/influence.h"
#include "keta/model.h"
#include "keta/nonlinear.h"
#include "keta/phasing.h"
#include "keta/section_stress.h"
#include "keta/statics.h"

namespace keta::param {

struct Point {
  Vec3 p = Vec3::Zero();
  friend bool operator==(const Point& a, const Point& b) { return a.p == b.p; }
};
struct Vector {
  Vec3 v = Vec3::Zero();
  friend bool operator==(const Vector& a, const Vector& b) { return a.v == b.v; }
};
struct Line {
  Vec3 a = Vec3::Zero(), b = Vec3::Zero();
  double length() const { return (b - a).norm(); }
  friend bool operator==(const Line& x, const Line& y) { return x.a == y.a && x.b == y.b; }
};

bool materials_equal(const Material& a, const Material& b);
bool sections_equal(const Section& a, const Section& b);

struct MaterialSpec {
  Material m;
  friend bool operator==(const MaterialSpec& a, const MaterialSpec& b) { return materials_equal(a.m, b.m); }
};

struct SectionSpec {
  Section s;
  friend bool operator==(const SectionSpec& a, const SectionSpec& b) { return sections_equal(a.s, b.s); }
};

struct BeamSpec {
  Line line;
  SectionSpec section;
  MaterialSpec material;
  bool truss = false;
  Releases releases{};
  double roll = 0.0;
  std::optional<Vec3> ecc;
  friend bool operator==(const BeamSpec& a, const BeamSpec& b) {
    return a.line == b.line && a.section == b.section && a.material == b.material &&
           a.truss == b.truss && a.releases == b.releases && a.roll == b.roll && a.ecc == b.ecc;
  }
};

struct SupportSpec {
  Vec3 point = Vec3::Zero();
  std::array<bool, 6> blocked{true, true, true, true, true, true};
  std::array<std::optional<double>, 6> springs{};
  std::optional<Line> line;
  friend bool operator==(const SupportSpec& a, const SupportSpec& b) {
    return a.point == b.point && a.blocked == b.blocked && a.springs == b.springs && a.line == b.line;
  }
};

struct PointMassSpec {
  Vec3 point = Vec3::Zero();
  double mass = 0.0;
  Vec3 inertia = Vec3::Zero();
  friend bool operator==(const PointMassSpec& a, const PointMassSpec& b) {
    return a.point == b.point && a.mass == b.mass && a.inertia == b.inertia;
  }
};

struct FoundationSpec {
  std::vector<Line> lines;
  double kfx = 0, kfy = 0, kfz = 0, kmx = 0;
  friend bool operator==(const FoundationSpec&, const FoundationSpec&) = default;
};

struct NodalLoad {
  Vec3 point = Vec3::Zero();
  Vec3 F = Vec3::Zero(), M = Vec3::Zero();
  friend bool operator==(const NodalLoad& a, const NodalLoad& b) {
    return a.point == b.point && a.F == b.F && a.M == b.M;
  }
};
struct UdlLoad {
  std::vector<Line> lines;
  Vec3 w = Vec3::Zero();
  LoadFrame frame = LoadFrame::Global;
  friend bool operator==(const UdlLoad& a, const UdlLoad& b) {
    return a.lines == b.lines && a.w == b.w && a.frame == b.frame;
  }
};
struct GravityLoad {
  Vec3 g = Vec3(0, 0, -kGravity);
  friend bool operator==(const GravityLoad& a, const GravityLoad& b) { return a.g == b.g; }
};
struct LinearLoad {
  std::vector<Line> lines;
  Vec3 w1 = Vec3::Zero(), w2 = Vec3::Zero();
  LoadFrame frame = LoadFrame::Global;
  double x1 = 0.0, x2 = 1.0;
  friend bool operator==(const LinearLoad& a, const LinearLoad& b) {
    return a.lines == b.lines && a.w1 == b.w1 && a.w2 == b.w2 && a.frame == b.frame &&
           a.x1 == b.x1 && a.x2 == b.x2;
  }
};
struct BarPointLoad {
  std::vector<Line> lines;
  double at = 0.5;
  Vec3 F = Vec3::Zero();
  LoadFrame frame = LoadFrame::Global;
  friend bool operator==(const BarPointLoad& a, const BarPointLoad& b) {
    return a.lines == b.lines && a.at == b.at && a.F == b.F && a.frame == b.frame;
  }
};
struct ThermalLoad {
  std::vector<Line> lines;
  double dt = 0, gy = 0, gz = 0;
  friend bool operator==(const ThermalLoad&, const ThermalLoad&) = default;
};
struct SettlementLoad {
  Vec3 point = Vec3::Zero();
  std::array<std::optional<double>, 6> d{};
  friend bool operator==(const SettlementLoad& a, const SettlementLoad& b) {
    return a.point == b.point && a.d == b.d;
  }
};
struct CaseLabel {
  std::string name;
  friend bool operator==(const CaseLabel&, const CaseLabel&) = default;
};

struct SurfacePressureLoad {
  std::vector<Vec3> outline;
  Vec3 w = Vec3::Zero();
  SurfaceFrame frame = SurfaceFrame::Global;
  friend bool operator==(const SurfacePressureLoad& a, const SurfacePressureLoad& b) {
    return a.outline == b.outline && a.w == b.w && a.frame == b.frame;
  }
};
struct SurfaceThermalLoad {
  std::vector<Vec3> outline;
  double dt = 0, grad = 0;
  friend bool operator==(const SurfaceThermalLoad&, const SurfaceThermalLoad&) = default;
};

struct LoadSpec {
  using Kind = std::variant<NodalLoad, UdlLoad, GravityLoad, LinearLoad, BarPointLoad, ThermalLoad,
                            SettlementLoad, CaseLabel, SurfacePressureLoad, SurfaceThermalLoad>;
  Kind kind;
  Id case_id = 1;
  friend bool operator==(const LoadSpec&, const LoadSpec&) = default;
};

struct ComboSpec {
  std::optional<std::string> name;
  std::vector<std::pair<double, Id>> terms;
  friend bool operator==(const ComboSpec&, const ComboSpec&) = default;
};

struct SetSpec {
  std::string name;
  std::vector<std::int64_t> indices;
  static SetSpec make(std::string name, std::vector<std::int64_t> idx);
  friend bool operator==(const SetSpec&, const SetSpec&) = default;
};

struct TendonSpec {
  std::vector<Line> lines;
  std::vector<PolySegment> profile;
  std::vector<std::pair<double, double>> force;
  bool pretension = false;
  std::optional<double> ep, ap;
  Id case_id = 1;
  std::optional<std::string> name;
  friend bool operator==(const TendonSpec& a, const TendonSpec& b) {
    if (a.profile.size() != b.profile.size()) return false;
    for (std::size_t i = 0; i < a.profile.size(); ++i) {
      const PolySegment &x = a.profile[i], &y = b.profile[i];
      if (x.s0 != y.s0 || x.s1 != y.s1 || x.cy != y.cy || x.cz != y.cz) return false;
      if (x.exact != y.exact || x.R != y.R || x.th != y.th || !(x.C == y.C) || !(x.U == y.U) ||
          !(x.D == y.D))
        return false;
      for (std::size_t k = 0; k < 4; ++k)
        if (!(x.p[k] == y.p[k])) return false;
    }
    return a.lines == b.lines && a.force == b.force && a.pretension == b.pretension && a.ep == b.ep &&
           a.ap == b.ap && a.case_id == b.case_id && a.name == b.name;
  }
};

struct PhaseSpec {
  std::optional<std::string> name;
  std::vector<Line> activate, deactivate;
  std::vector<SupportSpec> add_supports, remove_supports;
  std::vector<Id> cases;
  std::vector<std::pair<TendonSpec, double>> tension;
  friend bool operator==(const PhaseSpec&, const PhaseSpec&) = default;
};

enum class CableRoute { Length, HorizontalTension, EndTension };
struct CableSpec {
  Vec3 a = Vec3::Zero(), b = Vec3::Zero();
  double ea = 0, w = 0;
  CableRoute route = CableRoute::HorizontalTension;
  double value = 0;
  friend bool operator==(const CableSpec&, const CableSpec&) = default;
};

struct SlabSpec {
  std::vector<Vec3> outline;
  std::vector<std::vector<Vec3>> holes;
  double thickness = 0;
  MaterialSpec material;
  double mesh_size = 0.5;
  std::optional<Vec3> local_x;
  friend bool operator==(const SlabSpec& a, const SlabSpec& b) {
    return a.outline == b.outline && a.holes == b.holes && a.thickness == b.thickness && a.material == b.material &&
           a.mesh_size == b.mesh_size && a.local_x == b.local_x;
  }
};

struct PathSpec {
  std::string name;
  std::vector<Line> lines;
  friend bool operator==(const PathSpec&, const PathSpec&) = default;
};

struct ConvoySpec {
  std::string name;
  std::vector<std::pair<double, double>> axles;
  std::vector<std::array<double, 3>> segments;
  friend bool operator==(const ConvoySpec&, const ConvoySpec&) = default;
};

struct SectionStressBundle {
  std::shared_ptr<const SectionStressEngine> engine;
  StressResults results;
};

struct SharedSectionCache {
  std::mutex mu;
  SectionEngineCache cache;
};

std::shared_ptr<const SectionStressBundle> section_stress_bundle(const Model& model,
                                                                 const StaticResults& results,
                                                                 SharedSectionCache& cache,
                                                                 const SolveHooks* hooks = nullptr);

class LazySectionStress {
 public:
  explicit LazySectionStress(std::shared_ptr<SharedSectionCache> cache) : cache_(std::move(cache)) {}
  const SectionStressBundle& get(const Model& model, const StaticResults& results) const {
    std::call_once(once_, [&] { value_ = section_stress_bundle(model, results, *cache_); });
    return *value_;
  }

 private:
  std::shared_ptr<SharedSectionCache> cache_;
  mutable std::once_flag once_;
  mutable std::shared_ptr<const SectionStressBundle> value_;
};

struct AnalyzedModel {
  std::shared_ptr<const Model> model;
  StaticResults results;
  std::shared_ptr<const LazySectionStress> stress_source;
  const SectionStressBundle* stress() const {
    return stress_source ? &stress_source->get(*model, results) : nullptr;
  }
};

struct BuckledModel {
  std::shared_ptr<const Model> model;
  BucklingResults results;
};

struct ModalModel {
  std::shared_ptr<const Model> model;
  ModalResults results;
};

struct EnvSource {
  Id id = 0;
  std::string name;
  bool is_combo = false;
};

struct EnvelopeModel {
  std::shared_ptr<const Model> model;
  std::optional<std::string> name;
  std::vector<EnvSource> sources;
  Envelope env;
  std::shared_ptr<const AnalyzedModel> analyzed;
  std::optional<StressEnvelope> stress_env() const {
    const SectionStressBundle* b = analyzed ? analyzed->stress() : nullptr;
    if (!b) return std::nullopt;
    return stress_envelope(b->results, name.value_or(""));
  }
};

using ModelRef = std::shared_ptr<const Model>;
using ResultsRef = std::shared_ptr<const AnalyzedModel>;

struct PhasedModel {
  std::shared_ptr<const Model> model;
  PhasedResults phased;
  ResultsRef cumulated, incremental;
};
using PhasedRef = std::shared_ptr<const PhasedModel>;

enum class IlDim { Force, Moment, DispTranslation, DispRotation };

struct InfluenceModel {
  std::shared_ptr<const Model> model;
  InfluenceLine line;
  std::string label;
  Vec3 dir = Vec3(0, 0, -1);
  IlDim dim = IlDim::Moment;
};
using InfluenceRef = std::shared_ptr<const InfluenceModel>;

struct CableStaticModel {
  std::shared_ptr<const Model> model;
  CableStaticResults results;
};
using CableStaticRef = std::shared_ptr<const CableStaticModel>;

struct HarmonicModel {
  std::shared_ptr<const Model> model;
  HarmonicResults results;
};
using HarmonicRef = std::shared_ptr<const HarmonicModel>;

struct ArcTraceModel {
  std::shared_ptr<const Model> model;
  ArcTrace trace;
};
using ArcTraceRef = std::shared_ptr<const ArcTraceModel>;

struct NonlinearModel {
  std::shared_ptr<const Model> model;
  CorotResults results;
};
using NonlinearRef = std::shared_ptr<const NonlinearModel>;

struct PsdModel {
  std::shared_ptr<const Model> model;
  PsdResults results;
};
using PsdRef = std::shared_ptr<const PsdModel>;

struct SpectrumModel {
  std::shared_ptr<const Model> model;
  SpectrumResults results;
};
using SpectrumRef = std::shared_ptr<const SpectrumModel>;
using BucklingRef = std::shared_ptr<const BuckledModel>;
using ModalRef = std::shared_ptr<const ModalModel>;
using EnvelopeRef = std::shared_ptr<const EnvelopeModel>;

class Value {
 public:
  using Data = std::variant<double, std::int64_t, bool, std::string, Point, Vector, Line, MaterialSpec,
                            SectionSpec, BeamSpec, SupportSpec, PointMassSpec, LoadSpec, ComboSpec,
                            ModelRef, ResultsRef, FoundationSpec, SetSpec, BucklingRef, ModalRef,
                            EnvelopeRef, TendonSpec, PhaseSpec, PhasedRef, PathSpec,
                            ConvoySpec, InfluenceRef, CableSpec, CableStaticRef, HarmonicRef,
                            ArcTraceRef, NonlinearRef, PsdRef, SpectrumRef, SlabSpec>;

  Value() : d_(0.0) {}
  static Value number(double x) { return Value(Data(std::in_place_type<double>, x)); }
  static Value integer(std::int64_t i) { return Value(Data(std::in_place_type<std::int64_t>, i)); }
  static Value boolean(bool b) { return Value(Data(std::in_place_type<bool>, b)); }
  static Value text(std::string s) { return Value(Data(std::in_place_type<std::string>, std::move(s))); }
  template <class T>
  static Value of(T v) {
    return Value(Data(std::in_place_type<T>, std::move(v)));
  }

  const Data& data() const& { return d_; }
  const Data& data() const&& = delete;
  template <class T>
  const T* get() const& {
    return std::get_if<T>(&d_);
  }
  template <class T>
  const T* get() const&& = delete;

  std::optional<double> as_number() const;
  std::optional<std::int64_t> as_int() const;
  std::optional<bool> as_bool() const;
  std::optional<Vec3> as_point() const;
  std::optional<Vec3> as_vector() const { return as_point(); }
  const Line* as_line() const& { return get<Line>(); }
  const Line* as_line() const&& = delete;
  const std::string* as_text() const& { return get<std::string>(); }
  const std::string* as_text() const&& = delete;
  const SetSpec* as_set() const& { return get<SetSpec>(); }
  const SetSpec* as_set() const&& = delete;

  std::string type_tag() const;
  std::string describe() const;

  friend bool operator==(const Value& a, const Value& b) { return a.d_ == b.d_; }

 private:
  explicit Value(Data d) : d_(std::move(d)) {}
  Data d_;
};

}
