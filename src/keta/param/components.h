#pragma once
#include <atomic>
#include <chrono>
#include <memory>
#include <mutex>
#include <string>

#include "keta/linsolve.h"
#include "keta/param/helpers.h"

namespace keta::param {

struct NumberSlider : ComponentBase<NumberSlider, Value> {
  double value = 1.0, min = 0.0, max = 10.0;
  std::string label;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct IntSlider : ComponentBase<IntSlider, Value> {
  std::int64_t value = 3, min = 1, max = 30;
  std::string label;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct Panel : ComponentBase<Panel, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct PointXyz : ComponentBase<PointXyz, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct VectorXyz : ComponentBase<VectorXyz, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct LineAB : ComponentBase<LineAB, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct Series : ComponentBase<Series, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct FrameGrid : ComponentBase<FrameGrid, Value> {
  static constexpr std::int64_t kMaxDim = 60;
  static constexpr std::size_t kMaxBars = 100'000;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct GridNode : ComponentBase<GridNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};
struct PolarGridNode : ComponentBase<PolarGridNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};
struct ConnectNode : ComponentBase<ConnectNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct MaterialNode : ComponentBase<MaterialNode, Value> {
  std::string preset = "steel";
  double e = 210e9, nu = 0.3, rho = 7850.0;
  Material material() const;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SectionRect : ComponentBase<SectionRect, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct BeamNode : ComponentBase<BeamNode, Value> {
  bool truss = false;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct CableNode : ComponentBase<CableNode, Value> {
  std::string route = "h";
  double ea = 1.0e8, w = 0.0, value = 1.0e4;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SlabNode : ComponentBase<SlabNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};
struct SurfaceLoadNode : ComponentBase<SurfaceLoadNode, Value> {
  std::string frame = "global";
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};
struct SurfaceThermalNode : ComponentBase<SurfaceThermalNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct SupportNode : ComponentBase<SupportNode, Value> {
  std::array<bool, 6> blocked{true, true, true, true, true, true};
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct PointMassNode : ComponentBase<PointMassNode, Value> {
  double mass = 100.0;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

template <class Derived>
struct CaseNode : ComponentBase<Derived, Value> {
  Id case_id = 1;
  json::Value params() const override {
    json::Value p = json::Value::object();
    p.set("case", case_id);
    return p;
  }
  void set_params(const json::Value& p) override {
    if (const auto* c = p.get("case"); c && c->is_number()) case_id = c->as_int();
  }
};

LoadFrame parse_frame(const std::string& s);

template <class Derived>
struct FramedCaseNode : CaseNode<Derived> {
  std::string frame = "global";
  json::Value params() const override {
    json::Value p = CaseNode<Derived>::params();
    p.set("frame", frame);
    return p;
  }
  void set_params(const json::Value& p) override {
    CaseNode<Derived>::set_params(p);
    if (const auto* f = p.get("frame"); f && f->is_string()) frame = f->as_string();
  }
};

struct PointLoadNode : CaseNode<PointLoadNode> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct LineLoadNode : FramedCaseNode<LineLoadNode> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct GravityNode : CaseNode<GravityNode> {
  double factor = 1.0;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct LinearLoadNode : FramedCaseNode<LinearLoadNode> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct BarPointLoadNode : FramedCaseNode<BarPointLoadNode> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct ThermalLoadNode : CaseNode<ThermalLoadNode> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct SettlementNode : CaseNode<SettlementNode> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct FoundationNode : ComponentBase<FoundationNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct CaseLabelNode : CaseNode<CaseLabelNode> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct AssembleNode : ComponentBase<AssembleNode, Value> {
  double tolerance = 1e-3;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SharedFactorCache {
  std::mutex mu;
  FactorCache cache;
  FactorCache::Stats stats() {
    std::lock_guard<std::mutex> lk(mu);
    return cache.stats();
  }
};

struct AnalyzeNode : ComponentBase<AnalyzeNode, Value> {
  int stations = 11;
  using SharedCache = SharedFactorCache;
  std::shared_ptr<SharedCache> cache = std::make_shared<SharedCache>();
  std::shared_ptr<SharedSectionCache> stress_cache = std::make_shared<SharedSectionCache>();
  FactorCache::Stats cache_stats() const;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct CombinationNode : ComponentBase<CombinationNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct SecondOrderNode : ComponentBase<SecondOrderNode, Value> {
  int max_iterations = 30;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct BucklingNode : ComponentBase<BucklingNode, Value> {
  int n_modes = 6;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct ModalNode : ComponentBase<ModalNode, Value> {
  int n_modes = 6;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct ArcLengthNode : ComponentBase<ArcLengthNode, Value> {
  int desired_iterations = 0;
  double stop_lambda = 0.0;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct ImperfectionNode : ComponentBase<ImperfectionNode, Value> {
  int mode = 0;
  double scale = 0.01;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct NonlinearNode : ComponentBase<NonlinearNode, Value> {
  int max_iterations = 30;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct PsdNode : ComponentBase<PsdNode, Value> {
  int stations = 11;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SpectrumNode : ComponentBase<SpectrumNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct CableStaticNode : ComponentBase<CableStaticNode, Value> {
  int stations = 11;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct HarmonicNode : ComponentBase<HarmonicNode, Value> {
  int stations = 11;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

enum class UnaryOp { Negate, Abs, Sqrt, Sin, Cos, Tan, Floor, Ceil, Round };
struct UnaryMathNode : ComponentBase<UnaryMathNode, Value> {
  UnaryOp op = UnaryOp::Negate;
  explicit UnaryMathNode(UnaryOp o = UnaryOp::Negate) : op(o) {}
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

enum class BinaryOp { Add, Subtract, Multiply, Divide, Power, Modulo, Larger, Smaller, And, Or };
struct BinaryMathNode : ComponentBase<BinaryMathNode, Value> {
  BinaryOp op = BinaryOp::Add;
  explicit BinaryMathNode(BinaryOp o = BinaryOp::Add) : op(o) {}
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct NotNode : ComponentBase<NotNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct EqualsNode : ComponentBase<EqualsNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct RangeNode : ComponentBase<RangeNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct RemapNode : ComponentBase<RemapNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct MassAdditionNode : ComponentBase<MassAdditionNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct ExpressionNode : ComponentBase<ExpressionNode, Value> {
  std::string formula = "x+y";
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

#define KETA_PARAM_STATELESS(Name)                                                         \
  struct Name : ComponentBase<Name, Value> {                                               \
    ComponentInfo info() const override;                                                   \
    std::vector<PinSpec> inputs() const override;                                          \
    std::vector<PinSpec> outputs() const override;                                         \
    Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;     \
  }

KETA_PARAM_STATELESS(ListItemNode);
KETA_PARAM_STATELESS(ListLengthNode);
KETA_PARAM_STATELESS(SubListNode);
KETA_PARAM_STATELESS(ShiftListNode);
KETA_PARAM_STATELESS(ListReverseNode);
KETA_PARAM_STATELESS(ListInsertNode);
KETA_PARAM_STATELESS(SortListNode);
KETA_PARAM_STATELESS(CullPatternNode);
KETA_PARAM_STATELESS(DispatchNode);
KETA_PARAM_STATELESS(GraftNode);
KETA_PARAM_STATELESS(FlattenNode);
KETA_PARAM_STATELESS(SimplifyNode);
KETA_PARAM_STATELESS(TrimTreeNode);
KETA_PARAM_STATELESS(FlipMatrixNode);
KETA_PARAM_STATELESS(PruneTreeNode);
KETA_PARAM_STATELESS(ShiftPathsNode);
KETA_PARAM_STATELESS(MergeTreesNode);
KETA_PARAM_STATELESS(EntwineNode);
KETA_PARAM_STATELESS(CleanTreeNode);
KETA_PARAM_STATELESS(ParamViewerNode);
KETA_PARAM_STATELESS(CullIndexNode);
KETA_PARAM_STATELESS(CullDuplicatesNode);
KETA_PARAM_STATELESS(SortPointsNode);
KETA_PARAM_STATELESS(SelectBoxNode);
KETA_PARAM_STATELESS(SelectLevelNode);
KETA_PARAM_STATELESS(SelectLengthNode);
KETA_PARAM_STATELESS(SelectOrientationNode);
KETA_PARAM_STATELESS(SelectProximityNode);
KETA_PARAM_STATELESS(SelectBySectionNode);
KETA_PARAM_STATELESS(SelectByMaterialNode);
KETA_PARAM_STATELESS(GroupByNode);
KETA_PARAM_STATELESS(CreateSetNode);
KETA_PARAM_STATELESS(SetMembersNode);
KETA_PARAM_STATELESS(FilterBySetNode);

#undef KETA_PARAM_STATELESS

std::string tree_synopsis(const Tree& t);

struct SetOpNode : ComponentBase<SetOpNode, Value> {
  std::string op = "union";
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SelectionNode : ComponentBase<SelectionNode, Value> {
  std::string kind = "bars";
  std::vector<std::int64_t> ids;
  std::string name = "Selection";
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SectionCatalogNode : ComponentBase<SectionCatalogNode, Value> {
  std::string designation = "IPE300";
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SectionExactNode : ComponentBase<SectionExactNode, Value> {
  double fineness = 1.0;
  double nu = 0.3;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SectionEditorNode : ComponentBase<SectionEditorNode, Value> {
  std::vector<Eigen::Vector2d> outer{{-0.15, -0.25}, {0.15, -0.25}, {0.15, 0.25}, {-0.15, 0.25}};
  std::vector<std::vector<Eigen::Vector2d>> holes;
  double nu = 0.3;
  double fineness = 1.0;
  double grid_step = 0.05;
  bool snap = true;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct SectionCompositeNode : ComponentBase<SectionCompositeNode, Value> {
  double fineness = 1.0;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct ComboFamilyNode : ComponentBase<ComboFamilyNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct EnvelopeNode : ComponentBase<EnvelopeNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct LoadPathNode : ComponentBase<LoadPathNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct InfluenceLineNode : ComponentBase<InfluenceLineNode, Value> {
  std::shared_ptr<SharedFactorCache> cache = std::make_shared<SharedFactorCache>();
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct ConvoyNode : ComponentBase<ConvoyNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct MovingLoadNode : ComponentBase<MovingLoadNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct IlExtremesNode : ComponentBase<IlExtremesNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct InfluenceSurfaceNode : ComponentBase<InfluenceSurfaceNode, Value> {
  std::shared_ptr<SharedFactorCache> cache = std::make_shared<SharedFactorCache>();
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct WeldNode : ComponentBase<WeldNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct IntersectNode : ComponentBase<IntersectNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};
struct DivideLineNode : ComponentBase<DivideLineNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};
struct ShatterNode : ComponentBase<ShatterNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};
struct CullShortNode : ComponentBase<CullShortNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};
struct EndPointsNode : ComponentBase<EndPointsNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct CsvPointsNode : ComponentBase<CsvPointsNode, Value> {
  std::string path;
  std::string delimiter = "auto";
  bool has_header = true;
  std::string unit = "m";
  std::optional<std::size_t> map_id, map_x = 0, map_y = 1, map_z = 2;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct CsvBarsNode : ComponentBase<CsvBarsNode, Value> {
  std::string path;
  std::string delimiter = "auto";
  bool has_header = true;
  std::optional<std::size_t> map_id;
  std::size_t map_a = 0, map_b = 1;
  std::optional<std::size_t> map_section, map_material;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct TendonNode : ComponentBase<TendonNode, Value> {
  std::string mode = "Parabola";
  std::string kind = "Post";
  std::string name;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct PhaseNode : ComponentBase<PhaseNode, Value> {
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
};

struct SharedPhasedFactorCache {
  std::mutex mu;
  PhasedFactorCache cache;
  FactorCache::Stats stats() {
    std::lock_guard<std::mutex> lk(mu);
    return cache.stats();
  }
};
struct PhasedAnalyzeNode : ComponentBase<PhasedAnalyzeNode, Value> {
  int stations = 11;
  double tolerance = 1e-3;
  std::shared_ptr<SharedPhasedFactorCache> cache = std::make_shared<SharedPhasedFactorCache>();
  std::shared_ptr<SharedSectionCache> stress_cache = std::make_shared<SharedSectionCache>();
  FactorCache::Stats cache_stats() const { return cache->stats(); }
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

Tendon tendon_record(const TendonSpec& spec);

const std::vector<std::string>& all_type_tags();
std::string known_type_tag(const std::string& tag);

struct BakedDataNode : ComponentBase<BakedDataNode, Value> {
  struct Item {
    std::optional<Value> value;
    std::optional<json::Value> raw;
  };
  struct BranchRec {
    std::vector<std::int64_t> path;
    std::vector<Item> items;
  };
  std::vector<BranchRec> branches;
  std::string dominant = "any";

  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
  static BakedDataNode from_tree(const Tree& t);
};

class BakeError : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

NodeId bake_node(Graph<Value>& g, NodeId id);

struct DataDamNode : ComponentBase<DataDamNode, Value> {
  struct State {
    std::mutex m;
    std::optional<std::vector<Tree>> held;
    std::atomic<bool> release_pending{false};
    std::atomic<bool> stale{false};
    std::optional<std::chrono::steady_clock::time_point> stale_since;
  };
  std::shared_ptr<State> state = std::make_shared<State>();
  std::optional<float> after_secs;

  void request_release() const { state->release_pending = true; }
  bool is_stale() const { return state->stale; }
  std::optional<std::chrono::steady_clock::time_point> stale_since() const;

  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

inline constexpr const char* kClusterTypeId = "keta.cluster";
inline constexpr const char* kClusterInTypeId = "keta.cluster_in";
inline constexpr const char* kClusterOutTypeId = "keta.cluster_out";

struct ClusterInNode : ComponentBase<ClusterInNode, Value> {
  std::string name, tag;
  std::optional<Tree> injected;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct ClusterOutNode : ComponentBase<ClusterOutNode, Value> {
  std::string name, tag;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct ClusterPin {
  std::string name, tag;
  bool out = false;
  friend bool operator==(const ClusterPin&, const ClusterPin&) = default;
};

struct ClusterNode : ComponentBase<ClusterNode, Value> {
  std::string name;
  std::string doc;
  std::vector<ClusterPin> pins;
  std::shared_ptr<const Graph<Value>> inner;
  ComponentInfo info() const override;
  std::vector<PinSpec> inputs() const override;
  std::vector<PinSpec> outputs() const override;
  Outputs<Value> solve(const SolveCtx&, const std::vector<Tree>&) const override;
  json::Value params() const override;
  void set_params(const json::Value&) override;
};

struct ComponentFactory {
  ComponentInfo info;
  std::function<std::unique_ptr<Comp>()> make;
};

class Registry {
 public:
  void push(ComponentFactory f) { factories_.push_back(std::move(f)); }
  const ComponentFactory* by_type_id(const std::string& id) const;
  const ComponentFactory* resolve_type_id(const std::string& id) const;
  std::unique_ptr<Comp> make(const std::string& id) const;
  std::vector<std::string> categories() const;
  const std::vector<ComponentFactory>& factories() const { return factories_; }

 private:
  std::vector<ComponentFactory> factories_;
};

Registry standard_registry();

}
