#pragma once

#include <memory>

#include "exact_compiled_lane_eval.hpp"

namespace accumulatr::eval {
namespace detail {


constexpr std::size_t kExactLaneTileSize = 512U;

struct ExactStepLaneInput {
  const ParamView *params{nullptr};
  const std::uint8_t *shared_started{nullptr};
  double observed_time{0.0};
};

struct ExactStepLaneWorkspace {
  explicit ExactStepLaneWorkspace(const ExactVariantPlan &plan)
      : executor(plan.compiled_math),
        source_state(plan, kExactLaneTileSize) {
    step_inputs.reserve(kExactLaneTileSize);
    input_weights.reserve(kExactLaneTileSize);
    executor.lanes.set_source_state(&source_state);
  }

  ExactStepLaneWorkspace(const ExactStepLaneWorkspace &) = delete;
  ExactStepLaneWorkspace &operator=(const ExactStepLaneWorkspace &) = delete;
  ExactStepLaneWorkspace(ExactStepLaneWorkspace &&) = delete;
  ExactStepLaneWorkspace &operator=(ExactStepLaneWorkspace &&) = delete;

  CompiledLaneFrame &prepare(
      const ExactStepLaneInput *lanes,
      const std::size_t lane_count) {
    source_state.bind_matrix(*lanes[0].params->matrix, lane_count);
    auto &frame = executor.lanes.top(lane_count);
    const auto observed = static_cast<std::size_t>(
        CompiledMathTimeSlot::Observed) * frame.stride;
    for (std::size_t lane = 0; lane < lane_count; ++lane) {
      const auto &input = lanes[lane];
      source_state.bind_lane(lane, *input.params, input.shared_started);
      frame.time_values[observed + lane] = input.observed_time;
    }
    frame.time_valid[static_cast<std::size_t>(
        CompiledMathTimeSlot::Observed)] = 1U;
    return frame;
  }

  CompiledLaneFrame &prepare_initial(
    const ObservationLaneBatchView lanes,
    const std::uint8_t *shared_started) {
    const auto lane_count = lanes.size;
    source_state.bind_initial_batch(lanes, shared_started);
    auto &frame = executor.lanes.top(lane_count);
    const auto observed = static_cast<std::size_t>(
        CompiledMathTimeSlot::Observed) * frame.stride;
    std::copy_n(
        lanes.observed_times,
        lane_count,
        frame.time_values.data() + observed);
    frame.time_valid[static_cast<std::size_t>(
        CompiledMathTimeSlot::Observed)] = 1U;
    return frame;
  }

  void bind_initial_sources(
      const ObservationLaneBatchView lanes,
      const std::uint8_t *shared_started) {
    source_state.bind_initial_batch(lanes, shared_started);
  }

  template <typename LaneIndex>
  CompiledLaneFrame &prepare_mapped_times(
      const double *times,
      const LaneIndex *source_lanes,
      const std::size_t lane_count) {
    auto &frame = executor.lanes.top(lane_count);
    const auto observed = static_cast<std::size_t>(
        CompiledMathTimeSlot::Observed) * frame.stride;
    std::copy_n(times, lane_count, frame.time_values.data() + observed);
    for (std::size_t lane = 0U; lane < lane_count; ++lane) {
      const auto source =
          static_cast<semantic::Index>(source_lanes[lane]);
      frame.source_lanes[lane] = source;
      frame.source_lanes_identity =
          frame.source_lanes_identity &&
          source == static_cast<semantic::Index>(lane);
    }
    frame.time_valid[static_cast<std::size_t>(
        CompiledMathTimeSlot::Observed)] = 1U;
    return frame;
  }

  CompiledLaneExecutor executor;
  ExactLaneSourceState source_state;
  std::vector<double> root_values;
  std::vector<ExactStepLaneInput> step_inputs;
  std::vector<double> input_weights;
  std::vector<double> trigger_weights;
  std::vector<double> input_values;
  std::vector<double> terminal_times;
};

struct ExactStepLaneWorkspacePool {
  explicit ExactStepLaneWorkspacePool(const std::size_t plan_count)
      : workspaces(plan_count) {}

  ExactStepLaneWorkspace &get(
      const std::vector<ExactVariantPlan> &plans,
    const semantic::Index variant_index) {
    const auto position = static_cast<std::size_t>(variant_index);
    if (!workspaces[position]) {
      workspaces[position] =
          std::make_unique<ExactStepLaneWorkspace>(plans[position]);
    }
    return *workspaces[position];
  }

  std::vector<std::unique_ptr<ExactStepLaneWorkspace>> workspaces;
};

inline void evaluate_exact_outcome_density_lanes(
    const ExactVariantPlan &plan,
    CompiledLaneFrame *frame,
    const std::size_t lane_count,
    const semantic::Index target_idx,
    ExactStepLaneWorkspace *workspace,
    std::vector<double> *out) {
  const auto root_id = plan.compiled_outcomes[
      static_cast<std::size_t>(target_idx)].total_probability_root_id;
  const auto &root = plan.compiled_math.roots[static_cast<std::size_t>(root_id)];
  const auto &execution = root.execution;
  evaluate_compiled_lane_root(
      plan, root_id, &workspace->executor, frame, lane_count, out);
  if (execution.kind != CompiledMathExecutionKind::SourceProduct) {
    for (auto &value : *out) value = safe_density(value);
  }
}

} // namespace detail
} // namespace accumulatr::eval
