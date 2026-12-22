#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

#include "compiled_lane_workspace.hpp"
#include "exact_source_leaf_batch.hpp"
#include "exact_adaptive.hpp"

namespace accumulatr::eval {
namespace detail {

struct SourceLaneScratch {
  void ensure_items(const std::size_t count) {
    lanes.resize(count);
    positions.resize(count);
    times.resize(count);
  }

  void ensure_pool(const std::size_t count,
                   const std::size_t k,
                   const bool need_pdf) {
    pool_mass.assign(count * k, 0.0);
    std::fill_n(pool_mass.begin(), count, 1.0);
    if (need_pdf) pool_density.assign(count * k, 0.0);
  }

  std::vector<semantic::Index> lanes;
  std::vector<std::size_t> positions;
  std::vector<double> times;
  std::vector<double> weights, node_origins;
  std::vector<double> lower, upper, origins, cdf_totals, delay, jacobian;
  struct EndpointPowers { double left = 1.0, right = 1.0; };
  std::vector<EndpointPowers> powers;
  AdaptiveLaneWorkspace adaptive;
  PreparedSourceLeafBatch leaf_batch;
  SourceLaneFill out;
  SourceLaneFill shifted;
  std::vector<double> support_times;
  std::vector<double> pool_mass;
  std::vector<double> pool_density;
};

struct SourceLaneWorkspace {
  SourceLaneScratch &layer(const std::size_t depth) {
    while (layers.size() <= depth) {
      layers.push_back(std::make_unique<SourceLaneScratch>());
    }
    return *layers[depth];
  }

  std::vector<std::unique_ptr<SourceLaneScratch>> layers;
};

template <leaf::DistKind Kind,
          bool IdentitySourceLanes,
          typename ElapsedTime>
inline void prepare_source_leaf_batch(
    const CompiledMathSourceProductProgram &source_program,
    CompiledLaneWorkspace *workspace,
    const CompiledLaneFrame &frame,
    const semantic::Index *lanes,
    const std::size_t count,
    ElapsedTime &elapsed_time,
    PreparedSourceLeafBatch *out) {
  constexpr auto parameter_count = static_cast<std::size_t>(
      leaf::dist_param_count(Kind));
  out->ensure_lanes(count);
  if constexpr (Kind == leaf::DistKind::Exgauss) {
    workspace->source_state().prepare_normalizers();
    if (out->normalizers.size() < count) out->normalizers.resize(count);
  }
  const auto leaves = workspace->source_state().leaf_batch(
      source_program.leaf_index);
  auto *elapsed = out->elapsed();
  auto *q = out->q();
  std::array<double *, leaf::kMaxDistParamCount> parameters{};
  for (std::size_t slot = 0U; slot < parameter_count; ++slot) {
    parameters[slot] = out->parameter(slot);
  }
  for (std::size_t i = 0U; i < count; ++i) {
    std::size_t source_lane = i;
    if constexpr (!IdentitySourceLanes) {
      const auto frame_lane = static_cast<std::size_t>(
          compiled_frame_lane(lanes, i));
      source_lane = workspace->source_lane(frame, frame_lane);
    }
    const int physical_row = leaves.physical_row(source_lane);
    elapsed[i] = elapsed_time(i, leaves, physical_row);
    q[i] = leaves.q(physical_row);
    if constexpr (Kind == leaf::DistKind::Exgauss) {
      out->normalizer()[i] = workspace->source_state().cached_normalizer(
          source_program.leaf_index, source_lane, [&] {
            return exgauss_normalizer(leaves.param(0, physical_row),
                leaves.param(1, physical_row), leaves.param(2, physical_row));
          });
    }
    for (std::size_t slot = 0U; slot < parameter_count; ++slot) {
      parameters[slot][i] = leaves.param(slot, physical_row);
    }
  }
}

template <leaf::DistKind Kind, typename ElapsedTime>
inline void source_lane_leaf_program_kind(
    const CompiledMathSourceProductProgram &source_program,
    CompiledLaneWorkspace *workspace,
    const CompiledLaneFrame &frame,
    const semantic::Index *lanes,
    const std::size_t count,
    ElapsedTime &elapsed_time,
    PreparedSourceLeafBatch *leaf_batch,
    SourceLaneFill *out, double *score) {
  if (lanes == nullptr && frame.source_lanes_identity) {
    prepare_source_leaf_batch<Kind, true>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch);
  } else {
    prepare_source_leaf_batch<Kind, false>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch);
  }
  if (!score) {
    evaluate_prepared_source_leaf_batch<Kind>(*leaf_batch, out);
  } else {
    const auto leaf = workspace->source_state().leaf_batch(source_program.leaf_index);
    leaf_batch->score = {leaf.physical_rows, score, leaf.nrow,
        leaf.trigger_index >= 0 && leaf.shared_started[leaf.trigger_index] > 1,
        workspace->source_state().factor_floor()};
    if (out->mask == kLeafChannelPdf)
      evaluate_prepared_source_leaf_batch<Kind, kLeafChannelPdf, true>(*leaf_batch, out);
    else if (out->mask == kLeafChannelSurvival)
      evaluate_prepared_source_leaf_batch<Kind, kLeafChannelSurvival, true>(*leaf_batch, out);
    else evaluate_prepared_source_leaf_batch<Kind, kLeafChannelCdf, true>(*leaf_batch, out);
  }
}

template <typename ElapsedTime>
inline void source_lane_leaf_program(
    const CompiledMathSourceProductProgram &source_program,
    CompiledLaneWorkspace *workspace,
    const CompiledLaneFrame &frame,
    const semantic::Index *lanes,
    const std::size_t count,
    ElapsedTime &&elapsed_time,
    PreparedSourceLeafBatch *leaf_batch,
    SourceLaneFill *out, double *score = nullptr) {
  const auto fill = [&](auto kind) {
    source_lane_leaf_program_kind<decltype(kind)::value>(source_program, workspace,
        frame, lanes, count, elapsed_time, leaf_batch, out, score);
  };
  using D = leaf::DistKind;
  switch (static_cast<D>(source_program.leaf_dist_kind)) {
  case D::Lognormal: return fill(std::integral_constant<D, D::Lognormal>{});
  case D::Normal: return fill(std::integral_constant<D, D::Normal>{});
  case D::Gamma: return fill(std::integral_constant<D, D::Gamma>{});
  case D::Exgauss: return fill(std::integral_constant<D, D::Exgauss>{});
  case D::LBA: return fill(std::integral_constant<D, D::LBA>{});
  case D::RDM: return fill(std::integral_constant<D, D::RDM>{});
  }
}

inline SourceLaneFill &evaluate_source_program_lanes(
    const CompiledMathProgram &program,
    const semantic::Index source_program_id,
    CompiledLaneWorkspace *workspace,
    const CompiledLaneFrame &frame,
    const semantic::Index *lanes,
    const double *times,
    const std::size_t count,
    const std::uint8_t fill_mask,
    SourceLaneWorkspace *source_workspace,
    const std::size_t depth,
    const double *origins = nullptr, double *score = nullptr);

inline double source_program_support(
    const CompiledMathProgram &program, const semantic::Index id,
    CompiledLaneWorkspace *workspace, const CompiledLaneFrame &frame,
    const std::size_t lane, SourceLaneWorkspace *source_workspace,
    const std::size_t depth) {
  const auto &source = program.source_programs[id];
  if (source.kind == CompiledMathSourceProductProgramKind::FixedTime) return frame.time(source.fixed_time_id, lane);
  if (source.leaf_index != semantic::kInvalidIndex) {
    const auto leaf = workspace->source_state().leaf_batch(source.leaf_index);
    const auto row = leaf.physical_row(workspace->source_lane(frame, lane));
    return leaf.t0(row) + (source.kind == CompiledMathSourceProductProgramKind::LeafAbsolute
        ? leaf.onset(row) : leaf.onset(row) + source.leaf_onset_lag +
          source_program_support(program, source.onset_source_program_id,
              workspace, frame, lane, source_workspace, depth + 1U));
  }
  auto &supports = source_workspace->layer(depth).support_times;
  supports.resize(source.member_programs.size);
  for (semantic::Index i = 0; i < source.member_programs.size; ++i) {
    supports[i] = source_program_support(program,
        program.source_program_members[source.member_programs.offset + i], workspace, frame, lane, source_workspace, depth + 1U);
  }
  if (supports.empty()) return std::numeric_limits<double>::infinity();
  std::nth_element(supports.begin(), supports.begin() + source.pool_k - 1, supports.end());
  return supports[source.pool_k - 1];
}

// A pool can change at every member's onset. Carry each window separately
// through downstream delays, adding the powers of convolved densities.
inline void add_source_knots(const CompiledMathProgram &program, semantic::Index id,
    CompiledLaneWorkspace *work, const CompiledLaneFrame &frame, std::size_t lane,
    const AdaptiveLanePanel &panel, std::vector<IntegrationKnot> &points,
    double origin, double offset = 0.0, const DensityWindow *delay = nullptr) {
  using Kind = CompiledMathSourceProductProgramKind;
  const auto &source = program.source_programs[id];
  if (source.kind == Kind::PoolKOfN) {
    for (int i = 0; i < source.member_programs.size; ++i)
      add_source_knots(program, program.source_program_members[source.member_programs.offset + i],
          work, frame, lane, panel, points, origin, offset, delay);
    return;
  }
  DensityWindow w;
  if (source.kind == Kind::FixedTime) {
    const double t = frame.time(source.fixed_time_id, lane);
    w = delay ? *delay : DensityWindow{0, 0};
    w.shift(t);
  } else {
    if (source.leaf_index < 0) return;
    const auto leaf = work->source_state().leaf_batch(source.leaf_index);
    const int row = leaf.physical_row(work->source_lane(frame, lane));
    w = leaf_time_window(source, leaf, row, leaf.onset(row) + leaf.t0(row));
    if (delay) w.convolve(*delay);
    if (source.kind == Kind::OnsetConvolution) {
      w.shift(source.leaf_onset_lag);
      add_source_knots(program, source.onset_source_program_id, work, frame, lane,
          panel, points, origin, offset, &w);
      return;
    }
  }
  w.shift(-offset);
  w.add_knots(panel.lower, panel.upper, points, origin);
}

inline SourceLaneFill &evaluate_onset_source_program_lanes(
    const CompiledMathProgram &program,
    const CompiledMathSourceProductProgram &source_program,
    CompiledLaneWorkspace *workspace,
    const CompiledLaneFrame &frame,
    const semantic::Index *lanes,
    const double *times,
    const std::size_t count,
    const std::uint8_t fill_mask,
    SourceLaneWorkspace *source_workspace,
    const std::size_t depth,
    const double *origins) {
  auto &scratch = source_workspace->layer(depth);
  scratch.out.assign(count, fill_mask);
  const auto onset_id = source_program.onset_source_program_id;
  const auto &onset_program = program.source_programs[onset_id];
  if (onset_program.kind == CompiledMathSourceProductProgramKind::FixedTime) {
    source_lane_leaf_program(source_program, workspace, frame, lanes, count,
        [&](const std::size_t i, const ExactLaneLeafBatchView &leaf, const int row) {
          const double onset = frame.time(onset_program.fixed_time_id, compiled_frame_lane(lanes, i));
          if (!std::isfinite(onset)) return -std::numeric_limits<double>::infinity();
          const double start = leaf.t0(row) + (leaf.onset(row) + source_program.leaf_onset_lag + onset);
          return origins ? times[i] + (origins[i] - start) : times[i] - start;
        }, &scratch.leaf_batch, &scratch.out);
    return scratch.out;
  }
  const bool need_pdf = (fill_mask & kLeafChannelPdf) != 0U;
  const bool need_cdf =
      (fill_mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U;
  const auto leaf = workspace->source_state().leaf_batch(source_program.leaf_index);
  // Integrate elapsed times and pass the origin separately. A short delay
  // would otherwise round to zero when added to a much larger start time.
  scratch.lower.resize(count, 0.0);
  scratch.upper.resize(count);
  scratch.lanes.resize(kAdaptiveNodeBatchSize);
  scratch.powers.clear();
  scratch.origins.resize(count);
  for (std::size_t i = 0; i < count; ++i) {
    const auto lane = compiled_frame_lane(lanes, i);
    const int row = leaf.physical_row(workspace->source_lane(frame, lane));
    const double start = source_program_support(program, onset_id, workspace, frame, lane,
        source_workspace, depth + 1U);
    scratch.origins[i] = start;
    const double support = leaf.t0(row) + (leaf.onset(row) + source_program.leaf_onset_lag + start);
    scratch.upper[i] = origins ? times[i] + (origins[i] - support) : times[i] - support;
  }
  const auto seed = [&](AdaptiveLaneWorkspace *work) {
    split_adaptive_panels(work, [&](const auto &panel, auto &points) {
      const auto lane = compiled_frame_lane(lanes, panel.lane);
      const int row = leaf.physical_row(workspace->source_lane(frame, lane));
      add_source_knots(program, onset_id, workspace, frame, lane, panel, points,
          -std::numeric_limits<double>::infinity(), scratch.origins[panel.lane]);
      double left = 1.0;
      for (auto &point : points) {
        if (point.time == panel.lower) {
          left = std::min(left, point.power);
          point.power = 1.0;
        }
      }
      const auto second = leaf_time_window(source_program, leaf, row, 0.0);
      DensityWindow{panel.upper - second.upper, panel.upper - second.lower, panel.upper - second.shoulder}
          .add_knots(panel.lower, panel.upper, points);
      if (left == 1 && second.power == 1) return;
      // x = u^(1/p) cancels the density's x^(p-1) at either end.
      if (scratch.powers.empty()) scratch.powers.resize(count);
      scratch.powers[panel.lane] = {1.0 / left, 1.0 / second.power};
      const double half = (panel.upper - panel.lower) * 0.5;
      for (auto &knot : points) {
        auto &point = knot.time;
        if (point < panel.lower + half)
          point = panel.lower + half * std::pow((point - panel.lower) / half, left);
        else
          point = panel.upper - half * std::pow((panel.upper - point) / half, second.power);
      }
      points.push_back(panel.lower + half);
    });
  };
  const auto integrate = [&](std::uint8_t channel, std::vector<double> *out) {
    const auto evaluate = [&](const double *t, const std::size_t *parents,
                              std::size_t n, double *values) {
      scratch.node_origins.resize(n);
      for (std::size_t i = 0; i < n; ++i) {
        scratch.lanes[i] = compiled_frame_lane(lanes, parents[i]);
        scratch.node_origins[i] = scratch.origins[parents[i]];
      }
      const bool transformed = !scratch.powers.empty();
      if (transformed) {
        scratch.times.resize(n);
        scratch.jacobian.resize(n);
        scratch.delay.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
          const auto j = parents[i];
          const double x = t[i], y = scratch.upper[j] - t[i];
          const double p = x < y ? scratch.powers[j].left : scratch.powers[j].right;
          const double u = 2 * std::min(x, y) / (x + y);
          double scale = p == 1 ? 1 : std::pow(u, p - 1);
          scratch.jacobian[i] = p * scale;
          // For tiny gamma shapes u^p can underflow. Preserve the product
          // of the Jacobian and the limiting density proportional to t^(1/p-1).
          if (scale < 1e-150) {
            scale = 1e-150;
            scratch.jacobian[i] = p * std::pow(u * scale, 1 - 1 / p);
          }
          // Compute the shorter delay directly to avoid cancellation at either end.
          scratch.times[i] = x < y ? x * scale : (x + y) - y * scale;
          scratch.delay[i] = x < y ? (x + y) - x * scale : y * scale;
        }
      }
      const auto &onset = evaluate_source_program_lanes(
          program, onset_id, workspace, frame, scratch.lanes.data(), transformed ? scratch.times.data() : t,
          n, kLeafChannelPdf, source_workspace, depth + 1U, scratch.node_origins.data());
      scratch.shifted.resize(n, channel);
      source_lane_leaf_program(source_program, workspace, frame, scratch.lanes.data(), n,
          [&](std::size_t i, const auto &, int) {
            return transformed ? scratch.delay[i] : scratch.upper[parents[i]] - t[i];
          },
          &scratch.leaf_batch, &scratch.shifted);
      const auto &shifted = channel == kLeafChannelPdf ? scratch.shifted.pdf : scratch.shifted.cdf;
      for (std::size_t i = 0; i < n; ++i)
        values[i] = onset.pdf[i] * shifted[i] * (transformed ? scratch.jacobian[i] : 1.0);
    };
    adaptive_integrate_lane_batch<31>(count, scratch.lower.data(), scratch.upper.data(),
        evaluate, &scratch.adaptive, out, kAdaptiveAbsoluteTolerance, 1e-6,
        nullptr, nullptr, AdaptiveNoRefinement{}, seed);
  };
  if (need_pdf) integrate(kLeafChannelPdf, &scratch.out.pdf);
  if (need_cdf) {
    integrate(kLeafChannelCdf, &scratch.cdf_totals);
    // Eventual completion requires both events to occur.
    for (std::size_t i = 0; i < count; ++i) {
      double value = scratch.cdf_totals[i];
      if (times[i] == std::numeric_limits<double>::infinity()) {
        const auto lane = compiled_frame_lane(lanes, i);
        const auto &onset = evaluate_source_program_lanes(program, onset_id, workspace, frame,
            &lane, times + i, 1, kLeafChannelCdf, source_workspace, depth + 1U);
        const auto source = workspace->source_lane(frame, lane);
        value = onset.cdf[0] * (1.0 - leaf.q(leaf.physical_row(source)));
      }
      const double cdf = clamp_probability(value);
      if (fill_mask & kLeafChannelCdf) scratch.out.cdf[i] = cdf;
      if (fill_mask & kLeafChannelSurvival) scratch.out.survival[i] = 1.0 - cdf;
    }
  }
  return scratch.out;
}

inline SourceLaneFill &evaluate_pool_source_program_lanes(
    const CompiledMathProgram &program,
    const CompiledMathSourceProductProgram &source_program,
    CompiledLaneWorkspace *workspace,
    const CompiledLaneFrame &frame,
    const semantic::Index *lanes,
    const double *times,
    const std::size_t count,
    const std::uint8_t fill_mask,
    SourceLaneWorkspace *source_workspace,
    const std::size_t depth,
    const double *origins) {
  auto &scratch = source_workspace->layer(depth);
  scratch.out.assign(count, fill_mask);
  const auto members = static_cast<std::size_t>(source_program.member_programs.size);
  const auto k = static_cast<std::size_t>(source_program.pool_k);
  const bool need_pdf = (fill_mask & kLeafChannelPdf) != 0U;
  const bool need_cdf =
      (fill_mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U;
  const auto member_mask = static_cast<std::uint8_t>(
      kLeafChannelCdf | kLeafChannelSurvival |
      (need_pdf ? kLeafChannelPdf : 0U));
  scratch.ensure_pool(count, k, need_pdf);

  for (std::size_t member = 0; member < members; ++member) {
    const auto member_id =
        program.source_program_members[
            static_cast<std::size_t>(source_program.member_programs.offset) +
            member];
    const auto &values = evaluate_source_program_lanes(
        program,
        member_id,
        workspace,
        frame,
        lanes,
        times,
        count,
        member_mask,
        source_workspace,
        depth + 1U, origins);
    // P[j] is the probability of exactly j finishes; D[j] is the density
    // of finish j+1. Descending updates retain only the k required orders.
    // All terms are positive, including for defective member distributions.
    for (std::size_t order = std::min(k, member + 2U); order-- > 0U;) {
      const auto offset = order * count;
      for (std::size_t lane = 0; lane < count; ++lane) {
        const auto pos = offset + lane;
        const double cdf = values.cdf[lane];
        const double survival = values.survival[lane];
        if (need_pdf) {
          scratch.pool_density[pos] =
              survival * scratch.pool_density[pos] +
              values.pdf[lane] * scratch.pool_mass[pos] +
              (order == 0U ? 0.0 : cdf * scratch.pool_density[pos - count]);
        }
        scratch.pool_mass[pos] = survival * scratch.pool_mass[pos] +
            (order == 0U ? 0.0 : cdf * scratch.pool_mass[pos - count]);
      }
    }
  }
  if (need_pdf) {
    for (std::size_t lane = 0; lane < count; ++lane) {
      scratch.out.pdf[lane] = safe_density(
          scratch.pool_density[(k - 1U) * count + lane]);
    }
  }
  if (need_cdf) {
    scratch.weights.assign(count, 0.0);
    for (std::size_t successes = 0; successes < k; ++successes) {
      for (std::size_t lane = 0; lane < count; ++lane) {
        scratch.weights[lane] += scratch.pool_mass[successes * count + lane];
      }
    }
    for (std::size_t lane = 0; lane < count; ++lane) {
      const double survival = clamp_probability(scratch.weights[lane]);
      if ((fill_mask & kLeafChannelSurvival) != 0U) {
        scratch.out.survival[lane] = survival;
      }
      if ((fill_mask & kLeafChannelCdf) != 0U) {
        scratch.out.cdf[lane] = clamp_probability(1.0 - survival);
      }
    }
  }
  return scratch.out;
}

inline SourceLaneFill &evaluate_source_program_lanes(
    const CompiledMathProgram &program,
    const semantic::Index source_program_id,
    CompiledLaneWorkspace *workspace,
    const CompiledLaneFrame &frame,
    const semantic::Index *lanes,
    const double *times,
    const std::size_t count,
    const std::uint8_t fill_mask,
    SourceLaneWorkspace *source_workspace,
    const std::size_t depth,
    const double *origins, double *score) {
  auto &scratch = source_workspace->layer(depth);
  scratch.out.resize(count, fill_mask);
  if (source_program_id == semantic::kInvalidIndex || count == 0U) {
    scratch.out.assign(count, fill_mask);
    return scratch.out;
  }
  const auto &source_program =
      program.source_programs[
          static_cast<std::size_t>(source_program_id)];
  switch (source_program.kind) {
  case CompiledMathSourceProductProgramKind::ConstantZero:
    scratch.out.assign(count, fill_mask);
    return scratch.out;
  case CompiledMathSourceProductProgramKind::FixedTime:
    scratch.out.assign(count, fill_mask);
    for (std::size_t i = 0; i < count; ++i) {
      const double fixed = frame.time(source_program.fixed_time_id, compiled_frame_lane(lanes, i))
          - (origins ? origins[i] : 0.0);
      if (std::isfinite(fixed) &&
          (source_program.cdf_strict ? times[i] > fixed : times[i] >= fixed)) {
        source_lane_store_fill(&scratch.out, i, exact_source_certain_fill(fill_mask));
      }
    }
    return scratch.out;
  case CompiledMathSourceProductProgramKind::LeafAbsolute:
    source_lane_leaf_program(
        source_program,
        workspace,
        frame,
        lanes,
        count,
        [&](const std::size_t i,
            const ExactLaneLeafBatchView &leaf,
            const int row) {
          return origins ? times[i] + (origins[i] - (leaf.onset(row) + leaf.t0(row)))
                         : times[i] - leaf.onset(row) - leaf.t0(row);
        },
        &scratch.leaf_batch,
        &scratch.out, score);
    if (const double floor = workspace->source_state().factor_floor(); floor > 0) {
      if (fill_mask & kLeafChannelPdf)
        for (auto &pdf : scratch.out.pdf) pdf = std::max(pdf, floor);
      if (fill_mask & kLeafChannelSurvival)
        for (auto &survival : scratch.out.survival) survival = std::max(survival, floor);
    }
    return scratch.out;
  case CompiledMathSourceProductProgramKind::OnsetConvolution:
    return evaluate_onset_source_program_lanes(
        program,
        source_program,
        workspace,
        frame,
        lanes,
        times,
        count,
        fill_mask,
        source_workspace,
        depth, origins);
  case CompiledMathSourceProductProgramKind::PoolKOfN:
    return evaluate_pool_source_program_lanes(
        program,
        source_program,
        workspace,
        frame,
        lanes,
        times,
        count,
        fill_mask,
        source_workspace,
        depth, origins);
  }
  return scratch.out;
}

inline const double *source_lane_fill_values(
    const SourceLaneFill &fill,
    const std::uint8_t channel_mask) noexcept {
  if (channel_mask == kLeafChannelPdf) {
    return fill.pdf.data();
  }
  if (channel_mask == kLeafChannelCdf) {
    return fill.cdf.data();
  }
  return channel_mask == kLeafChannelSurvival
             ? fill.survival.data()
             : nullptr;
}

inline std::vector<double> &source_lane_fill_storage(
    SourceLaneFill *fill,
    const std::uint8_t channel_mask) noexcept {
  if (channel_mask == kLeafChannelPdf) {
    return fill->pdf;
  }
  if (channel_mask == kLeafChannelCdf) {
    return fill->cdf;
  }
  return fill->survival;
}

inline SourceLaneFill &evaluate_source_program_cached_lanes(
    const CompiledMathProgram &program,
    const semantic::Index source_program_id,
    CompiledLaneWorkspace *workspace,
    CompiledLaneFrame *frame,
    const semantic::Index *lanes,
    const double *times,
    const std::size_t count,
    const std::uint8_t fill_mask,
    const semantic::Index cache_slot,
    SourceLaneWorkspace *source_workspace,
    SourceLaneFill *out, double *score = nullptr) {
  if (source_program_id == semantic::kInvalidIndex) {
    out->assign(count, fill_mask);
    return *out;
  }
  if (count == 0U) {
    out->resize(0U, fill_mask);
    return *out;
  }
  // The cache holds values only. Repeated factors each contribute a log derivative.
  if (score || cache_slot == semantic::kInvalidIndex) {
    return evaluate_source_program_lanes(
        program,
        source_program_id,
        workspace,
        *frame,
        lanes,
        times,
        count,
        fill_mask,
        source_workspace,
        1U, nullptr, score);
  }
  out->resize(count, fill_mask);
  auto &scratch = source_workspace->layer(0U);
  scratch.ensure_items(count);
  std::size_t missing = 0U;
  for (std::size_t i = 0; i < count; ++i) {
    const auto lane = static_cast<std::size_t>(
        compiled_frame_lane(lanes, i));
    const auto pos = frame->source_program_pos(cache_slot, lane);
    const bool cached =
        frame->source_program_epoch[pos] ==
            frame->source_program_current_epoch &&
        (frame->source_program_valid_mask[pos] & fill_mask) == fill_mask;
    if (cached) {
      if ((fill_mask & kLeafChannelPdf) != 0U) {
        out->pdf[i] = frame->source_program_pdf[pos];
      }
      if ((fill_mask & kLeafChannelCdf) != 0U) {
        out->cdf[i] = frame->source_program_cdf[pos];
      }
      if ((fill_mask & kLeafChannelSurvival) != 0U) {
        out->survival[i] = frame->source_program_survival[pos];
      }
      continue;
    }
    scratch.lanes[missing] = compiled_frame_lane(lanes, i);
    scratch.positions[missing] = i;
    scratch.times[missing] = times[i];
    ++missing;
  }
  if (missing == 0U) {
    return *out;
  }
  const auto &fill = evaluate_source_program_lanes(
      program,
      source_program_id,
      workspace,
      *frame,
      scratch.lanes.data(),
      scratch.times.data(),
      missing,
      fill_mask,
      source_workspace,
      1U);
  for (std::size_t j = 0; j < missing; ++j) {
    const auto output_pos = scratch.positions[j];
    const auto lane = static_cast<std::size_t>(scratch.lanes[j]);
    const auto cache_pos = frame->source_program_pos(cache_slot, lane);
    if (frame->source_program_epoch[cache_pos] !=
        frame->source_program_current_epoch) {
      frame->source_program_epoch[cache_pos] =
          frame->source_program_current_epoch;
      frame->source_program_valid_mask[cache_pos] = 0U;
    }
    frame->source_program_valid_mask[cache_pos] |= fill_mask;
    if ((fill_mask & kLeafChannelPdf) != 0U) {
      const double value = fill.pdf[j];
      frame->source_program_pdf[cache_pos] = value;
      out->pdf[output_pos] = value;
    }
    if ((fill_mask & kLeafChannelCdf) != 0U) {
      const double value = fill.cdf[j];
      frame->source_program_cdf[cache_pos] = value;
      out->cdf[output_pos] = value;
    }
    if ((fill_mask & kLeafChannelSurvival) != 0U) {
      const double value = fill.survival[j];
      frame->source_program_survival[cache_pos] = value;
      out->survival[output_pos] = value;
    }
  }
  return *out;
}

} // namespace detail
} // namespace accumulatr::eval
