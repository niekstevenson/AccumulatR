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

namespace accumulatr::eval {
namespace detail {

struct SourceLaneScratch {
  void ensure_items(const std::size_t count) {
    lanes.resize(count);
    positions.resize(count);
    times.resize(count);
    parent_times.resize(count);
    weights.resize(count);
    terminal.resize(count);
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
  std::vector<double> parent_times;
  std::vector<double> weights;
  std::vector<std::uint8_t> terminal;
  std::vector<double> cdf_totals;
  std::vector<double> knots;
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
    q[i] = leaves.q(source_lane, physical_row);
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
    SourceLaneFill *out) {
  if (lanes == nullptr && frame.source_lanes_identity) {
    prepare_source_leaf_batch<Kind, true>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch);
  } else {
    prepare_source_leaf_batch<Kind, false>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch);
  }
  evaluate_prepared_source_leaf_batch<Kind>(*leaf_batch, out);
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
    SourceLaneFill *out) {
  switch (static_cast<leaf::DistKind>(source_program.leaf_dist_kind)) {
  case leaf::DistKind::Lognormal:
    source_lane_leaf_program_kind<leaf::DistKind::Lognormal>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch, out);
    break;
  case leaf::DistKind::Gamma:
    source_lane_leaf_program_kind<leaf::DistKind::Gamma>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch, out);
    break;
  case leaf::DistKind::Exgauss:
    source_lane_leaf_program_kind<leaf::DistKind::Exgauss>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch, out);
    break;
  case leaf::DistKind::LBA:
    source_lane_leaf_program_kind<leaf::DistKind::LBA>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch, out);
    break;
  case leaf::DistKind::RDM:
    source_lane_leaf_program_kind<leaf::DistKind::RDM>(
        source_program, workspace, frame, lanes, count,
        elapsed_time, leaf_batch, out);
    break;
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
    const std::size_t depth);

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

inline DensityWindow source_time_window(const CompiledMathProgram &program, semantic::Index id,
    CompiledLaneWorkspace *work, const CompiledLaneFrame &frame, std::size_t lane) {
  using Kind = CompiledMathSourceProductProgramKind;
  const auto &source = program.source_programs[id];
  if (source.kind == Kind::FixedTime) {
    const double t = frame.time(source.fixed_time_id, lane);
    return {t, t};
  }
  if (source.kind == Kind::PoolKOfN) {
    DensityWindow bounds{std::numeric_limits<double>::infinity(), 0.0};
    for (int i = 0; i < source.member_programs.size; ++i) {
      const auto member = program.source_program_members[source.member_programs.offset + i];
      const auto w = source_time_window(program, member, work, frame, lane);
      bounds.lower = std::min(bounds.lower, w.lower);
      bounds.upper = std::max(bounds.upper, w.upper);
    }
    return bounds;
  }
  if (source.leaf_index < 0 || static_cast<leaf::DistKind>(source.leaf_dist_kind) != leaf::DistKind::Exgauss)
    return {};
  const auto leaf = work->source_state().leaf_batch(source.leaf_index);
  const int row = leaf.physical_row(work->source_lane(frame, lane));
  const auto w = exgauss_time_window(leaf.onset(row) + leaf.t0(row),
      leaf.param(0, row), leaf.param(1, row), leaf.param(2, row));
  if (source.kind == Kind::LeafAbsolute) return w;
  const auto onset = source_time_window(program, source.onset_source_program_id, work, frame, lane);
  return {onset.lower + source.leaf_onset_lag + w.lower,
          onset.upper + source.leaf_onset_lag + w.upper};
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
    const std::size_t depth) {
  auto &scratch = source_workspace->layer(depth);
  scratch.out.assign(count, fill_mask);
  const auto &onset_program = program.source_programs[source_program.onset_source_program_id];
  if (onset_program.kind == CompiledMathSourceProductProgramKind::FixedTime) {
    source_lane_leaf_program(source_program, workspace, frame, lanes, count,
        [&](const std::size_t i, const ExactLaneLeafBatchView &leaf, const int row) {
          const double onset = frame.time(onset_program.fixed_time_id, compiled_frame_lane(lanes, i));
          return std::isfinite(onset)
              ? times[i] - onset - source_program.leaf_onset_lag - leaf.onset(row) - leaf.t0(row)
              : -std::numeric_limits<double>::infinity();
        }, &scratch.leaf_batch, &scratch.out);
    return scratch.out;
  }
  const bool need_pdf = (fill_mask & kLeafChannelPdf) != 0U;
  const bool need_cdf =
      (fill_mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U;
  const auto shifted_mask = static_cast<std::uint8_t>(
      (need_pdf ? kLeafChannelPdf : 0U) |
      (need_cdf ? kLeafChannelCdf : 0U));

  scratch.ensure_items(kExactExpandedLaneTileSize);
  if (need_cdf) {
    scratch.cdf_totals.resize(count);
    std::fill(
        scratch.cdf_totals.begin(),
        scratch.cdf_totals.end(),
        std::numeric_limits<double>::quiet_NaN());
  }
  std::size_t child_count = 0;
  bool has_terminal = false;
  const auto flush = [&] {
    if (!child_count) return;
    const auto &onset = evaluate_source_program_lanes(
        program,
        source_program.onset_source_program_id,
        workspace,
        frame,
        scratch.lanes.data(),
        scratch.times.data(),
        child_count,
        has_terminal ? kLeafChannelPdf | kLeafChannelCdf : kLeafChannelPdf,
        source_workspace,
        depth + 1U);
    scratch.shifted.resize(child_count, shifted_mask);
    source_lane_leaf_program(
        source_program,
        workspace,
        frame,
        scratch.lanes.data(),
        child_count,
        [&](const std::size_t child,
            const ExactLaneLeafBatchView &leaf,
            const int row) {
          if (scratch.terminal[child]) return std::numeric_limits<double>::infinity();
          return scratch.parent_times[child] - scratch.times[child] -
                 source_program.leaf_onset_lag - leaf.onset(row) -
                 leaf.t0(row);
        },
        &scratch.leaf_batch,
        &scratch.shifted);
    for (std::size_t child = 0; child < child_count; ++child) {
      if (scratch.terminal[child]) {
        scratch.cdf_totals[scratch.positions[child]] = onset.cdf[child] * scratch.shifted.cdf[child];
        continue;
      }
      const double onset_density = onset.pdf[child];
      if (!(onset_density > 0.0)) {
        continue;
      }
      const auto parent = scratch.positions[child];
      const double weight = scratch.weights[child] * onset_density;
      if (need_pdf) {
        scratch.out.pdf[parent] += weight * scratch.shifted.pdf[child];
      }
      if (need_cdf) {
        scratch.cdf_totals[parent] += weight * scratch.shifted.cdf[child];
      }
    }
    child_count = 0;
    has_terminal = false;
  };
  constexpr auto order = quadrature::kDefaultFiniteOrder;
  const auto leaf = workspace->source_state().leaf_batch(source_program.leaf_index);
  for (std::size_t i = 0; i < count; ++i) {
    const auto lane = static_cast<std::size_t>(compiled_frame_lane(lanes, i));
    const auto source_lane = workspace->source_lane(frame, lane);
    const auto row = leaf.physical_row(source_lane);
    const double upper = times[i] - source_program.leaf_onset_lag - leaf.onset(row) - leaf.t0(row);
    const double lower = source_program_support(program, source_program.onset_source_program_id, workspace, frame, lane, source_workspace, depth + 1U);
    if (!(upper > lower)) {
      continue;
    }
    if (need_cdf) {
      scratch.cdf_totals[i] = 0.0;
    }
    if (upper == std::numeric_limits<double>::infinity()) {
      if (!need_cdf) continue;
      if (child_count == kExactExpandedLaneTileSize) flush();
      has_terminal = true;
      scratch.lanes[child_count] = compiled_frame_lane(lanes, i);
      scratch.positions[child_count] = i;
      scratch.times[child_count] = upper;
      scratch.parent_times[child_count] = upper;
      scratch.weights[child_count] = 1.0;
      scratch.terminal[child_count++] = 1U;
      continue;
    }
    auto &cuts = scratch.knots;
    cuts.clear();
    if (!program.exgauss_time_sources.empty()) {
      source_time_window(program, source_program.onset_source_program_id,
          workspace, frame, lane).add_knots(lower, upper, cuts);
      if (static_cast<leaf::DistKind>(source_program.leaf_dist_kind) == leaf::DistKind::Exgauss) {
        const auto w = exgauss_time_window(0.0, leaf.param(0, row), leaf.param(1, row), leaf.param(2, row));
        DensityWindow{upper - w.upper, upper - w.lower, upper - w.shoulder}.add_knots(lower, upper, cuts);
      }
      std::sort(cuts.begin(), cuts.end());
    }
    cuts.push_back(upper);
    double left = lower;
    for (const double right : cuts) {
      if (right <= left) continue;
      if (child_count + order > kExactExpandedLaneTileSize) flush();
      const auto nodes = quadrature::map_rule_to_finite_interval<order>(left, right);
      for (std::size_t q = 0; q < order; ++q) {
        scratch.lanes[child_count] = compiled_frame_lane(lanes, i);
        scratch.positions[child_count] = i;
        scratch.times[child_count] = nodes.nodes[q];
        scratch.parent_times[child_count] = times[i];
        scratch.weights[child_count] = nodes.weights[q];
        scratch.terminal[child_count++] = 0U;
      }
      left = right;
    }
  }
  flush();
  for (std::size_t i = 0; i < count; ++i) {
    if (need_pdf) {
      scratch.out.pdf[i] = safe_density(scratch.out.pdf[i]);
    }
    if (need_cdf && std::isfinite(scratch.cdf_totals[i])) {
      const double cdf = clamp_probability(scratch.cdf_totals[i]);
      if ((fill_mask & kLeafChannelCdf) != 0U) {
        scratch.out.cdf[i] = cdf;
      }
      if ((fill_mask & kLeafChannelSurvival) != 0U) {
        scratch.out.survival[i] = clamp_probability(1.0 - cdf);
      }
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
    const std::size_t depth) {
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
        depth + 1U);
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
    const std::size_t depth) {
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
      const double fixed = frame.time(source_program.fixed_time_id, compiled_frame_lane(lanes, i));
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
          return times[i] - leaf.onset(row) - leaf.t0(row);
        },
        &scratch.leaf_batch,
        &scratch.out);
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
        depth);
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
        depth);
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
    SourceLaneFill *out) {
  if (source_program_id == semantic::kInvalidIndex) {
    out->assign(count, fill_mask);
    return *out;
  }
  if (count == 0U) {
    out->resize(0U, fill_mask);
    return *out;
  }
  if (cache_slot == semantic::kInvalidIndex) {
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
        1U);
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
