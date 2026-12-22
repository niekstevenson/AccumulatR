#pragma once

#include "exact_types.hpp"
#include "exact_compiled_math_lowering.hpp"

namespace accumulatr::eval {
namespace detail {

inline semantic::Index exact_complexity_integral_depth_for_node(
    const CompiledMathProgram &program,
    const semantic::Index node_id,
    std::vector<semantic::Index> *memo,
    std::vector<std::uint8_t> *visiting) {
  if (node_id == semantic::kInvalidIndex ||
      static_cast<std::size_t>(node_id) >= program.nodes.size()) {
    return 0;
  }
  const auto node_pos = static_cast<std::size_t>(node_id);
  if ((*memo)[node_pos] != semantic::kInvalidIndex) {
    return (*memo)[node_pos];
  }
  if ((*visiting)[node_pos] != 0U) {
    return 0;
  }
  (*visiting)[node_pos] = 1U;
  const auto &node = program.nodes[node_pos];
  semantic::Index depth{0};
  for (semantic::Index i = 0; i < node.children.size; ++i) {
    const auto child_pos =
        static_cast<std::size_t>(node.children.offset + i);
    if (child_pos >= program.child_nodes.size()) {
      continue;
    }
    depth = std::max(
        depth,
        exact_complexity_integral_depth_for_node(
            program,
            program.child_nodes[child_pos],
            memo,
            visiting));
  }
  if (compiled_math_is_integral_node(node.kind)) {
    const auto root_id = compiled_math_integral_root_id(node);
    semantic::Index child_depth{0};
    if (root_id != semantic::kInvalidIndex &&
        static_cast<std::size_t>(root_id) < program.roots.size()) {
      child_depth =
          exact_complexity_integral_depth_for_node(
              program,
              program.roots[static_cast<std::size_t>(root_id)].node_id,
              memo,
              visiting);
    }
    depth = std::max(depth, static_cast<semantic::Index>(child_depth + 1));
  }
  (*visiting)[node_pos] = 0U;
  (*memo)[node_pos] = depth;
  return depth;
}

inline semantic::Index exact_complexity_max_integral_depth(
    const CompiledMathProgram &program) {
  std::vector<semantic::Index> memo(
      program.nodes.size(), semantic::kInvalidIndex);
  std::vector<std::uint8_t> visiting(program.nodes.size(), 0U);
  semantic::Index out{0};
  for (const auto &root : program.roots) {
    out =
        std::max(
            out,
            exact_complexity_integral_depth_for_node(
                program, root.node_id, &memo, &visiting));
  }
  return out;
}

inline void exact_complexity_finalize(ExactVariantBuildState *plan) {
  if (plan->complexity_metrics == nullptr) {
    return;
  }
  auto &metrics = *plan->complexity_metrics;
  const auto &program = plan->compiled_math;
  metrics.compiled_root_count =
      static_cast<semantic::Index>(program.roots.size());
  metrics.compiled_node_count =
      static_cast<semantic::Index>(program.nodes.size());
  metrics.integral_node_count = 0;
  for (const auto &node : program.nodes) {
    if (compiled_math_is_integral_node(node.kind)) {
      ++metrics.integral_node_count;
    }
  }
  metrics.integral_kernel_count =
      static_cast<semantic::Index>(program.integral_kernels.size());
  metrics.source_product_integral_kernel_count = 0;
  metrics.generic_integral_kernel_count = 0;
  for (const auto &kernel : program.integral_kernels) {
    if (kernel.execution.kind == CompiledMathExecutionKind::Schedule) {
      ++metrics.generic_integral_kernel_count;
    } else {
      ++metrics.source_product_integral_kernel_count;
    }
  }
  metrics.max_integral_depth =
      exact_complexity_max_integral_depth(program);
}

inline semantic::Index push_source_product_program(
    CompiledMathProgram *program,
    CompiledMathSourceProductProgram source_program) {
  const auto id = static_cast<semantic::Index>(
      program->source_programs.size());
  program->source_programs.push_back(
      source_program);
  return id;
}

inline semantic::Index compile_source_product_base_program(
    ExactVariantBuildState *plan,
    const semantic::Index source_id,
    const semantic::Index source_view_id,
    const bool cdf_strict = false);

inline semantic::Index compile_source_product_leaf_program(
    ExactVariantBuildState *plan,
    const ExactSourceKernel &kernel) {
  CompiledMathSourceProductProgram source_program;
  source_program.kind = CompiledMathSourceProductProgramKind::LeafAbsolute;
  source_program.source_id = kernel.source_id;
  source_program.leaf_index = kernel.leaf_index;
  if (kernel.leaf_index != semantic::kInvalidIndex &&
      static_cast<std::size_t>(kernel.leaf_index) <
          plan->program.leaf_descriptors.size()) {
    const auto &leaf =
        plan->program.leaf_descriptors[
            static_cast<std::size_t>(kernel.leaf_index)];
    source_program.leaf_dist_kind = leaf.dist_kind;
  }
  return push_source_product_program(&plan->compiled_math, source_program);
}

inline semantic::Index compile_source_product_onset_program(
    ExactVariantBuildState *plan,
    const ExactSourceKernel &kernel,
    const semantic::Index source_view_id) {
  CompiledMathSourceProductProgram source_program;
  source_program.kind = CompiledMathSourceProductProgramKind::OnsetConvolution;
  source_program.source_id = kernel.source_id;
  source_program.leaf_index = kernel.leaf_index;
  source_program.onset_source_program_id =
      compile_source_product_base_program(
          plan, kernel.onset_source_id, source_view_id);
  if (kernel.leaf_index != semantic::kInvalidIndex &&
      static_cast<std::size_t>(kernel.leaf_index) <
          plan->program.leaf_descriptors.size()) {
    const auto &leaf =
        plan->program.leaf_descriptors[
            static_cast<std::size_t>(kernel.leaf_index)];
    source_program.leaf_dist_kind = leaf.dist_kind;
    source_program.leaf_onset_lag = leaf.onset_lag;
  }
  return push_source_product_program(&plan->compiled_math, source_program);
}

inline semantic::Index compile_source_product_pool_program(
    ExactVariantBuildState *plan,
    const ExactSourceKernel &kernel,
    const semantic::Index source_view_id,
    const bool cdf_strict) {
  auto &program = plan->compiled_math;
  CompiledMathSourceProductProgram source_program;
  source_program.kind = CompiledMathSourceProductProgramKind::PoolKOfN;
  source_program.source_id = kernel.source_id;
  source_program.pool_k = kernel.pool_k;
  std::vector<semantic::Index> member_programs;
  member_programs.reserve(
      static_cast<std::size_t>(kernel.pool_member_count));
  const auto member_end = kernel.pool_member_offset + kernel.pool_member_count;
  for (semantic::Index i = kernel.pool_member_offset; i < member_end; ++i) {
    const auto member_source =
        plan->program.pool_member_source_ids[
            static_cast<std::size_t>(i)];
    member_programs.push_back(
        compile_source_product_base_program(
            plan, member_source, source_view_id, cdf_strict));
  }
  const auto member_offset = static_cast<semantic::Index>(
      program.source_program_members.size());
  program.source_program_members.insert(
      program.source_program_members.end(),
      member_programs.begin(),
      member_programs.end());
  source_program.member_programs = CompiledMathIndexSpan{
      member_offset,
      kernel.pool_member_count};
  return push_source_product_program(&program, source_program);
}

inline semantic::Index compile_source_product_kernel_program(
    ExactVariantBuildState *plan,
    const semantic::Index source_id,
    const semantic::Index source_view_id,
    bool cdf_strict = false) {
  cdf_strict = cdf_strict && source_view_id > 0 && source_id >= 0 &&
      static_cast<std::size_t>(source_id) < plan->source_kernels.size() &&
      plan->source_kernels[source_id].kind == CompiledSourceChannelKernelKind::PoolKOfN;
  const ExactSourceProgramCompileKey key{
      source_id,
      source_view_id == semantic::kInvalidIndex ? 0 : source_view_id, cdf_strict};
  const auto existing = plan->source_kernel_program_index.find(key);
  if (existing != plan->source_kernel_program_index.end()) {
    return existing->second;
  }
  semantic::Index program_id = semantic::kInvalidIndex;
  if (source_id == semantic::kInvalidIndex ||
      static_cast<std::size_t>(source_id) >= plan->source_kernels.size()) {
    CompiledMathSourceProductProgram source_program;
    source_program.kind = CompiledMathSourceProductProgramKind::ConstantZero;
    program_id =
        push_source_product_program(&plan->compiled_math, source_program);
  } else {
    const auto &kernel =
        plan->source_kernels[static_cast<std::size_t>(source_id)];
    switch (kernel.kind) {
    case CompiledSourceChannelKernelKind::LeafAbsolute:
      program_id = compile_source_product_leaf_program(
          plan, kernel);
      break;
    case CompiledSourceChannelKernelKind::LeafOnsetConvolution:
      program_id = compile_source_product_onset_program(
          plan, kernel, key.source_view_id);
      break;
    case CompiledSourceChannelKernelKind::PoolKOfN:
      program_id = compile_source_product_pool_program(
          plan, kernel, key.source_view_id, cdf_strict);
      break;
    case CompiledSourceChannelKernelKind::Invalid:
      break;
    }
    if (program_id == semantic::kInvalidIndex) {
      CompiledMathSourceProductProgram source_program;
      source_program.kind = CompiledMathSourceProductProgramKind::ConstantZero;
      program_id =
          push_source_product_program(&plan->compiled_math, source_program);
    }
  }
  plan->source_kernel_program_index.emplace(key, program_id);
  return program_id;
}

inline semantic::Index compile_source_product_base_program(
    ExactVariantBuildState *plan,
    const semantic::Index source_id,
    const semantic::Index source_view_id,
    const bool cdf_strict) {
  const ExactSourceProgramCompileKey key{
      source_id,
      source_view_id == semantic::kInvalidIndex ? 0 : source_view_id, cdf_strict};
  const auto existing = plan->source_base_program_index.find(key);
  if (existing != plan->source_base_program_index.end()) {
    return existing->second;
  }
  for (const auto &binding : plan->compiled_math.source_time_bindings[key.source_view_id]) {
    if (binding.first == source_id) {
      CompiledMathSourceProductProgram fixed;
      fixed.kind = CompiledMathSourceProductProgramKind::FixedTime;
      fixed.source_id = source_id;
      fixed.fixed_time_id = binding.second;
      fixed.cdf_strict = cdf_strict;
      const auto id = push_source_product_program(&plan->compiled_math, fixed);
      plan->source_base_program_index.emplace(key, id);
      return id;
    }
  }
  const auto id = compile_source_product_kernel_program(plan, source_id, key.source_view_id, cdf_strict);
  plan->source_base_program_index.emplace(key, id);
  return id;
}

inline semantic::Index compile_source_product_channel_program(
    ExactVariantBuildState *plan, CompiledMathSourceProductChannel *channel) {
  if (channel->source_product_program_id == semantic::kInvalidIndex) {
    channel->source_product_program_id = compile_source_product_kernel_program(
        plan, channel->source_id, channel->source_view_id, channel->cdf_strict);
  }
  return channel->source_product_program_id;
}

inline CompiledMathSourceProductOps compile_source_product_ops_for_factor_span(
    ExactVariantBuildState *plan,
    const CompiledMathIndexSpan factors) {
  auto *program = &plan->compiled_math;
  const auto offset = static_cast<semantic::Index>(
      program->source_product_ops.size());
  std::size_t pdf_count = 0U;
  bool observed_leaves = !factors.empty();
  for (semantic::Index i = 0; i < factors.size; ++i) {
    const auto factor_pos =
        static_cast<std::size_t>(factors.offset + i);
    const auto &factor =
        program->source_value_factors[factor_pos];
    const auto channel_pos =
        static_cast<std::size_t>(factor.source_product_channel_id);
    const auto &channel =
        program->source_product_channels[channel_pos];
    const auto value_mask =
        compiled_math_source_factor_channel_mask(factor.kind);
    const auto program_id =
        compile_source_product_channel_program(
            plan,
            &program->source_product_channels[channel_pos]);
    CompiledMathSourceProductOp op;
    op.source_product_program_id = program_id;
    op.time_id = channel.time_id;
    op.time_cap_id = channel.time_cap_id;
    op.value_channel_mask = value_mask;
    op.fill_channel_mask = value_mask;
    program->source_product_ops.push_back(op);
    pdf_count += factor.kind == CompiledMathNodeKind::SourcePdf;
    observed_leaves = observed_leaves && value_mask && op.time_cap_id < 0 &&
        op.time_id == int(CompiledMathTimeSlot::Observed) &&
        program->source_programs[program_id].kind == CompiledMathSourceProductProgramKind::LeafAbsolute;
  }
  return CompiledMathSourceProductOps{
      offset,
      static_cast<semantic::Index>(
          program->source_product_ops.size() -
          static_cast<std::size_t>(offset)),
      pdf_count > 1U, observed_leaves};
}

inline void compile_source_product_execution_ops(
    ExactVariantBuildState *plan,
    CompiledMathExecutionPlan *execution) {
  auto &program = plan->compiled_math;
  if (execution->kind == CompiledMathExecutionKind::SourceProduct) {
    execution->source_product_ops =
        compile_source_product_ops_for_factor_span(
            plan, execution->source_value_factors);
    return;
  }
  if (execution->kind != CompiledMathExecutionKind::SourceProductSum) {
    return;
  }
  execution->source_product_ops =
      compile_source_product_ops_for_factor_span(
          plan, execution->source_value_factors);
  for (semantic::Index i = 0; i < execution->source_product_terms.size; ++i) {
    auto &term = program.source_product_terms[
        static_cast<std::size_t>(execution->source_product_terms.offset + i)];
    term.source_product_ops =
        compile_source_product_ops_for_factor_span(
            plan, term.source_value_factors);
  }
}

inline void compile_source_product_execution_programs(
    ExactVariantBuildState *plan) {
  auto &program = plan->compiled_math;
  plan->source_kernel_program_index.clear();
  plan->source_base_program_index.clear();
  program.source_product_ops.clear();
  program.source_programs.clear();
  program.source_program_members.clear();
  for (auto &channel : program.source_product_channels) {
    channel.source_product_program_id = semantic::kInvalidIndex;
  }
  for (auto &kernel : program.integral_kernels) {
    compile_source_product_execution_ops(plan, &kernel.execution);
  }
  for (auto &root : program.roots) {
    compile_source_product_execution_ops(plan, &root.execution);
  }
}

inline semantic::Index compile_source_node_program(
    ExactVariantBuildState *plan,
    const CompiledMathNode &node) {
  CompiledMathSourceProductChannel channel;
  channel.source_id = node.subject_id;
  channel.source_view_id =
      node.source_view_id == semantic::kInvalidIndex ? 0 : node.source_view_id;
  channel.time_id = node.time_id;
  channel.time_cap_id = node.aux_id;
  channel.cdf_strict = node.aux2_id == 1;
  channel.required_channels =
      compiled_math_source_factor_channel_mask(node.kind);
  return compile_source_product_channel_program(plan, &channel);
}

inline void compile_source_node_programs(ExactVariantBuildState *plan) {
  auto &program = plan->compiled_math;
  for (auto &node : program.nodes) {
    if (!compiled_math_is_source_value_node(node.kind)) {
      continue;
    }
    node.source_program_id = compile_source_node_program(plan, node);
  }
}

template <typename Visitor>
inline void visit_source_product_execution_ops(
    const CompiledMathProgram &program,
    const CompiledMathExecutionPlan &execution,
    Visitor &&visit) {
  if (execution.kind == CompiledMathExecutionKind::SourceProduct) {
    visit(execution.source_product_ops);
    return;
  }
  if (execution.kind != CompiledMathExecutionKind::SourceProductSum) {
    return;
  }
  visit(execution.source_product_ops);
  for (semantic::Index i = 0; i < execution.source_product_terms.size; ++i) {
    const auto &term = program.source_product_terms[
        static_cast<std::size_t>(execution.source_product_terms.offset + i)];
    visit(term.source_product_ops);
  }
}

inline void compile_source_program_cache_slots(CompiledMathProgram *program) {
  // Cache a distribution query, not just a distribution. The same kernel can
  // be evaluated at several observed or latent times in one frame.
  std::map<std::array<semantic::Index, 3>, semantic::Index> queries;
  const auto query = [&](semantic::Index source, semantic::Index time, semantic::Index cap) {
    return queries.emplace(std::array<semantic::Index, 3>{source, time, cap},
        static_cast<semantic::Index>(queries.size())).first->second;
  };
  for (auto &node : program->nodes) {
    if (compiled_math_is_source_value_node(node.kind))
      node.source_cache_slot = query(node.source_program_id, node.time_id, node.aux_id);
  }
  for (auto &op : program->source_product_ops) {
    if (op.value_channel_mask) op.cache_slot = query(op.source_product_program_id, op.time_id, op.time_cap_id);
  }
  std::vector<std::size_t> counts(queries.size());
  std::vector<std::uint8_t> masks(queries.size()), reused(queries.size());
  const auto mark = [&](const CompiledMathExecutionPlan &execution) {
    std::fill(counts.begin(), counts.end(), 0U);
    std::fill(masks.begin(), masks.end(), 0U);
    visit_source_product_execution_ops(*program, execution, [&](const CompiledMathSourceProductOps ops) {
      for (semantic::Index i = 0; i < ops.size; ++i) {
        const auto &op = program->source_product_ops[ops.offset + i];
        if (op.cache_slot < 0) continue;
        ++counts[op.cache_slot];
        masks[op.cache_slot] |= op.value_channel_mask;
      }
    });
    visit_source_product_execution_ops(*program, execution, [&](const CompiledMathSourceProductOps ops) {
      for (semantic::Index i = 0; i < ops.size; ++i) {
        auto &op = program->source_product_ops[ops.offset + i];
        if (op.cache_slot >= 0 && counts[op.cache_slot] > 1U) {
          reused[op.cache_slot] = 1U;
          op.fill_channel_mask |= masks[op.cache_slot];
        }
      }
    });
  };
  for (const auto &kernel : program->integral_kernels) mark(kernel.execution);
  for (const auto &root : program->roots) {
    mark(root.execution);
    if (root.execution.kind != CompiledMathExecutionKind::Schedule) continue;
    std::fill(counts.begin(), counts.end(), 0U);
    for (semantic::Index i = 0; i < root.schedule.size; ++i) {
      const auto &node = program->nodes[program->root_schedule_nodes[root.schedule.offset + i]];
      if (node.source_cache_slot >= 0 && ++counts[node.source_cache_slot] > 1U) reused[node.source_cache_slot] = 1U;
    }
  }
  std::vector<semantic::Index> slots(queries.size(), semantic::kInvalidIndex);
  program->source_program_cache_count = 0;
  for (std::size_t i = 0; i < slots.size(); ++i) if (reused[i]) slots[i] = program->source_program_cache_count++;
  for (auto &node : program->nodes) if (node.source_cache_slot >= 0) node.source_cache_slot = slots[node.source_cache_slot];
  for (auto &op : program->source_product_ops) if (op.cache_slot >= 0) op.cache_slot = slots[op.cache_slot];
}

inline void validate_compiled_source_program_references(
    const CompiledMathProgram &program) {
  for (std::size_t i = 0;
       i < program.source_product_ops.size();
       ++i) {
    const auto &op = program.source_product_ops[i];
    if (op.value_channel_mask != 0U &&
        (op.source_product_program_id == semantic::kInvalidIndex ||
         static_cast<std::size_t>(op.source_product_program_id) >=
             program.source_programs.size())) {
      throw std::runtime_error(
          "source-product op " + std::to_string(i) +
          " has no compiled source-product program");
    }
  }
  for (std::size_t i = 0; i < program.nodes.size(); ++i) {
    const auto &node = program.nodes[i];
    if (!compiled_math_is_source_value_node(node.kind)) {
      continue;
    }
    if (node.source_program_id == semantic::kInvalidIndex ||
        static_cast<std::size_t>(node.source_program_id) >=
            program.source_programs.size()) {
      throw std::runtime_error(
          "source node " + std::to_string(i) +
          " has no compiled source arithmetic program");
    }
  }
}

inline void finalize_compiled_math_time_slots(CompiledMathProgram *program) {
  semantic::Index count =
      static_cast<semantic::Index>(CompiledMathTimeSlot::Infinity) + 1U;
  const auto include = [&](const semantic::Index time_id) {
    if (time_id != semantic::kInvalidIndex && time_id >= count) {
      count = time_id + 1U;
    }
  };
  for (const auto &node : program->nodes) {
    include(node.time_id);
    if (compiled_math_is_source_value_node(node.kind) || compiled_math_is_integral_node(node.kind) ||
        node.kind == CompiledMathNodeKind::TimeGate ||
        node.kind == CompiledMathNodeKind::StrictTimeGate) {
      include(node.aux_id);
    }
  }
  for (const auto &kernel : program->integral_kernels) {
    include(kernel.bind_time_id);
  }
  for (const auto &op : program->source_product_ops) {
    if (op.value_channel_mask == 0U) {
      continue;
    }
    include(op.time_id);
    include(op.time_cap_id);
  }
  for (const auto &source : program->source_programs) include(source.fixed_time_id);
  program->time_slot_count = count;
}

} // namespace detail
} // namespace accumulatr::eval
