#pragma once

#include "leaf_kernel.hpp"
#include "compiled_math_kernel_planning.hpp"
#include "compiled_probability.hpp"
#include "exact_compiled_math_finalize.hpp"

namespace accumulatr::eval::detail {

inline void compiled_integral_source_leaves(
    const CompiledMathProgram &program, const semantic::Index id,
    std::vector<semantic::Index> *leaves) {
  if (id < 0) return;
  const auto &source = program.source_programs[id];
  if (source.leaf_index >= 0) leaves->push_back(source.leaf_index);
  compiled_integral_source_leaves(program, source.onset_source_program_id, leaves);
  for (semantic::Index i = 0; i < source.member_programs.size; ++i) {
    compiled_integral_source_leaves(program,
        program.source_program_members[source.member_programs.offset + i], leaves);
  }
}

inline void compiled_integral_dependencies(
    const CompiledMathProgram &program, const semantic::Index id,
    std::vector<semantic::Index> *bound,
    std::vector<semantic::Index> *leaves,
    std::vector<semantic::Index> *times) {
  const auto &node = program.nodes[id];
  const auto include_time = [&](semantic::Index time) {
    if (time != semantic::kInvalidIndex &&
        time != static_cast<semantic::Index>(CompiledMathTimeSlot::Zero) &&
        time != static_cast<semantic::Index>(CompiledMathTimeSlot::Infinity) &&
        std::find(bound->begin(), bound->end(), time) == bound->end()) times->push_back(time);
  };
  if (compiled_math_is_integral_node(node.kind)) {
    include_time(node.time_id);
    include_time(node.aux_id);
    bound->push_back(compiled_math_integral_bind_time_id(node));
    compiled_integral_dependencies(program,
        program.roots[node.subject_id].node_id, bound, leaves, times);
    bound->pop_back();
    return;
  }
  if (compiled_math_is_source_value_node(node.kind)) {
    include_time(node.time_id);
    include_time(node.aux_id);
    for (const auto &binding : program.source_time_bindings[node.source_view_id]) {
      include_time(binding.second);
    }
    compiled_integral_source_leaves(program, node.source_program_id, leaves);
  } else if (node.kind == CompiledMathNodeKind::TimeGate ||
             node.kind == CompiledMathNodeKind::StrictTimeGate) {
    include_time(node.time_id);
    include_time(node.aux_id);

  }
  for (semantic::Index i = 0; i < node.children.size; ++i) {
    compiled_integral_dependencies(program,
        program.child_nodes[node.children.offset + i], bound, leaves, times);
  }
}

// A density can be inside an inner marginalization. Its support still bounds
// the outer completion time, after removing bindings owned by inner integrals.
inline void compiled_integral_support(ExactVariantBuildState *plan,
    const semantic::Index id, const semantic::Index time,
    std::vector<semantic::Index> *bound, std::vector<semantic::Index> *supports) {
  auto &program = plan->compiled_math;
  const auto node = program.nodes[id];
  if (compiled_math_is_integral_node(node.kind)) {
    const auto inner = compiled_math_integral_bind_time_id(node);
    if (inner == time) return;
    bound->push_back(inner);
    compiled_integral_support(plan, program.roots[node.subject_id].node_id, time, bound, supports);
    bound->pop_back();
  } else if ((node.kind == CompiledMathNodeKind::SourcePdf || node.kind == CompiledMathNodeKind::SourceCdf) &&
             node.time_id == time) {
    auto bindings = program.source_time_bindings[node.source_view_id];
    bindings.erase(std::remove_if(bindings.begin(), bindings.end(), [&](const auto &binding) {
      return std::find(bound->begin(), bound->end(), binding.second) != bound->end();
    }), bindings.end());
    const auto view = compiled_math_source_view(&program, std::move(bindings));
    supports->push_back(compile_source_product_kernel_program(plan, node.subject_id, view));
  } else if (node.kind == CompiledMathNodeKind::Sum || node.kind == CompiledMathNodeKind::CleanSignedSum) {
    // Products vanish below their latest lower support; sums below their
    // earliest. Reuse the order-statistic support kernel for these extrema.
    const auto extreme = [&](std::vector<semantic::Index> members, bool maximum) {
      std::sort(members.begin(), members.end());
      members.erase(std::unique(members.begin(), members.end()), members.end());
      if (members.size() == 1U) return members.front();
      CompiledMathSourceProductProgram support;
      support.kind = CompiledMathSourceProductProgramKind::PoolKOfN;
      support.pool_k = maximum ? members.size() : 1;
      support.member_programs = {static_cast<semantic::Index>(program.source_program_members.size()),
                                static_cast<semantic::Index>(members.size())};
      program.source_program_members.insert(program.source_program_members.end(), members.begin(), members.end());
      return push_source_product_program(&program, support);
    };
    std::vector<semantic::Index> alternatives;
    for (semantic::Index i = 0; i < node.children.size; ++i) {
      std::vector<semantic::Index> branch;
      compiled_integral_support(plan, program.child_nodes[node.children.offset + i], time, bound, &branch);
      if (branch.empty()) return;
      alternatives.push_back(extreme(std::move(branch), true));
    }
    if (!alternatives.empty()) supports->push_back(extreme(std::move(alternatives), false));
  } else if (node.kind == CompiledMathNodeKind::Product ||
             node.kind == CompiledMathNodeKind::TimeGate || node.kind == CompiledMathNodeKind::StrictTimeGate ||
             node.kind == CompiledMathNodeKind::ClampProbability || node.kind == CompiledMathNodeKind::Negate) {
    for (semantic::Index i = 0; i < node.children.size; ++i)
      compiled_integral_support(plan, program.child_nodes[node.children.offset + i], time, bound, supports);
  }
}

inline void compile_cumulative_integral_dependencies(ExactVariantBuildState *plan) {
  auto *program = &plan->compiled_math;
  for (auto &kernel : program->integral_kernels) {
    std::vector<semantic::Index> bound{kernel.bind_time_id};
    auto &leaves = kernel.cumulative_leaves;
    compiled_integral_dependencies(*program,
        program->roots[kernel.root_id].node_id, &bound, &leaves, &kernel.cumulative_times);
    std::sort(leaves.begin(), leaves.end());
    leaves.erase(std::unique(leaves.begin(), leaves.end()), leaves.end());
    auto &times = kernel.cumulative_times;
    std::sort(times.begin(), times.end());
    times.erase(std::unique(times.begin(), times.end()), times.end());
    bound.clear();
    compiled_integral_support(plan, program->roots[kernel.root_id].node_id,
        kernel.bind_time_id, &bound, &kernel.support_programs);
    auto &bounds = kernel.support_programs;
    std::sort(bounds.begin(), bounds.end());
    bounds.erase(std::unique(bounds.begin(), bounds.end()), bounds.end());

    // For f(t) times probability factors, the CDF checks mass missed by quadrature.
    const auto &execution = kernel.execution;
    int densities = 0;
    std::vector<CompiledMathSourceProductOp> factors;
    const auto measure = [&](const CompiledMathSourceProductOps ops) {
      for (semantic::Index i = 0; i < ops.size; ++i) {
        auto op = program->source_product_ops[ops.offset + i];
        if (op.value_channel_mask & 1U) {
          ++densities;
          const auto initial = op.source_product_program_id;
          if (op.time_id == kernel.bind_time_id && op.time_cap_id < 0 && initial >= 0 &&
              program->source_programs[initial].kind == CompiledMathSourceProductProgramKind::LeafAbsolute)
            kernel.density_measure = initial;
          op.value_channel_mask &= ~1U;
          op.fill_channel_mask &= ~1U;
        }
        if (op.value_channel_mask) factors.push_back(op);
      }
    };
    if (execution.kind == CompiledMathExecutionKind::SourceProduct) {
      measure(execution.source_product_ops);
    } else if (execution.kind == CompiledMathExecutionKind::SourceProductSum &&
               execution.source_product_terms.size == 1) {
      const auto &term = program->source_product_terms[execution.source_product_terms.offset];
      if (term.sign == 1.0 && term.integral_factor_nodes.empty() &&
          term.time_gate_nodes.empty()) {
        measure(execution.source_product_ops);
        measure(term.source_product_ops);
      }
    }
    if (densities != 1) kernel.density_measure = semantic::kInvalidIndex;
    if (kernel.density_measure >= 0) {
      // For a pure ordering of absolute clocks, only relative onsets
      // matter when integrating over the full support.
      kernel.translation_invariant = std::all_of(factors.begin(), factors.end(), [&](const auto &op) {
        return op.time_id == kernel.bind_time_id && op.time_cap_id < 0 &&
            program->source_programs[op.source_product_program_id].kind ==
                CompiledMathSourceProductProgramKind::LeafAbsolute;
      });
      // Each evaluation batch has one shared-trigger state. Eliminate
      // identically zero factors or integrate the remaining density directly.
      const auto &table = plan->trigger_state_table;
      if (kernel.translation_invariant && table.states.size() > 1) {
        for (const auto &state : table.states) {
          auto absent = [&](int id) {
            const int leaf = program->source_programs[id].leaf_index;
            const int trigger = plan->program.leaf_descriptors[leaf].trigger_index;
            return trigger >= 0 && !table.shared_started_values[state.shared_started_offset + trigger];
          };
          bool zero = absent(kernel.density_measure), lone = true;
          for (const auto &op : factors) {
            if (!absent(op.source_product_program_id)) lone = false;
            else if (op.value_channel_mask & kLeafChannelCdf) zero = true;
          }
          kernel.trigger_reductions.push_back(zero ? IntegralReduction::Zero :
              lone ? IntegralReduction::Cdf : IntegralReduction::Integrate);
        }
      }
      kernel.density_factors.offset = program->source_product_ops.size();
      kernel.density_factors.size = factors.size();
      program->source_product_ops.insert(program->source_product_ops.end(), factors.begin(), factors.end());
    }
  }
}

} // namespace accumulatr::eval::detail
