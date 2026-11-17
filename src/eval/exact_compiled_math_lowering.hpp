#pragma once

#include "exact_types.hpp"

namespace accumulatr::eval {
namespace detail {

inline semantic::Index compile_expr_value_node(
    ExactVariantBuildState *plan,
    semantic::Index expr_id,
    CompiledMathValueKind value_kind,
    semantic::Index time_id =
        static_cast<semantic::Index>(CompiledMathTimeSlot::Observed),
    semantic::Index source_view_id = 0);

inline semantic::Index compile_expr_distribution_node(
    ExactVariantBuildState *plan,
    semantic::Index expr_id,
    CompiledMathValueKind value_kind,
    semantic::Index time_id,
    semantic::Index source_view_id);

inline semantic::Index compile_joint_source_node(
    ExactVariantBuildState *plan, CompiledMathNodeKind kind,
    semantic::Index source, semantic::Index time);

inline semantic::Index compile_expr_source_node(
    ExactVariantBuildState *plan,
    const CompiledMathNodeKind kind,
    const semantic::Index source_id,
    const semantic::Index time_id =
        static_cast<semantic::Index>(CompiledMathTimeSlot::Observed),
    const semantic::Index source_view_id = 0) {
  if (source_view_id == 0 && !plan->source_kernel_independent[source_id]) {
    return compile_joint_source_node(plan, kind, source_id, time_id);
  }
  return compiled_math_source_node(
      &plan->compiled_math,
      kind,
      source_id,
      time_id,
      source_view_id);
}

inline semantic::Index compile_integral_zero_to_current_node(
    ExactVariantBuildState *plan,
    const semantic::Index integrand_node,
    const semantic::Index time_id =
        static_cast<semantic::Index>(CompiledMathTimeSlot::Observed),
    const semantic::Index source_view_id = 0,
    const semantic::Index bind_time_id = semantic::kInvalidIndex) {
  const auto integrand_root =
      compiled_math_make_root(&plan->compiled_math, integrand_node);
  return compiled_math_integral_node(
      &plan->compiled_math,
      CompiledMathNodeKind::ProbabilityIntegral,
      integrand_root,
      time_id,
      source_view_id,
      bind_time_id);
}

inline semantic::Index compile_expr_value_node_raw(
    ExactVariantBuildState *plan,
    const semantic::Index expr_id,
    const CompiledMathValueKind value_kind,
    const semantic::Index time_id,
    const semantic::Index source_view_id = 0) {
  const auto &program = plan->program;
  const auto &kernel = plan->expr_kernels[static_cast<std::size_t>(expr_id)];
  const auto constant = [&](const double value) {
    return compiled_math_constant(&plan->compiled_math, value);
  };
  const auto complement = [&](const semantic::Index child) {
    return compiled_math_unary_node(
        &plan->compiled_math,
        CompiledMathNodeKind::Complement,
        child,
        CompiledMathValueKind::Cdf);
  };
  switch (kernel.kind) {
  case semantic::ExprKind::Impossible:
    if (value_kind == CompiledMathValueKind::Survival) {
      return constant(1.0);
    }
    return constant(0.0);

  case semantic::ExprKind::TrueExpr:
    if (value_kind == CompiledMathValueKind::Density) {
      return constant(0.0);
    }
    return constant(1.0);

  case semantic::ExprKind::Event:
    if (value_kind == CompiledMathValueKind::Density) {
      return compile_expr_source_node(
          plan,
          CompiledMathNodeKind::SourcePdf,
          kernel.event_source_id,
          time_id,
          source_view_id);
    }
    if (value_kind == CompiledMathValueKind::Cdf) {
      return compile_expr_source_node(
          plan,
          CompiledMathNodeKind::SourceCdf,
          kernel.event_source_id,
          time_id,
          source_view_id);
    }
    return compile_expr_source_node(
        plan,
        CompiledMathNodeKind::SourceSurvival,
        kernel.event_source_id,
        time_id,
        source_view_id);

  case semantic::ExprKind::And:
  case semantic::ExprKind::Or:
    return compile_expr_distribution_node(
        plan,
        expr_id,
        value_kind,
        time_id,
        source_view_id);

  case semantic::ExprKind::Not: {
    const auto child =
        program.expr_args[static_cast<std::size_t>(kernel.children.offset)];
    if (value_kind == CompiledMathValueKind::Cdf) {
      return complement(
          compile_expr_value_node(
              plan,
              child,
              CompiledMathValueKind::Cdf,
              time_id,
              source_view_id));
    }
    if (value_kind == CompiledMathValueKind::Survival) {
      return compile_expr_value_node(
          plan,
          child,
          CompiledMathValueKind::Cdf,
          time_id,
          source_view_id);
    }
    return compiled_math_unary_node(
        &plan->compiled_math,
        CompiledMathNodeKind::Negate,
        compile_expr_value_node(
            plan,
            child,
            CompiledMathValueKind::Density,
            time_id,
            source_view_id),
        CompiledMathValueKind::Density);
  }

  case semantic::ExprKind::Guard:
    return compile_expr_distribution_node(
        plan,
        expr_id,
        value_kind,
        time_id,
        source_view_id);
  }

  throw std::runtime_error(
      "exact expression compilation reached unsupported expression " +
      std::to_string(expr_id));
}

inline semantic::Index compile_expr_value_node(
    ExactVariantBuildState *plan,
    const semantic::Index expr_id,
    const CompiledMathValueKind value_kind,
    const semantic::Index time_id,
    const semantic::Index source_view_id) {
  return compile_expr_value_node_raw(
      plan, expr_id, value_kind, time_id, source_view_id);
}

inline semantic::Index compiled_math_root_node_id(
    const CompiledMathProgram &program,
    const semantic::Index root_id) {
  if (root_id == semantic::kInvalidIndex) {
    return semantic::kInvalidIndex;
  }
  return program.roots[static_cast<std::size_t>(root_id)].node_id;
}

} // namespace detail
} // namespace accumulatr::eval
