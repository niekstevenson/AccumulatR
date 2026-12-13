#pragma once

#include <cstdint>
#include <vector>

#include "exact_common_types.hpp"

namespace accumulatr::eval {
namespace detail {

enum class ExactTransitionGuardKind : std::uint8_t {
  SourceBefore = 0,
  SourceAfter = 1,
  ExprBefore = 2,
  ExprAfter = 3
};

struct ExactTransitionGuard {
  ExactTransitionGuardKind kind{ExactTransitionGuardKind::SourceBefore};
  semantic::Index subject_id{semantic::kInvalidIndex};
};

struct ExactTransitionGuardSet {
  std::vector<ExactTransitionGuard> guards;
  [[nodiscard]] bool empty() const noexcept {
    return guards.empty();
  }
};

struct ExactSymbolicTransitionTime {
  semantic::Index release_source_id{semantic::kInvalidIndex};
  ExactTransitionGuardSet readiness;
  ExactTransitionGuardSet guards;
  std::vector<ExactSourceOrderFact> source_order_facts;
  ExactRelationTemplate relation_template;
};

struct ExactSymbolicTransitionScenario {
  ExactSymbolicTransitionTime transition;
  semantic::Index probability_root_id{semantic::kInvalidIndex};
};

} // namespace detail
} // namespace accumulatr::eval
