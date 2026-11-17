#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "../semantic/model.hpp"

namespace accumulatr::eval {
namespace detail {

enum class ExactRelation : std::uint8_t {
  Unknown = 0,
  Before = 1,
  At = 2,
  After = 3
};

struct ExactIndexSpan {
  semantic::Index offset{0};
  semantic::Index size{0};

  [[nodiscard]] bool empty() const noexcept {
    return size == 0;
  }
};

struct ExactSourceOrderFact {
  semantic::Index before_source_id{semantic::kInvalidIndex};
  semantic::Index after_source_id{semantic::kInvalidIndex};
};

struct ExactRelationTemplate {
  std::vector<semantic::Index> source_ids;
  std::vector<ExactRelation> relations;

  bool empty() const noexcept {
    return source_ids.empty();
  }
};

inline double clean_signed_value(const double value) {
  return std::isfinite(value) ? value : 0.0;
}

} // namespace detail
} // namespace accumulatr::eval
