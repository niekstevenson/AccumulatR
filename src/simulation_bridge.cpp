#include <Rcpp.h>

#include "simulation.hpp"
#include "../inst/include/AccumulatR/api.hpp"

// [[Rcpp::export(rng = false)]]
SEXP make_simulation_context_cpp() {
  return R_MakeExternalPtr(nullptr, R_NilValue, R_NilValue);
}

// Simulation collapses the repeated bounds in each accumulator block.
// [[Rcpp::export(rng = false)]]
Rcpp::List observation_bounds_cpp(Rcpp::List data, int n_trials, int max_rank, int rows_per_trial = 1) {
  const auto column = [&](const char *name, double fallback) -> Rcpp::NumericVector {
    if (!data.containsElementNamed(name)) return Rcpp::NumericVector(n_trials, fallback);
    SEXP input = data[name];
    if (XLENGTH(input) != n_trials * rows_per_trial)
      Rcpp::stop("Observation bounds require one trial_df row per accumulator per trial");
    if (!Rf_isNumeric(input) ||
        (Rf_isObject(input) && !Rcpp::as<bool>(Rcpp::Function("is.numeric", R_BaseEnv)(input))))
      Rcpp::stop("Observation bound column '%s' must contain numbers or NA", name);
    const bool logical = TYPEOF(input) == LGLSXP;
    const Rcpp::NumericVector values = Rcpp::as<Rcpp::NumericVector>(input);
    Rcpp::NumericVector result = Rcpp::no_init(n_trials);
    int row = 0;
    for (int trial = 0; trial < n_trials; ++trial) {
      for (int j = 0; j < rows_per_trial; ++j) {
        double value = values[row++];
        if (logical || std::isnan(value)) {
          if (!R_IsNA(value)) Rcpp::stop("Observation bound column '%s' must contain numbers or NA", name);
          value = fallback;
        }
        if (value < 0) Rcpp::stop("Observation bounds must be non-negative numbers");
        if (j == 0) result[trial] = value;
        else if (value != result[trial])
          Rcpp::stop("Observation bounds must be constant within each trial");
      }
    }
    return result;
  };
  const auto lt = column("LT", 0), ut = column("UT", R_PosInf);
  const auto lc = column("LC", 0), uc = column("UC", R_PosInf);
  for (int i = 0; i < n_trials; ++i) {
    if (!(lt[i] < ut[i])) Rcpp::stop("Truncation bounds require finite LT and UT > LT");
    if (lc[i] > uc[i]) Rcpp::stop("Censoring bounds require LC <= UC");
    if (lc[i] > ut[i] || uc[i] < lt[i])
      Rcpp::stop("Censoring bounds require LC <= UT and UC >= LT");
    if (max_rank > 1 && (lt[i] > 0 || std::isfinite(ut[i]) || lc[i] > 0 || std::isfinite(uc[i])))
      Rcpp::stop("ranked observations do not support censoring or truncation");
  }
  return Rcpp::List::create(Rcpp::_["LT"] = lt, Rcpp::_["UT"] = ut,
                            Rcpp::_["LC"] = lc, Rcpp::_["UC"] = uc);
}

// [[Rcpp::export]]
SEXP simulate_cpp(SEXP prep, SEXP context,
                  SEXP parameters, SEXP component, SEXP onset,
                  const bool keep_detail, const bool keep_component, SEXP trial_df) {
  using namespace accumulatr::simulation;
  auto *native = static_cast<Program *>(R_ExternalPtrAddr(context));
  // Serialization drops the native address and finalizer; initialize both together.
  if (native == nullptr) {
    native = new Program(Rcpp::List(prep));
    R_SetExternalPtrAddr(context, native);
    R_SetExternalPtrProtected(context, Rf_getAttrib(Rcpp::List(prep)["outcomes"], R_NamesSymbol));
    Rcpp::XPtr<Program>(context).setDeleteFinalizer();
  }
  const auto &program = *native;
  const auto &model = program.model;
  const int n_leaves = model.leaves.size();
  const int stride = Rf_nrows(parameters);
  const int n_trials = stride / n_leaves;
  const int weight_start = Rf_ncols(parameters) - program.weight_param_count;
  const double *parameter_values = REAL(parameters);
  const int *component_codes = component == R_NilValue ? nullptr : INTEGER(component);
  const double *onsets = onset == R_NilValue ? nullptr : REAL(onset);
  const double *lt = nullptr, *ut = nullptr, *lc = nullptr, *uc = nullptr;
  Rcpp::List window;
  if (!Rf_isNull(trial_df)) {
    const Rcpp::List data(trial_df);
    const bool censor = data.containsElementNamed("LC") || data.containsElementNamed("UC");
    if (censor || data.containsElementNamed("LT") || data.containsElementNamed("UT")) {
      window = observation_bounds_cpp(data, n_trials, program.readouts, n_leaves);
      lt = REAL(window["LT"]);
      ut = REAL(window["UT"]);
      if (censor) {
        lc = REAL(window["LC"]);
        uc = REAL(window["UC"]);
      }
    }
  }
  const int n_bounds = lc ? 4 : lt ? 2 : 0;
  const int n_columns = 1 + 2 * program.readouts + keep_component + (lc != nullptr) + n_bounds;
  const SEXP outcome_names = R_ExternalPtrProtected(context);
  Rcpp::List output(n_columns);
  Rcpp::CharacterVector names(n_columns);
  int next = 0;
  const auto add_column = [&](const std::string &name, SEXP values) {
    names[next] = name;
    output[next++] = values;
  };
  Rcpp::IntegerVector trials = Rcpp::no_init(n_trials);
  add_column("trials", trials);
  std::vector<Rcpp::CharacterVector> responses;
  std::vector<Rcpp::NumericVector> times;
  for (int rank = 0; rank < program.readouts; ++rank) {
    responses.emplace_back(n_trials, NA_STRING);
    times.emplace_back(Rcpp::no_init(n_trials));
    const auto suffix = rank == 0 ? "" : std::to_string(rank + 1);
    add_column("R" + suffix, responses.back());
    add_column("rt" + suffix, times.back());
  }
  Rcpp::CharacterVector components(keep_component ? n_trials : 0);
  if (keep_component) add_column("component", components);
  int *missingness = nullptr;
  if (lc) {
    Rcpp::IntegerVector code(n_trials, NA_INTEGER);
    add_column("missingness", code);
    missingness = INTEGER(code);
  }
  Rcpp::List details(keep_detail ? n_trials : 0);
  Trial trial(program);
  int retained = 0;
  for (int i = 0; i < n_trials; ++i) {
    const double *params = parameter_values + i * n_leaves;
    int chosen = trial.sample(params, stride, weight_start,
      component_codes ? component_codes[i] : NA_INTEGER, onsets ? onsets + i*n_leaves : nullptr);
    if (lt && trial.labels.front() != accumulatr::semantic::kInvalidIndex) {
      const double time = trial.result(trial.candidates.front()).time;
      if (time < lt[i] || time > ut[i]) continue;
      if (lc && (time < lc[i] || time > uc[i])) {
        missingness[retained] = time < lc[i] ? 1 : 2;
        trial.times.front() = NA_REAL;
      }
    }
    const int row = retained++;
    trials[row] = i + 1;
    const auto& plan = program.components[chosen];
    if (keep_component) components[row] = model.components[chosen].id;
    if (keep_detail) details[row] = trial.detail(chosen);
    for (int rank = 0; rank < program.readouts; ++rank) {
      if (trial.labels[rank] != accumulatr::semantic::kInvalidIndex)
        responses[rank][row] = STRING_ELT(outcome_names, trial.labels[rank]);
      times[rank][row] = trial.times[rank];
    }
    if (keep_detail && plan.readouts > 1) {
      Rcpp::IntegerVector ranks(plan.readouts);
      Rcpp::CharacterVector labels(plan.readouts, NA_STRING);
      Rcpp::NumericVector values(plan.readouts, NA_REAL);
      for (int rank = 0; rank < plan.readouts; ++rank) {
        ranks[rank] = rank + 1;
        labels[rank] = responses[rank][row];
        values[rank] = times[rank][row];
      }
      Rcpp::List detail(details[row]);
      Rcpp::List ranked = Rcpp::List::create(
          Rcpp::Named("rank") = ranks, Rcpp::Named("label") = labels,
          Rcpp::Named("time") = values);
      ranked.attr("class") = "data.frame";
      ranked.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, -plan.readouts);
      detail["ranked_outcomes"] = ranked;
      details[row] = detail;
    }
  }
  if (n_bounds) {
    const Rcpp::CharacterVector bound_names = window.names();
    for (int i = 0; i < n_bounds; ++i) {
      Rcpp::NumericVector values = window[i];
      if (retained < n_trials) {
        for (int j = 0; j < retained; ++j) values[j] = values[trials[j] - 1];
      }
      add_column(Rcpp::as<std::string>(bound_names[i]), values);
    }
  }
  output.attr("names") = names;
  if (retained < n_trials) {
    for (R_xlen_t i = 0; i < output.size(); ++i)
      output[i] = Rf_lengthgets(output[i], retained);
    if (keep_detail) details = Rf_lengthgets(details, retained);
  }
  output.attr("class") = "data.frame";
  output.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, -retained);
  if (keep_detail) output.attr("details") = details;
  return output;
}

namespace {
const accumulatr::SimulationAPI* native_simulation_api() {
  using namespace accumulatr::simulation;
  static const accumulatr::SimulationAPI api{
    [](SEXP prep) -> void* { return new Program(Rcpp::List(prep)); },
    [](void* p) { delete static_cast<Program*>(p); },
    [](const void* p) -> void* { return new Trial(*static_cast<const Program*>(p)); },
    [](void* w) { delete static_cast<Trial*>(w); },
    [](const void* p, void* w, const double* parameters, int stride, int columns,
       int component, const double* onsets, const char** labels, double* times) {
      const auto& program = *static_cast<const Program*>(p);
      auto& trial = *static_cast<Trial*>(w);
      int chosen = trial.sample(parameters,stride,columns-program.weight_param_count,component,onsets);
      for (int rank = 0; rank < program.readouts; ++rank) {
        const auto label = trial.labels[rank];
        labels[rank] = label == accumulatr::semantic::kInvalidIndex
            ? nullptr : program.model.outcomes[label].label.c_str();
        times[rank] = trial.times[rank];
      }
      return chosen;
    },
    [](int distribution, const double* row, int stride) {
      return accumulatr::leaf::sample_time(static_cast<accumulatr::leaf::DistKind>(distribution),row,stride);
    }
  };
  return &api;
}
}
// [[Rcpp::init]]
void register_simulation_api(DllInfo* dll) {
  R_RegisterCCallable("AccumulatR", "simulation_api_1", reinterpret_cast<DL_FUNC>(&native_simulation_api));
}
