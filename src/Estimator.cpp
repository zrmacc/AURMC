// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

// For debugging: Rcpp::Rcout << << std::endl; 

// ----------------------------------------------------------------------------
// Utilities.
// ----------------------------------------------------------------------------

// Check if Value is in Vector
// 
// @param a Value to search for.
// @param b Vector to search.
// @return bool.
bool IsIn(const double &a, const arma::vec &b) {
  return arma::any(b == a);
}


// Union
// 
// @param a Vector.
// @param b Vector.
// @return Vector.
arma::colvec Union(const arma::colvec &a, const arma::colvec &b) {
  arma::colvec out = arma::unique(arma::join_cols(a, b));
  return out;
}


// Truncate
//
// @param time Vector of time points.
// @param tau Truncation time.
// @return Truncated vector.
arma::colvec Truncate(const arma::colvec &time, const double tau) {
  
  // Find indices where time > tau.
  arma::uvec indices = find(time > tau);  
  
  // No truncation required.
  if (indices.is_empty()) {
    return time;  
  }

  arma::colvec truncated = time;
  
  // Set elements at indices to tau.
  truncated(indices).fill(tau);  
  return arma::unique(truncated);
}


// Integration weights
//
// Return the coefficient applied to the curve value at each grid point for a
// left, right, or trapezoidal sum.
arma::colvec IntegrationWeights(
    const arma::colvec &time,
    const std::string &int_method
) {
  const int n_time = time.size();
  if (n_time < 2) {
    throw std::invalid_argument("At least two distinct time points are required");
  }

  const arma::colvec delta_t = arma::diff(time);
  if (arma::any(delta_t <= 0)) {
    throw std::invalid_argument("Evaluation times must be strictly increasing");
  }

  arma::colvec weights = arma::zeros(n_time);
  if (int_method == "left") {
    weights.subvec(0, n_time - 2) = delta_t;
  } else if (int_method == "right") {
    weights.subvec(1, n_time - 1) = delta_t;
  } else if (int_method == "trapezoid") {
    weights.subvec(0, n_time - 2) += 0.5 * delta_t;
    weights.subvec(1, n_time - 1) += 0.5 * delta_t;
  } else {
    throw std::invalid_argument("Invalid integration method");
  }
  return weights;
}


// ----------------------------------------------------------------------------
// Value matrix.
// ----------------------------------------------------------------------------

// Tabulate Value Matrix Cpp
//
// Tabulate \eqn{D_{i}(t)} with subjects as rows and evaluation times as columns.
//  
// @param eval_times Evaluation times.
// @param idx Unique subject index. 
// @param time Observation time.
// @param value Observation value.
// @return Numeric matrix.

arma::mat ValueMatrixCpp(
    const arma::colvec eval_times,
    const arma::colvec idx,
    const arma::colvec time,
    const arma::colvec value
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Create a subject by evaluation times matrix, where
  // D(i, t) is subject i's current value at time t.
  const int n_times = eval_times.size();
  arma::mat dmat = arma::zeros(n, n_times);
  
  // Loop over subjects.
  for(int i = 0; i < n; i++) {
    
    // Current subject.
    arma::uvec subj_indices = arma::find(idx == unique_idx(i));
    arma::colvec subj_times = time.elem(subj_indices);
    arma::colvec subj_values = value.elem(subj_indices);
    const double last_time = subj_times.max();
    
    // Initialize.
    double current_value = 0;
    double next_value = 0;

    // Loop over evaluation times.
    for(int j = 0; j < n_times; j++) {

      const double current_time = eval_times(j);
      // When the grid skips the endpoint, the first later column stays zero.
      if (current_time > last_time) {
        break;
      }

      arma::uvec indices = arma::find(subj_times <= current_time);
      if (!indices.is_empty()) {
        next_value = subj_values(indices(indices.n_elem - 1));
      }

      if (std::isfinite(next_value)) {
        current_value = next_value;
      }

      dmat(i, j) = current_value;

      if (current_time == last_time) {
        break;
      }
    }
  }
  return dmat;
}


//' Tabulate Value Matrix R
//'
//' Tabulate \eqn{D_{i}(t)} with subjects as rows and evaluation times as columns.
//'
//' @param eval_times Evaluation times.
//' @param idx Unique subject index.
//' @param time Observation time.
//' @param value Observation value.
//' @return Numeric matrix.
// [[Rcpp::export]]

SEXP ValueMatrixR(
    const arma::colvec eval_times,
    const arma::colvec idx,
    const arma::colvec time,
    const arma::colvec value
){
  return Rcpp::wrap(ValueMatrixCpp(eval_times, idx, time, value));
}


// ----------------------------------------------------------------------------
// At risk matrix.
// ----------------------------------------------------------------------------


//' Tabulate At-Risk Matrix R
//'
//' Construct a subject (row) by evaluation time (col) matrix.
//'  
//' @param eval_times Evaluation times.
//' @param idx Unique subject index. 
//' @param time Observation time.
//' @return Numeric matrix.
// [[Rcpp::export]]

SEXP AtRiskMatrixR(
    const arma::colvec eval_times,
    const arma::colvec idx,
    const arma::colvec time
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Create a subject by evaluation times matrix, where
  // Y(i, t) is 1 if subject i is at-risk at time t.
  const int n_times = eval_times.size();
  arma::mat y = arma::zeros(n, n_times);
  
  // Loop over subjects.
  for(int i=0; i<n; i++) {
    
    // Current subject.
    arma::colvec subj_times = time.elem(arma::find(idx == unique_idx(i)));
    
    // Subject is at risk until time > the subject's last time.
    double subj_last_time = subj_times.max();

    // Loop over times.
    for(int j = 0; j < n_times; j++) {
      
      double current_time = eval_times(j);

      if(current_time <= subj_last_time) {
        y(i, j) = 1;
      } else {
        break;
      }
    }
  }
  return Rcpp::wrap(y);
}


// ----------------------------------------------------------------------------


// Tabulate At-Risk Matrix Cpp
//
// Construct a subject (row) by evaluation time (col) matrix.
//  
// @param eval_times Evaluation times.
// @param idx Unique subject index. 
// @param time Observation time.
// @return Numeric matrix.

arma::mat AtRiskMatrixCpp(
    const arma::colvec eval_times,
    const arma::colvec idx,
    const arma::colvec time
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Create a subject by evaluation times matrix, where
  // Y[i, t] is 1 if subject i is at-risk at time t.
  const int n_times = eval_times.size();
  arma::mat y = arma::zeros(n, n_times);
  
  // Loop over subjects.
  for(int i = 0; i < n; i++) {
    
    // Current subject.
    arma::uvec subj_indices = arma::find(idx == unique_idx(i));
    arma::colvec subj_times = time.elem(subj_indices);
    
    // Subject is at risk until time > the subject's last time.
    double subj_last_time = subj_times.max();
    
    // Loop over times.
    for(int j = 0; j < n_times; j++) {
      
      double current_time = eval_times(j);

      if(current_time <= subj_last_time) {
        y(i, j) = 1;
      } else {
        break;
      }
    }
  }
  return y;
}


// ----------------------------------------------------------------------------
// Kaplan Meier.
// ----------------------------------------------------------------------------


//' Tabulate Kaplan Meier R
//'
//' Constructs a matrix with evaluation times as rows, and 4 columns:
//' * time Evaluation times.
//' * nar Number at risk.
//' * surv Left-limit survival probability, \eqn{\hat S(t-)}.
//' * haz Hazard.
//'  
//' @param eval_times Evaluation times.
//' @param idx Unique subject index.
//' @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
//' @param time Observation time.
//' @return Data.frame.
// [[Rcpp::export]]

SEXP KaplanMeierR(
    const arma::colvec eval_times,
    const arma::colvec idx,
    const arma::colvec status,
    const arma::colvec time
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Unique times.
  arma::colvec unique_times = Union(eval_times, arma::unique(time));
  const int n_unique_time = unique_times.size();
  
  // Censoring, death, and at risk counts.
  arma::colvec censor(n_unique_time);
  arma::colvec death(n_unique_time);
  arma::colvec nar(n_unique_time);
  
  // Loop over unique times.
  double current_nar = n;

  for(int i = 0; i < n_unique_time; i++) {
    
    double current_time = unique_times(i);
    const arma::colvec current_status = status.elem(arma::find(time == current_time));
    
    nar(i) = current_nar;
    censor(i) = arma::sum(current_status == 0.0);
    death(i) = arma::sum(current_status == 2.0);
    
    // Update NAR.
    current_nar -= censor(i) + death(i);
  }
  
  // Hazard.
  const arma::colvec haz = death / nar;
  
  // Left-limit survival probability. At time t_j this product contains only
  // hazard increments at times strictly before t_j.
  const arma::colvec surv_after = arma::cumprod(1 - haz);
  arma::colvec surv = arma::ones(n_unique_time);
  if(n_unique_time > 1) {
    surv.tail(n_unique_time - 1) = surv_after.head(n_unique_time - 1);
  }
  
  // Restrict to evaluation times.
  const int n_eval_time = eval_times.size();
  arma::colvec nar_out(n_eval_time);
  arma::colvec haz_out(n_eval_time);
  arma::colvec surv_out(n_eval_time);

  int pointer = 0;
  for(int i = 0; i < n_unique_time; i++) {
    
    double current_time = unique_times(i);
    if(IsIn(current_time, eval_times)) {
      nar_out(pointer) = nar(i);
      haz_out(pointer) = haz(i);
      surv_out(pointer) = surv(i);
      pointer += 1;
    }
    
  }

  // Output.
  return Rcpp::DataFrame::create(
    Rcpp::Named("time")=eval_times,
    Rcpp::Named("nar")=nar_out,
    Rcpp::Named("surv")=surv_out,
    Rcpp::Named("haz")=haz_out
  );
}


// ----------------------------------------------------------------------------


// Tabulate Kaplan Meier Cpp
//  
// Constructs a matrix with evaluation times as rows, and 4 columns:
// * time Evaluation times.
// * nar Number at risk.
// * surv Left-limit survival probability, S(t-).
// * haz Hazard.
//
// @param eval_times Evaluation times.
// @param idx Unique subject index.
// @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
// @param time Observation time.
// @return Numeric matrix.

arma::mat KaplanMeierCpp(
    const arma::colvec eval_times,
    const arma::colvec idx,
    const arma::colvec status,
    const arma::colvec time
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Unique times.
  arma::colvec unique_times = Union(eval_times, arma::unique(time));
  const int n_unique_time = unique_times.size();
  
  // Censoring, death, and at risk counts.
  arma::colvec censor(n_unique_time);
  arma::colvec death(n_unique_time);
  arma::colvec nar(n_unique_time);
  
  // Loop over unique times.
  double current_nar = n;

  for(int i = 0; i < n_unique_time; i++) {
    
    double current_time = unique_times(i);
    const arma::colvec current_status = status.elem(arma::find(time == current_time));
    
    nar(i) = current_nar;
    censor(i) = arma::sum(current_status == 0.0);
    death(i) = arma::sum(current_status == 2.0);
    
    // Update NAR.
    current_nar -= censor(i) + death(i);
  }
  
  // Hazard.
  const arma::colvec haz = death / nar;
  
  // Left-limit survival probability. At time t_j this product contains only
  // hazard increments at times strictly before t_j.
  const arma::colvec surv_after = arma::cumprod(1 - haz);
  arma::colvec surv = arma::ones(n_unique_time);
  if(n_unique_time > 1) {
    surv.tail(n_unique_time - 1) = surv_after.head(n_unique_time - 1);
  }
  
  // Restrict to evaluation times.
  const int n_eval_time = eval_times.size();
  arma::colvec nar_out(n_eval_time);
  arma::colvec haz_out(n_eval_time);
  arma::colvec surv_out(n_eval_time);

  int pointer = 0;
  for(int i = 0; i < n_unique_time; i++) {
    
    double current_time = unique_times(i);
    if(IsIn(current_time, eval_times)) {
      nar_out(pointer) = nar(i);
      haz_out(pointer) = haz(i);
      surv_out(pointer) = surv(i);
      pointer += 1;
    }
    
  }
  
  // Output.
  arma::mat out = arma::join_rows(eval_times, nar_out, surv_out, haz_out);
  return out;
}


// ----------------------------------------------------------------------------
// Estimators.
// ----------------------------------------------------------------------------

//' Tabulate Estimator R
//'  
//' @param idx Unique subject index. 
//' @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
//' @param time Observation time.
//' @param value Observation value.
//' @param eval_times Evaluation times. If omitted, defaults to the
//' unique values of time.
//' @param int_method Integration method, selected from "left", "right", "trapezoid".
//' @param replace_na Replace NaN with zero? Default: FALSE.
//' @param return_auc Return the AUC? Default: FALSE.
//' @param trunc_time Truncation time? Optional. If omitted, defaults
//' to the maximum evaluation time.
//' @return Data.frame.
// [[Rcpp::export]]

SEXP EstimatorR(
  const arma::colvec idx,
  const arma::colvec status,
  const arma::colvec time,
  const arma::colvec value,
  const Rcpp::Nullable<Rcpp::NumericVector> eval_times=R_NilValue,
  const std::string int_method = "trapezoid",
  const bool replace_na=false,
  const bool return_auc=false,
  const Rcpp::Nullable<double> trunc_time=R_NilValue
){

  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();

  // Unique times.
  // Armadillo's unique function sorts the values in ascending order.
  arma::colvec unique_times;
  if(eval_times.isNotNull()) {
    unique_times = Rcpp::as<arma::colvec>(eval_times);
    unique_times = arma::unique(unique_times);
  } else {
    unique_times = arma::unique(time);
  }

  // Truncate.
  if(trunc_time.isNotNull()) {
    double tau = Rcpp::as<double>(trunc_time);
    unique_times = Truncate(unique_times, tau);
  } 
  // Tabulate D_{i}(t).
  arma::mat value_mat = ValueMatrixCpp(unique_times, idx, time, value);

  // Estimate d(t).
  arma::colvec d = arma::trans(arma::sum(value_mat, 0)) / n;
  
  // Kaplan-Meier.
  arma::mat km_mat = KaplanMeierCpp(unique_times, idx, status, time);
  if(replace_na) {
  	km_mat.replace(arma::datum::nan, 0);
  }

  const arma::colvec nar = km_mat.col(1);
  const arma::colvec surv = km_mat.col(2);
  const arma::colvec haz = km_mat.col(3);

  // Proportion at risk.
  const arma::colvec y = nar / n;

  // Expectation E{D(t)}.
  arma::colvec exp = surv % (d / y);
  if(replace_na) {
  	exp.replace(arma::datum::nan, 0);
  }

  if(return_auc) {
    const arma::colvec weights = IntegrationWeights(unique_times, int_method);
    double auc = arma::sum(weights % exp);
    return Rcpp::wrap(auc);

  }

  // Output.
  return Rcpp::DataFrame::create(
    Rcpp::Named("time")=unique_times,
    Rcpp::Named("nar")=nar,
    Rcpp::Named("y")=y,
    Rcpp::Named("haz")=haz,
    Rcpp::Named("surv")=surv,
    Rcpp::Named("d")=d,
    Rcpp::Named("exp")=exp
  );
}


// ----------------------------------------------------------------------------


// Tabulate Estimator Cpp
//
// If AUC is requested, returns 1x1 AUC. Otherwise, returns the estimator
// at each evaluation time.
//  
// @param eval_times Evaluation times.
// @param idx Unique subject index. 
// @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
// @param time Observation time.
// @param value Observation value.
// @param int_method Integration method, selected from "left", "right", "trapezoid".
// @param replace_na Replace NaN with zero?
// @param return_auc Return the AUC?
// @return Numeric vector.

arma::mat EstimatorCpp(
  arma::colvec eval_times,
  const arma::colvec idx,
  const arma::colvec status,
  const arma::colvec time,
  const double trunc_time,
  const arma::colvec value,
  const std::string int_method = "trapezoid",
  const bool replace_na=false,
  const bool return_auc=false
){

  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Evaluation times.
  eval_times = Truncate(eval_times, trunc_time);
  // Tabulate D_{i}(t).
  arma::mat value_mat = ValueMatrixCpp(eval_times, idx, time, value);

  // Estimate d(t).
  arma::colvec d = arma::trans(arma::sum(value_mat, 0)) / n;
  
  // Construct Kaplan-Meier curve: evalulation time (row) by 2.
  arma::mat km_mat =  KaplanMeierCpp(eval_times, idx, status, time);
  if(replace_na) {
  	km_mat.replace(arma::datum::nan, 0);
  }
  arma::colvec y = km_mat.col(1) / n;
  arma::colvec surv = km_mat.col(2);
  arma::colvec haz = km_mat.col(3);

  // Expectation: E{D(t)}.
  arma::colvec exp = surv % (d / y);
  if(replace_na) {
  	exp.replace(arma::datum::nan, 0);
  }

  if(return_auc) {
    const arma::colvec weights = IntegrationWeights(eval_times, int_method);
    double auc = arma::sum(weights % exp);
    arma::mat out(1, 1);
    out(0, 0) = auc;
    return out;

  } else {

    arma::mat out = arma::join_rows(eval_times, y, haz, surv);
    out = arma::join_rows(out, d, exp);
  	return out;

  }
}


// ----------------------------------------------------------------------------
// Bootstrap
// ----------------------------------------------------------------------------

//' Draw Bootstrap R
//'  
//' @param idx Unique subject index. 
//' @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
//' @param time Observation time.
//' @param value Observation value.
//' @return Numeric matrix.
// [[Rcpp::export]]

SEXP DrawBootstrapR(
  const arma::colvec idx,
  const arma::colvec status,
  const arma::colvec time,
  const arma::colvec value
){

  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();

  // Bind columns to form matrix.
  arma::mat data = arma::join_rows(idx, status, time, value);

  // Bootstrap.
  arma::mat boot(0, 4);
  for(int i=0; i<n; i++) {

    const int draw = arma::randi(arma::distr_param(0, n - 1));
    const int draw_idx = unique_idx(draw);
    arma::mat slice = data.rows(arma::find(idx == draw_idx));
    slice.col(0) = i * arma::ones(slice.n_rows);
    boot = arma::join_cols(boot, slice);

  }

  return Rcpp::wrap(boot);
}


// ----------------------------------------------------------------------------


// Draw Bootstrap Cpp
//  
// @param idx Unique subject index. 
// @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
// @param time Observation time.
// @param value Observation value.
// @return Numeric matrix.

arma::mat DrawBootstrapCpp(
  const arma::colvec idx,
  const arma::colvec status,
  const arma::colvec time,
  const arma::colvec value
){

  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();

  // Bind columns to form matrix.
  arma::mat data = arma::join_rows(idx, status, time, value);
  

  // Bootstrap.
  arma::mat boot(0, 4);
  for(int i=0; i<n; i++) {

    const int draw = arma::randi(arma::distr_param(0, n - 1));
    const int draw_idx = unique_idx(draw);
    arma::mat slice = data.rows(arma::find(idx == draw_idx));
    slice.col(0) = i * arma::ones(slice.n_rows);
    boot = arma::join_cols(boot, slice);

  }

  return boot;
}


// ----------------------------------------------------------------------------


//' Bootstrap Samples R
//'
//' Returns a bootstrap (row) by statistic (col) matrix. If \code{return_auc = TRUE},
//' the output has a single column, the AUC. If \code{return_auc = FALSE}, the output
//' has a single column for each evaluation time.
//'  
//' @param boot Bootstrap replicates.
//' @param eval_times Evaluation times.
//' @param idx Unique subject index. 
//' @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
//' @param time Observation time.
//' @param value Observation value.
//' @param int_method Integration method, selected from "left", "right", "trapezoid".
//' @param replace_na Replace NaN with zero?
//' @param return_auc Return the AUC?
//' @param trunc_time Truncation time? Optional. If omitted, defaults
//' to the maximum evaluation time.
//' @return Numeric matrix.
// [[Rcpp::export]]

SEXP BootstrapSamplesR(
  const int boot,
  arma::colvec eval_times,
  const arma::colvec idx,
  const arma::colvec status,
  const arma::colvec time,
  const arma::colvec value,
  const std::string int_method = "trapezoid",
  const bool replace_na=false,
  const bool return_auc=false,
  const Rcpp::Nullable<double> trunc_time=R_NilValue
){
  
  // Truncation time.
  double tau;
  if(trunc_time.isNotNull()) {
    tau = Rcpp::as<double>(trunc_time);
    eval_times = Truncate(eval_times, tau);
  } else {
    tau = eval_times.max();
  }

  // Structure to store bootstrap samples.
  arma::mat samples;
  if(return_auc) {
    samples = arma::zeros(boot);
  } else {
    const int n_times = eval_times.size();
    samples = arma::zeros(n_times, boot);
  }

  // Loop over bootstrap samples.
  for(int b=0; b<boot; b++) {

    arma::mat boot_data = DrawBootstrapCpp(idx, status, time, value);

    arma::colvec boot_idx = boot_data.col(0);
    arma::colvec boot_status = boot_data.col(1);
    arma::colvec boot_time = boot_data.col(2);
    arma::colvec boot_value = boot_data.col(3);

    arma::mat est = EstimatorCpp(
      eval_times,
      boot_idx,
      boot_status,
      boot_time,
      tau,
      boot_value,
      int_method,
      replace_na, 
      return_auc
    );

    if(return_auc) {
      samples(b, 0) = est(0, 0);
    } else {
      samples.col(b) = est.col(5);
    }
  }

  return Rcpp::wrap(arma::trans(samples));
}


// ----------------------------------------------------------------------------
// Influence function.
// ----------------------------------------------------------------------------


//' Calculate Mu R
//'
//' Evaluate the quadrature tail associated with
//' \eqn{\mu(t; \tau) = \int_{t}^{\tau}{S(u-)d(u)/y(u)}du}.
//' The current grid point is excluded because the hazard jump at \eqn{t}
//' affects \eqn{\hat S(u-)} only for \eqn{u > t}.
//' 
//' @param d Value of d(t) at each time point.
//' @param surv Value of \eqn{S(t-)} at each time point.
//' @param unique_times Unique values of time t.
//' @param y Value of y(t) at each time point.
//' @param int_method Integration method, selected from "left", "right", "trapezoid".
//' @return Numeric vector of \eqn{\mu(t; tau)}.
// [[Rcpp::export]]
SEXP CalcMuR(
  const arma::colvec d,
  const arma::colvec surv,
  const arma::colvec unique_times,
  const arma::colvec y,
  const std::string int_method = "trapezoid"
) {
  const arma::colvec weights = IntegrationWeights(unique_times, int_method);
  arma::colvec integrand = surv % (d / y);
  
  // Inclusive tail of the quadrature integrand.
  const arma::colvec inclusive_tail = arma::reverse(
    arma::cumsum(arma::reverse(weights % integrand))
  );

  // A hazard jump at grid point j changes left-limit survival only at later
  // grid points. Therefore the influence tail is strictly after j.
  arma::colvec out = arma::zeros(unique_times.size());
  if(unique_times.size() > 1) {
    out.head(unique_times.size() - 1) = inclusive_tail.tail(unique_times.size() - 1);
  }
  return Rcpp::wrap(out);
}


// Calculate Mu Cpp
//
// Evaluate the quadrature tail associated with
// mu(t; tau) = integral_t^tau S(u-)d(u)/y(u)du. The current grid point is
// excluded because the hazard jump at t affects S(u-) only for u > t.
// 
// @param d Value of d(t) at each time point.
// @param surv Value of S(t-) at each time point.
// @param unique_times Unique values of time t.
// @param y Value of y(t) at each time point.
// @param int_method Integration method.
// @return Numeric vector of \eqn{\mu(t; tau)}.
arma::colvec CalcMuCpp(
  const arma::colvec d,
  const arma::colvec surv,
  const arma::colvec unique_times,
  const arma::colvec y,
  const std::string int_method
) {
  const arma::colvec weights = IntegrationWeights(unique_times, int_method);
  arma::colvec integrand = surv % (d / y);
  
  // Inclusive tail of the quadrature integrand.
  const arma::colvec inclusive_tail = arma::reverse(
    arma::cumsum(arma::reverse(weights % integrand))
  );

  // Influence tail strictly after the current grid point.
  arma::colvec out = arma::zeros(unique_times.size());
  if(unique_times.size() > 1) {
    out.head(unique_times.size() - 1) = inclusive_tail.tail(unique_times.size() - 1);
  }
  return out;
}


// ----------------------------------------------------------------------------


//' Calculate Martingale
//'
//' Calculate \eqn{dM_{i}(t) = dN_{i}(t) - Y_{i}(t)d\Lambda(t)}.
//' 
//' @param haz Value of the hazard at each unique time.
//' @param idx Subject index.
//' @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
//' @param time Subject observation times.
//' @param unique_times Unique times at which to obtain the martingale.
//' @return Matrix with subjects as rows and unique times as columns.
// [[Rcpp::export]]
SEXP CalcMartingaleR(
  const arma::colvec haz,
  const arma::colvec idx,
  const arma::colvec status,
  const arma::colvec time,
  const arma::colvec unique_times
) {
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Unique times.
  const int n_times = unique_times.size();
  
  // Create a subject by evaluation times matrix, where
  // dM[i, t] is the martingale increment for subject i at time t.
  arma::mat dm = arma::zeros(n, n_times);
  
  // Loop over subjects.
  for(int i=0; i<n; i++) {
    
    // Time and status for the focus subject.
    arma::colvec subj_times = time.elem(arma::find(idx == unique_idx(i)));
    arma::colvec subj_status = status.elem(arma::find(idx == unique_idx(i)));
    
    // Subject is at risk until time > the subject's last time.
    double subj_last_time = subj_times.max();
    
    // Subject's final status.
    arma::uvec key_final_status = arma::find(
      (subj_times == subj_last_time) %
      ((subj_status == 0.0) + (subj_status == 2.0)),
      1,
      "first"
    );
    double final_status = arma::as_scalar(
      subj_status.elem(key_final_status)
    );
    
    // Loop over times.
    for(int j=0; j<n_times; j++) {
      
      double current_time = unique_times(j);
      double current_haz = haz(j);
      
      // Add dN_{i}(t).
      if(current_time == subj_last_time) {
        if(final_status != 0) {
          dm(i, j) += 1;
        }
      }
      
      // Add -Y_{i}(t)d\Lambda(t).
      if(current_time <= subj_last_time) {
        dm(i, j) -= current_haz;
      } else {
        break;
      }
    }
  }
  return Rcpp::wrap(dm);
}


// Calculate Martingale
//
// Calculate \eqn{dM_{i}(t) = dN_{i}(t) - Y_{i}(t)d\Lambda(t)}.
// 
// @param haz Value of the hazard at each unique time.
// @param idx Subject index.
// @param status Subject status.
// @param time Subject observation times.
// @param unique_times Unique times at which to obtain the martingale.
// @return Matrix with subjects as rows and unique times as columns.

arma::mat CalcMartingaleCpp(
    const arma::colvec haz,
    const arma::colvec idx,
    const arma::colvec status,
    const arma::colvec time,
    const arma::colvec unique_times
) {
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Unique times.
  const int n_times = unique_times.size();
  
  // Create a subject by evaluation times matrix, where
  // dM[i, t] is the martingale increment for subject i at time t.
  arma::mat dm = arma::zeros(n, n_times);
  
  // Loop over subjects.
  for(int i=0; i<n; i++) {
    
    // Time and status for the focus subject.
    arma::colvec subj_times = time.elem(arma::find(idx == unique_idx(i)));
    arma::colvec subj_status = status.elem(arma::find(idx == unique_idx(i)));
    
    // Subject is at risk until time > the subject's las time.
    double subj_last_time = subj_times.max();
    
    // Subject's final status.
    arma::uvec key_final_status = arma::find(
      (subj_times == subj_last_time) %
      ((subj_status == 0.0) + (subj_status == 2.0)),
      1,
      "first"
    );
    double final_status = arma::as_scalar(
      subj_status.elem(key_final_status)
    );
    
    // Loop over times.
    for(int j=0; j<n_times; j++) {
      
      double current_time = unique_times(j);
      double current_haz = haz(j);
      
      // Add dN_{i}(t).
      if(current_time == subj_last_time) {
        if(final_status != 0) {
          dm(i, j) += 1;
        }
      }
      
      // Add -Y_{i}(t)d\Lambda(t).
      if(current_time <= subj_last_time) {
        dm(i, j) -= current_haz;
      } else {
        break;  
      }
    }
  }
  return dm;
}


// ----------------------------------------------------------------------------


// Calculate I1
//
// Integrate the martingale increments against the weighted survival tail.
// 
// @param dm Matrix of dM_{i}(t).
// @param mu Vector of mu(t; tau).
// @param survival_risk Denominator y(t), or y(t) times 1 - hazard(t) for the
// product derivative. At an absorbing jump the tail is zero.
// @return Vector with I1 for each subject.
arma::colvec CalcI1Cpp(
    const arma::mat dm,
    const arma::colvec mu,
    const arma::colvec survival_risk
) {
  int n = dm.n_rows;
  arma::colvec out = arma::zeros(n);
  for(int i=0; i<n; i++) {
    arma::colvec dmi = arma::trans(dm.row(i));
    out(i) = -1 * arma::sum(mu % dmi / survival_risk);
  }
  return out;
}


// Calculate I2
//
// Calculate \eqn{I_{2,i} = \int_{0}^{\tau} S(t-)\{D_{i}(t) - d(t)\}/y(t) dt}.
// 
// @param d Vector of d(t).
// @param surv Vector of S(t-).
// @param unique_times Vector of unique times t.
// @param value_mat Matrix of D_{i}(t).
// @param y Vector of y(t).
// @return Vector with I2 for each subject.
arma::colvec CalcI2Cpp(
    const arma::mat d,
    const arma::colvec surv,
    const arma::colvec unique_times,
    const arma::mat value_mat,
    const arma::colvec y,
    const std::string int_method
) {
  int n = value_mat.n_rows;
  arma::colvec out = arma::zeros(n);
  const arma::colvec weights = IntegrationWeights(unique_times, int_method);
  
  // Loop over subjects.
  for(int i=0; i<n; i++) {
    arma::colvec di = arma::trans(value_mat.row(i));
    
    // Integrate.
    out(i) = arma::sum(surv % (di - d) % weights / y);
  }
  return out;
}


// Calculate I3
//
// Calculate \eqn{I_{3,i} = \int_{0}^{\tau} -S(t-)d(t)\{Y_{i}(t) - y(t)\} / y^2(t) dt}.
// 
// @param d Vector of d(t).
// @param risk_mat Matrix of Y_{i}(t).
// @param surv Vector of S(t-).
// @param unique_times Vector of unique times t.
// @param y Vector of y(t).
// @return Vector with I3 for each subject.
arma::colvec CalcI3Cpp(
    const arma::mat d,
    const arma::mat risk_mat,
    const arma::colvec surv,
    const arma::colvec unique_times,
    const arma::colvec y,
    const std::string int_method
) {
  int n = risk_mat.n_rows;
  arma::colvec out = arma::zeros(n);
  const arma::colvec weights = IntegrationWeights(unique_times, int_method);
  
  const arma::colvec y2 = arma::pow(y, 2);
  
  // Loop over subjects.
  for(int i=0; i<n; i++) {
    arma::colvec yi = arma::trans(risk_mat.row(i));
    
    // Integrate.
    out(i) = -1 * arma::sum(surv % d % (yi - y) % weights / y2);
  }
  return out;
}


// ----------------------------------------------------------------------------

namespace {

// A carried value occupies grid points [first, past_last) for one subject.
struct ValueInterval {
  arma::uword subject;
  arma::uword first;
  arma::uword past_last;
  double value;
};

// Visit the disjoint, aligned blocks that cover an interval in the tree.
// Leaves start at leaf_base, and each parent covers its two child blocks.
template <typename Visit>
void ForValueBlocks(const ValueInterval& interval, arma::uword leaf_base, Visit visit) {
  arma::uword first = leaf_base + interval.first;
  arma::uword past_last = leaf_base + interval.past_last;
  while (first < past_last) {
    if (first % 2 != 0) {
      visit(first++);
    }
    if (past_last % 2 != 0) {
      visit(--past_last);
    }
    first /= 2;
    past_last /= 2;
  }
}

} // namespace

//' Estimate the Area and Subject Influence Together
//'
//' Computes the package's one-sample estimator and influence function using
//' intervals of constant carried values and cumulative risk-set contributions.
//'
//' @param idx Consecutive subject indices, grouped and ordered by time within subject.
//' @param status Record status, coded as 0 (censoring), 1 (measurement), or 2 (death).
//' @param time Non-negative record times.
//' @param value Numeric values, with missing updates carried forward.
//' @param trunc_time Positive truncation time within observed follow-up.
//' @param int_method Quadrature rule, one of "left", "right", or "trapezoid".
//' @param km_correction Use the exact Kaplan-Meier product derivative?
//' @return List with the area, subject influence values in index order, and
//'   a roundoff threshold for detecting degenerate multiplier inference.
//' @noRd
// [[Rcpp::export]]
Rcpp::List AURMCFitR(
    const arma::uvec& idx,
    const arma::vec& status,
    const arma::vec& time,
    const arma::vec& value,
    const double trunc_time,
    const std::string& int_method,
    const bool km_correction = false
) {
  const arma::uword rows = idx.n_elem;
  if (rows == 0 || status.n_elem != rows || time.n_elem != rows || value.n_elem != rows ||
      idx.back() == 0 || idx.back() > rows) {
    Rcpp::stop("Invalid dimensions or subject indices for the prepared input.");
  }
  // The validated input includes baseline and at least one time at or beyond tau.
  const arma::vec grid = arma::unique(arma::clamp(time, 0.0, trunc_time));
  const arma::vec weights = IntegrationWeights(grid, int_method);
  const arma::uword m = grid.n_elem;
  const arma::uword n = idx.back();
  arma::uvec last_grid(n);
  arma::uvec endings(m, arma::fill::zeros);
  arma::uvec deaths(m, arma::fill::zeros);
  std::vector<bool> observed_death(n, false);
  std::vector<ValueInterval> intervals;

  for (arma::uword begin = 0, subject = 0; begin < rows; ++subject) {
    if (subject >= n || idx(begin) != subject + 1) {
      Rcpp::stop("Expected consecutive indices sorted by subject.");
    }
    arma::uword end = begin + 1;
    while (end < rows && idx(end) == idx(begin)) {
      ++end;
    }
    const double end_time = time(end - 1);
    const arma::uword past_last = std::upper_bound(grid.begin(), grid.end(), end_time) - grid.begin();
    if (past_last == 0) {
      Rcpp::stop("Subject follow-up ends before the evaluation grid.");
    }
    last_grid(subject) = past_last - 1;
    if (end_time <= trunc_time) {
      ++endings(past_last - 1);
      // The terminating record can be followed by a measurement at the same time.
      for (arma::uword row = end; row > begin && time(row - 1) == end_time; --row) {
        if (status(row - 1) == 2.0) {
          ++deaths(past_last - 1);
          observed_death[subject] = true;
        }
      }
    }

    double carried = 0.0;
    arma::uword start = 0;
    for (arma::uword row = begin; row < end && time(row) <= trunc_time; ++row) {
      // Select the last record of a tie before deciding whether its update is missing.
      if ((row + 1 < end && time(row + 1) == time(row)) || !std::isfinite(value(row))) {
        continue;
      }
      if (value(row) == carried) {
        continue;
      }
      const arma::uword next = std::lower_bound(grid.begin(), grid.end(), time(row)) - grid.begin();
      if (carried != 0.0) {
        intervals.push_back({subject, start, next, carried});
      }
      carried = value(row);
      start = next;
    }
    if (carried != 0.0) {
      intervals.push_back({subject, start, past_last, carried});
    }
    begin = end;
  }

  // Propagate block totals to the leaves to obtain the outcome sum at each time.
  // Direct block sums also prevent a large expired outcome from affecting later totals.
  arma::uword leaf_base = 1;
  while (leaf_base < m) {
    leaf_base *= 2;
  }
  arma::vec blocks(2 * leaf_base, arma::fill::zeros);
  double value_scale = 0.0;
  for (const auto& interval : intervals) {
    value_scale = std::max(value_scale, std::abs(interval.value));
    ForValueBlocks(interval, leaf_base, [&](arma::uword block) {
      blocks(block) += interval.value;
    });
  }
  for (arma::uword block = 2; block < leaf_base + m; ++block) {
    blocks(block) += blocks(block / 2);
  }

  // Risk sets include the terminating time. Survival uses only earlier hazards.
  // Replace each leaf total with the integration weight for a carried value.
  arma::vec survival_risk(m), hazard(m), area_terms(m), risk_area(m);
  double survival = 1.0;
  arma::uword at_risk = n;
  double risk_prefix = 0.0;
  for (arma::uword j = 0; j < m; ++j) {
    const double y = static_cast<double>(at_risk) / n;
    hazard(j) = static_cast<double>(deaths(j)) / at_risk;
    const double d = blocks(leaf_base + j) / n;
    area_terms(j) = weights(j) * (survival * (d / y));
    risk_prefix += area_terms(j) / y;
    risk_area(j) = risk_prefix;
    blocks(leaf_base + j) = weights(j) * survival / y;
    // The product derivative omits the perturbed survival factor 1 - hazard.
    // Count the risk set minus deaths at this time, before removing censorings.
    survival_risk(j) = km_correction ? static_cast<double>(at_risk - deaths(j)) / n : y;
    survival *= 1.0 - hazard(j);
    at_risk -= endings(j);
  }

  for (arma::uword block = leaf_base - 1; block > 0; --block) {
    blocks(block) = blocks(2 * block) + blocks(2 * block + 1);
  }
  arma::vec psi(n, arma::fill::zeros);
  for (const auto& interval : intervals) {
    double weight = 0.0;
    ForValueBlocks(interval, leaf_base, [&](arma::uword block) {
      weight += blocks(block);
    });
    psi(interval.subject) += interval.value * weight;
  }

  // The value and risk influence components have opposite common constants.
  // The far-right hazard has no effect on later grid values if everyone dies.
  arma::vec mortality_weight(m), mortality_area(m);
  double tail = 0.0;
  for (arma::uword j = m; j > 0; --j) {
    const double denominator = survival_risk(j - 1);
    mortality_weight(j - 1) = denominator > 0.0 ? tail / denominator : 0.0;
    tail += area_terms(j - 1);
  }
  double mortality_prefix = 0.0;
  for (arma::uword j = 0; j < m; ++j) {
    mortality_prefix += hazard(j) * mortality_weight(j);
    mortality_area(j) = mortality_prefix;
  }
  for (arma::uword subject = 0; subject < n; ++subject) {
    const arma::uword last = last_grid(subject);
    const double death_jump = observed_death[subject] ? mortality_weight(last) : 0.0;
    psi(subject) = (mortality_area(last) - death_jump) + (psi(subject) - risk_area(last));
  }

  // Outcome magnitude times integration window gives the scale of the area.
  // Inflate machine epsilon for accumulation over subjects and grid points.
  const double roundoff = std::numeric_limits<double>::epsilon() *
    (16.0 + n + m) * value_scale * trunc_time;
  return Rcpp::List::create(Rcpp::Named("auc") = arma::sum(area_terms),
                            Rcpp::Named("psi") = psi,
                            Rcpp::Named("roundoff") = roundoff);
}


//' Influence Function R
//' 
//' Influence function contributions for the AUC. Includes the three component
//' integrals (`i1`, `i2`, `i3`) and the overall influence `psi`.
//'  
//' @param idx Unique subject index. 
//' @param int_method Integration method, selected from "left", "right", "trapezoid".
//' @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
//' @param time Observation time.
//' @param trunc_time Truncation time? Optional. If omitted, defaults
//' to the maximum evaluation time.
//' @param value Observation value.
//' @param km_correction Use the exact Kaplan-Meier product derivative?
//' @return Data.frame.
// [[Rcpp::export]]

SEXP InfluenceR(
    const arma::colvec idx,
    const arma::colvec status,
    const arma::colvec time,
    const double trunc_time,
    const arma::colvec value,
    const std::string int_method = "trapezoid",
    const bool km_correction = false
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  // const int n = unique_idx.size();
  
  // Unique times.
  arma::colvec unique_times = arma::unique(time);
  unique_times = Truncate(unique_times, trunc_time);
  // const int n_times = unique_times.size();
  
  // Return columns: {0: time, 1: y, 2: haz, 3: surv, 4: d, 5: exp}.
  arma::mat est = EstimatorCpp(
    unique_times, idx, status, time, trunc_time, value);
  // Rcpp::Rcout << est << std::endl; 
  
  const arma::colvec y = est.col(1);
  const arma::colvec haz = est.col(2);
  const arma::colvec surv = est.col(3);
  const arma::colvec d = est.col(4);
  
  // Calculate mu.
  const arma::colvec mu = CalcMuCpp(d, surv, unique_times, y, int_method);
  // Rcpp::Rcout << mu << std::endl; 
  
  // Calculate martingales.
  const arma::mat dm = CalcMartingaleCpp(haz, idx, status, time, unique_times);
  // Rcpp::Rcout << dm << std::endl; 
  
  // An absorbing jump occurs at the last grid point, where the later tail
  // is zero. A unit denominator there avoids dividing that zero tail by zero.
  arma::colvec survival_risk = y;
  if (km_correction) {
    survival_risk %= (1.0 - haz);
    survival_risk.replace(0.0, 1.0);
  }
  const arma::colvec i1 = CalcI1Cpp(dm, mu, survival_risk);
  // Rcpp::Rcout << i1 << std::endl; 
  
  // Calculate value matrix.
  const arma::mat value_mat = ValueMatrixCpp(unique_times, idx, time, value);
  
  // Calculate I2.
  const arma::colvec i2 = CalcI2Cpp(
    d, surv, unique_times, value_mat, y, int_method);
  // Rcpp::Rcout << i2 << std::endl; 
  
  // Calculate at risk matrix.
  const arma::mat risk_mat = AtRiskMatrixCpp(unique_times, idx, time);
  
  // Calculate I3.
  const arma::colvec i3 = CalcI3Cpp(
    d, risk_mat, surv, unique_times, y, int_method);
  // Rcpp::Rcout << i3 << std::endl; 
  
  // Overall influence function.
  const arma::colvec psi = i1 + i2 + i3;

  // Output.
  return Rcpp::DataFrame::create(
    Rcpp::Named("idx")=unique_idx,
    Rcpp::Named("i1")=i1,
    Rcpp::Named("i2")=i2,
    Rcpp::Named("i3")=i3,
    Rcpp::Named("psi")=psi
  );
}


// Influence Function R
// 
// Influence function contributions for the AUC. Returns the overall influence
// only.
// 
// @param idx Unique subject index. 
// @param int_method Integration method.
// @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
// @param time Observation time.
// @param trunc_time Truncation time? Optional. If omitted, defaults
// to the maximum evaluation time.
// @param value Observation value.
// @return Numeric vector.

arma::colvec InfluenceCpp(
    const arma::colvec idx,
    const std::string int_method,
    const arma::colvec status,
    const arma::colvec time,
    const double trunc_time,
    const arma::colvec value
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  // const int n = unique_idx.size();
  
  // Unique times.
  arma::colvec unique_times = arma::unique(time);
  unique_times = Truncate(unique_times, trunc_time);
  // const int n_times = unique_times.size();
  
  // Return columns: {0: time, 1: y, 2: haz, 3: surv, 4: d, 5: exp}.
  arma::mat est = EstimatorCpp(
    unique_times, idx, status, time, trunc_time, value);
  // Rcpp::Rcout << est << std::endl; 
  
  const arma::colvec y = est.col(1);
  const arma::colvec haz = est.col(2);
  const arma::colvec surv = est.col(3);
  const arma::colvec d = est.col(4);
  
  // Calculate mu.
  const arma::colvec mu = CalcMuCpp(d, surv, unique_times, y, int_method);
  // Rcpp::Rcout << mu << std::endl; 
  
  // Calculate martingales.
  const arma::mat dm = CalcMartingaleCpp(haz, idx, status, time, unique_times);
  // Rcpp::Rcout << dm << std::endl; 
  
  // Calculate I1.
  const arma::colvec i1 = CalcI1Cpp(dm, mu, y);
  // Rcpp::Rcout << i1 << std::endl; 
  
  // Calculate value matrix.
  const arma::mat value_mat = ValueMatrixCpp(unique_times, idx, time, value);
  
  // Calculate I2.
  const arma::colvec i2 = CalcI2Cpp(
    d, surv, unique_times, value_mat, y, int_method);
  // Rcpp::Rcout << i2 << std::endl; 
  
  // Calculate at risk matrix.
  const arma::mat risk_mat = AtRiskMatrixCpp(unique_times, idx, time);
  
  // Calculate I3.
  const arma::colvec i3 = CalcI3Cpp(
    d, risk_mat, surv, unique_times, y, int_method);
  // Rcpp::Rcout << i3 << std::endl; 
  
  // Overall influence function.
  const arma::colvec psi = i1 + i2 + i3;

  // Output.
  return psi;
}


// ----------------------------------------------------------------------------

//' Perturb Previously Computed Subject Influence Values
//'
//' @param psi Subject influence values in subject index order.
//' @param perturbations Number of Gaussian multiplier replicates.
//' @return The mean weighted influence for each replicate.
//' @noRd
// [[Rcpp::export]]
arma::colvec PerturbInfluenceR(const arma::colvec& psi, const int perturbations) {
  if (psi.is_empty() || perturbations < 0) {
    Rcpp::stop("Perturbation requires subject influence values and a non-negative replicate count.");
  }
  arma::colvec out(perturbations);
  arma::colvec weights(psi.n_elem);
  for (int i = 0; i < perturbations; ++i) {
    weights = arma::randn(psi.n_elem);
    out(i) = arma::mean(psi % weights);
  }
  return out;
}

//' Perturbation R
//'  
//' Generates realizations of \eqn{\frac{1}{n}\sum_{i=1}^{n}\psi_{i}w_{i}},
//' where \eqn{\psi_{i}} is the influence function for the ith subject and the
//' \eqn{w_{i}} are IID random weights.
//' 
//' @section Notes:
//' The random seed should be set in R prior to calling this function.
//'  
//' @param idx Unique subject index. 
//' @param int_method Integration method, selected from "left", "right", "trapezoid".
//' @param perturbations Number of perturbations
//' @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
//' @param time Observation time.
//' @param trunc_time Truncation time? Optional. If omitted, defaults
//' to the maximum evaluation time.
//' @param value Observation value.
//' @return Numeric vector.
// [[Rcpp::export]]

SEXP PerturbationR(
    const arma::colvec idx,
    const int perturbations,
    const arma::colvec status,
    const arma::colvec time,
    const double trunc_time,
    const arma::colvec value,
    const std::string int_method = "trapezoid"
){

  const arma::colvec psi = InfluenceCpp(
    idx, int_method, status, time, trunc_time, value);
  return Rcpp::wrap(PerturbInfluenceR(psi, perturbations));
}


// ----------------------------------------------------------------------------


//' Interpolation R
//'  
//' Linearly interpolates between each subject's measurements.
//' Exact grid matches retain the recorded value, even next to a missing knot.
//'  
//' @param grid Grid of unique points at which to interpolate.
//' @param idx Unique subject index. 
//' @param status Status, coded as 0 for censoring, 1 for a measurement, 2 for a terminal event.
//' @param time Observation time.
//' @param value Observation value.
//' @return Data.frame.
// [[Rcpp::export]]

SEXP InterpolateR(
    const arma::colvec grid,
    const arma::colvec idx,
    const arma::colvec status,
    const arma::colvec time,
    const arma::colvec value
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Output structure.
  int n_points = grid.size();
  const bool sorted_grid = grid.is_sorted();
  arma::colvec out_idx = arma::zeros(n * n_points);
  arma::colvec out_status = arma::ones(n * n_points);
  arma::colvec out_time = arma::zeros(n * n_points);
  arma::colvec out_value = arma::zeros(n * n_points);

  for(int i=0; i<n; i++) {
    
    // Current subject.
    arma::colvec subj_status = status.elem(arma::find(idx == unique_idx(i)));
    arma::colvec subj_time = time.elem(arma::find(idx == unique_idx(i)));
    double final_time = subj_time.max();
    arma::uvec final_key = arma::find(
      (subj_time == final_time) %
      ((subj_status == 0.0) + (subj_status == 2.0)),
      1,
      "first"
    );
    double final_status = arma::as_scalar(subj_status.elem(final_key));
    arma::colvec subj_value = value.elem(arma::find(idx == unique_idx(i)));
    
    // Use the same unique knots as Armadillo's linear interpolation.
    const arma::uvec knots = arma::find_unique(subj_time, false);
    const arma::vec knot_times = subj_time.elem(knots);
    const arma::vec knot_values = subj_value.elem(knots);
    arma::colvec yhat;
    arma::interp1(knot_times, knot_values, grid, yhat, sorted_grid ? "*linear" : "linear");
    
    // Align status to grid.
    subj_status = arma::ones(n_points);
    for(int j=0; j<n_points; j++) {
      const double eval_time = grid(j);
      if (eval_time >= final_time) {
        subj_status(j) = final_status;
      }
      // At an exact knot, a missing neighbor can otherwise propagate through
      // a term with interpolation weight zero and erase the observed value.
      if (std::isnan(yhat(j)) && eval_time <= final_time) {
        const auto knot = std::lower_bound(knot_times.begin(), knot_times.end(), eval_time);
        if (knot != knot_times.end() && *knot == eval_time) {
          yhat(j) = knot_values(knot - knot_times.begin());
        }
      }
    }
    
    // Store.
    int first_idx = i * n_points;
    int last_idx = (i + 1) * n_points - 1;
    out_idx(arma::span(first_idx, last_idx)) = unique_idx(i) * arma::ones(n_points);
    out_status(arma::span(first_idx, last_idx)) = subj_status;
    out_time(arma::span(first_idx, last_idx)) = grid;
    out_value(arma::span(first_idx, last_idx)) = yhat;
  }
  
  // Output.
  return Rcpp::DataFrame::create(
    Rcpp::Named("idx")=out_idx,
    Rcpp::Named("status")=out_status,
    Rcpp::Named("time")=out_time,
    Rcpp::Named("value")=out_value
  );
}
