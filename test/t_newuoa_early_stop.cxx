// NEWUOA stopped while it is still evaluating its initial interpolation
// points (maxeval, forced stop, stopval) must return the best point evaluated
// so far and its value (issue #667). Before, the returned x was built from
// uninitialized memory.

#include <cstdlib>
#include <iostream>
#include <vector>
#include <nlopt.hpp>

static std::vector<std::vector<double> > seen;
static int stop_after = 0; // force a stop after this many evaluations (0: never)
static nlopt::opt *current = NULL;
static double target = 1;

double objective(const std::vector<double> &x, std::vector<double> &grad, void *data)
{
  (void)grad;
  (void)data;
  seen.push_back(x);
  double s = 0;
  for (size_t i = 0; i < x.size(); ++i)
    s += (x[i] - target) * (x[i] - target);
  if (stop_after && (int)seen.size() == stop_after)
    current->force_stop();
  return s;
}

// make it likely that NEWUOA's malloc'd work array reuses non-zero memory
static void dirty_heap(double val)
{
  for (size_t bytes = 512; bytes <= 65536; bytes *= 2) {
    std::vector<double *> ptrs;
    for (int k = 0; k < 64; ++k) {
      double *p = (double *)malloc(bytes);
      for (size_t i = 0; i < bytes / sizeof(double); ++i)
        p[i] = val;
      ptrs.push_back(p);
    }
    for (size_t k = 0; k < ptrs.size(); ++k)
      free(ptrs[k]);
  }
}

// the returned x must be one of the evaluated points, and minf must be the
// best value among them
static bool check(const std::vector<double> &x, double minf)
{
  double best = HUGE_VAL;
  bool found = false;
  for (size_t k = 0; k < seen.size(); ++k) {
    double s = 0;
    for (size_t i = 0; i < x.size(); ++i)
      s += (seen[k][i] - target) * (seen[k][i] - target);
    if (s < best)
      best = s;
    if (seen[k] == x)
      found = true;
  }
  return found && minf == best;
}

int main()
{
  int failures = 0;
  const nlopt::algorithm algorithms[] = {nlopt::LN_NEWUOA, nlopt::LN_NEWUOA_BOUND};
  const unsigned dims[] = {3, 20};
  for (nlopt::algorithm algorithm : algorithms) {
    for (unsigned n : dims) {
      // up to the initial 2n+1 points, plus the first step after them
      for (int mode = 0; mode < 2; ++mode) {
        for (int limit = 1; limit <= 2 * (int)n + 2; ++limit) {
          nlopt::opt opt(algorithm, n);
          opt.set_min_objective(objective, NULL);
          if (algorithm == nlopt::LN_NEWUOA_BOUND) {
            opt.set_lower_bounds(-5);
            opt.set_upper_bounds(5);
          }
          // mode 0 stops with maxeval, mode 1 with a forced stop
          if (mode == 0)
            opt.set_maxeval(limit);
          else
            opt.set_maxeval(100000);
          stop_after = mode == 1 ? limit : 0;
          current = &opt;
          seen.clear();
          dirty_heap(12345.0);
          std::vector<double> x(n, 0.0);
          double minf = HUGE_VAL;
          try {
            opt.optimize(x, minf);
          } catch (nlopt::forced_stop &) {
            minf = opt.last_optimum_value();
          }
          if ((int)seen.size() != limit || !check(x, minf)) {
            std::cout << "FAIL alg=" << algorithm << " n=" << n << " mode=" << mode << " limit=" << limit
                      << " nevals=" << seen.size() << " minf=" << minf << " x[0]=" << x[0] << std::endl;
            ++failures;
          }
        }
      }
    }
  }
  // bounded: the initial step from x leaves the box, so the evaluated points
  // are clipped to it; the returned x must be the clipped one, not the step
  target = 5;
  for (int limit = 1; limit <= 4; ++limit) { // 2n+1 = 5 initial points
    nlopt::opt opt(nlopt::LN_NEWUOA_BOUND, 2);
    opt.set_min_objective(objective, NULL);
    opt.set_lower_bounds(-1);
    opt.set_upper_bounds(1);
    opt.set_initial_step(0.5);
    opt.set_maxeval(limit);
    stop_after = 0;
    current = &opt;
    seen.clear();
    dirty_heap(12345.0);
    std::vector<double> x(2, 0.9);
    double minf = HUGE_VAL;
    opt.optimize(x, minf);
    if ((int)seen.size() != limit || !check(x, minf)) {
      std::cout << "FAIL clipped limit=" << limit << " minf=" << minf << " x[0]=" << x[0] << std::endl;
      ++failures;
    }
  }
  std::cout << failures << " failures" << std::endl;
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
