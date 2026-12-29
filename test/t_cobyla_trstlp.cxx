// COBYLA must get through its linear subproblem (trstlp in cobyla.c), see issue #118

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <nlopt.hpp>

// The slope along the last variable is so small that its square is zero. This
// gave a nan, and COBYLA gave up after the first 4 evaluations.
static double tiny_slope(const std::vector<double> &x, std::vector<double> &, void *)
{
  return x[0] + 1e-170 * x[2];
}

static bool test_tiny_slope()
{
  nlopt::opt opt(nlopt::LN_COBYLA, 3);
  opt.set_min_objective(tiny_slope, NULL);
  opt.set_lower_bounds({0, -1, -1});
  opt.set_upper_bounds(1);
  opt.set_xtol_abs(1e-6);
  opt.set_maxeval(1000);
  std::vector<double> x(3, 0.0);
  double minf = HUGE_VAL;
  nlopt::result result = opt.optimize(x, minf);  // throws roundoff_limited on a nan
  std::cout << "result " << result << ", f = " << minf << std::endl;
  return result > 0 && std::fabs(minf) < 1e-8;
}

int main()
{
  return test_tiny_slope() ? EXIT_SUCCESS : EXIT_FAILURE;
}
