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

// Two of the constraints are the same one with different scaling. The iterations
// alternated between them forever, each time gaining only a rounding error.
static double linear(const std::vector<double> &x, std::vector<double> &, void *)
{
  return -3 * x[0] - 0.002 * x[1];
}

static double constraint(const std::vector<double> &x, std::vector<double> &, void *data)
{
  const double *c = static_cast<const double *>(data);
  return c[0] * x[0] + c[1] * x[1] - c[2];
}

static bool test_cycling()
{
  double c[3][3] = {{2, 0.003, 1}, {0, -0.003, 0}, {0, -0.001, 0}};
  nlopt::opt opt(nlopt::LN_COBYLA, 2);
  opt.set_min_objective(linear, NULL);
  for (int i = 0; i < 3; ++i)
    opt.add_inequality_constraint(constraint, c[i], 1e-8);
  opt.set_maxeval(300);
  std::vector<double> x(2, 0.0);
  double minf = HUGE_VAL;
  opt.optimize(x, minf);
  std::cout << "f = " << minf << std::endl;
  return std::fabs(minf + 1.5) < 1e-6;
}

int main(int argc, char *argv[])
{
  bool ok = argc > 1 && std::atoi(argv[1]) == 1 ? test_cycling() : test_tiny_slope();
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
