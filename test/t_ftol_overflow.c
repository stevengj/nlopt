#include <nlopt.h>
#include <float.h>
#include <math.h>
#include <stdio.h>

typedef struct { double scale; unsigned nonfinite; } objective_data;

static double quadratic(unsigned n, const double *x, double *grad, void *data)
{
    objective_data *state = (objective_data *) data;
    double delta = x[0] - sqrt(0.95);
    double value = state->scale * delta * delta;
    (void) n;
    (void) grad;
    if (!(value >= -DBL_MAX && value <= DBL_MAX)) ++state->nonfinite;
    return value;
}

int main(void)
{
    const double scales[] = {1, 1e307, 1e308};
    unsigned i, failures = 0;
    for (i = 0; i < sizeof(scales) / sizeof(scales[0]); ++i) {
        nlopt_opt opt = nlopt_create(NLOPT_LN_NELDERMEAD, 1);
        objective_data data;
        double x = 0, value;
        nlopt_result result;
        data.scale = scales[i];
        data.nonfinite = 0;
        if (!opt) return 2;
        if (nlopt_set_lower_bounds1(opt, 0) < 0 || nlopt_set_upper_bounds1(opt, 2) < 0
            || nlopt_set_initial_step1(opt, 0.01) < 0 || nlopt_set_ftol_rel(opt, 1e-12) < 0
            || nlopt_set_maxeval(opt, 200) < 0 || nlopt_set_min_objective(opt, quadratic, &data) < 0) return 3;
        result = nlopt_optimize(opt, &x, &value);
        if (result <= 0 || data.nonfinite || !(fabs(x - sqrt(0.95)) < 1e-6)) {
            fprintf(stderr, "incorrect scaled quadratic result: scale=%g x=%.17g status=%d\n", scales[i], x, (int) result);
            ++failures;
        }
        nlopt_destroy(opt);
    }
    return failures ? 1 : 0;
}
