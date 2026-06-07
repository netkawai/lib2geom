#ifndef __GSL_CHEBYSHEV_H__
#define __GSL_CHEBYSHEV_H__

#include <stddef.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  double * c;
  size_t order;
  double a;
  double b;
} gsl_cheb_series;

gsl_cheb_series * gsl_cheb_alloc (const size_t order);
void gsl_cheb_free (gsl_cheb_series * cs);
int gsl_cheb_init (gsl_cheb_series * cs, const gsl_function * func, const double a, const double b);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_CHEBYSHEV_H__ */
