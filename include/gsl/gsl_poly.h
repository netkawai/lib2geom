#ifndef __GSL_POLY_H__
#define __GSL_POLY_H__

#include <stddef.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  size_t limit;
  double * double_exact;
} gsl_poly_complex_workspace;

typedef double * gsl_complex_packed_ptr;

gsl_poly_complex_workspace * gsl_poly_complex_workspace_alloc (size_t n);
void gsl_poly_complex_workspace_free (gsl_poly_complex_workspace * w);
int gsl_poly_complex_solve (const double * a, size_t n, gsl_poly_complex_workspace * w, gsl_complex_packed_ptr z);
double gsl_poly_eval (const double c[], const int len, const double x);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_POLY_H__ */
