#ifndef __GSL_INTEGRATION_H__
#define __GSL_INTEGRATION_H__

#include <stddef.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  size_t limit;
  size_t size;
  double * alist;
  double * blist;
  double * rlist;
  double * elist;
  size_t * order;
  size_t nrmax;
} gsl_integration_workspace;

gsl_integration_workspace * gsl_integration_workspace_alloc (const size_t n);
void gsl_integration_workspace_free (gsl_integration_workspace * w);

int gsl_integration_qag (const gsl_function * f, double a, double b, double epsabs, double epsrel, size_t limit, int key, gsl_integration_workspace * workspace, double * result, double * abserr);

enum {
  GSL_INTEG_GAUSS15 = 1,
  GSL_INTEG_GAUSS21 = 2,
  GSL_INTEG_GAUSS31 = 3,
  GSL_INTEG_GAUSS41 = 4,
  GSL_INTEG_GAUSS51 = 5,
  GSL_INTEG_GAUSS61 = 6
};

#ifdef __cplusplus
}
#endif

#endif /* __GSL_INTEGRATION_H__ */
