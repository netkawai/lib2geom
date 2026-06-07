#ifndef __GSL_MULTIROOTS_H__
#define __GSL_MULTIROOTS_H__

#include <stddef.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  int (* f) (const gsl_vector * x, void * params, gsl_vector * f);
  size_t n;
  void * params;
} gsl_multiroot_function;

typedef struct {
  const char * name;
  size_t size;
  int (*alloc) (void * state, size_t n);
  int (*set) (void * state, gsl_multiroot_function * function, gsl_vector * x, gsl_vector * f, gsl_vector * dx);
  int (*iterate) (void * state, gsl_multiroot_function * function, gsl_vector * x, gsl_vector * f, gsl_vector * dx);
  void (*free) (void * state);
} gsl_multiroot_fsolver_type;

typedef struct {
  const gsl_multiroot_fsolver_type * type;
  gsl_multiroot_function * function;
  gsl_vector * x;
  gsl_vector * f;
  gsl_vector * dx;
  void * state;
} gsl_multiroot_fsolver;

extern const gsl_multiroot_fsolver_type * gsl_multiroot_fsolver_hybrids;

gsl_multiroot_fsolver * gsl_multiroot_fsolver_alloc (const gsl_multiroot_fsolver_type * T, size_t n);
void gsl_multiroot_fsolver_free (gsl_multiroot_fsolver * s);
int gsl_multiroot_fsolver_set (gsl_multiroot_fsolver * s, gsl_multiroot_function * f, const gsl_vector * x);
int gsl_multiroot_fsolver_iterate (gsl_multiroot_fsolver * s);
int gsl_multiroot_test_residual (const gsl_vector * f, double epsabs);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_MULTIROOTS_H__ */
