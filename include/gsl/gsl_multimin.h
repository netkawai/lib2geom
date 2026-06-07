#ifndef __GSL_MULTIMIN_H__
#define __GSL_MULTIMIN_H__

#include <stddef.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  double (* f) (const gsl_vector * x, void * params);
  size_t n;
  void * params;
} gsl_multimin_function;

typedef struct {
  const char * name;
  size_t size;
  int (*alloc) (void * state, size_t n);
  int (*set) (void * state, gsl_multimin_function * f, const gsl_vector * x, gsl_vector * size);
  int (*iterate) (void * state, gsl_multimin_function * f, gsl_vector * x, double * size, double * fval);
  void (*free) (void * state);
} gsl_multimin_fminimizer_type;

typedef struct {
  const gsl_multimin_fminimizer_type * type;
  gsl_multimin_function * f;
  gsl_vector * x;
  double fval;
  double size;
  void * state;
} gsl_multimin_fminimizer;

extern const gsl_multimin_fminimizer_type * gsl_multimin_fminimizer_nmsimplex;

gsl_multimin_fminimizer * gsl_multimin_fminimizer_alloc (const gsl_multimin_fminimizer_type * T, size_t n);
void gsl_multimin_fminimizer_free (gsl_multimin_fminimizer * s);
int gsl_multimin_fminimizer_set (gsl_multimin_fminimizer * s, gsl_multimin_function * f, const gsl_vector * x, const gsl_vector * step_size);
int gsl_multimin_fminimizer_iterate (gsl_multimin_fminimizer * s);
double gsl_multimin_fminimizer_size (const gsl_multimin_fminimizer * s);
int gsl_multimin_test_size (const double size, double epsabs);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_MULTIMIN_H__ */
