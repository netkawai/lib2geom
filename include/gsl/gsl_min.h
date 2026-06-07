#ifndef __GSL_MIN_H__
#define __GSL_MIN_H__

#include <stddef.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  const char * name;
  size_t size;
  int (*alloc) (void * state);
  int (*set) (void * state, gsl_function * f, double x_minimum, double x_lower, double x_upper);
  int (*iterate) (void * state, gsl_function * f, double * x_minimum, double * x_lower, double * x_upper);
  void (*free) (void * state);
} gsl_min_fminimizer_type;

typedef struct {
  const gsl_min_fminimizer_type * type;
  gsl_function * function;
  double x_minimum;
  double x_lower;
  double x_upper;
  void * state;
} gsl_min_fminimizer;

extern const gsl_min_fminimizer_type * gsl_min_fminimizer_brent;
extern const gsl_min_fminimizer_type * gsl_min_fminimizer_goldensection;

gsl_min_fminimizer * gsl_min_fminimizer_alloc (const gsl_min_fminimizer_type * T);
void gsl_min_fminimizer_free (gsl_min_fminimizer * s);
int gsl_min_fminimizer_set (gsl_min_fminimizer * s, gsl_function * f, double x_minimum, double x_lower, double x_upper);
int gsl_min_fminimizer_iterate (gsl_min_fminimizer * s);
const char * gsl_min_fminimizer_name (const gsl_min_fminimizer * s);
double gsl_min_fminimizer_x_minimum (const gsl_min_fminimizer * s);
double gsl_min_fminimizer_x_lower (const gsl_min_fminimizer * s);
double gsl_min_fminimizer_x_upper (const gsl_min_fminimizer * s);
int gsl_min_test_interval (double x_lower, double x_upper, double epsabs, double epsrel);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_MIN_H__ */
