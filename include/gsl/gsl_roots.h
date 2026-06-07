#ifndef __GSL_ROOTS_H__
#define __GSL_ROOTS_H__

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
  int (*set) (void * state, gsl_function * f, double * root, double x_lower, double x_upper);
  int (*iterate) (void * state, gsl_function * f, double * root, double * x_lower, double * x_upper);
  void (*free) (void * state);
} gsl_root_fsolver_type;

typedef struct {
  const gsl_root_fsolver_type * type;
  gsl_function * function;
  double root;
  double x_lower;
  double x_upper;
  void * state;
} gsl_root_fsolver;

typedef struct {
  const char * name;
  size_t size;
  int (*alloc) (void * state);
  int (*set) (void * state, gsl_function_fdf * fdf, double * root);
  int (*iterate) (void * state, gsl_function_fdf * fdf, double * root);
  void (*free) (void * state);
} gsl_root_fdfsolver_type;

typedef struct {
  const gsl_root_fdfsolver_type * type;
  gsl_function_fdf * fdf;
  double root;
  void * state;
} gsl_root_fdfsolver;

extern const gsl_root_fsolver_type * gsl_root_fsolver_brent;
extern const gsl_root_fdfsolver_type * gsl_root_fdfsolver_newton;

gsl_root_fsolver * gsl_root_fsolver_alloc (const gsl_root_fsolver_type * T);
void gsl_root_fsolver_free (gsl_root_fsolver * s);
int gsl_root_fsolver_set (gsl_root_fsolver * s, gsl_function * f, double x_lower, double x_upper);
int gsl_root_fsolver_iterate (gsl_root_fsolver * s);
double gsl_root_fsolver_root (const gsl_root_fsolver * s);
double gsl_root_fsolver_x_lower (const gsl_root_fsolver * s);
double gsl_root_fsolver_x_upper (const gsl_root_fsolver * s);

gsl_root_fdfsolver * gsl_root_fdfsolver_alloc (const gsl_root_fdfsolver_type * T);
void gsl_root_fdfsolver_free (gsl_root_fdfsolver * s);
int gsl_root_fdfsolver_set (gsl_root_fdfsolver * s, gsl_function_fdf * fdf, double root);
int gsl_root_fdfsolver_iterate (gsl_root_fdfsolver * s);
double gsl_root_fdfsolver_root (const gsl_root_fdfsolver * s);

int gsl_root_test_interval (double x_lower, double x_upper, double epsabs, double epsrel);
int gsl_root_test_delta (double x1, double x0, double epsabs, double epsrel);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_ROOTS_H__ */
