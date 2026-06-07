#ifndef __GSL_ODEIV_H__
#define __GSL_ODEIV_H__

#include <stddef.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  int (* function) (double t, const double y[], double dydt[], void * params);
  int (* jacobian) (double t, const double y[], double * dfdy, double dfdt[], void * params);
  size_t dimension;
  void * params;
} gsl_odeiv_system;

typedef struct {
  const char * name;
} gsl_odeiv_step_type;

typedef struct {
  const gsl_odeiv_step_type * type;
  size_t dimension;
  void * state;
} gsl_odeiv_step;

typedef struct {
  const char * name;
} gsl_odeiv_control_type;

typedef struct {
  const gsl_odeiv_control_type * type;
  void * state;
} gsl_odeiv_control;

typedef struct {
  size_t dimension;
} gsl_odeiv_evolve;

extern const gsl_odeiv_step_type * gsl_odeiv_step_rk8pd;

gsl_odeiv_step * gsl_odeiv_step_alloc (const gsl_odeiv_step_type * T, size_t dim);
void gsl_odeiv_step_free (gsl_odeiv_step * s);

gsl_odeiv_control * gsl_odeiv_control_y_new (double eps_abs, double eps_rel);
void gsl_odeiv_control_free (gsl_odeiv_control * c);

gsl_odeiv_evolve * gsl_odeiv_evolve_alloc (size_t dim);
void gsl_odeiv_evolve_free (gsl_odeiv_evolve * e);
int gsl_odeiv_evolve_apply (gsl_odeiv_evolve * e, gsl_odeiv_control * con, gsl_odeiv_step * step, const gsl_odeiv_system * sys, double * t, double t1, double * h, double y[]);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_ODEIV_H__ */
