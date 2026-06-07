#ifndef __GSL_MATH_H__
#define __GSL_MATH_H__

#ifdef __cplusplus
extern "C" {
#endif

struct gsl_function_struct {
  double (* function) (double x, void * params);
  void * params;
};
typedef struct gsl_function_struct gsl_function;

struct gsl_function_fdf_struct {
  double (* f) (double x, void * params);
  double (* df) (double x, void * params);
  void (* fdf) (double x, void * params, double * f, double * df);
  void * params;
};
typedef struct gsl_function_fdf_struct gsl_function_fdf;

#ifdef __cplusplus
}
#endif

#endif /* __GSL_MATH_H__ */
