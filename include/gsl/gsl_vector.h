#ifndef __GSL_VECTOR_H__
#define __GSL_VECTOR_H__

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  size_t size;
  size_t stride;
  double * data;
  double * block;
  int owner;
} gsl_vector;

typedef struct {
  gsl_vector vector;
} gsl_vector_view;

typedef struct {
  gsl_vector vector;
} gsl_vector_const_view;

gsl_vector * gsl_vector_alloc (const size_t n);
void gsl_vector_free (gsl_vector * v);
double gsl_vector_get (const gsl_vector * v, const size_t i);
void gsl_vector_set (gsl_vector * v, const size_t i, double x);
double * gsl_vector_ptr (gsl_vector * v, const size_t i);
const double * gsl_vector_const_ptr (const gsl_vector * v, const size_t i);
void gsl_vector_set_all (gsl_vector * v, double x);
void gsl_vector_set_basis (gsl_vector * v, size_t i);
int gsl_vector_memcpy (gsl_vector * dest, const gsl_vector * src);
int gsl_vector_isnull (const gsl_vector * v);
double gsl_vector_max (const gsl_vector * v);
double gsl_vector_min (const gsl_vector * v);
size_t gsl_vector_max_index (const gsl_vector * v);
size_t gsl_vector_min_index (const gsl_vector * v);
int gsl_vector_swap_elements (gsl_vector * v, size_t i, size_t j);
int gsl_vector_reverse (gsl_vector * v);
int gsl_vector_scale (gsl_vector * a, const double x);
int gsl_vector_add_constant (gsl_vector * a, const double x);
int gsl_vector_add (gsl_vector * a, const gsl_vector * b);
int gsl_vector_sub (gsl_vector * a, const gsl_vector * b);

gsl_vector_view gsl_vector_subvector (gsl_vector * v, size_t offset, size_t n);
gsl_vector_const_view gsl_vector_const_subvector (const gsl_vector * v, size_t offset, size_t n);
gsl_vector_view gsl_vector_subvector_with_stride (gsl_vector * v, size_t offset, size_t stride, size_t n);
gsl_vector_const_view gsl_vector_const_subvector_with_stride (const gsl_vector * v, size_t offset, size_t stride, size_t n);

gsl_vector_view gsl_vector_view_array (double * base, size_t n);
gsl_vector_const_view gsl_vector_const_view_array (const double * base, size_t n);
gsl_vector_view gsl_vector_view_array_with_stride (double * base, size_t stride, size_t n);
gsl_vector_const_view gsl_vector_const_view_array_with_stride (const double * base, size_t stride, size_t n);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_VECTOR_H__ */
