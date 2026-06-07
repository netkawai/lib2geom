#ifndef __GSL_MATRIX_H__
#define __GSL_MATRIX_H__

#include <stddef.h>
#include <gsl/gsl_vector.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  size_t size1;
  size_t size2;
  size_t tda;
  double * data;
  double * block;
  int owner;
} gsl_matrix;

typedef struct {
  gsl_matrix matrix;
} gsl_matrix_view;

typedef struct {
  gsl_matrix matrix;
} gsl_matrix_const_view;

gsl_matrix * gsl_matrix_alloc (const size_t n1, const size_t n2);
void gsl_matrix_free (gsl_matrix * m);
double gsl_matrix_get (const gsl_matrix * m, const size_t i, const size_t j);
void gsl_matrix_set (gsl_matrix * m, const size_t i, const size_t j, const double x);
double * gsl_matrix_ptr (gsl_matrix * m, const size_t i, const size_t j);
const double * gsl_matrix_const_ptr (const gsl_matrix * m, const size_t i, const size_t j);
void gsl_matrix_set_all (gsl_matrix * m, double x);
void gsl_matrix_set_identity (gsl_matrix * m);
int gsl_matrix_memcpy (gsl_matrix * dest, const gsl_matrix * src);
int gsl_matrix_isnull (const gsl_matrix * m);
double gsl_matrix_max (const gsl_matrix * m);
double gsl_matrix_min (const gsl_matrix * m);
void gsl_matrix_max_index (const gsl_matrix * m, size_t * imax, size_t * jmax);
void gsl_matrix_min_index (const gsl_matrix * m, size_t * imax, size_t * jmax);
int gsl_matrix_swap_columns (gsl_matrix * m, const size_t i, const size_t j);
int gsl_matrix_swap_rows (gsl_matrix * m, const size_t i, const size_t j);
int gsl_matrix_transpose (gsl_matrix * m);
int gsl_matrix_scale (gsl_matrix * m, const double x);
int gsl_matrix_add_constant (gsl_matrix * m, const double x);
int gsl_matrix_add (gsl_matrix * a, const gsl_matrix * b);
int gsl_matrix_sub (gsl_matrix * a, const gsl_matrix * b);

gsl_vector_view gsl_matrix_row (gsl_matrix * m, const size_t i);
gsl_vector_const_view gsl_matrix_const_row (const gsl_matrix * m, const size_t i);
gsl_vector_view gsl_matrix_column (gsl_matrix * m, const size_t j);
gsl_vector_const_view gsl_matrix_const_column (const gsl_matrix * m, const size_t j);

gsl_matrix_view gsl_matrix_submatrix (gsl_matrix * m, size_t i, size_t j, size_t n1, size_t n2);
gsl_matrix_const_view gsl_matrix_const_submatrix (const gsl_matrix * m, size_t i, size_t j, size_t n1, size_t n2);

gsl_matrix_view gsl_matrix_view_array (double * base, size_t n1, size_t n2);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_MATRIX_H__ */
