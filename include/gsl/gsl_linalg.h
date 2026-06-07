#ifndef __GSL_LINALG_H__
#define __GSL_LINALG_H__

#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

int gsl_linalg_LU_decomp (gsl_matrix * A, gsl_permutation * p, int * signum);
int gsl_linalg_LU_solve (const gsl_matrix * LU, const gsl_permutation * p, const gsl_vector * b, gsl_vector * x);
int gsl_linalg_SV_decomp (gsl_matrix * A, gsl_matrix * V, gsl_vector * S, gsl_vector * work);
int gsl_linalg_SV_solve (const gsl_matrix * U, const gsl_matrix * V, const gsl_vector * S, const gsl_vector * b, gsl_vector * x);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_LINALG_H__ */
