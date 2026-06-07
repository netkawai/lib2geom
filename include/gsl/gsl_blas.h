#ifndef __GSL_BLAS_H__
#define __GSL_BLAS_H__

#include <gsl/gsl_vector.h>
#include <gsl/gsl_errno.h>

#ifdef __cplusplus
extern "C" {
#endif

int gsl_blas_ddot (const gsl_vector * x, const gsl_vector * y, double * result);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_BLAS_H__ */
