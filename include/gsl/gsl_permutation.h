#ifndef __GSL_PERMUTATION_H__
#define __GSL_PERMUTATION_H__

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  size_t size;
  size_t * data;
} gsl_permutation;

gsl_permutation * gsl_permutation_alloc (const size_t n);
gsl_permutation * gsl_permutation_calloc (const size_t n);
void gsl_permutation_free (gsl_permutation * p);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_PERMUTATION_H__ */
