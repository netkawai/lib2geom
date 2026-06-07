#ifndef __GSL_ERRNO_H__
#define __GSL_ERRNO_H__

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

enum {
  GSL_SUCCESS = 0,
  GSL_FAILURE = -1,
  GSL_CONTINUE = -2,
  GSL_EFAULT = 1,
  GSL_EINVAL = 4
};

typedef void gsl_error_handler_t (const char * reason, const char * file, int line, int gsl_errno);
gsl_error_handler_t * gsl_set_error_handler (gsl_error_handler_t * new_handler);
void gsl_error (const char * reason, const char * file, int line, int gsl_errno);

#ifdef __cplusplus
}
#endif

#endif /* __GSL_ERRNO_H__ */
