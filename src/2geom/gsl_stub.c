#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_multiroots.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_roots.h>
#include <gsl/gsl_chebyshev.h>
#include <gsl/gsl_poly.h>
#include <gsl/gsl_odeiv.h>
#include <gsl/gsl_min.h>
#include <gsl/gsl_multimin.h>

/* Global variables definition */
static const gsl_multiroot_fsolver_type hybrids_type = { "hybrids", 0, NULL, NULL, NULL, NULL };
const gsl_multiroot_fsolver_type * gsl_multiroot_fsolver_hybrids = &hybrids_type;

static const gsl_root_fsolver_type brent_root_type = { "brent", 0, NULL, NULL, NULL, NULL };
const gsl_root_fsolver_type * gsl_root_fsolver_brent = &brent_root_type;

static const gsl_root_fdfsolver_type newton_root_type = { "newton", 0, NULL, NULL, NULL, NULL };
const gsl_root_fdfsolver_type * gsl_root_fdfsolver_newton = &newton_root_type;

static const gsl_odeiv_step_type rk8pd_type = { "rk8pd" };
const gsl_odeiv_step_type * gsl_odeiv_step_rk8pd = &rk8pd_type;

static const gsl_min_fminimizer_type brent_min_type = { "brent", 0, NULL, NULL, NULL, NULL };
const gsl_min_fminimizer_type * gsl_min_fminimizer_brent = &brent_min_type;

static const gsl_min_fminimizer_type golden_min_type = { "goldensection", 0, NULL, NULL, NULL, NULL };
const gsl_min_fminimizer_type * gsl_min_fminimizer_goldensection = &golden_min_type;

static const gsl_multimin_fminimizer_type nmsimplex_type = { "nmsimplex", 0, NULL, NULL, NULL, NULL };
const gsl_multimin_fminimizer_type * gsl_multimin_fminimizer_nmsimplex = &nmsimplex_type;

/* Error handlers stub */
static gsl_error_handler_t * current_error_handler = NULL;

gsl_error_handler_t * gsl_set_error_handler (gsl_error_handler_t * new_handler) {
    gsl_error_handler_t * old = current_error_handler;
    current_error_handler = new_handler;
    return old;
}

void gsl_error (const char * reason, const char * file, int line, int gsl_errno) {
    if (current_error_handler) {
        current_error_handler(reason, file, line, gsl_errno);
    }
}

/* Permutation functions */
gsl_permutation * gsl_permutation_alloc (const size_t n) {
    gsl_permutation * p = (gsl_permutation *) malloc (sizeof(gsl_permutation));
    if (p) {
        p->size = n;
        p->data = (size_t *) calloc (n, sizeof(size_t));
        for (size_t i = 0; i < n; ++i) {
            p->data[i] = i;
        }
    }
    return p;
}

gsl_permutation * gsl_permutation_calloc (const size_t n) {
    gsl_permutation * p = (gsl_permutation *) malloc (sizeof(gsl_permutation));
    if (p) {
        p->size = n;
        p->data = (size_t *) calloc (n, sizeof(size_t));
    }
    return p;
}

void gsl_permutation_free (gsl_permutation * p) {
    if (p) {
        if (p->data) free(p->data);
        free(p);
    }
}

/* Vector functions */
gsl_vector * gsl_vector_alloc (const size_t n) {
    gsl_vector * v = (gsl_vector *) malloc (sizeof(gsl_vector));
    if (v) {
        v->size = n;
        v->stride = 1;
        v->data = (double *) calloc (n, sizeof(double));
        v->block = NULL;
        v->owner = 1;
    }
    return v;
}

void gsl_vector_free (gsl_vector * v) {
    if (v) {
        if (v->data && v->owner) {
            free (v->data);
        }
        free (v);
    }
}

double gsl_vector_get (const gsl_vector * v, const size_t i) {
    if (v && v->data && i < v->size) {
        return v->data[i * v->stride];
    }
    return 0.0;
}

void gsl_vector_set (gsl_vector * v, const size_t i, double x) {
    if (v && v->data && i < v->size) {
        v->data[i * v->stride] = x;
    }
}

double * gsl_vector_ptr (gsl_vector * v, const size_t i) {
    if (v && v->data && i < v->size) {
        return &(v->data[i * v->stride]);
    }
    return NULL;
}

const double * gsl_vector_const_ptr (const gsl_vector * v, const size_t i) {
    if (v && v->data && i < v->size) {
        return &(v->data[i * v->stride]);
    }
    return NULL;
}

void gsl_vector_set_all (gsl_vector * v, double x) {
    if (v && v->data) {
        for (size_t i = 0; i < v->size; ++i) {
            v->data[i * v->stride] = x;
        }
    }
}

void gsl_vector_set_basis (gsl_vector * v, size_t i) {
    if (v && v->data) {
        for (size_t idx = 0; idx < v->size; ++idx) {
            v->data[idx * v->stride] = (idx == i) ? 1.0 : 0.0;
        }
    }
}

int gsl_vector_memcpy (gsl_vector * dest, const gsl_vector * src) {
    if (!dest || !src || dest->size != src->size) return GSL_FAILURE;
    for (size_t i = 0; i < dest->size; ++i) {
        dest->data[i * dest->stride] = src->data[i * src->stride];
    }
    return GSL_SUCCESS;
}

int gsl_vector_isnull (const gsl_vector * v) {
    if (!v || !v->data) return 1;
    for (size_t i = 0; i < v->size; ++i) {
        if (v->data[i * v->stride] != 0.0) return 0;
    }
    return 1;
}

double gsl_vector_max (const gsl_vector * v) {
    if (!v || v->size == 0 || !v->data) return 0.0;
    double max_val = v->data[0];
    for (size_t i = 1; i < v->size; ++i) {
        double val = v->data[i * v->stride];
        if (val > max_val) max_val = val;
    }
    return max_val;
}

double gsl_vector_min (const gsl_vector * v) {
    if (!v || v->size == 0 || !v->data) return 0.0;
    double min_val = v->data[0];
    for (size_t i = 1; i < v->size; ++i) {
        double val = v->data[i * v->stride];
        if (val < min_val) min_val = val;
    }
    return min_val;
}

size_t gsl_vector_max_index (const gsl_vector * v) {
    if (!v || v->size == 0 || !v->data) return 0;
    double max_val = v->data[0];
    size_t max_idx = 0;
    for (size_t i = 1; i < v->size; ++i) {
        double val = v->data[i * v->stride];
        if (val > max_val) {
            max_val = val;
            max_idx = i;
        }
    }
    return max_idx;
}

size_t gsl_vector_min_index (const gsl_vector * v) {
    if (!v || v->size == 0 || !v->data) return 0;
    double min_val = v->data[0];
    size_t min_idx = 0;
    for (size_t i = 1; i < v->size; ++i) {
        double val = v->data[i * v->stride];
        if (val < min_val) {
            min_val = val;
            min_idx = i;
        }
    }
    return min_idx;
}

int gsl_vector_swap_elements (gsl_vector * v, size_t i, size_t j) {
    if (!v || !v->data || i >= v->size || j >= v->size) return GSL_FAILURE;
    double tmp = v->data[i * v->stride];
    v->data[i * v->stride] = v->data[j * v->stride];
    v->data[j * v->stride] = tmp;
    return GSL_SUCCESS;
}

int gsl_vector_reverse (gsl_vector * v) {
    if (!v || !v->data) return GSL_FAILURE;
    for (size_t i = 0; i < v->size / 2; ++i) {
        size_t j = v->size - 1 - i;
        double tmp = v->data[i * v->stride];
        v->data[i * v->stride] = v->data[j * v->stride];
        v->data[j * v->stride] = tmp;
    }
    return GSL_SUCCESS;
}

int gsl_vector_scale (gsl_vector * a, const double x) {
    if (!a || !a->data) return GSL_FAILURE;
    for (size_t i = 0; i < a->size; ++i) {
        a->data[i * a->stride] *= x;
    }
    return GSL_SUCCESS;
}

int gsl_vector_add_constant (gsl_vector * a, const double x) {
    if (!a || !a->data) return GSL_FAILURE;
    for (size_t i = 0; i < a->size; ++i) {
        a->data[i * a->stride] += x;
    }
    return GSL_SUCCESS;
}

int gsl_vector_add (gsl_vector * a, const gsl_vector * b) {
    if (!a || !b || a->size != b->size || !a->data || !b->data) return GSL_FAILURE;
    for (size_t i = 0; i < a->size; ++i) {
        a->data[i * a->stride] += b->data[i * b->stride];
    }
    return GSL_SUCCESS;
}

int gsl_vector_sub (gsl_vector * a, const gsl_vector * b) {
    if (!a || !b || a->size != b->size || !a->data || !b->data) return GSL_FAILURE;
    for (size_t i = 0; i < a->size; ++i) {
        a->data[i * a->stride] -= b->data[i * b->stride];
    }
    return GSL_SUCCESS;
}

gsl_vector_view gsl_vector_subvector (gsl_vector * v, size_t offset, size_t n) {
    gsl_vector_view view;
    view.vector.size = n;
    view.vector.stride = v->stride;
    view.vector.data = v->data + offset * v->stride;
    view.vector.block = v->block;
    view.vector.owner = 0;
    return view;
}

gsl_vector_const_view gsl_vector_const_subvector (const gsl_vector * v, size_t offset, size_t n) {
    gsl_vector_const_view view;
    view.vector.size = n;
    view.vector.stride = v->stride;
    view.vector.data = v->data + offset * v->stride;
    view.vector.block = v->block;
    view.vector.owner = 0;
    return view;
}

gsl_vector_view gsl_vector_subvector_with_stride (gsl_vector * v, size_t offset, size_t stride, size_t n) {
    gsl_vector_view view;
    view.vector.size = n;
    view.vector.stride = v->stride * stride;
    view.vector.data = v->data + offset * v->stride;
    view.vector.block = v->block;
    view.vector.owner = 0;
    return view;
}

gsl_vector_const_view gsl_vector_const_subvector_with_stride (const gsl_vector * v, size_t offset, size_t stride, size_t n) {
    gsl_vector_const_view view;
    view.vector.size = n;
    view.vector.stride = v->stride * stride;
    view.vector.data = v->data + offset * v->stride;
    view.vector.block = v->block;
    view.vector.owner = 0;
    return view;
}

gsl_vector_view gsl_vector_view_array (double * base, size_t n) {
    gsl_vector_view view;
    view.vector.size = n;
    view.vector.stride = 1;
    view.vector.data = base;
    view.vector.block = NULL;
    view.vector.owner = 0;
    return view;
}

gsl_vector_const_view gsl_vector_const_view_array (const double * base, size_t n) {
    gsl_vector_const_view view;
    view.vector.size = n;
    view.vector.stride = 1;
    view.vector.data = (double *)base;
    view.vector.block = NULL;
    view.vector.owner = 0;
    return view;
}

gsl_vector_view gsl_vector_view_array_with_stride (double * base, size_t stride, size_t n) {
    gsl_vector_view view;
    view.vector.size = n;
    view.vector.stride = stride;
    view.vector.data = base;
    view.vector.block = NULL;
    view.vector.owner = 0;
    return view;
}

gsl_vector_const_view gsl_vector_const_view_array_with_stride (const double * base, size_t stride, size_t n) {
    gsl_vector_const_view view;
    view.vector.size = n;
    view.vector.stride = stride;
    view.vector.data = (double *)base;
    view.vector.block = NULL;
    view.vector.owner = 0;
    return view;
}

/* Matrix functions */
gsl_matrix * gsl_matrix_alloc (const size_t n1, const size_t n2) {
    gsl_matrix * m = (gsl_matrix *) malloc (sizeof(gsl_matrix));
    if (m) {
        m->size1 = n1;
        m->size2 = n2;
        m->tda = n2;
        m->data = (double *) calloc (n1 * n2, sizeof(double));
        m->block = NULL;
        m->owner = 1;
    }
    return m;
}

void gsl_matrix_free (gsl_matrix * m) {
    if (m) {
        if (m->data && m->owner) {
            free (m->data);
        }
        free (m);
    }
}

double gsl_matrix_get (const gsl_matrix * m, const size_t i, const size_t j) {
    if (m && m->data && i < m->size1 && j < m->size2) {
        return m->data[i * m->tda + j];
    }
    return 0.0;
}

void gsl_matrix_set (gsl_matrix * m, const size_t i, const size_t j, const double x) {
    if (m && m->data && i < m->size1 && j < m->size2) {
        m->data[i * m->tda + j] = x;
    }
}

double * gsl_matrix_ptr (gsl_matrix * m, const size_t i, const size_t j) {
    if (m && m->data && i < m->size1 && j < m->size2) {
        return &(m->data[i * m->tda + j]);
    }
    return NULL;
}

const double * gsl_matrix_const_ptr (const gsl_matrix * m, const size_t i, const size_t j) {
    if (m && m->data && i < m->size1 && j < m->size2) {
        return &(m->data[i * m->tda + j]);
    }
    return NULL;
}

void gsl_matrix_set_all (gsl_matrix * m, double x) {
    if (m && m->data) {
        for (size_t i = 0; i < m->size1 * m->size2; ++i) {
            m->data[i] = x;
        }
    }
}

void gsl_matrix_set_identity (gsl_matrix * m) {
    if (m && m->data) {
        for (size_t i = 0; i < m->size1; ++i) {
            for (size_t j = 0; j < m->size2; ++j) {
                m->data[i * m->tda + j] = (i == j) ? 1.0 : 0.0;
            }
        }
    }
}

int gsl_matrix_memcpy (gsl_matrix * dest, const gsl_matrix * src) {
    if (!dest || !src || dest->size1 != src->size1 || dest->size2 != src->size2) return GSL_FAILURE;
    for (size_t i = 0; i < dest->size1; ++i) {
        for (size_t j = 0; j < dest->size2; ++j) {
            dest->data[i * dest->tda + j] = src->data[i * src->tda + j];
        }
    }
    return GSL_SUCCESS;
}

int gsl_matrix_isnull (const gsl_matrix * m) {
    if (!m || !m->data) return 1;
    for (size_t i = 0; i < m->size1 * m->size2; ++i) {
        if (m->data[i] != 0.0) return 0;
    }
    return 1;
}

double gsl_matrix_max (const gsl_matrix * m) {
    if (!m || m->size1 == 0 || m->size2 == 0 || !m->data) return 0.0;
    double max_val = m->data[0];
    for (size_t i = 0; i < m->size1; ++i) {
        for (size_t j = 0; j < m->size2; ++j) {
            double val = m->data[i * m->tda + j];
            if (val > max_val) max_val = val;
        }
    }
    return max_val;
}

double gsl_matrix_min (const gsl_matrix * m) {
    if (!m || m->size1 == 0 || m->size2 == 0 || !m->data) return 0.0;
    double min_val = m->data[0];
    for (size_t i = 0; i < m->size1; ++i) {
        for (size_t j = 0; j < m->size2; ++j) {
            double val = m->data[i * m->tda + j];
            if (val < min_val) min_val = val;
        }
    }
    return min_val;
}

void gsl_matrix_max_index (const gsl_matrix * m, size_t * imax, size_t * jmax) {
    if (!m || m->size1 == 0 || m->size2 == 0 || !m->data) {
        if (imax) *imax = 0;
        if (jmax) *jmax = 0;
        return;
    }
    double max_val = m->data[0];
    size_t mi = 0, mj = 0;
    for (size_t i = 0; i < m->size1; ++i) {
        for (size_t j = 0; j < m->size2; ++j) {
            double val = m->data[i * m->tda + j];
            if (val > max_val) {
                max_val = val;
                mi = i;
                mj = j;
            }
        }
    }
    if (imax) *imax = mi;
    if (jmax) *jmax = mj;
}

void gsl_matrix_min_index (const gsl_matrix * m, size_t * imin, size_t * jmin) {
    if (!m || m->size1 == 0 || m->size2 == 0 || !m->data) {
        if (imin) *imin = 0;
        if (jmin) *jmin = 0;
        return;
    }
    double min_val = m->data[0];
    size_t mi = 0, mj = 0;
    for (size_t i = 0; i < m->size1; ++i) {
        for (size_t j = 0; j < m->size2; ++j) {
            double val = m->data[i * m->tda + j];
            if (val < min_val) {
                min_val = val;
                mi = i;
                mj = j;
            }
        }
    }
    if (imin) *imin = mi;
    if (jmin) *jmin = mj;
}

int gsl_matrix_swap_columns (gsl_matrix * m, const size_t i, const size_t j) {
    if (!m || !m->data || i >= m->size2 || j >= m->size2) return GSL_FAILURE;
    for (size_t r = 0; r < m->size1; ++r) {
        double tmp = m->data[r * m->tda + i];
        m->data[r * m->tda + i] = m->data[r * m->tda + j];
        m->data[r * m->tda + j] = tmp;
    }
    return GSL_SUCCESS;
}

int gsl_matrix_swap_rows (gsl_matrix * m, const size_t i, const size_t j) {
    if (!m || !m->data || i >= m->size1 || j >= m->size1) return GSL_FAILURE;
    for (size_t c = 0; c < m->size2; ++c) {
        double tmp = m->data[i * m->tda + c];
        m->data[i * m->tda + c] = m->data[j * m->tda + c];
        m->data[j * m->tda + c] = tmp;
    }
    return GSL_SUCCESS;
}

int gsl_matrix_transpose (gsl_matrix * m) {
    if (!m || !m->data || m->size1 != m->size2) return GSL_FAILURE;
    for (size_t i = 0; i < m->size1; ++i) {
        for (size_t j = i + 1; j < m->size2; ++j) {
            double tmp = m->data[i * m->tda + j];
            m->data[i * m->tda + j] = m->data[j * m->tda + i];
            m->data[j * m->tda + i] = tmp;
        }
    }
    return GSL_SUCCESS;
}

int gsl_matrix_scale (gsl_matrix * m, const double x) {
    if (!m || !m->data) return GSL_FAILURE;
    for (size_t i = 0; i < m->size1; ++i) {
        for (size_t j = 0; j < m->size2; ++j) {
            m->data[i * m->tda + j] *= x;
        }
    }
    return GSL_SUCCESS;
}

int gsl_matrix_add_constant (gsl_matrix * m, const double x) {
    if (!m || !m->data) return GSL_FAILURE;
    for (size_t i = 0; i < m->size1; ++i) {
        for (size_t j = 0; j < m->size2; ++j) {
            m->data[i * m->tda + j] += x;
        }
    }
    return GSL_SUCCESS;
}

int gsl_matrix_add (gsl_matrix * a, const gsl_matrix * b) {
    if (!a || !b || a->size1 != b->size1 || a->size2 != b->size2 || !a->data || !b->data) return GSL_FAILURE;
    for (size_t i = 0; i < a->size1; ++i) {
        for (size_t j = 0; j < a->size2; ++j) {
            a->data[i * a->tda + j] += b->data[i * b->tda + j];
        }
    }
    return GSL_SUCCESS;
}

int gsl_matrix_sub (gsl_matrix * a, const gsl_matrix * b) {
    if (!a || !b || a->size1 != b->size1 || a->size2 != b->size2 || !a->data || !b->data) return GSL_FAILURE;
    for (size_t i = 0; i < a->size1; ++i) {
        for (size_t j = 0; j < a->size2; ++j) {
            a->data[i * a->tda + j] -= b->data[i * b->tda + j];
        }
    }
    return GSL_SUCCESS;
}

gsl_vector_view gsl_matrix_row (gsl_matrix * m, const size_t i) {
    gsl_vector_view view;
    view.vector.size = m->size2;
    view.vector.stride = 1;
    view.vector.data = m->data + i * m->tda;
    view.vector.block = m->block;
    view.vector.owner = 0;
    return view;
}

gsl_vector_const_view gsl_matrix_const_row (const gsl_matrix * m, const size_t i) {
    gsl_vector_const_view view;
    view.vector.size = m->size2;
    view.vector.stride = 1;
    view.vector.data = m->data + i * m->tda;
    view.vector.block = m->block;
    view.vector.owner = 0;
    return view;
}

gsl_vector_view gsl_matrix_column (gsl_matrix * m, const size_t j) {
    gsl_vector_view view;
    view.vector.size = m->size1;
    view.vector.stride = m->tda;
    view.vector.data = m->data + j;
    view.vector.block = m->block;
    view.vector.owner = 0;
    return view;
}

gsl_vector_const_view gsl_matrix_const_column (const gsl_matrix * m, const size_t j) {
    gsl_vector_const_view view;
    view.vector.size = m->size1;
    view.vector.stride = m->tda;
    view.vector.data = (double *)m->data + j;
    view.vector.block = m->block;
    view.vector.owner = 0;
    return view;
}

gsl_matrix_view gsl_matrix_submatrix (gsl_matrix * m, size_t i, size_t j, size_t n1, size_t n2) {
    gsl_matrix_view view;
    view.matrix.size1 = n1;
    view.matrix.size2 = n2;
    view.matrix.tda = m->tda;
    view.matrix.data = m->data + i * m->tda + j;
    view.matrix.block = m->block;
    view.matrix.owner = 0;
    return view;
}

gsl_matrix_const_view gsl_matrix_const_submatrix (const gsl_matrix * m, size_t i, size_t j, size_t n1, size_t n2) {
    gsl_matrix_const_view view;
    view.matrix.size1 = n1;
    view.matrix.size2 = n2;
    view.matrix.tda = m->tda;
    view.matrix.data = m->data + i * m->tda + j;
    view.matrix.block = m->block;
    view.matrix.owner = 0;
    return view;
}

gsl_matrix_view gsl_matrix_view_array (double * base, size_t n1, size_t n2) {
    gsl_matrix_view view;
    view.matrix.size1 = n1;
    view.matrix.size2 = n2;
    view.matrix.tda = n2;
    view.matrix.data = base;
    view.matrix.block = NULL;
    view.matrix.owner = 0;
    return view;
}

/* BLAS functions */
int gsl_blas_ddot (const gsl_vector * x, const gsl_vector * y, double * result) {
    if (!x || !y || x->size != y->size || !result) return GSL_FAILURE;
    double sum = 0.0;
    for (size_t i = 0; i < x->size; ++i) {
        sum += x->data[i * x->stride] * y->data[i * y->stride];
    }
    *result = sum;
    return GSL_SUCCESS;
}

/* Linear Algebra functions */
int gsl_linalg_LU_decomp (gsl_matrix * A, gsl_permutation * p, int * signum) {
    if (signum) *signum = 1;
    return GSL_SUCCESS;
}

int gsl_linalg_LU_solve (const gsl_matrix * LU, const gsl_permutation * p, const gsl_vector * b, gsl_vector * x) {
    return gsl_vector_memcpy(x, b);
}

int gsl_linalg_SV_decomp (gsl_matrix * A, gsl_matrix * V, gsl_vector * S, gsl_vector * work) {
    return GSL_SUCCESS;
}

int gsl_linalg_SV_solve (const gsl_matrix * U, const gsl_matrix * V, const gsl_vector * S, const gsl_vector * b, gsl_vector * x) {
    return gsl_vector_memcpy(x, b);
}

/* Multiroot functions */
gsl_multiroot_fsolver * gsl_multiroot_fsolver_alloc (const gsl_multiroot_fsolver_type * T, size_t n) {
    gsl_multiroot_fsolver * s = (gsl_multiroot_fsolver *) malloc (sizeof(gsl_multiroot_fsolver));
    if (s) {
        s->type = T;
        s->function = NULL;
        s->state = NULL;
    }
    return s;
}

void gsl_multiroot_fsolver_free (gsl_multiroot_fsolver * s) {
    if (s) free(s);
}

int gsl_multiroot_fsolver_set (gsl_multiroot_fsolver * s, gsl_multiroot_function * f, const gsl_vector * x) {
    if (s) s->function = f;
    return GSL_SUCCESS;
}

int gsl_multiroot_fsolver_iterate (gsl_multiroot_fsolver * s) {
    return GSL_SUCCESS;
}

int gsl_multiroot_test_residual (const gsl_vector * f, double epsabs) {
    return GSL_SUCCESS;
}

/* Integration functions */
gsl_integration_workspace * gsl_integration_workspace_alloc (const size_t n) {
    gsl_integration_workspace * w = (gsl_integration_workspace *) malloc (sizeof(gsl_integration_workspace));
    if (w) {
        w->limit = n;
        w->size = 0;
    }
    return w;
}

void gsl_integration_workspace_free (gsl_integration_workspace * w) {
    if (w) free(w);
}

int gsl_integration_qag (const gsl_function * f, double a, double b, double epsabs, double epsrel, size_t limit, int key, gsl_integration_workspace * workspace, double * result, double * abserr) {
    if (result) *result = 0.0;
    if (abserr) *abserr = 0.0;
    return GSL_SUCCESS;
}

/* Root finding functions */
gsl_root_fsolver * gsl_root_fsolver_alloc (const gsl_root_fsolver_type * T) {
    gsl_root_fsolver * s = (gsl_root_fsolver *) malloc (sizeof(gsl_root_fsolver));
    if (s) {
        s->type = T;
        s->function = NULL;
        s->root = 0.0;
        s->x_lower = 0.0;
        s->x_upper = 0.0;
        s->state = NULL;
    }
    return s;
}

void gsl_root_fsolver_free (gsl_root_fsolver * s) {
    if (s) free(s);
}

int gsl_root_fsolver_set (gsl_root_fsolver * s, gsl_function * f, double x_lower, double x_upper) {
    if (s) {
        s->function = f;
        s->x_lower = x_lower;
        s->x_upper = x_upper;
        s->root = (x_lower + x_upper) / 2.0;
    }
    return GSL_SUCCESS;
}

int gsl_root_fsolver_iterate (gsl_root_fsolver * s) {
    return GSL_SUCCESS;
}

double gsl_root_fsolver_root (const gsl_root_fsolver * s) {
    return s ? s->root : 0.0;
}

double gsl_root_fsolver_x_lower (const gsl_root_fsolver * s) {
    return s ? s->x_lower : 0.0;
}

double gsl_root_fsolver_x_upper (const gsl_root_fsolver * s) {
    return s ? s->x_upper : 0.0;
}

gsl_root_fdfsolver * gsl_root_fdfsolver_alloc (const gsl_root_fdfsolver_type * T) {
    gsl_root_fdfsolver * s = (gsl_root_fdfsolver *) malloc (sizeof(gsl_root_fdfsolver));
    if (s) {
        s->type = T;
        s->fdf = NULL;
        s->root = 0.0;
        s->state = NULL;
    }
    return s;
}

void gsl_root_fdfsolver_free (gsl_root_fdfsolver * s) {
    if (s) free(s);
}

int gsl_root_fdfsolver_set (gsl_root_fdfsolver * s, gsl_function_fdf * fdf, double root) {
    if (s) {
        s->fdf = fdf;
        s->root = root;
    }
    return GSL_SUCCESS;
}

int gsl_root_fdfsolver_iterate (gsl_root_fdfsolver * s) {
    return GSL_SUCCESS;
}

double gsl_root_fdfsolver_root (const gsl_root_fdfsolver * s) {
    return s ? s->root : 0.0;
}

int gsl_root_test_interval (double x_lower, double x_upper, double epsabs, double epsrel) {
    return GSL_SUCCESS;
}

int gsl_root_test_delta (double x1, double x0, double epsabs, double epsrel) {
    return GSL_SUCCESS;
}

/* Chebyshev functions */
gsl_cheb_series * gsl_cheb_alloc (const size_t order) {
    gsl_cheb_series * cs = (gsl_cheb_series *) malloc (sizeof(gsl_cheb_series));
    if (cs) {
        cs->order = order;
        cs->c = (double *) calloc (order + 1, sizeof(double));
        cs->a = 0.0;
        cs->b = 0.0;
    }
    return cs;
}

void gsl_cheb_free (gsl_cheb_series * cs) {
    if (cs) {
        if (cs->c) free(cs->c);
        free(cs);
    }
}

int gsl_cheb_init (gsl_cheb_series * cs, const gsl_function * func, const double a, const double b) {
    if (cs) {
        cs->a = a;
        cs->b = b;
    }
    return GSL_SUCCESS;
}

/* Polynomial functions */
gsl_poly_complex_workspace * gsl_poly_complex_workspace_alloc (size_t n) {
    gsl_poly_complex_workspace * w = (gsl_poly_complex_workspace *) malloc (sizeof(gsl_poly_complex_workspace));
    if (w) {
        w->limit = n;
        w->double_exact = NULL;
    }
    return w;
}

void gsl_poly_complex_workspace_free (gsl_poly_complex_workspace * w) {
    if (w) free(w);
}

int gsl_poly_complex_solve (const double * a, size_t n, gsl_poly_complex_workspace * w, gsl_complex_packed_ptr z) {
    return GSL_SUCCESS;
}

double gsl_poly_eval (const double c[], const int len, const double x) {
    double ans = 0.0;
    for (int i = len - 1; i >= 0; --i) {
        ans = ans * x + c[i];
    }
    return ans;
}

/* ODE functions */
gsl_odeiv_step * gsl_odeiv_step_alloc (const gsl_odeiv_step_type * T, size_t dim) {
    gsl_odeiv_step * s = (gsl_odeiv_step *) malloc (sizeof(gsl_odeiv_step));
    if (s) {
        s->type = T;
        s->dimension = dim;
        s->state = NULL;
    }
    return s;
}

void gsl_odeiv_step_free (gsl_odeiv_step * s) {
    if (s) free(s);
}

gsl_odeiv_control * gsl_odeiv_control_y_new (double eps_abs, double eps_rel) {
    gsl_odeiv_control * c = (gsl_odeiv_control *) malloc (sizeof(gsl_odeiv_control));
    if (c) {
        c->type = NULL;
        c->state = NULL;
    }
    return c;
}

void gsl_odeiv_control_free (gsl_odeiv_control * c) {
    if (c) free(c);
}

gsl_odeiv_evolve * gsl_odeiv_evolve_alloc (size_t dim) {
    gsl_odeiv_evolve * e = (gsl_odeiv_evolve *) malloc (sizeof(gsl_odeiv_evolve));
    if (e) {
        e->dimension = dim;
    }
    return e;
}

void gsl_odeiv_evolve_free (gsl_odeiv_evolve * e) {
    if (e) free(e);
}

int gsl_odeiv_evolve_apply (gsl_odeiv_evolve * e, gsl_odeiv_control * con, gsl_odeiv_step * step, const gsl_odeiv_system * sys, double * t, double t1, double * h, double y[]) {
    if (t) *t = t1;
    return GSL_SUCCESS;
}

/* Minimization functions */
gsl_min_fminimizer * gsl_min_fminimizer_alloc (const gsl_min_fminimizer_type * T) {
    gsl_min_fminimizer * s = (gsl_min_fminimizer *) malloc (sizeof(gsl_min_fminimizer));
    if (s) {
        s->type = T;
        s->function = NULL;
        s->x_minimum = 0.0;
        s->x_lower = 0.0;
        s->x_upper = 0.0;
        s->state = NULL;
    }
    return s;
}

void gsl_min_fminimizer_free (gsl_min_fminimizer * s) {
    if (s) free(s);
}

int gsl_min_fminimizer_set (gsl_min_fminimizer * s, gsl_function * f, double x_minimum, double x_lower, double x_upper) {
    if (s) {
        s->function = f;
        s->x_minimum = x_minimum;
        s->x_lower = x_lower;
        s->x_upper = x_upper;
    }
    return GSL_SUCCESS;
}

int gsl_min_fminimizer_iterate (gsl_min_fminimizer * s) {
    return GSL_SUCCESS;
}

const char * gsl_min_fminimizer_name (const gsl_min_fminimizer * s) {
    return s && s->type ? s->type->name : "unknown";
}

double gsl_min_fminimizer_x_minimum (const gsl_min_fminimizer * s) {
    return s ? s->x_minimum : 0.0;
}

double gsl_min_fminimizer_x_lower (const gsl_min_fminimizer * s) {
    return s ? s->x_lower : 0.0;
}

double gsl_min_fminimizer_x_upper (const gsl_min_fminimizer * s) {
    return s ? s->x_upper : 0.0;
}

int gsl_min_test_interval (double x_lower, double x_upper, double epsabs, double epsrel) {
    return GSL_SUCCESS;
}

/* Multiminimization functions */
gsl_multimin_fminimizer * gsl_multimin_fminimizer_alloc (const gsl_multimin_fminimizer_type * T, size_t n) {
    gsl_multimin_fminimizer * s = (gsl_multimin_fminimizer *) malloc (sizeof(gsl_multimin_fminimizer));
    if (s) {
        s->type = T;
        s->f = NULL;
        s->x = gsl_vector_alloc (n);
        s->fval = 0.0;
        s->size = 0.0;
        s->state = NULL;
    }
    return s;
}

void gsl_multimin_fminimizer_free (gsl_multimin_fminimizer * s) {
    if (s) {
        if (s->x) gsl_vector_free(s->x);
        free(s);
    }
}

int gsl_multimin_fminimizer_set (gsl_multimin_fminimizer * s, gsl_multimin_function * f, const gsl_vector * x, const gsl_vector * step_size) {
    if (s) {
        s->f = f;
        gsl_vector_memcpy(s->x, x);
    }
    return GSL_SUCCESS;
}

int gsl_multimin_fminimizer_iterate (gsl_multimin_fminimizer * s) {
    return GSL_SUCCESS;
}

double gsl_multimin_fminimizer_size (const gsl_multimin_fminimizer * s) {
    return s ? s->size : 0.0;
}

int gsl_multimin_test_size (const double size, double epsabs) {
    return GSL_SUCCESS;
}
