#ifndef MPU_SIEVE_LINEAR_FORMS_H
#define MPU_SIEVE_LINEAR_FORMS_H

#include "ptypes.h"

/* The linear form a*m + b. */
typedef struct {
  IV a;
  IV b;
} mpu_linear_form_t;

/* Status codes. */
#define MPU_LF_OK        0   /* Completed normally */
#define MPU_LF_STOPPED   1   /* Stopped early because the limit was reached */
#define MPU_LF_NONE      2   /* find_first only: no solution exists */
#define MPU_LF_OVERFLOW -1   /* A form value does not fit in a UV (or the IV search space ran out) */
#define MPU_LF_BADARG   -3   /* Invalid arguments */

/* Pass as `limit` to return every solution. */
#define MPU_LF_NO_LIMIT  UV_MAX

/* All m in [beg, end], ascending, such that a_i*m + b_i is prime for every
 * form.  Returns at most `limit` values (0 gives an empty list).
 * On error returns NULL, sets *numret = 0, and *status (if not NULL) holds
 * MPU_LF_OVERFLOW or MPU_LF_BADARG.  The caller frees the list with Safefree.
 * The unsigned variant allows m up to UV_MAX.  Both allow signed a and b. */
extern IV* sieve_linear_forms(IV beg, IV end, uint32_t nf,
                              const mpu_linear_form_t* forms,
                              UV limit, UV* numret, int* status);
extern UV* sieve_linear_forms_uv(UV beg, UV end, uint32_t nf,
                                 const mpu_linear_form_t* forms,
                                 UV limit, UV* numret, int* status);

/* The least m >= start such that a_i*m + b_i is prime for every form.
 * Returns MPU_LF_OK and sets *result, MPU_LF_NONE if no such m exists
 * (opposing signs, a composite constant, an inadmissible set, ...), or
 * MPU_LF_OVERFLOW if the search needs more than native integers. */
extern int find_first_linear_form_prime(IV start, uint32_t nf,
                                        const mpu_linear_form_t* forms,
                                        IV* result);

/* Frees the sieve kept between calls (not kept when USE_ITHREADS). */
extern void sieve_linear_forms_clear_cache(void);

#endif
