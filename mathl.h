#ifndef MPU_MATHL_H
#define MPU_MATHL_H

#include <float.h>
#include <math.h>
#include "ptypes.h"

#ifdef LDBL_INFINITY
  #undef INFINITY
  #define INFINITY LDBL_INFINITY
#elif !defined(INFINITY)
  #define INFINITY (DBL_MAX + DBL_MAX)
#endif

/* Some older systems have long double but lack its C99 math functions. */
#undef HAS_LDBL_FUNCS
#if defined(__FreeBSD__) && (__FreeBSD_version < 1000034)
  /* Added in 2013. */
#elif _MSC_VER || defined(__IBMC__) || defined(__IBMCPP__)
#  define HAS_LDBL_FUNCS 1
#elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 199901L
#  define HAS_LDBL_FUNCS 1
#else
  /* We don't have them */
#endif

/* The math library can have less range and precision than LNV storage. */
#if defined(USE_QUADMATH)
  #define loglnv(x)          logq(x)
  #define explnv(x)          expq(x)
  #define sqrtlnv(x)         sqrtq(x)
  #define powlnv(x,y)        powq(x,y)
  #define fabslnv(x)         fabsq(x)
  #define floorlnv(x)        floorq(x)
  #define ceillnv(x)         ceilq(x)
  #define LNV_MATH_MAX       FLT128_MAX
  #define LNV_MATH_MAX_EXP   FLT128_MAX_EXP
  #define LNV_MATH_EPSILON   FLT128_EPSILON
#elif defined(HAS_LDBL_FUNCS)
  #define loglnv(x)          logl(x)
  #define explnv(x)          expl(x)
  #define sqrtlnv(x)         sqrtl(x)
  #define powlnv(x,y)        powl(x,y)
  #define fabslnv(x)         fabsl(x)
  #define floorlnv(x)        floorl(x)
  #define ceillnv(x)         ceill(x)
  #define LNV_MATH_MAX       LDBL_MAX
  #define LNV_MATH_MAX_EXP   LDBL_MAX_EXP
  #define LNV_MATH_EPSILON   LDBL_EPSILON
#else
  /* Lambert W needs log(x) and log(x/w) even when x exceeds DBL_MAX.
   * Scale by powers of the radix before converting to double. */
  static INLINE LNV loglnv(LNV x) {
    int scale = 0;
    if (x == INFINITY) return x;
    while (x > DBL_MAX) { x *= DBL_MIN; scale++; }
    while (x > 0 && x < DBL_MIN) { x /= DBL_MIN; scale--; }
    return (LNV)log((double)x) - scale * (LNV)log(DBL_MIN);
  }
  static INLINE LNV fabslnv(LNV x) {
    return x == 0 ? LNV_ZERO : (x < 0 ? -x : x);
  }
  #define explnv(x)          ((LNV)exp((double)(x)))
  #define sqrtlnv(x)         ((LNV)sqrt((double)(x)))
  #define powlnv(x,y)        ((LNV)pow((double)(x),(double)(y)))
  #define floorlnv(x)        ((LNV)floor((double)(x)))
  #define ceillnv(x)         ((LNV)ceil((double)(x)))
  #define LNV_MATH_MAX       DBL_MAX
  #define LNV_MATH_MAX_EXP   DBL_MAX_EXP
  #define LNV_MATH_EPSILON   DBL_EPSILON
#endif

#ifndef LDBL_EPSILON
  #define LDBL_EPSILON 1e-16
#endif
#ifndef LDBL_MAX
  #define LDBL_MAX DBL_MAX
#endif

#endif
