#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ptypes.h"
#include "sieve.h"
#include "util.h"
#include "util_bits.h"
#include "moebius.h"
#include "constants.h"
#include "real.h"
#include "mathl.h"

/* 1) Naive FP summation
 * 2) Kahan summation
 * 3) Neumaier, also called KBN or "improved Kahan–Babuška algorithm"
 * 4) Klein, also called KB2 or second-order Kahan-Babuška
 */
#define SUM_TYPE_NORMAL    0
#define SUM_TYPE_KAHAN     0
#define SUM_TYPE_NEUMAIER  1
#define SUM_TYPE_KLEIN     0

#if SUM_TYPE_NORMAL
  #define SUM_INIT(s)        LNV s = 0.0;
  #define SUM_ADD(s, term)   s = s + (term);
  #define SUM_FINAL(s)       s
#endif
#if SUM_TYPE_KAHAN
  #define SUM_INIT(s) \
    LNV s ## _y, s ## _t; \
    LNV s ## _c = 0.0; \
    LNV s = 0.0;
  #define SUM_ADD(s, term) \
    do { \
      s ## _y = (term) - s ## _c; \
      s ## _t = s + s ## _y; \
      s ## _c = (s ## _t - s) - s ## _y; \
      s = s ## _t; \
    } while (0)
  #define SUM_FINAL(s)       s
#endif
#if SUM_TYPE_NEUMAIER
  #define SUM_INIT(s) \
    LNV s ## _c = 0.0; \
    LNV s = 0.0;
  #define SUM_ADD(s, term) \
    do { \
      LNV _term = term; \
      LNV _t = s + _term; \
      if ( fabslnv(s) >= fabslnv(_term) ) \
        s ## _c += (s - _t) + _term; \
      else \
        s ## _c += (_term - _t) + s; \
      s = _t; \
    } while (0)
  #define SUM_FINAL(s)  (s + s ## _c)
#endif
#if SUM_TYPE_KLEIN
  #define SUM_INIT(s) \
    LNV s ## _cs  = 0.0; \
    LNV s ## _ccs = 0.0; \
    LNV s = 0.0;
  #define SUM_ADD(s, term) \
    do { \
      LNV _term = term; \
      LNV _c, _cc, _t = s + _term; \
      if ( fabslnv(s) >= fabslnv(_term) ) \
        _c = (s - _t) + _term; \
      else \
        _c = (_term - _t) + s; \
      s = _t; \
      _t = s ## _cs + _c; \
      if ( fabslnv(s ## _cs) >= fabslnv(_c) ) \
        _cc = (s ## _cs - _t) + _c; \
      else \
        _cc = (_c - _t) + s ## _cs; \
      s ## _cs = _t; \
      s ## _ccs += _cc; \
    } while (0)
  #define SUM_FINAL(s)  (s + s ## _cs + s ## _ccs)
#endif


/******************************************************************************/
/*                       REAL FUNCTIONS (EI,LI,etc.)                          */
/******************************************************************************/

/*
 * See:
 *  "Multiple-Precision Exponential Integral and Related Functions"
 *      by David M. Smith
 *  "On the Evaluation of the Complex-Valued Exponential Integral"
 *      by Vincent Pegoraro and Philipp Slusallek
 *  "Numerical Recipes" 3rd edition
 *      by William H. Press et al.
 *  "Rational Chevyshev Approximations for the Exponential Integral E_1(x)"
 *      by W. J. Cody and Henry C. Thacher, Jr.
 *  "High-precision Computation of Uniform Asymptotic Expansions for Special Functions"
 *      by Guillermo Navas-Palencia (2019)
 *
 * Any mistakes here are mine.  This code has not been rigorously verified.
 * Alternates: Navas-Palencia, Boost, MPFR, Pari/GP, Arb.
 *
 * The rational Chebyshev approximations have limited precision.  Choose
 * the series for wider formats, including binary128 long double.
 *
 * Performance, i7-6700HQ, 2.6GHz, 1e-9 to 1000 step 0.001
 * range x > 0:
 *   0.22 microseconds, NV = double         max rel error 1.4e-14
 *   0.19 microseconds, NV = long double    max rel error 4.3e-17
 *  18.97 microseconds, NV = quad           max rel error 4.4e-32
 * range x < 0:
 *   0.18 microseconds, NV = double         max rel error 1.4e-14
 *   0.15 microseconds, NV = long double    max rel error 1.2e-17
 *   9.31 microseconds, NV = quad           max rel error 1.7e-32
 *
 * The maximum error is near the root 0.3725074...
 * The relative error profile for double precision is essentially identical
 * to the Navas-Palencia expintei(x) function.
 * Using long double on x86 improves the results with no time penalty.
 * Using quadmath gives improved results at a substantial time penalty.
 */

static LNV const euler_mascheroni = LNVCONST(0.57721566490153286060651209008240243104215933593992);
static LNV const li2 = LNVCONST(1.045163780117492784844588889194613136522615578151);

/* Rational Chebyshev approximation (Cody, Thacher), good for -1 < x < 0 */
static LNV _ei_chebyshev_neg(const LNV x) {
  static const LNV C6p[7] = { LNVCONST(-148151.02102575750838086),
                              LNVCONST( 150260.59476436982420737),
                              LNVCONST(  89904.972007457256553251),
                              LNVCONST(  15924.175980637303639884),
                              LNVCONST(   2150.0672908092918123209),
                              LNVCONST(    116.69552669734461083368),
                              LNVCONST(      5.0196785185439843791020) };
  static const LNV C6q[7] = { LNVCONST( 256664.93484897117319268),
                              LNVCONST( 184340.70063353677359298),
                              LNVCONST(  52440.529172056355429883),
                              LNVCONST(   8125.8035174768735759866),
                              LNVCONST(    750.43163907103936624165),
                              LNVCONST(     40.205465640027706061433),
                              LNVCONST(      1.0000000000000000000000) };
  LNV sumn = C6p[0]-x*(C6p[1]-x*(C6p[2]-x*(C6p[3]-x*(C6p[4]-x*(C6p[5]-x*C6p[6])))));
  LNV sumd = C6q[0]-x*(C6q[1]-x*(C6q[2]-x*(C6q[3]-x*(C6q[4]-x*(C6q[5]-x*C6q[6])))));
  return loglnv(-x) - sumn/sumd;
}
/* Cody / Thacher rational Chebyshev for x > 24 */
static LNV _ei_chebyshev_pos24(const LNV x) {
  static const LNV P2[10] = {
      LNVCONST( 1.75338801265465972390E02),
      LNVCONST(-2.23127670777632409550E02),
      LNVCONST(-1.81949664929868906455E01),
      LNVCONST(-2.79798528624305389340E01),
      LNVCONST(-7.63147701620253630855E00),
      LNVCONST(-1.52856623636929636839E01),
      LNVCONST(-7.06810977895029358836E00),
      LNVCONST(-5.00006640413131002475E00),
      LNVCONST(-3.00000000320981265753E00),
      LNVCONST( 1.00000000000000485503E00) };
  static const LNV Q2[9] = {
      LNVCONST( 3.97845977167414720840E04),
      LNVCONST( 3.97277109100414518365E00),
      LNVCONST( 1.37790390235747998793E02),
      LNVCONST( 1.17179220502086455287E02),
      LNVCONST( 7.04831847180424675988E01),
      LNVCONST(-1.20187763547154743238E01),
      LNVCONST(-7.99243595776339741065E00),
      LNVCONST(-2.99999894040324959612E00),
      LNVCONST( 1.99999999999048104167E00) };
  LNV invx = LNV_ONE / x, frac = 0.0;
  uint32_t n;
  for (n = 0; n <= 8; n++)
    frac = Q2[n] / (P2[n] + x + frac);
  frac += P2[9];
  if (x < LNVCONST(700.0))
    return explnv(x) * (invx + invx*invx*frac);
  return explnv(x-loglnv(x)) * (LNV_ONE + invx*frac);
}
#if 0
/* Continued fraction, good for x < -1 */
static LNV _ei_cfrac_neg(const LNV x) {
  LNV lc = 0, ld = LNV_ONE / (LNV_ONE - x);
  LNV val = ld * (-explnv(x));
  uint32_t n;
  for (n = 1; n <= 20000; n++) {
    LNV old, t, n2 = n * n;
    t = (LNV)(2*n + 1) - x;
    lc = LNV_ONE / (t - n2 * lc);
    ld = LNV_ONE / (t - n2 * ld);
    old = val;
    val *= ld/lc;
    if ( fabslnv(val-old) <= LNV_EPSILON*fabslnv(val) )
      break;
  }
  return val;
}
#endif
/* eint_v using Laguerre series, Navas-Palencia (2019). */
static LNV _eintv_laguerre_series(const LNV v, const LNV x) {
  LNV L_k = 1.0, L_k1 = x + v;
  LNV q, r, u = LNV_ONE, d = LNV_ONE;
  uint32_t k;
  SUM_INIT(sum);
  SUM_ADD(sum, (LNV_ONE/L_k1));
  for (k = 1; k < 500; k++) {
    u *= v + k - 1;
    d *= 1 + k;
    q = L_k1 * (x + 2*k + v) / (k + 1)  -  L_k * (k + v - 1) / (k + 1);
    r = u / (d * (q * L_k1));
    SUM_ADD(sum, r);
    L_k = L_k1;
    L_k1 = q;
    if (fabslnv(r) < 0.1 * LNV_EPSILON)
      break;
  }
  return SUM_FINAL(sum) * explnv(-x);
}
/* Convergent series for small negative x through medium positive x */
static LNV _ei_series_convergent(LNV const x) {
  LNV term, fact_n = x;
  uint32_t n;
  SUM_INIT(sum);
  for (n = 2; n <= 400; n++) {
    LNV invn = LNV_ONE / n;
    fact_n *= (LNV)x * invn;
    term = fact_n * invn;
    SUM_ADD(sum, term);
    /* printf("C after adding %.20Lf, val = %.20Lf\n", term, SUM_FINAL(sum)); */
    if (fabslnv(term) < LNV_EPSILON*fabslnv(SUM_FINAL(sum))) break;
  }
  SUM_ADD(sum, euler_mascheroni);
  SUM_ADD(sum, loglnv(fabslnv(x)));
  SUM_ADD(sum, x);
  return SUM_FINAL(sum);
}
/* Asymptotic divergent series, for large positive x */
static LNV _ei_series_divergent(LNV const x) {
  LNV invx = LNV_ONE / x, term = invx;
  unsigned int n;
  SUM_INIT(sum);
  for (n = 2; n <= 400; n++) {
    LNV last_term = term;
    term = term * ( (LNV)n * invx );
    if (term < LNV_EPSILON*SUM_FINAL(sum)) break;
    if (term < last_term) {
      SUM_ADD(sum, term);
      /* printf("A after adding %.20llf, sum = %.20llf\n", term, SUM_FINAL(sum)); */
    } else {
      SUM_ADD(sum, (-last_term/1.07) );
      /* printf("A after adding %.20llf, sum = %.20llf\n", -last_term/1.07, SUM_FINAL(sum)); */
      break;
    }
  }
  SUM_ADD(sum, invx);
  SUM_ADD(sum, LNV_ONE);
  if (x < LNVCONST(700.0))
    return explnv(x) * SUM_FINAL(sum) * invx;
  return explnv(x-loglnv(x)) * SUM_FINAL(sum);
}

LNV Ei(LNV x) {
  bool high_precision = LNV_MANT_DIG > 64;
  if (x == 0) croak("Invalid input to ExponentialIntegral:  x must be != 0");
  /* Protect against messed up rounding modes */
  if (x >=  12000) return INFINITY;
  if (x <= -12000) return 0;

  if (x < 0) {
    if (x >= -1.0 && !high_precision)  return _ei_chebyshev_neg(x);
    else if (x < -0.80)            return -_eintv_laguerre_series(1, -x);
    else                           return _ei_series_convergent(x);
  } else {
    if (x < (-2 * loglnv(LNV_EPSILON)))         return _ei_series_convergent(x);
    if (x >= 24 && (!high_precision || x <= 43.2))  return _ei_chebyshev_pos24(x);
    else                                        return _ei_series_divergent(x);
  }
}

/* Write li(x) and R(x) as (x-1)/L plus a smaller correction, L = log(x).
 * This evaluates the leading term directly from x instead of recovering
 * it from powers of a rounded logarithm.  See primecount issue 63 and
 * https://github.com/kimwalisch/primecount/pull/160
 */
#include "real_coeffs.h"

/* For 0 < L <= 96 and p <= 113 the degree is at most 271.  The first
 * omitted term of either correction is at most L^k / (k (k+1)!),
 * with subsequent ratios at most L/(k+2). */
#define USE_LI_R_SERIES(L) (LNV_MANT_DIG <= 113 && (L) > 0 && (L) <= 96)

static LNV _li_r_series(const LNV *coeff, LNV L)
{
  unsigned m = 2 * (unsigned)L + 2 * LNV_MANT_DIG / 3 + 4;
  LNV u = L/128, u2 = u*u, odd = 0, even = 0;

  /* Independent Horner chains for the odd and even powers. */
  if (m & 1) odd = coeff[--m];
  while (m) {
    even = coeff[--m] + u2*even;
    odd  = coeff[--m] + u2*odd;
  }
  return u * (odd + u*even);
}

static LNV _with_leading_term(LNV x, LNV L, LNV correction)
{
#if defined(FP_FAST_FMAL) && defined(HAS_LDBL_FUNCS) && !defined(USE_QUADMATH)
  /* Recover the division remainder and subtract 1 there, where it
   * cannot be swallowed by a large x.  Avoid cancellation near x = 1. */
  if (L >= 4) {
    LNV q = x / L;
    LNV rem = fmal(-q, L, x) - 1;
    return q + (correction + rem/L);
  }
#endif
  return (x-1)/L + correction;
}

/* MPU uses the unshifted li(x) = Ei(log x). */
static LNV _li_correction(LNV logx)
{
  return _li_r_series(li_coeffs, logx) + (loglnv(logx) + (euler_mascheroni - 1));
}

/* The twin-prime estimate needs li(x) - x/log(x). */
LNV li_minus_x_over_logx(LNV x, LNV logx)
{
  if (x > 2 && USE_LI_R_SERIES(logx))
    return _li_correction(logx) - LNV_ONE/logx;
  return Ei(logx) - x/logx;
}

static LNV _li_with_log(LNV x, LNV logx)
{
  if (x > 2 && USE_LI_R_SERIES(logx))
    return _with_leading_term(x, logx, _li_correction(logx));

  if (x == 2) return li2;
  if (x == 1) return -INFINITY;
  if (x > LNVCONST(1e16)) return Ei(logx);

  /* Calculate directly using Ramanujan's series. */
  if (x > 1) {
    LNV sum = 0, old_sum, factorial = 1, power2 = 1;
    LNV q, p = -1;
    int k = 0, n = 0;
    SUM_INIT(inner_sum);

    for (n = 1, k = 0; n < 200; n++) {
      factorial *= n;
      p *= -logx;
      q = factorial * power2;
      power2 *= 2;
      for (; k <= (n - 1) / 2; k++)
        SUM_ADD(inner_sum, LNV_ONE / (2 * k + 1));
      old_sum = sum;
      sum += (p / q) * SUM_FINAL(inner_sum);
      if (fabslnv(sum - old_sum) <= LNV_EPSILON) break;
    }
    return euler_mascheroni + loglnv(logx) + sqrtlnv(x) * sum;
  }

  return Ei(logx);
}

LNV Li(LNV x)
{
  if (x == 0) return 0;
  if (x == 1) return -INFINITY;
  if (x == 2) return li2;
  if (x < 0) croak("Invalid input to LogarithmicIntegral:  x must be >= 0");
  return _li_with_log(x, loglnv(x));
}

LNV lnv_inverse_li(LNV lx) {
  const LNV limit = LNV_MATH_MAX;
  int i;
  LNV t, term, old_term = 0;
  /* Initial estimate */
  if (lx < 2.719) {
    t = 2 + (lx >= 1.668);
  } else {
    LNV L = loglnv(lx), factor = L + loglnv(L);
    /* The estimate can overflow even if the answer fits. */
    if (lx >= limit/factor) {
      t = limit;
      if (lx > Li(t)) return INFINITY;
    } else {
      t = lx * factor;
    }
  }
  /* Iterate Halley's method until error grows. */
  for (i = 0; i < 4; i++) {
    LNV logt = loglnv(t), next;
    LNV dn = _li_with_log(t, logt) - lx;
    term = dn*logt / (1 + (dn/t)/2);
    next = t - term;
    if (next == t || (i > 0 && fabslnv(term) >= fabslnv(old_term))) break;
    old_term = term;
    t = next;
  }
  return t;
}

#if HAVE_UINT128 && BITS_PER_WORD == 64
/* On systems with binary64 long doubles, most inverse_li calls near
 * 10^12 need a second comparison.  Evaluate Ei(log(k)) with 64 fraction
 * bits before resorting to BigFloat.  k < 2^45 so log(k) < 32 and the
 * positive series, including intermediate products, fits in 128 bits. */
static UV inverse_li_fixed(UV k, UV x) {
  const uint128_t one = (uint128_t)1 << 64;
  const UV log2bits = UVCONST(12786308645202655659);  /* floor(2^64 log 2) */
  int e = log2floor(k);
  UV b = UVCONST(1) << e;
  uint128_t z = ((uint128_t)(k-b) << 64) / (k+b);
  uint128_t z2 = (z*z) >> 64;
  uint128_t t = (uint128_t)e * log2bits;
  uint128_t sum, term, gap, guard, target = (uint128_t)x << 64;
  unsigned j;

  /* log(k) = e log(2) + 2 atanh(z), 0 <= z <= 1/3. */
  for (j = 1; z; j += 2) {
    t += 2 * (z/j);
    z = (z*z2) >> 64;
  }

  sum = (uint128_t)((euler_mascheroni + loglnv(loglnv((LNV)k))) * one);
  for (term = one, j = 1; term; j++) {
    /* term *= t/j, splitting the product at the binary point. */
    term = (term * (t >> 64) + (term >> 64) * (UV)t
            + (((uint128_t)(UV)term * (UV)t) >> 64)) / j;
    sum += term/j;
  }

  /* In units of 2^-64, log(k) loses < 128 (e <= 44 and at most 21
   * terms).  Ei amplifies that by k/log(k).  Rounding the factorial
   * recurrence costs < exp(t) units per term before dividing by j,
   * hence < 8*k in total.  Reserve 2^-40 for the native log(log(k)).
   * Adjacent li values differ by more than 1/32 here. */
  guard = 256 * (uint128_t)k / ((t >> 64) + 1) + 8*k + (one >> 40);
  gap = (sum > target) ? sum-target : target-sum;
  return gap > guard && gap + guard < one/32 ? k + (sum < target) : 0;
}
#endif

/* Return 0 to request a higher precision comparison in PP.  Even when
 * adjacent Li values are distinguishable, one can round across x. */
UV checked_inverse_li(UV x) {
  LNV t, lx = (LNV) x;
  LNV guard = 64 * LNV_MATH_EPSILON * lx;
  UV r;

  if (x <= 2) return x + (x > 0);
  t = lnv_inverse_li(lx);
  r = 1 + (UV)t;
  if (Li((LNV)(r-1)) < lx - guard && Li((LNV)r) > lx + guard) return r;
#if HAVE_UINT128 && BITS_PER_WORD == 64
  if (r < (UVCONST(1) << 45))
    return inverse_li_fixed((UV)(t + 0.5), x);
#endif
  return 0;
}

static LNV _riemannr_with_log(LNV x, LNV eps, LNV logx);

static LNV lnv_inverse_R(LNV lx) {
  int i;
  LNV t, dn, term, next, old_term = 0;

  /* Rough estimate */
  if (lx <= 3.5) {
    t = lx + 2.24*(lx-1)/2;
  } else {
    t = lx * loglnv(lx);
    if      (lx <   50) { t *= 1.2; }
    else if (lx < 1000) { t *= 1.15; }
    else {   /* use inverse Li (one iteration) for first inverse R approx */
      LNV logt = loglnv(t);
      dn = _li_with_log(t, logt) - lx;
      term = dn * logt / (1.0 + dn/(2*t));
      t -= term;
    }
  }
  /* Iterate 1-n rounds of Halley, usually only 3 needed. */
  for (i = 0; i < 100; i++) {
    LNV logt = loglnv(t);
    dn = _riemannr_with_log(t, 1e-12, logt) - lx;
#if 1  /* Use f(t) = li(t) for derivatives */
    term = dn * logt / (1.0 + dn/(2*t));
#else  /* Use f(t) = li(t) - li(sqrt(t))/2 for derivatives */
    LNV sqrtt = sqrtlnv(t);
    LNV FA = 2 * sqrtt * logt;
    LNV FB = 2 * sqrtt - 1;
    LNV ifz = FA / FB;
    LNV iffz = (logt - 2*FB) / (2 * sqrtt * FA * FA * FA * FA);
    term = dn * ifz * (1.0 - dn * iffz);
#endif
    next = t - term;
    if (next == t) break;
    if (i > 0 && fabslnv(term) >= fabslnv(old_term)) { t -= term/4; break; }
    old_term = term;
    t = next;
  }
  return t;
}

UV inverse_R(UV x) {
  LNV r;
  if (x < 2) return x + (x > 0);
  r = ceillnv(lnv_inverse_R((LNV)x));
  return (r >= (LNV)UV_MAX) ? UV_MAX : (UV)r;
}


/* zeta(k+1) - 1 for the Gram series.  The values in ZetaBigFloat.pm
 * rounded to 38 significant digits cover up through binary128. */
static const LNV riemann_zeta_table[] = {
  LNVCONST(6.4493406684822643647241516664602518922e-1),  /* zeta(2) - 1 */
  LNVCONST(2.0205690315959428539973816151144999076e-1),
  LNVCONST(8.2323233711138191516003696541167902775e-2),
  LNVCONST(3.6927755143369926331365486457034168057e-2),
  LNVCONST(1.7343061984449139714517929790920527902e-2),
  LNVCONST(8.3492773819228268397975498497967595999e-3),
  LNVCONST(4.0773561979443393786852385086524652590e-3),
  LNVCONST(2.0083928260822144178527692324120604856e-3),
  LNVCONST(9.9457512781808533714595890031901700602e-4),
  LNVCONST(4.9418860411946455870228252646993646861e-4),
  LNVCONST(2.4608655330804829863799804773967096042e-4),
  LNVCONST(1.2271334757848914675183652635739571428e-4),
  LNVCONST(6.1248135058704829258545105135333747482e-5),
  LNVCONST(3.0588236307020493551728510645062587628e-5),
  LNVCONST(1.5282259408651871732571487636722023237e-5),
  LNVCONST(7.6371976378997622736002935630292130882e-6),
  LNVCONST(3.8172932649998398564616446219397304547e-6),
  LNVCONST(1.9082127165539389256569577951013532586e-6),
  LNVCONST(9.5396203387279611315203868344934594379e-7),
  LNVCONST(4.7693298678780646311671960437304596645e-7),
  LNVCONST(2.3845050272773299000364818675299493504e-7),
  LNVCONST(1.1921992596531107306778871888232638725e-7),
  LNVCONST(5.9608189051259479612440207935801227504e-8),
  LNVCONST(2.9803503514652280186063705069366011845e-8),
  LNVCONST(1.4901554828365041234658506630698628865e-8),
  LNVCONST(7.4507117898354294919810041706041194547e-9),
  LNVCONST(3.7253340247884570548192040184024232329e-9),
  LNVCONST(1.8626597235130490064039099454169480617e-9),
  LNVCONST(9.3132743241966818287176473502121981357e-10),
  LNVCONST(4.6566290650337840729892332512200710627e-10),
  LNVCONST(2.3283118336765054920014559759404950248e-10),
  LNVCONST(1.1641550172700519775929738354563095165e-10),
  LNVCONST(5.8207720879027008892436859891063054173e-11),
  LNVCONST(2.9103850444970996869294252278840464107e-11),
  LNVCONST(1.4551921891041984235929632245318420984e-11),
  LNVCONST(7.2759598350574810145208690123380592649e-12),
  LNVCONST(3.6379795473786511902372363558732735126e-12),
  LNVCONST(1.8189896503070659475848321007300850306e-12),
  LNVCONST(9.0949478402638892825331183869490875386e-13),
  LNVCONST(4.5474737830421540267991120294885703390e-13),
  LNVCONST(2.2737368458246525152268215779786912138e-13),
  LNVCONST(1.1368684076802278493491048380259064374e-13),
  LNVCONST(5.6843419876275856092771829675240685531e-14),
  LNVCONST(2.8421709768893018554550737049426620744e-14),
  LNVCONST(1.4210854828031606769834307141739537679e-14),
  LNVCONST(7.1054273952108527128773544799568000227e-15),
  LNVCONST(3.5527136913371136732984695340593429921e-15),
  LNVCONST(1.7763568435791203274733490144002795702e-15),
  LNVCONST(8.8817842109308159030960913863913863256e-16),
  LNVCONST(4.4408921031438133641977709402681213365e-16),
  LNVCONST(2.2204460507980419839993200942046539642e-16),
  LNVCONST(1.1102230251410661337205445699213827025e-16),
  LNVCONST(5.5511151248454812437237365905094302817e-17),
  LNVCONST(2.7755575621361241725816324538540697690e-17),
  LNVCONST(1.3877787809725232762839094906500221908e-17),
  LNVCONST(6.9388939045441536974460853262498092748e-18),
  LNVCONST(3.4694469521659226247442714961093346220e-18),
  LNVCONST(1.7347234760475765720489729699375959075e-18),
  LNVCONST(8.6736173801199337283420550673429514879e-19),
  LNVCONST(4.3368086900206504874970235659062413613e-19),
  LNVCONST(2.1684043449972197850139101683209845762e-19),
  LNVCONST(1.0842021724942414063012711165461382589e-19),
  LNVCONST(5.4210108624566454109187004043886337151e-20),
  LNVCONST(2.7105054312234688319546213119497764319e-20),
#if LNV_MANT_DIG > 64
  LNVCONST(1.3552527156101164581485233996826928329e-20),  /* zeta(66) - 1 */
  LNVCONST(6.7762635780451890979952987415566862060e-21),
  LNVCONST(3.3881317890207968180857031004508368340e-21),
  LNVCONST(1.6940658945097991654064927471248619403e-21),
  LNVCONST(8.4703294725469983482469926091821675223e-22),
  LNVCONST(4.2351647362728333478622704833579344088e-22),
  LNVCONST(2.1175823681361947318442094398180025869e-22),
  LNVCONST(1.0587911840680233852265001539238398471e-22),
  LNVCONST(5.2939559203398703238139123029185055866e-23),
  LNVCONST(2.6469779601698529611341166842038715593e-23),
  LNVCONST(1.3234889800848990803094510250944989684e-23),
  LNVCONST(6.6174449004244040673552453323082200147e-24),
  LNVCONST(3.3087224502121715889469563843144048093e-24),
  LNVCONST(1.6543612251060756462299236771810488298e-24),
  LNVCONST(8.2718061255303444036711056167440724040e-25),
  LNVCONST(4.1359030627651609260093824555081412853e-25),
  LNVCONST(2.0679515313825767043959679193468950443e-25),
  LNVCONST(1.0339757656912870993284095591745860911e-25),
  LNVCONST(5.1698788284564313204101332166355512894e-26),
  LNVCONST(2.5849394142282142681277617708450222269e-26),
  LNVCONST(1.2924697071141066700381126118331865309e-26),
  LNVCONST(6.4623485355705318034380021611221670660e-27),
  LNVCONST(3.2311742677852653861348141180266574174e-27),
  LNVCONST(1.6155871338926325212060114057052272721e-27),
  LNVCONST(8.0779356694631620331587381863408997399e-28),
  LNVCONST(4.0389678347315808256222628129858130379e-28),
  LNVCONST(2.0194839173657903491587626465673047519e-28),
  LNVCONST(1.0097419586828951533619250700091044145e-28),
  LNVCONST(5.0487097934144756960847711725486604361e-29),
  LNVCONST(2.5243548967072378244674341937966175648e-29),
  LNVCONST(1.2621774483536189043753999660777148711e-29),
  LNVCONST(6.3108872417680944956826093943332037501e-30),
  LNVCONST(3.1554436208840472391098412184847972814e-30),
  LNVCONST(1.5777218104420236166444327830159601782e-30),
  LNVCONST(7.8886090522101180735205378276604136879e-31),
  LNVCONST(3.9443045261050590335263935513575963608e-31),
  LNVCONST(1.9721522630525295156852383215213909988e-31),
  LNVCONST(9.8607613152626475748329967604159218378e-32),
  LNVCONST(4.9303806576313237862187667644776975622e-32),
  LNVCONST(2.4651903288156618927101395103287812528e-32),
  LNVCONST(1.2325951644078309462219884645277065146e-32),
  LNVCONST(6.1629758220391547306663380205162648609e-33),
  LNVCONST(3.0814879110195773651853009095507130250e-33),
  LNVCONST(1.5407439555097886825433610878728841686e-33),
  LNVCONST(7.7037197775489434125525075496895150086e-34),
  LNVCONST(3.8518598887744717062214878116197893873e-34),
  LNVCONST(1.9259299443872358530924885847349054450e-34),
  LNVCONST(9.6296497219361792654015918534245633718e-35),
  LNVCONST(4.8148248609680896326805122366289604788e-35),
#endif
};
#define NPRECALC_ZETA (sizeof(riemann_zeta_table)/sizeof(riemann_zeta_table[0]))

/* Riemann Zeta on the real line, with 1 subtracted.
 * Compare to Math::Cephes zetac.  Also zeta with q=1 and subtracting 1.
 *
 * The Cephes zeta function uses a series (2k)!/B_2k which converges rapidly
 * and has a very wide range of values.  We use it here for some values.
 *
 * For 0.5 to 5 use Cody and Thacher's rational Chebyshev approximation.
 * Its coefficients give about 20 digits, even with a wider working type.
 */
LNV lnv_riemann_zeta(LNV x) {
  int i;

  if (x < 0)  croak("Invalid input to RiemannZeta:  x must be >= 0");
  if (x == 1) return INFINITY;

  if (x >= 2 && x < 2 + (LNV)NPRECALC_ZETA && x == floorlnv(x))
    return riemann_zeta_table[(size_t)x-2];

  /* Cody / Thacher rational Chebyshev approximation for small values */
  if (x >= 0.5 && x <= 5.0) {
    static const LNV C8p[9] = {
      LNVCONST(1.287168121482446392809e10),
      LNVCONST(1.375396932037025111825e10),
      LNVCONST(5.106655918364406103683e09),
      LNVCONST(8.561471002433314862469e08),
      LNVCONST(7.483618124380232984824e07),
      LNVCONST(4.860106585461882511535e06),
      LNVCONST(2.739574990221406087728e05),
      LNVCONST(4.631710843183427123061e03),
      LNVCONST(5.787581004096660659109e01)
    };
    static const LNV C8q[9] = {
      LNVCONST(2.574336242964846244667e10),
      LNVCONST(5.938165648679590160003e09),
      LNVCONST(9.006330373261233439089e08),
      LNVCONST(8.042536634283289888587e07),
      LNVCONST(5.609711759541920062814e06),
      LNVCONST(2.247431202899137523543e05),
      LNVCONST(7.574578909341537560115e03),
      -LNVCONST(2.373835781373772623086e01),
      LNVCONST(1.000000000000000000000)
    };
    LNV d = x - 1, sumn = C8p[8], sumd = C8q[8];
    /* At the pole the first omitted term in the Laurent expansion
     * contributes only O(d^2) relative error. */
    if (d*d < LNV_EPSILON)
      return LNV_ONE/d + (euler_mascheroni - 1);
    for (i = 7; i >= 0; i--) {
      sumn = C8p[i] + x*sumn;
      sumd = C8q[i] + x*sumd;
    }
    return (sumn - d*sumd) / (d*sumd);
  }

  if (x > 17000.0)
    return 0.0;

#if 0
  {
    SUM_INIT(sum);
    /* Simple defining series, works well. */
    for (i = 5; i <= 1000000; i++) {
      LNV term = powlnv(i, -x);
      SUM_ADD(sum, term);
      if (term < LNV_EPSILON*SUM_FINAL(sum)) break;
    }
    SUM_ADD(sum, powlnv(4, -x) );
    SUM_ADD(sum, powlnv(3, -x) );
    SUM_ADD(sum, powlnv(2, -x) );
    return SUM_FINAL(sum);
  }
#endif

  /* The 2n!/B_2k series used by the Cephes library. */
  {
    /* gp/pari:
     *   for(i=1,13,printf("%.38g\n",(2*i)!/bernreal(2*i)))
     * MPU:
     *   use bignum;
     *   say +(factorial(2*$_)/bernreal(2*$_))->bround(38) for 1..13;
     */
    static const LNV A[] = {
      12.0,
     -720.0,
      30240.0,
     -1209600.0,
      47900160.0,
     -LNVCONST(1892437580.3183791606367583212735166425),
      LNVCONST(74724249600.0),
     -LNVCONST(2950130727918.1642244954382084600497650),
      LNVCONST(116467828143500.67248729113000661089201),
     -LNVCONST(4597978722407472.6105457273596737891656),
      LNVCONST(181521054019435467.73425331153534235290),
     -LNVCONST(7166165256175667011.3346447367083352775),
      LNVCONST(282908877253042996618.18640556532523927),
    };
    LNV a, b, s, t;
    const LNV w = 10.0;
    s = 0.0;
    b = 0.0;
    for (i = 2; i < 11; i++) {
      b = powlnv( i, -x );
      s += b;
      if (fabslnv(b) < fabslnv(LNV_EPSILON * s))
        return s;
    }
    s = s + b*w/(x-1.0) - 0.5 * b;
    a = 1.0;
    for (i = 0; i < 13; i++) {
      LNV k = 2*i;
      a *= x + k;
      b /= w;
      t = a*b/A[i];
      s = s + t;
      if (fabslnv(t) < fabslnv(LNV_EPSILON * s))
        break;
      a *= x + k + 1.0;
      b /= w;
    }
    return s;
  }
}

LNV RiemannR(LNV x, LNV eps) {
  if (x <= 0) croak("Invalid input to RiemannR:  x must be > 0");
  if (x == 1) return 1;
  return _riemannr_with_log(x, eps, loglnv(x));
}

static LNV _riemannr_with_log(LNV x, LNV eps, LNV logx) {
  LNV part_term, term, ki, old_sum;
  unsigned int k;
  SUM_INIT(sum);

  if (x > 1 && USE_LI_R_SERIES(logx))
    return _with_leading_term(x, logx, _li_r_series(gram_coeffs, logx));

  if (eps < LNV_EPSILON) eps = LNV_EPSILON;

  if (x > 1e19) {
    const signed char* amob = range_moebius(0, 100);
    SUM_ADD(sum, _li_with_log(x, logx));
    for (k = 2; k <= 100; k++) {
      if (amob[k] == 0) continue;
      ki = LNV_ONE / k;
      part_term = powlnv(x,ki);
      if (part_term > LNV_MATH_MAX) {
        Safefree(amob);
        return INFINITY;
      }
      term = amob[k] * ki * Li(part_term);
      old_sum = SUM_FINAL(sum);
      SUM_ADD(sum, term);
      if (fabslnv(SUM_FINAL(sum) - old_sum) <= eps) break;
    }
    Safefree(amob);
    return SUM_FINAL(sum);
  }

  SUM_ADD(sum, 1.0);
  part_term = 1;

  for (k = 1; k <= 10000; k++) {
    /* For k > p significant bits, zeta(k+1)-1 <= (1+2/k) / 2^(k+1)
     * is too small to affect k + k*ki in round-to-nearest arithmetic. */
    ki = (k > LNV_MANT_DIG) ? LNV_ZERO
       : (k-1 < NPRECALC_ZETA) ? riemann_zeta_table[k-1]
       : lnv_riemann_zeta(k+1);
    part_term *= logx / k;
    term = part_term / (k + k * ki);
    old_sum = SUM_FINAL(sum);
    SUM_ADD(sum, term);
    if (fabslnv(SUM_FINAL(sum) - old_sum) <= eps) break;
  }

  return SUM_FINAL(sum);
}

/* Options for LambertW initial approximation:
 *
 * - Four regions, we used before:
 *      Pade(3,2), Winitzki 2003, Vargas 2013, Corless 1993
 *   Has issues near -1/e but ok around zero.
 *
 * - Iacono and Boyd (2017).  Very simple function over whole range.
 *   Doesn't work right very near -1/e and around zero.
 *
 * - Vazquez-Leal et al. (2019).  Divides into four regions, power
 *   series for each.  Great results.  Also has issues near -1/e and zero.
 *
 * We use known solutions for near -1/e and around zero.  See Fukushima (2013)
 * and Johannson (2017,2020) for lots of discussion and solutions.
 * Use Vazquez-Leal (PSEM Approximations) for the rest.
 */
static LNV _lambertw_puiseux(LNV x, bool direct)
{
  /* Compute e*(x+1/e) without the cancellation in 1+e*x.  The high
   * part is exactly representable in binary64. */
  const LNV inv_e_hi = LNVCONST(0.367879441171442334024277442949824035167694091796875);
  const LNV inv_e_lo = -LNVCONST(1.24287536727883631677218829607651071655e-17);
  const LNV e = LNVCONST(2.71828182845904523536028747135266249776);
  LNV z = ((x + inv_e_hi) + inv_e_lo) * e;
  LNV p, u;

  if (z <= 0) return -LNV_ONE;
  p = sqrtlnv(2*z);
  /* Puiseux series for u = 1+W(x).  See Fukushima (2013), section 2.5. */
  u = LNVCONST(226287557.0)/LNVCONST(37623398400.0);
  u = -LNVCONST(1963.0)/204120 + p*u;
  u = LNVCONST(680863.0)/43545600 + p*u;
  u = -LNVCONST(221.0)/8505 + p*u;
  u = LNVCONST(769.0)/17280 + p*u;
  u = -LNVCONST(43.0)/540 + p*u;
  u = LNVCONST(11.0)/72 + p*u;
  u = -LNV_ONE/3 + p*u;
  u = p*(1 + p*u);

#if LNV_MANT_DIG > DBL_MANT_DIG
  if (direct) {
    /* Solve z = (u-1)*exp(u)+1 in u.  Sum the integral of t*exp(t)
     * from 0 to u to avoid subtracting nearly equal values. */
    int i, j;
    for (i = 0; i < 2; i++) {
      LNV term = LNVCONST(0.5), sum = term;
      for (j = 0; j < 19; j++) {
        term *= u*(j+2)/((j+1)*(j+3));
        sum += term;
      }
      u -= (u*u*sum - z)/(u*explnv(u));
    }
  }
#else
  (void)direct;
#endif
  return u-1;
}

static double _lambertw_approx(double x) {
  double w, k1, k2, k3;

  if (x > -0.14 && x < 0.085) {
    /* Around zero.  See Fukushima (2013) section 2.6. */
    w = (1.0 + (-1.0 + (3.0/2.0 + (-8.0/3.0 + (125.0/24.0 + (-54.0/5.0 + (16807.0/720.0 + (-16384.0/315.0 + 531441.0/4480.0
        * x) * x) * x) * x) * x) * x) * x) * x) * x;

  } else if (x < 1) {
    /* This and the rest from Vazquez-Leal et al. (2019). */
    k1 = sqrt(1.0 + 2.7182818284590452353603 * x);
    k2 = 0.33333333333333333333333 + 0.70710678118654752440084 / k1 - 0.058925565098878960366737 * k1 +
         (x + 0.36787944117144) * (0.050248489761611 + (0.11138904851051 + 0.040744556245195 * x) * x)
         /
         (1.0 + (2.7090878606183 + (1.5510922597820 + 0.095477712183841 * x) * x) * x);
    w = -(k2-1)/k2;

  } else if (x < 40) {
    k1 = 1.0 + (5.950065500550155 + (13.96586471370701 + (10.52192021050505 + (3.065294254265870 + 0.1204576876518760 * x) * x) * x) * x) * x;
    w = 0.1600049638651493 * log(k1);

  } else if (x < 20000) {
    k1 = 1.0 + (-3.16866642511229e11 + (3.420439800038598e10 +
         (-1.501433652432257e9 + (3.44887729947585e7 + (-4.453783741137856e5 +
         (3257.926478908996 + (-10.82545259305382 + (0.6898058947898353e-1 +
         0.4703653406071575e-4 * x) * x) * x) * x) * x) * x) * x) * x) * x;
    w = 0.9898045358731312e-1 * log(k1);

  } else {
    k2 = 1.0 + log(1.0 + x);
    k1 = 1.0 / k2;
    k3 = log(k2);
    w = k2-1-k3+(1+k3+(-1.0/2.0+(1.0/2.0)*k3*k3 +
        (-1.0/6.0+(-1.0+(-1.0/2.0+(1.0/3.0)*k3)*k3)*k3) * k1) * k1) * k1;
  }
  return w;
}

#if LNV_MANT_DIG > DBL_MANT_DIG
static LNV _lambertw_refine(LNV x, LNV w)
{
  LNV w1 = 1 + w;
  LNV zn = loglnv(x/w) - w;
  LNV qn = 2 * w1 * (w1+(LNVCONST(2.0)/3)*zn);
  LNV en = (zn/w1) * (qn-zn)/(qn-2*zn);
  return w + w*en;
}
#endif

LNV lambertw(LNV x) {
  const LNV branch_limit = -LNVCONST(0.36787944117145);
  double w;
  int i;

  if (isnan(x)) return x;
  /* Match GMP and absorb small conversion errors around the branch point. */
  if (x < branch_limit)
    croak("Invalid input to LambertW:  x must be >= -1/e");
  if (x == INFINITY) return x;
  if (x == 0.0) return 0.0;

#if LNV_MANT_DIG > DBL_MANT_DIG
  /* Keep tiny and huge arguments out of the double iteration. */
  if (fabslnv(x) < LNV_EPSILON/4) return x;  /* W(x) rounds to x. */
  if (x > DBL_MAX) {
    LNV lw = loglnv(x);
    lw -= loglnv(lw);
    lw = _lambertw_refine(x, lw);
    return _lambertw_refine(x, lw);
  }
#endif

  if (x < -0.312) {
    bool direct = x < -0.36768;
    LNV lw = _lambertw_puiseux(x, direct);
    if (direct) return lw;
    w = (double)lw;
  } else {
    w = _lambertw_approx((double)x);
  }

#if 0  /* Halley */
  double lastw = w;
  for (i = 0; i < 100; i++) {
    double ew = exp(w);
    double wew = w * ew;
    double wewx = wew - x;
    double w1 = w + 1;
    w = w - wewx / (ew * w1 - (w+2) * wewx/(2*w1));
    if (w != 0.0 && fabs((w-lastw)/w) <= 8*DBL_EPSILON) break;
    lastw = w;
  }
#else  /* Fritsch, see Veberic 2009.  1-2 iterations are enough. */
  for (i = 0; i < 6 && w != 0.0; i++) {
    double w1 = 1 + w;
    double zn = log((double)x/w) - w;
    double qn = 2 * w1 * (w1+(2.0/3.0)*zn);
    double en = (zn/w1) * (qn-zn)/(qn-2.0*zn);
    double wen = w * en;
    if (isnan(wen)) return wen;
    w += wen;
    if (fabs(en) <= 64*DBL_EPSILON) break;
  }
#endif

#if LNV_MANT_DIG > DBL_MANT_DIG /* Refine the double estimate in working precision. */
  if (w != 0) return _lambertw_refine(x, w);
#endif

  return w;
}


/******************************************************************************/
/*                        Chebyshev PSI / THETA                               */
/******************************************************************************/

LNV chebyshev_psi(UV n)
{
  UV k;
  SUM_INIT(sum);

  for (k = log2floor(n); k > 0; k--)
    SUM_ADD(sum, chebyshev_theta(rootint(n,k)));
  return SUM_FINAL(sum);
}

#if BITS_PER_WORD == 64
/* We could store the residual from n-isqrt(n) instead of the raw value.
 * This would save space only if we also changed the representation. */
typedef struct {
  UV n;
  LNV theta;
} cheby_theta_t;
static const cheby_theta_t _cheby_theta[] = { /* >= quad math precision */
  { UVCONST(      67108864),LNVCONST(    67100507.6357700963903836828562472350035880) },
  { UVCONST(     100000000),LNVCONST(    99987730.0180220043832124342600487053812729) },
  { UVCONST(     134217728),LNVCONST(   134204014.5735572091791081610859055728165544) },
  { UVCONST(     268435456),LNVCONST(   268419741.6134308193112682817754501071404173) },
  { UVCONST(     536870912),LNVCONST(   536842885.8045763840625719515011160692495056) },
  { UVCONST(    1000000000),LNVCONST(   999968978.5775661447991262386023331863364793) },
  { UVCONST(    1073741824),LNVCONST(  1073716064.8860663337617909073555831842945484) },
  { UVCONST(    2147483648),LNVCONST(  2147432200.2475857676814950053003448716360822) },
  { UVCONST(    4294967296),LNVCONST(  4294889489.1735446386752045191908417183337360) },
  { UVCONST(    8589934592),LNVCONST(  8589863179.5654263491545135406516173629373070) },
  { UVCONST(   10000000000),LNVCONST(  9999939830.6577573841592219954033850595228736) },
  { UVCONST(   12884901888),LNVCONST( 12884796620.4324254952601520445848183460347362) },
  { UVCONST(   17179869184),LNVCONST( 17179757715.9924077567777285147574707468995695) },
  { UVCONST(   21474836480),LNVCONST( 21474693322.0998273969188369449626287713082943) },
  { UVCONST(   25769803776),LNVCONST( 25769579799.3751535467593954636665656772211515) },
  { UVCONST(   30064771072),LNVCONST( 30064545001.2305211029215168703433831598544454) },
  { UVCONST(   34359738368),LNVCONST( 34359499180.0126643918259085362039638823175054) },
  { UVCONST(   51539607552),LNVCONST( 51539356394.9531019037592855639826469993402730) },
  { UVCONST(   68719476736),LNVCONST( 68719165213.6369838785284711480925219076501720) },
  { UVCONST(   85899345920),LNVCONST( 85899083852.3471545629838432726841470626910905) },
  { UVCONST(  100000000000),LNVCONST( 99999737653.1074446948519125729820679772770146) },
  { UVCONST(  103079215104),LNVCONST(103079022007.113299711630969211422868856259124) },
  { UVCONST(  120259084288),LNVCONST(120258614516.787336970535750737470005730125261) },
  { UVCONST(  137438953472),LNVCONST(137438579206.444595884982301543904849253294539) },
  { UVCONST(  171798691840),LNVCONST(171798276885.585945657918751085729734540334501) },
  { UVCONST(  206158430208),LNVCONST(206158003808.160276853604927822609009916573462) },
  { UVCONST(  240518168576),LNVCONST(240517893445.995868018331936763125264759516048) },
  { UVCONST(  274877906944),LNVCONST(274877354651.045354829956619821889825596300686) },
  { UVCONST(  309237645312),LNVCONST(309237050379.850690561796126460858271984023198) },
  { UVCONST(  343597383680),LNVCONST(343596855806.595496630500062749631211394707114) },
  { UVCONST(  377957122048),LNVCONST(377956498560.227794386327526022452943941537993) },
  { UVCONST(  412316860416),LNVCONST(412316008796.349553568121442261222464590518293) },
  { UVCONST(  446676598784),LNVCONST(446675972485.936512329625489223180824947531484) },
  { UVCONST(  481036337152),LNVCONST(481035608287.572961376833237046440177624505864) },
  { UVCONST(  515396075520),LNVCONST(515395302740.633513931333424447688399032397200) },
  { UVCONST(  549755813888),LNVCONST(549755185085.539613556787409928561107952681488) },
  { UVCONST(  584115552256),LNVCONST(584115015741.698143680148976236958207248900725) },
  { UVCONST(  618475290624),LNVCONST(618474400071.621528348965919774195984612254220) },
  { UVCONST(  652835028992),LNVCONST(652834230470.583317059774197550110194348469358) },
  { UVCONST(  687194767360),LNVCONST(687193697328.927006867624832386534836384752774) },
  { UVCONST(  721554505728),LNVCONST(721553211683.605313067593521060195071837766347) },
  { UVCONST(  755914244096),LNVCONST(755913502349.878525212441903698096011352015192) },
  { UVCONST(  790273982464),LNVCONST(790273042590.053075430445971969285969445183076) },
  { UVCONST(  824633720832),LNVCONST(824633080997.428352876758261549475609957696369) },
  { UVCONST(  858993459200),LNVCONST(858992716288.318498931165663742671579465316192) },
  { UVCONST(  893353197568),LNVCONST(893352235882.851072417721659027263613727927680) },
  { UVCONST(  927712935936),LNVCONST(927711881043.628817668337317445143018372892386) },
  { UVCONST(  962072674304),LNVCONST(962071726126.508938539006575212272731584070786) },
  { UVCONST(  996432412672),LNVCONST(996431411588.361462717402562171913706963939018) },
  { UVCONST( 1099511627776),LNVCONST(1099510565082.05800550569923209414874779035972) },
  { UVCONST( 1168231104512),LNVCONST(1168230478726.83399452743801182220790107593115) },
  { UVCONST( 1236950581248),LNVCONST(1236949680081.02610603189530371762093291521116) },
  { UVCONST( 1305670057984),LNVCONST(1305668780900.04255251887970870257110498423202) },
  { UVCONST( 1374389534720),LNVCONST(1374388383792.63751003694755359184583212193880) },
  { UVCONST( 1443109011456),LNVCONST(1443107961091.80955496949174183091839841371227) },
  { UVCONST( 1511828488192),LNVCONST(1511827317611.91227277802426032456922797572429) },
  { UVCONST( 1580547964928),LNVCONST(1580546753969.30607547506449941085747942395437) },
  { UVCONST( 1649267441664),LNVCONST(1649265973878.75361554498682516738256005501353) },
  { UVCONST( 1717986918400),LNVCONST(1717985403764.24562741452793071287954107946922) },
  { UVCONST( 1786706395136),LNVCONST(1786704769212.04241689416220650800274263053933) },
  { UVCONST( 1855425871872),LNVCONST(1855425013030.54920163513184322741954734357404) },
  { UVCONST( 1924145348608),LNVCONST(1924143701943.02957992419280264060220278182021) },
  { UVCONST( 1992864825344),LNVCONST(1992863373568.84039296068619447120308124302086) },
  { UVCONST( 2061584302080),LNVCONST(2061583632335.91985095534685076604018573279204) },
  { UVCONST( 2130303778816),LNVCONST(2130302689187.98942222669372308202312951989559) },
  { UVCONST( 2199023255552),LNVCONST(2199021399611.18488312543276191461914978761981) },
  { UVCONST( 2267742732288),LNVCONST(2267740947106.05038218811506263712808318234921) },
  { UVCONST( 2336462209024),LNVCONST(2336460081480.34962633829077377680844065198307) },
  { UVCONST( 2405181685760),LNVCONST(2405179969505.38642629423585641169740223940265) },
  { UVCONST( 2473901162496),LNVCONST(2473899311193.37872375168104562948639924654178) },
  { UVCONST( 2542620639232),LNVCONST(2542619362554.88893589220737167756411653816418) },
  { UVCONST( 2611340115968),LNVCONST(2611338370515.94936514022501267847930999670553) },
  { UVCONST( 2680059592704),LNVCONST(2680057722824.52981820001574883706268873541107) },
  { UVCONST( 2748779069440),LNVCONST(2748777610452.18903407570165081726781627254885) },
  { UVCONST( 2817498546176),LNVCONST(2817497017165.31924616507392971415494161401775) },
  { UVCONST( 2886218022912),LNVCONST(2886216579432.32232322707222172612181994322081) },
  { UVCONST( 2954937499648),LNVCONST(2954936100812.97301730406598982753121204977388) },
  { UVCONST( 3023656976384),LNVCONST(3023654789503.82041452274471455184651411931920) },
  { UVCONST( 3298534883328),LNVCONST(3298533215621.76606493931157388037915263658637) },
  { UVCONST( 3573412790272),LNVCONST(3573411344351.74163523704886736624674718378131) },
  { UVCONST( 3848290697216),LNVCONST(3848288415701.82534219216958446478503907262807) },
  { UVCONST( 4123168604160),LNVCONST(4123166102085.86116301709394219323327831487542) },
  { UVCONST( 4398046511104),LNVCONST(4398044965678.05143041707871320554940671182665) },
  { UVCONST( 4672924418048),LNVCONST(4672922414672.04998927945349278916525727295687) },
  { UVCONST( 4947802324992),LNVCONST(4947800056419.04384937181159608905993450182729) },
  { UVCONST( 5222680231936),LNVCONST(5222678728087.69487334278665824384732845008859) },
  { UVCONST( 5497558138880),LNVCONST(5497555766573.55159115560501595606332808978878) },
  { UVCONST( 5772436045824),LNVCONST(5772433560746.27053256770924553245647027548204) },
  { UVCONST( 6047313952768),LNVCONST(6047310750621.24497633828761530843255989494448) },
  { UVCONST( 6322191859712),LNVCONST(6322189275338.39747421237532473168802646234745) },
  { UVCONST( 6597069766656),LNVCONST(6597067738119.01413317907499608668386316810764) },
  { UVCONST( 6871947673600),LNVCONST(6871945430474.61791600096091374271286154432006) },
  { UVCONST( 7146825580544),LNVCONST(7146823258390.34361980709600216319269118247416) },
  { UVCONST( 7421703487488),LNVCONST(7421700443390.35536080251964387835425662360121) },
  { UVCONST( 7696581394432),LNVCONST(7696578975137.73249441643024336954233783264803) },
  { UVCONST( 7971459301376),LNVCONST(7971457197928.90863708984184849978605273042512) },
  { UVCONST( 8246337208320),LNVCONST(8246333982863.77146812177727648999195989358960) },
  { UVCONST( 8521215115264),LNVCONST(8521211918388.35152642268180078699290717668582) },
  { UVCONST( 8796093022208),LNVCONST(8796089836425.34909684634625258535266362465034) },
  { UVCONST( 9070970929152),LNVCONST(9070967770510.88594820767938657938561323289892) },
  { UVCONST( 9345848836096),LNVCONST(9345845828116.77456046925508587313534817937977) },
  { UVCONST( 9620726743040),LNVCONST(9620723272631.31334368819250451504680638108357) },
  { UVCONST( 9895604649984),LNVCONST(9895601077915.26821447819584407149565820201587) },
  { UVCONST(10000000000000),LNVCONST(9999996988293.03419965318214160283774190475659) },
  /* 9999999999971 9999996988293.03419965318214160283774190475658702867609250211419678888826552534599232771110946314355362548356356703609504 */
  { UVCONST(15000000000000),LNVCONST(14999996482301.7098815115045166858) },
  { UVCONST(20000000000000),LNVCONST(19999995126082.2286880312461318496) },
  { UVCONST(25000000000000),LNVCONST(24999994219058.4086216020475916538) },
  { UVCONST(30000000000000),LNVCONST(29999995531389.8454274046657200568) },
  { UVCONST(35000000000000),LNVCONST(34999992921190.8049427456456479005) },
  { UVCONST(40000000000000),LNVCONST(39999993533724.3168289589273168844) },
  { UVCONST(45000000000000),LNVCONST(44999993567606.9795798378256194424) },
  { UVCONST(50000000000000),LNVCONST(49999992543194.2636545758235373677) },
  { UVCONST(55000000000000),LNVCONST(54999990847877.2435105757522625171) },
  { UVCONST(60000000000000),LNVCONST(59999990297033.6261976055811111726) },
  { UVCONST(65000000000000),LNVCONST(64999990861395.5522142429859245014) },
  { UVCONST(70000000000000),LNVCONST(69999994316409.8717306521862685981) },
  { UVCONST(75000000000000),LNVCONST(74999990126219.8344899338374090165) },
  { UVCONST(80000000000000),LNVCONST(79999990160858.3042387288372250950) },
  { UVCONST(85000000000000),LNVCONST(84999987096970.5915212896832780715) },
  { UVCONST(90000000000000),LNVCONST(89999989501395.0738966599857919767) },
  { UVCONST(95000000000000),LNVCONST(94999990785908.6672552042792168144) },
  { UVCONST(100000000000000),LNVCONST(99999990573246.9785384070303475639) },
};
#define NCHEBY_VALS (sizeof(_cheby_theta)/sizeof(_cheby_theta[0]))
#endif

LNV chebyshev_theta(UV n)
{
  unsigned i = 0, batch;
  UV tp, startn, seg_base, seg_low, seg_high;
  unsigned char* segment;
  void* ctx;
  LNV initial_sum, prod = LNV_ONE;
  SUM_INIT(sum);

  if (n < primes_small[NPRIMES_SMALL-1]) {
    for (i = 1;  (tp = primes_small[i]) <= n; i++) {
      if (i % 4) {
        prod *= (LNV) tp;
      } else {
        SUM_ADD(sum, loglnv(prod));
        prod = (LNV) tp;
      }
    }
    if (i > 1) SUM_ADD(sum, loglnv(prod));
    return SUM_FINAL(sum);
  }

#if defined NCHEBY_VALS
  if (n >= _cheby_theta[0].n) {
    size_t j;
    for (j = 1; j < NCHEBY_VALS; j++)
      if (n < _cheby_theta[j].n)
        break;
    initial_sum = _cheby_theta[j-1].theta;
    if (n == _cheby_theta[j-1].n) return initial_sum;
    startn = _cheby_theta[j-1].n + 1;
  } else
#endif
  {
    initial_sum = loglnv(LNVCONST(13082761331670030.0)); /* 43#, exact in binary64 */
    startn = 47;
  }

  ctx = start_segment_primes(startn, n, &segment);
#if 0
  while (next_segment_primes(ctx, &seg_base, &seg_low, &seg_high)) {
    START_DO_FOR_EACH_SIEVE_PRIME( segment, seg_base, seg_low, seg_high ) {
      SUM_ADD(sum, loglnv(p));
    } END_DO_FOR_EACH_SIEVE_PRIME
  }
#else
  /* Bound the product even if a prime rounds up to the next power of two.
   * The product must fit in the argument type of loglnv. */
  batch = (LNV_MATH_MAX_EXP - 1) / (log2floor(n) + 1);
  while (next_segment_primes(ctx, &seg_base, &seg_low, &seg_high)) {
    START_DO_FOR_EACH_SIEVE_PRIME( segment, seg_base, seg_low, seg_high ) {
      prod *= (LNV) p;
      if (++i == batch) {
        SUM_ADD(sum, loglnv(prod));
        prod = LNV_ONE;
        i = 0;
      }
    } END_DO_FOR_EACH_SIEVE_PRIME
  }
  if (i != 0) SUM_ADD(sum, loglnv(prod));
#endif
  end_segment_primes(ctx);

  SUM_ADD(sum, initial_sum);
  return SUM_FINAL(sum);
}


/******************************************************************************/
/*                                Other                                       */
/******************************************************************************/

#if 0
/* This is the de Bruijn approximation, not exact! */
static LNV dickman_rho(LNV u) {
  int i;
  LNV zeta;

  if (u <= 1) return 1;
  if (u <= 2) return 1-loglnv(u);

  /* Also see:
   *   Granville 2008   https://dms.umontreal.ca/~andrew/PDF/msrire.pdf
   *   Gorodetsky 2022  https://arxiv.org/pdf/2212.01949.pdf
   *   van Hoek 2019    https://studenttheses.uu.nl/bitstream/handle/20.500.12932/32867/Masterscriptie%20Bart%20van%20Hoek.pdf
   *   Weingartner 2026 https://arxiv.org/pdf/2606.07785
   */

  /* Calculate zeta.  See Bach and Sorenson (2013) page 10 */
  zeta = 2*(u-1);
  for (i = 0; i < 7; i++) {
    LNV uz1 = 1 + u*zeta;
    zeta = zeta - ( (zeta-loglnv(uz1))*uz1 ) / (uz1-u);
  }
  /* Alternately:  zeta = -1/u - LambertW1(-exp(-1/u)/u) */

  return explnv(-u*zeta+Ei(zeta)) / (zeta * sqrtlnv(2*3.1415926535*u));
}
#endif
