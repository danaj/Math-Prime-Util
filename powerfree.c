#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ptypes.h"
#include "constants.h"
#include "powerfree.h"
#include "util.h"
#include "util_bits.h"
#include "util_math.h"
#include "factor.h"
#include "moebius.h"
#include "real.h"
#include "sieve.h"

static INLINE UV T(UV n) {
  return (n+1)/2 * (n|1);
}
static UV fprod(UV n, UV r) {
  factored_t nf;
  UV P;
  uint32_t i;

  nf = factorint(n);
  for (P = 1, i = 0; i < nf.nfactors; i++)
    P *= 1 - ipow(nf.f[i], r);
  return P;
}

bool is_powerfree(UV n, uint32_t k)
{
  factored_t nf;
  uint32_t i;

  if (k < 2 || n <= 1)           return (n==1);

  if (k >= BITS_PER_WORD)        return 1;
  if (n < (UVCONST(1) << (k-1))) return 1;
  if (n == ((n >> k) << k))      return 0;
  if (k == 2)                    return is_square_free(n);

  /* Try to quickly find common powers so we don't have to factor */
  if (k == 3) {
    if ( !(n % 27) || !(n % 125) || !(n % 343) || !(n%1331) || !(n%2197) )
      return 0;
    if (n < 4913) return 1;
  }

  /* A factor iterator would be good to use here */
  nf = factorint(n);
  for (i = 0; i < nf.nfactors; i++) {
    if (nf.e[i] >= k)
      return 0;
  }

  return 1;
}

/* Basic method from https://arxiv.org/pdf/1107.4890.pdf */
static UV squarefree_count(UV n)
{
  signed char* mu;
  void* mctx;
  int16_t *M;
  IV *Mx, Mxisum, mert;
  UV I, D, i, j, lo, hi, S1 = 0, S2 = 0;

  if (n < 4) return n;

  I = rootint(n, 5);   /* times loglogn ^ (4/5) */
  D = isqrt(n / I);

  S1 += n;
  /* D <= 50,860,970 for native n, where all Mertens values fit int16_t. */
  New(0, M, D+1, int16_t);
  mert = 0;
  mctx = start_segment_moebius(0, D, &mu);
  while (next_segment_moebius(mctx, &lo, &hi)) {
    for (i = lo; i <= hi; i++) {
      signed char mui = mu[i-lo];
      if (i >= 2 && mui != 0)
        S1 += mui * (n/(i*i));
      mert += mui;
      M[i] = mert;
    }
  }
  end_segment_moebius(mctx);

  Newz(0, Mx, I+1, IV);
  Mxisum = 0;
  for (i = I-1; i > 0; i--) {
    IV Mxi = 1;
    UV xi = isqrt(n/i);
    UV L = isqrt(xi);
    for (j = 1; j <= xi/(L+1); j++)
      Mxi -= M[j] * (xi/j - xi/(j+1));
    for (j = 2; j <= L; j++)
      Mxi -=  (xi/j <= D)  ?  M[xi/j]  :  Mx[j*j*i];
    Mx[i] = Mxi;
    Mxisum += Mxi;
  }
  S2 = Mxisum - (I - 1) * M[D];
  Safefree(Mx);
  Safefree(M);

  return S1 + S2;
}

UV powerfree_count(UV n, uint32_t k)
{
  UV i, nk, count;

  if (k < 2) return (n >= 1);
  if (n < 4) return n;
  if (k == 2) return squarefree_count(n);

  count = n;
  nk = rootint(n, k);

  if (nk <= 100) {
    for (i = 2; i <= nk; i++) {
      int m = moebius(i);
      if (m != 0)
        count += m * (n / ipow(i, k));
    }
  } else {
    signed char* mu;
    void* mctx;
    UV lo, hi;
    mctx = start_segment_moebius(2, nk, &mu);
    while (next_segment_moebius(mctx, &lo, &hi)) {
      for (i = lo; i <= hi; i++)
        if (mu[i-lo] != 0)
          count += mu[i-lo] * (n/ipow(i,k));
    }
    end_segment_moebius(mctx);
  }
  return count;
}

UV powerfree_sum(UV n, uint32_t k)
{
  UV i, nk, sum;

  if (k < 2) return (n >= 1);

  if (n >= (UVCONST(1) << (BITS_PER_WORD/2)))  return 0;  /* Overflow */

  sum = T(n);
  nk = rootint(n, k);

  for (i = 2; i <= nk; i++) {
    int m = moebius(i);
    if (m != 0) {
      UV ik = (k==2) ? i*i : ipow(i,k);
      UV nik = n / ik;
      sum += m * ik * T(nik);
    }
  }
  return sum;
}


UV powerfree_part(UV n, uint32_t k)
{
  factored_t nf;
  UV t, P;
  uint32_t i;

  if (k < 2 || n <= 1)
    return (n==1);

  if (k >= BITS_PER_WORD || n < (UVCONST(1) << (k-1)))
    return n;

  /* Pull all powers of two out */
  t = ctz(n);
  P = n >> t;
  if ((t % k))  P <<= (t % k);

  nf = factorint(P);
  for (i = 0; i < nf.nfactors; i++)
    if (nf.e[i] >= k)
      P /= ipow(nf.f[i], nf.e[i] - (nf.e[i] % k));

  return P;
}


UV powerfree_part_sum(UV n, uint32_t k)
{
  UV j, nk, sum = 0;

  if (k < 2 || n <= 1) return (n >= 1);

  if (n >= (UVCONST(1) << (BITS_PER_WORD/2)))  return 0;  /* Overflow */

  sum = T(n);
  nk = rootint(n,k);

  /* Using the factor iterator is overkill because of the limited range. */

  if (nk <= 100) {
    for (j = 2; j <= nk; j++)
      sum += fprod(j,k) * T(n/ipow(j,k));
  } else {
    UV P, *factors;
    factor_range_context_t fctx;
    int i, nfactors;

    fctx = factor_range_init(2, nk, 0);
    for (j = 2; j <= nk; j++) {
      nfactors = factor_range_next(&fctx);
      factors = fctx.factors;
      for (P = 1, i = 0; i < nfactors; i++)
        if (i == 0 || factors[i] != factors[i-1])
          P *= 1 - ipow(factors[i], k);
      sum += P * T(n/ipow(j,k));
    }
    factor_range_destroy(&fctx);
  }

  return sum;
}

#if BITS_PER_WORD == 64
  #define MAX_PFC2 UVCONST(11214275663373200251)
  #define MAX_PFC3 UVCONST(15345982395028449439)
  #define MAX_PFC4 UVCONST(17043655258566511333)
#else
  #define MAX_PFC2 UVCONST(2611027094)
  #define MAX_PFC3 UVCONST(3573014938)
  #define MAX_PFC4 UVCONST(3968285222)
#endif

UV nth_powerfree(UV n, uint32_t k)
{
  long double zm, estimate;
  UV qk, count, diff, delta, thresh, i;

  if (k < 2) return 0;
  if (n < 4) return n;

  /* Check for overflow. */
  if (k == 2 && n > MAX_PFC2) return 0;
  if (k == 3 && n > MAX_PFC3) return 0;
  if (k >= 4 && n > MAX_PFC4) {
    if (k == 4) return 0;
    if (n > powerfree_count(UV_MAX,k)) return 0;
  }

  /* Step 1:  Density ZM and expected value QK. */
  zm = 1.0 + ld_riemann_zeta(k);
  estimate = zm * (long double) n + 0.5L;
  qk = (estimate >= (long double)UV_MAX) ? UV_MAX : (UV)estimate;
  thresh = (k <= 2) ? 200 : (k == 3) ? 60 : (k == 4) ? 2 : 1;

  for (i = 0; i < 10; i++) {
    /* Step 2: Initial count at QK and difference from goal. */
    count = powerfree_count(qk, k);
    diff = (count >= n) ? count-n : n-count;
    /* Step 3: Update estimate using expected density. */
    if (diff <= thresh || i == 9) break;
    estimate = (long double)diff * zm;
    delta = (estimate >= (long double)UV_MAX) ? UV_MAX : (UV)estimate;
    if (count > n)  qk = (delta < qk) ? qk-delta : 1;
    else            qk = (delta <= UV_MAX-qk) ? qk+delta : UV_MAX;
  }

  /* Step 4: Get ourselves onto a powerfree number */
  while (!is_powerfree(qk,k))  qk--;

  /* Step 5: Walk forwards or backwards until we get to the goal. */
  while (count != n) {
    do { qk += (count < n) ? 1 : -1; } while (!is_powerfree(qk,k));
    count += (count < n) ? 1 : -1;
  }
  return qk;
}

/******************************************************************************/

UV squarefree_kernel(UV n)
{
  factored_t nf;
  UV P;
  uint32_t i;

  nf = factorint(n);
  for (P = 1, i = 0; i < nf.nfactors; i++)
    P *= nf.f[i];
  return P;
}

unsigned char* range_issquarefree(UV lo, UV hi) {
  unsigned char* isf;
  UV i, p2, range, sqrthi;

  if (hi < lo) return 0;
  if (hi-lo == UV_MAX || hi-lo+1 > (UV)MAX_SIZET)
    croak("range_issquarefree: range too large");

  range = hi - lo + 1;
  sqrthi = isqrt(hi);

  New(0, isf, range, unsigned char);
  /* Avoid setting up a sieve for a handful of large integers. */
  if (sqrthi > 65535 && range <= (sqrthi >= (1UL << 29) ? 48 : 8)) {
    for (i = 0; i < range; i++)
      isf[i] = is_square_free(lo+i);
    return isf;
  }
  memset(isf, 1, range);
  if (lo == 0) isf[0] = 0;

  { /* Sieve multiples of 2^2,3^2,5^2 */
    UV p = 2;
    while (p < 7 && p <= sqrthi) {
      for (p2=p*p, i = P_GT_LO_0(p2, p2, lo); i < range; i += p2)
        isf[i] = 0;
      p += 1 + (p > 2);
    }
  }
  /* For a short interval high up, sieve small prime squares as usual.
   * For larger squares reverse the loops: for each m mark all m*d^2
   * in [lo,hi] with d > cut.  Composite d are harmless.  Starting at
   * floor(sqrt(hi/m)) keeps the products within UV even at UV_MAX. */
  if (sqrthi > 65535 && range <= sqrthi) {
    UV m, cut = 3 * icbrt(hi);
    UV maxm = hi / ((cut+1) * (cut+1));
    for (m = 1; m <= maxm; m++) {
      UV d;
      if (m % 4 == 0 || m % 9 == 0) continue;  /* already marked */
      d = isqrt(hi/m);
      while (d > cut && m*d*d >= lo) {
        isf[m*d*d - lo] = 0;
        d--;
      }
    }
    sqrthi = cut;
  }
  if (sqrthi >= 7) { /* Sieve multiples of higher prime squares */
    unsigned char* segment;
    UV seg_base, seg_low, seg_high;
    void* ctx = start_segment_primes(7, sqrthi, &segment);
    while (next_segment_primes(ctx, &seg_base, &seg_low, &seg_high)) {
      START_DO_FOR_EACH_SIEVE_PRIME( segment, seg_base, seg_low, seg_high )
        for (p2=p*p, i = P_GT_LO_0(p2, p2, lo); i < range; i += p2) {
          isf[i] = 0;
          if (range-i <= p2)
            break;
        }
      END_DO_FOR_EACH_SIEVE_PRIME
    }
    end_segment_primes(ctx);
  }
  return isf;
}
