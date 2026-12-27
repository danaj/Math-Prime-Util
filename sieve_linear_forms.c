#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "ptypes.h"
#include "util.h"
#include "util_math.h"
#include "mulmod.h"
#include "primality.h"
#include "sieve_linear_forms.h"

/*
 * Find the integers m in [beg, end] (or the least m >= start) for which every
 * linear form a_i*m + b_i is prime (Dickson's conjecture / Hypothesis H).
 *
 * A prime p divides a_i*m + b_i only for m == -b_i/a_i (mod p), so each p
 * leaves a set S_p of admissible residues of m.
 *
 *  1. Primes are ranked by selectivity, lazily and best first.
 *  2. The best primes are combined by the CRT into a wheel: the sorted list
 *     of all residues mod M = prod(p) that survive them.
 *  3. The next best are grouped (period Q = prod(p) <= 2^23) into bit tables,
 *     so one lookup per group filters a candidate.
 *  4. Survivors are tested with BPSW: Euler-Plumb for every form, then
 *     Lucas for every form (as in sieve_cluster.c).
 *
 * The sieve removes m whose form value is a sieving prime p, yet that value is
 * itself prime.  Those values are <= P, the largest sieving prime, so they
 * lie within a short run at either end of the range, which is scanned
 * directly.  Only the middle part is sieved.
 *
 * The range is first cut to where every form is in [2, UV_MAX].  Then
 * a*m+b can be evaluated exactly with wrapping UV arithmetic.  A range that
 * the UV_MAX limit would cut returns MPU_LF_OVERFLOW (the caller uses bigints).
 *
 * Without a double-width integer, everything returns MPU_LF_OVERFLOW.
 */

#if (BITS_PER_WORD == 32 && HAVE_UINT64)
  typedef int64_t lf_wide_t;
#  define LF_HAVE_WIDE 1
#elif (BITS_PER_WORD == 64 && HAVE_UINT128)
  typedef int128_t lf_wide_t;
#  define LF_HAVE_WIDE 1
#else
#  define LF_HAVE_WIDE 0
#endif

#if !LF_HAVE_WIDE

IV* sieve_linear_forms(IV beg, IV end, uint32_t nf, const mpu_linear_form_t* forms,
                       UV limit, UV* numret, int* status) {
  if (numret != NULL) *numret = 0;
  if (status != NULL) *status = MPU_LF_OVERFLOW;
  return NULL;
}
UV* sieve_linear_forms_uv(UV beg, UV end, uint32_t nf, const mpu_linear_form_t* forms,
                          UV limit, UV* numret, int* status) {
  if (numret != NULL) *numret = 0;
  if (status != NULL) *status = MPU_LF_OVERFLOW;
  return NULL;
}
int find_first_linear_form_prime(IV start, uint32_t nf, const mpu_linear_form_t* forms,
                                 IV* result) {
  return MPU_LF_OVERFLOW;
}
void sieve_linear_forms_clear_cache(void) { }

#else

/* Memory caps: ~1GB (64-bit) or ~128MB (32-bit) of wheel residues. */
#ifndef MPU_LF_MAX_RESIDUES
#  define MPU_LF_MAX_RESIDUES  ((size_t)1 << (BITS_PER_WORD == 64 ? 27 : 25))
#endif
#define LF_MAX_MOD           ((UV)1 << (BITS_PER_WORD - 2))  /* Wheel modulus cap */
#define LF_MAX_TABLE_PERIOD  ((uint32_t)1 << 23)             /* 1MB bit tables */
#define LF_MAX_TABLES        32
#define LF_MAX_PRIME         ((UV)1 << 30)
#define LF_TINY_WIDTH        24                              /* Scan directly */
#define LF_MAXSMALL          997

#define LF_UMAX  ((lf_wide_t)UV_MAX)

#define LF_PUSH(a, n, cap, T, v) \
  do { \
    if ((n) >= (cap)) { (cap) = (cap) ? 2*(cap) : 16;  Renew(a, cap, T); } \
    (a)[(n)++] = (v); \
  } while (0)

/* ---- small helpers ---- */

static UV lf_abs(IV x) { return (x < 0) ? (UV)0 - (UV)x : (UV)x; }

/* floor(n/d) and ceil(n/d) for d > 0 */
static lf_wide_t lf_fdiv(lf_wide_t n, lf_wide_t d) {
  lf_wide_t q = n / d;
  return (n % d != 0 && n < 0) ? q - 1 : q;
}
static lf_wide_t lf_cdiv(lf_wide_t n, lf_wide_t d) {
  lf_wide_t q = n / d;
  return (n % d != 0 && n > 0) ? q + 1 : q;
}
/* x mod m in [0, m) */
static UV lf_mod(lf_wide_t x, UV m) {
  lf_wide_t r = x % (lf_wide_t)m;
  return (UV)((r < 0) ? r + (lf_wide_t)m : r);
}
static UV lf_mod_iv(IV x, UV p) {
  UV r = lf_abs(x) % p;
  return (x < 0 && r != 0) ? p - r : r;
}

/* ---- the run: forms to test, and the results so far ---- */

typedef struct {
  uint32_t nf;
  const mpu_linear_form_t* f;   /* canonical, ascending: tested last to first */
  UV* v;                        /* scratch for the form values */
  UV* list;
  size_t n, cap;
  UV limit;
  int stopped;
} lf_run_t;

static void lf_run_init(lf_run_t* r, uint32_t nf, UV limit) {
  r->nf = 0;  r->f = NULL;
  r->n = 0;  r->cap = 64;  r->limit = limit;  r->stopped = 0;
  New(0, r->list, r->cap, UV);
  New(0, r->v, (nf > 0) ? nf : 1, UV);
}

static int lf_pass1(UV v) {
  if (v <= LF_MAXSMALL) return is_prime(v);
  return (v & 1) && is_euler_plumb_pseudoprime(v);
}

/* Test m.  Store it if every form is prime.  Returns 1 once limit is reached. */
static int lf_check(lf_run_t* r, UV m) {
  uint32_t i;
  for (i = r->nf; i-- > 0; ) {
    r->v[i] = (UV)r->f[i].a * m + (UV)r->f[i].b;
    if (!lf_pass1(r->v[i])) return 0;
  }
  for (i = r->nf; i-- > 0; )
    if (r->v[i] > LF_MAXSMALL && !is_almost_extra_strong_lucas_pseudoprime(r->v[i], 1))
      return 0;
  if (r->n >= r->cap) { r->cap *= 2;  Renew(r->list, r->cap, UV); }
  r->list[r->n++] = m;
  return r->stopped = (r->n >= r->limit);
}

/* Test every m in [lo, hi].  Returns 1 if stopped. */
static int lf_scan(lf_run_t* r, lf_wide_t lo, lf_wide_t hi) {
  lf_wide_t m;
  for (m = lo; m <= hi; m++)
    if (lf_check(r, (UV)m)) return 1;
  return 0;
}

/* ---- range clamping ---- */

/* Cut [*A,*B] to the m where every form lies in [2, UV_MAX].  Returns 0 if no
 * m remains.  *trim is set if the UV_MAX bound (not the lower bound of 2)
 * removed any m that would otherwise have been considered. */
static int lf_clamp(uint32_t nf, const mpu_linear_form_t* f,
                    lf_wide_t* A, lf_wide_t* B, int* trim) {
  lf_wide_t lo = *A, hi = *B, ulo, uhi, d, t;
  uint32_t i;

  *trim = 0;
  for (i = 0; i < nf; i++) {
    if (f[i].a == 0) {
      if (f[i].b < 2) return 0;
      continue;
    }
    d = (lf_wide_t) lf_abs(f[i].a);
    if (f[i].a > 0) { t = lf_cdiv(2 - (lf_wide_t)f[i].b, d);  if (t > lo) lo = t; }
    else            { t = lf_fdiv((lf_wide_t)f[i].b - 2, d);  if (t < hi) hi = t; }
  }
  if (lo > hi) return 0;

  ulo = lo;  uhi = hi;
  for (i = 0; i < nf; i++) {
    if (f[i].a == 0) continue;
    d = (lf_wide_t) lf_abs(f[i].a);
    if (f[i].a > 0) { t = lf_fdiv(LF_UMAX - f[i].b, d);  if (t < uhi) uhi = t; }
    else            { t = lf_cdiv((lf_wide_t)f[i].b - LF_UMAX, d);  if (t > ulo) ulo = t; }
  }
  *trim = (ulo > lo || uhi < hi);
  *A = ulo;  *B = uhi;
  return ulo <= uhi;
}

/* ---- sieve state ---- */

typedef struct {
  uint32_t p;
  uint32_t s;           /* |S_p| */
  uint32_t* res;        /* sorted admissible residues mod p */
  double score;         /* selectivity */
} lf_prime_t;

typedef struct {
  size_t first, np;     /* primes seq[first .. first+np-1] */
  unsigned char* bits;  /* bit i is set iff i mod p is in S_p for every p */
} lf_table_t;

typedef struct {
  uint32_t nf;
  mpu_linear_form_t* forms;     /* Canonical forms this state is for */
  UV lastp;                     /* Largest prime evaluated so far */
  lf_prime_t **ready;           /* Evaluated, not yet ranked: by descending score */
  size_t nready, cready;
  lf_prime_t **seq;             /* Primes in descending score (ties by size) */
  size_t nseq, cseq;
  size_t nwheel;                /* seq[0..nwheel-1] are in the wheel */
  size_t nused;                 /* seq[0..nused-1] sieved the last call */
  UV mod;                       /* Wheel modulus M */
  UV* res;                      /* Sorted admissible residues mod M */
  size_t nres;
  lf_table_t* tabs;             /* Tables built for the current wheel */
  size_t ntabs, ctabs;
} lf_state_t;

static void lf_clear_tables(lf_state_t* st) {
  size_t i;
  for (i = 0; i < st->ntabs; i++)  Safefree(st->tabs[i].bits);
  st->ntabs = 0;
}

static void lf_prime_free(lf_prime_t* e) {
  Safefree(e->res);
  Safefree(e);
}

static void lf_state_free(lf_state_t* st) {
  size_t i;
  if (st == NULL) return;
  for (i = 0; i < st->nready; i++)  lf_prime_free(st->ready[i]);
  for (i = 0; i < st->nseq; i++)    lf_prime_free(st->seq[i]);
  lf_clear_tables(st);
  Safefree(st->ready);  Safefree(st->seq);  Safefree(st->tabs);
  Safefree(st->res);    Safefree(st->forms);
  Safefree(st);
}

static lf_state_t* lf_state_new(uint32_t nf, const mpu_linear_form_t* forms) {
  lf_state_t* st;
  Newz(0, st, 1, lf_state_t);
  st->nf = nf;
  New(0, st->forms, nf, mpu_linear_form_t);
  memcpy(st->forms, forms, nf * sizeof(mpu_linear_form_t));
  st->lastp = 1;
  st->mod = 1;
  New(0, st->res, 1, UV);
  st->res[0] = 0;
  st->nres = 1;
  return st;
}

/* The admissible residues of p, or NULL if no residue of m is excluded. */
static lf_prime_t* lf_make_prime(const lf_state_t* st, uint32_t p) {
  lf_prime_t* e;
  unsigned char* forb;
  uint32_t i, k, nforb = 0;

  Newz(0, forb, p, unsigned char);
  for (i = 0; i < st->nf; i++) {
    UV a = lf_mod_iv(st->forms[i].a, p), b, r;
    if (a == 0) continue;
    b = lf_mod_iv(st->forms[i].b, p);
    r = mulmod((b == 0) ? 0 : p - b, modinverse(a, p), p);      /* m == -b/a */
    if (!forb[r]) { forb[r] = 1;  nforb++; }
  }
  if (nforb == 0) { Safefree(forb);  return NULL; }

  New(0, e, 1, lf_prime_t);
  e->p = p;
  e->s = p - nforb;
  New(0, e->res, (e->s > 0) ? e->s : 1, uint32_t);
  for (i = 0, k = 0; i < p; i++)
    if (!forb[i]) e->res[k++] = i;
  Safefree(forb);
  e->score = (e->s == 0) ? 2e9
           : (e->s == 1) ? 1e9 - (double)p
           : log((double)p / e->s) / log((double)e->s);
  return e;
}

/* Next prime in rank order.  A prime p forbids at most nf residues, so it
 * scores at most log(p/(p-nf))/log(p-nf), decreasing in p; evaluate primes
 * until that bound falls below the best score waiting in `ready`. */
static lf_prime_t* lf_pull(lf_state_t* st) {
  lf_prime_t* e;
  size_t i;

  for (;;) {
    UV np = next_prime(st->lastp);
    double bound;
    if (np >= LF_MAX_PRIME) break;
    bound = (np <= st->nf + 1) ? 2e9
          : log((double)np / (double)(np - st->nf)) / log((double)(np - st->nf));
    if (st->nready > 0 && bound <= st->ready[0]->score) break;
    st->lastp = np;
    e = lf_make_prime(st, (uint32_t)np);
    if (e == NULL) continue;
    LF_PUSH(st->ready, st->nready, st->cready, lf_prime_t*, e);
    for (i = st->nready - 1; i > 0 && st->ready[i-1]->score < e->score; i--)
      st->ready[i] = st->ready[i-1];
    st->ready[i] = e;
  }
  if (st->nready == 0) return NULL;
  e = st->ready[0];
  st->nready--;
  memmove(st->ready, st->ready + 1, st->nready * sizeof(lf_prime_t*));
  return e;
}

/* The i-th best prime (NULL if there are no more). */
static lf_prime_t* lf_prime_at(lf_state_t* st, size_t i) {
  while (st->nseq <= i) {
    lf_prime_t* e = lf_pull(st);
    if (e == NULL) return NULL;
    LF_PUSH(st->seq, st->nseq, st->cseq, lf_prime_t*, e);
  }
  return st->seq[i];
}

/* ---- wheel ---- */

/* Multiply the wheel by prime c.  x = r + M*t (r in the wheel, 0 <= t < p) is
 * admissible iff t == sigma - rho (mod p) for some sigma = s/M and rho = r/M
 * (mod p), s in S_p.  Filling bucket t in order of r gives the new residues
 * already sorted. */
static void lf_wheel_extend(lf_state_t* st, const lf_prime_t* c) {
  const uint32_t p = c->p, s = c->s;
  const uint32_t minv = (uint32_t) modinverse(st->mod % p, p);
  const size_t len = st->nres;
  uint32_t *sigma, rho, t;
  size_t *rho_cnt, *off, i, k, sum;
  UV *nbuf;

  New(0, sigma, s, uint32_t);
  Newz(0, rho_cnt, p, size_t);
  Newz(0, off, p, size_t);
  for (k = 0; k < s; k++)
    sigma[k] = (uint32_t) mulmod(c->res[k], minv, p);
  for (i = 0; i < len; i++)
    rho_cnt[mulmod(st->res[i] % p, minv, p)]++;
  for (rho = 0; rho < p; rho++) {          /* bucket sizes */
    if (rho_cnt[rho] == 0) continue;
    for (k = 0; k < s; k++)
      off[(sigma[k] >= rho) ? sigma[k] - rho : sigma[k] + p - rho] += rho_cnt[rho];
  }
  for (t = 0, sum = 0; t < p; t++) {       /* sizes -> offsets */
    size_t n = off[t];  off[t] = sum;  sum += n;
  }

  New(0, nbuf, len * s, UV);
  for (i = 0; i < len; i++) {
    UV r = st->res[i];
    rho = (uint32_t) mulmod(r % p, minv, p);
    for (k = 0; k < s; k++) {
      t = (sigma[k] >= rho) ? sigma[k] - rho : sigma[k] + p - rho;
      nbuf[off[t]++] = r + st->mod * t;
    }
  }
  Safefree(sigma);  Safefree(rho_cnt);  Safefree(off);
  Safefree(st->res);
  st->res = nbuf;
  st->nres = len * s;
  st->mod *= p;
  st->nwheel++;
  lf_clear_tables(st);
}

/* Add the best primes to the wheel while the candidates saved outweigh the
 * cost of a bigger wheel. */
static void lf_grow_wheel(lf_state_t* st, double width) {
  const double work = (st->nf >= 8) ? 16.0 + st->nf : 15.0;

  while (st->nres > 0) {
    const lf_prime_t* c = lf_prime_at(st, st->nwheel);
    if (c == NULL) break;
    if (c->s == 0) {                       /* Every m is excluded by c->p */
      st->nwheel++;
      Safefree(st->res);  st->res = NULL;  st->nres = 0;
      lf_clear_tables(st);
      break;
    }
    if (st->mod > LF_MAX_MOD / c->p || st->nres > MPU_LF_MAX_RESIDUES / c->s) break;
    if ((double)st->mod * c->p * c->s >= width * work * (c->p - c->s)) break;
    lf_wheel_extend(st, c);
  }
}

/* ---- bit tables ---- */

static const unsigned char* lf_table_bits(lf_state_t* st, size_t first, size_t np, uint32_t Q) {
  lf_table_t t;
  size_t i, nbytes = ((size_t)Q + 7) >> 3;

  for (i = 0; i < st->ntabs; i++)
    if (st->tabs[i].first == first && st->tabs[i].np == np)
      return st->tabs[i].bits;

  t.first = first;  t.np = np;
  New(0, t.bits, nbytes, unsigned char);
  memset(t.bits, 0xFF, nbytes);
  for (i = first; i < first + np; i++) {
    const lf_prime_t* e = st->seq[i];
    uint32_t r, k = 0;
    UV pos;
    for (r = 0; r < e->p; r++) {
      if (k < e->s && e->res[k] == r) { k++;  continue; }
      for (pos = r; pos < Q; pos += e->p)
        t.bits[pos >> 3] &= (unsigned char) ~(1U << (pos & 7));
    }
  }
  LF_PUSH(st->tabs, st->ntabs, st->ctabs, lf_table_t, t);
  return t.bits;
}

/* Group the primes after the wheel into tables with period Q <= 5 * the
 * expected number of candidates.  Returns the number of tables. */
static size_t lf_build_tables(lf_state_t* st, double width,
                              uint32_t* Q, const unsigned char** bits) {
  size_t idx = st->nwheel, ntab = 0;
  double cand;

  st->nused = st->nwheel;
  if (st->nres == 0) return 0;
  cand = width * (double)st->nres / (double)st->mod;

  while (ntab < LF_MAX_TABLES) {
    double maxq = cand * 5.0, pass = 1.0;
    uint32_t period = 1;
    size_t n = 0;
    const lf_prime_t* e;

    if (maxq > (double)LF_MAX_TABLE_PERIOD) maxq = (double)LF_MAX_TABLE_PERIOD;
    while ((e = lf_prime_at(st, idx + n)) != NULL && (double)period * e->p <= maxq) {
      period *= e->p;
      pass *= (double)e->s / e->p;
      n++;
    }
    if (n == 0 || pass > 0.9) break;
    Q[ntab] = period;
    bits[ntab++] = lf_table_bits(st, idx, n, period);
    idx += n;
    cand *= pass;
  }
  st->nused = idx;
  return ntab;
}

/* ---- scanning ---- */

/* First index with a[i] >= target. */
static size_t lf_lower(const UV* a, size_t n, UV target) {
  size_t lo = 0, hi = n;
  while (lo < hi) {
    size_t mid = lo + ((hi - lo) >> 1);
    if (a[mid] < target) lo = mid + 1;  else hi = mid;
  }
  return lo;
}

/* Scan [A,B] period by period: m = base + r with base a multiple of M. */
static int lf_scan_wheel(lf_run_t* r, const lf_state_t* st, size_t ntab,
                         const uint32_t* Q, const unsigned char* const* bits,
                         lf_wide_t A, lf_wide_t B) {
  const UV M = st->mod;
  const UV* res = st->res;
  lf_wide_t base = A - (lf_wide_t) lf_mod(A, M);
  UV q[LF_MAX_TABLES], step[LF_MAX_TABLES];
  size_t i, j, lo, hi;

  for (j = 0; j < ntab; j++) {          /* q = base mod Q */
    q[j] = lf_mod(base, Q[j]);
    step[j] = M % Q[j];
  }
  for (;;) {
    lf_wide_t rem = B - base;
    UV bu = (UV)base;

    lo = (base < A) ? lf_lower(res, st->nres, (UV)(A - base)) : 0;
    hi = (rem < (lf_wide_t)M) ? lf_lower(res, st->nres, (UV)rem + 1) : st->nres;
    for (i = lo; i < hi; i++) {
      UV x = res[i];
      for (j = 0; j < ntab; j++) {
        UV t = (q[j] + x) % Q[j];
        if (!((bits[j][t >> 3] >> (t & 7)) & 1)) break;
      }
      if (j == ntab && lf_check(r, bu + x)) return 1;
    }
    if (rem < (lf_wide_t)M) return 0;
    base += M;
    for (j = 0; j < ntab; j++) {
      q[j] += step[j];
      if (q[j] >= Q[j]) q[j] -= Q[j];
    }
  }
}

/* Sieve [A,B], a range where all forms are in [2, UV_MAX].  *done is set if
 * no solution can lie above B. */
static int lf_sieve(lf_run_t* r, lf_state_t* st, lf_wide_t A, lf_wide_t B, int* done) {
  uint32_t Q[LF_MAX_TABLES];
  const unsigned char* bits[LF_MAX_TABLES];
  double width = (double)(B - A) + 1.0;
  lf_wide_t L = A - 1, R = B + 1, lo, hi, t;
  UV P = 0;
  size_t i, ntab;
  int has_neg = 0;

  lf_grow_wheel(st, width);
  ntab = lf_build_tables(st, width, Q, bits);
  for (i = 0; i < st->nused; i++)
    if (st->seq[i]->p > P) P = st->seq[i]->p;

  /* Only m with some form value <= P can equal a sieving prime: m <= L for
   * the increasing forms or m >= R for the decreasing ones.  Scan those. */
  for (i = 0; i < r->nf; i++) {
    lf_wide_t a = r->f[i].a, b = r->f[i].b;
    if (a > 0) { t = lf_fdiv((lf_wide_t)P - b, a);   if (t > L) L = t; }
    else       { t = lf_cdiv(b - (lf_wide_t)P, -a);  if (t < R) R = t;  has_neg = 1; }
  }
  MPUverbose(1, "linear_forms sieve: res=%lu tables=%lu P=%lu\n",
             (unsigned long)st->nres, (unsigned long)ntab, (unsigned long)P);
  *done = (st->nres == 0 && L <= B && !has_neg);

  if (L >= A && lf_scan(r, A, (L < B) ? L : B)) return 1;
  lo = (L + 1 > A) ? L + 1 : A;
  hi = (R - 1 < B) ? R - 1 : B;
  if (st->nres > 0 && lo <= hi && lf_scan_wheel(r, st, ntab, Q, bits, lo, hi)) return 1;
  if (R < lo) R = lo;
  if (R <= B && lf_scan(r, R, B)) return 1;
  return 0;
}

/* ---- the sieve kept between calls (like the other caches; not with threads) ---- */

#if !defined(USE_ITHREADS) && !defined(MPU_LF_NO_GLOBAL_CACHE)
static lf_state_t* lf_cached = NULL;
static lf_state_t* lf_cache_take(void) {
  lf_state_t* st = lf_cached;
  lf_cached = NULL;
  return st;
}
static void lf_cache_put(lf_state_t* st) {
  lf_state_free(lf_cached);
  lf_cached = st;
}
void sieve_linear_forms_clear_cache(void) {
  lf_state_free(lf_cached);
  lf_cached = NULL;
}
#else
static lf_state_t* lf_cache_take(void) { return NULL; }
static void lf_cache_put(lf_state_t* st) { lf_state_free(st); }
void sieve_linear_forms_clear_cache(void) { }
#endif

static lf_state_t* lf_acquire(lf_state_t** pst, uint32_t nf, const mpu_linear_form_t* f) {
  lf_state_t* st = *pst;
  if (st != NULL && (st->nf != nf || memcmp(st->forms, f, nf * sizeof(*f)) != 0)) {
    lf_state_free(st);
    st = NULL;
  }
  if (st == NULL) st = lf_state_new(nf, f);
  return *pst = st;
}

/* ---- search ---- */

static int lf_cmp_form(const void* pa, const void* pb) {
  const mpu_linear_form_t *x = (const mpu_linear_form_t*)pa, *y = (const mpu_linear_form_t*)pb;
  UV ax = lf_abs(x->a), ay = lf_abs(y->a), bx = lf_abs(x->b), by = lf_abs(y->b);
  if (ax != ay) return (ax < ay) ? -1 : 1;
  if (bx != by) return (bx < by) ? -1 : 1;
  if (x->a != y->a) return (x->a < y->a) ? -1 : 1;
  if (x->b != y->b) return (x->b < y->b) ? -1 : 1;
  return 0;
}

/* Add to `run` the solutions in [A,B].  *done is set if there can be no
 * solutions above B (so a search for the first one can stop). */
static int lf_search(lf_run_t* run, lf_wide_t A, lf_wide_t B, uint32_t nf,
                     const mpu_linear_form_t* forms, lf_state_t** pst, int* done) {
  mpu_linear_form_t* act;
  lf_wide_t cand = 0;
  uint32_t i, nact = 0;
  int trim, have_cand = 0, rc = MPU_LF_OK;

  *done = 0;
  if (nf == 0 || run->limit == 0 || A > B) return MPU_LF_OK;
  if (!lf_clamp(nf, forms, &A, &B, &trim)) {
    if (trim) return MPU_LF_OVERFLOW;
    *done = 1;
    return MPU_LF_OK;
  }
  if (trim) return MPU_LF_OVERFLOW;

  /* A constant must be prime.  If g = gcd(a,b) > 1, a*m+b is prime only when
   * it equals g, which happens for at most one m; every other form is then
   * checked at that m. */
  New(0, act, nf, mpu_linear_form_t);
  for (i = 0; i < nf && !have_cand; i++) {
    UV g;
    if (forms[i].a == 0) {
      if (!is_prime((UV)forms[i].b)) goto none;
      continue;
    }
    g = gcd_ui(lf_abs(forms[i].a), lf_abs(forms[i].b));
    if (g == 1) { act[nact++] = forms[i];  continue; }
    cand = (lf_wide_t)g - forms[i].b;
    if (!is_prime(g) || cand % forms[i].a != 0) goto none;
    cand /= forms[i].a;
    have_cand = 1;
  }

  run->nf = nf;
  run->f = forms;
  if (have_cand) {
    *done = (cand <= B);
    if (cand >= A && cand <= B) lf_check(run, (UV)cand);
  } else if (nact == 0) {
    lf_scan(run, A, B);                     /* Only prime constants */
  } else {
    uint32_t uniq = 1;
    qsort(act, nact, sizeof(mpu_linear_form_t), lf_cmp_form);
    for (i = 1; i < nact; i++)
      if (lf_cmp_form(&act[i], &act[uniq-1]) != 0) act[uniq++] = act[i];
    run->nf = nact = uniq;
    run->f = act;
    if (B - A < LF_TINY_WIDTH)
      lf_scan(run, A, B);
    else
      lf_sieve(run, lf_acquire(pst, nact, act), A, B, done);
  }
  Safefree(act);
  return rc;

none:
  *done = 1;
  Safefree(act);
  return rc;
}

static UV* lf_collect(lf_wide_t A, lf_wide_t B, uint32_t nf, const mpu_linear_form_t* forms,
                      UV limit, UV* numret, int* status) {
  lf_run_t run;
  lf_state_t* st;
  int rc, done;

  if (numret == NULL || (nf > 0 && forms == NULL)) {
    if (numret != NULL) *numret = 0;
    if (status != NULL) *status = MPU_LF_BADARG;
    return NULL;
  }
  lf_run_init(&run, nf, limit);
  st = lf_cache_take();
  rc = lf_search(&run, A, B, nf, forms, &st, &done);
  lf_cache_put(st);
  Safefree(run.v);
  if (rc < 0) {
    Safefree(run.list);
    *numret = 0;
    if (status != NULL) *status = rc;
    return NULL;
  }
  *numret = (UV)run.n;
  if (status != NULL) *status = run.stopped ? MPU_LF_STOPPED : MPU_LF_OK;
  return run.list;
}

IV* sieve_linear_forms(IV beg, IV end, uint32_t nf, const mpu_linear_form_t* forms,
                       UV limit, UV* numret, int* status) {
  return (IV*) lf_collect(beg, end, nf, forms, limit, numret, status);
}

UV* sieve_linear_forms_uv(UV beg, UV end, uint32_t nf, const mpu_linear_form_t* forms,
                          UV limit, UV* numret, int* status) {
  return lf_collect(beg, end, nf, forms, limit, numret, status);
}

/* Search windows of doubling width so the wheel is reused. */
int find_first_linear_form_prime(IV start, uint32_t nf, const mpu_linear_form_t* forms,
                                 IV* result) {
  lf_run_t run;
  lf_state_t* st;
  lf_wide_t A = start, B = (lf_wide_t)IV_MAX, B0, end, span = 1023;
  int trim, rc, done;

  if (result == NULL || (nf > 0 && forms == NULL)) return MPU_LF_BADARG;
  if (nf == 0) { *result = start;  return MPU_LF_OK; }
  if (!lf_clamp(nf, forms, &A, &B, &trim)) return trim ? MPU_LF_OVERFLOW : MPU_LF_NONE;
  B0 = B;

  lf_run_init(&run, nf, 1);
  st = lf_cache_take();
  for (;;) {
    end = (B0 - A > span) ? A + span : B0;
    rc = lf_search(&run, A, end, nf, forms, &st, &done);
    if (rc < 0) break;
    if (run.n > 0)  { *result = (IV)run.list[0];  rc = MPU_LF_OK;  break; }
    if (done)       { rc = MPU_LF_NONE;  break; }
    if (end == B0)  { rc = (trim || B0 == (lf_wide_t)IV_MAX) ? MPU_LF_OVERFLOW : MPU_LF_NONE;  break; }
    A = end + 1;
    if (span < ((lf_wide_t)1 << 62)) span = 2 * span + 1;
  }
  lf_cache_put(st);
  Safefree(run.list);
  Safefree(run.v);
  return rc;
}

#endif /* LF_HAVE_WIDE */
