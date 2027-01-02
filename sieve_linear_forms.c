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
 *  5. Between the tables and the primality tests, a few hundred more primes
 *     (the next in rank order, up to LF_FILTER_MAX_PRIME) reject a candidate
 *     by one reduction of m and a bit lookup each, independent of the number
 *     of forms.  Testing a candidate costs far more than this.
 *
 * The sieve removes m whose form value is a sieving prime p, yet that value is
 * itself prime.  Those m = (p - b_i)/a_i are few, so they are tested
 * separately (for the filter primes as well) and merged into the output.
 *
 * Limited searches and find_first_linear_form_prime() scan in doubling windows
 * so the wheel is sized only for what is needed; the sieve state is cached
 * between calls (when not threaded).
 *
 * The range is first cut to where every form is in [2, UV_MAX].  Then
 * a*m+b can be evaluated exactly with wrapping UV arithmetic.  A range that
 * the UV_MAX limit would cut returns MPU_LF_OVERFLOW (the caller uses bigints).
 *
 * Without a double-width integer, everything returns MPU_LF_OVERFLOW.
 */

#if (BITS_PER_WORD == 32 && HAVE_UINT64)
  typedef int64_t lf_wide_t;
  typedef uint64_t lf_uwide_t;
#  define LF_HAVE_WIDE 1
#elif (BITS_PER_WORD == 64 && HAVE_UINT128)
  typedef int128_t lf_wide_t;
  typedef uint128_t lf_uwide_t;
#  define LF_HAVE_WIDE 1
#else
#  define LF_HAVE_WIDE 0
#endif

#if !LF_HAVE_WIDE

IV* sieve_linear_forms(IV beg, IV end, uint32_t num_forms, const mpu_linear_form_t* forms,
                       UV limit, UV* numret, int* status) {
  if (numret != NULL) *numret = 0;
  if (status != NULL) *status = MPU_LF_OVERFLOW;
  return NULL;
}
UV* sieve_linear_forms_uv(UV beg, UV end, uint32_t num_forms, const mpu_linear_form_t* forms,
                          UV limit, UV* numret, int* status) {
  if (numret != NULL) *numret = 0;
  if (status != NULL) *status = MPU_LF_OVERFLOW;
  return NULL;
}
int find_first_linear_form_prime(IV start, uint32_t num_forms, const mpu_linear_form_t* forms,
                                 IV* result) {
  return MPU_LF_OVERFLOW;
}
void sieve_linear_forms_clear_cache(void) { }

#else

/* Memory caps: ~1GB (64-bit) or ~128MB (32-bit address space / 32-bit UV) of wheel residues. */
#ifndef MPU_LF_MAX_RESIDUES
#  if (BITS_PER_WORD == 64 && (!defined(SIZE_MAX) || SIZE_MAX > 0xFFFFFFFFUL))
#    define MPU_LF_MAX_RESIDUES  ((size_t)1 << 27)
#  elif (BITS_PER_WORD == 64)
#    define MPU_LF_MAX_RESIDUES  ((size_t)1 << 24)
#  else
#    define MPU_LF_MAX_RESIDUES  ((size_t)1 << 25)
#  endif
#endif
#define LF_MAX_MOD           ((UV)1 << (BITS_PER_WORD - 2))  /* Wheel modulus cap */
#define LF_MAX_TABLE_PERIOD  ((uint32_t)1 << 23)             /* 1MB bit tables */
#define LF_MAX_TABLES        32
#define LF_MAX_CACHED_TABLES 128
#define LF_MAX_PRIME         ((UV)1 << 30)
#define LF_TINY_WIDTH        24                              /* Scan directly */
#define LF_FIRST_WINDOW      1024
#define LF_MAXSMALL          997
#define LF_FILTER_MAX_PRIME  1200    /* Second-stage filter: largest prime, */
#define LF_FILTER_MAX        192     /*   most primes, */
#define LF_FILTER_MIN_CAND   256     /*   fewest expected candidates, and */
#define LF_FILTER_MIN_FRAC   100     /*   a prime must remove 1/this of them */
#define LF_WHEEL_WORK_SCALE  0.25    /* Cost of a wheel residue relative to a visit */

#define LF_UMAX  ((lf_wide_t)UV_MAX)

#define LF_PUSH(arr, count, cap, elem_type, val) \
  do { \
    if ((count) >= (cap)) { (cap) = (cap) ? 2 * (cap) : 16;  Renew(arr, cap, elem_type); } \
    (arr)[(count)++] = (val); \
  } while (0)

/* ---- small helpers ---- */

static UV lf_abs(IV x) { return (x < 0) ? (UV)0 - (UV)x : (UV)x; }

/* floor(num/den) and ceil(num/den) for den > 0 */
static lf_wide_t lf_fdiv(lf_wide_t num, lf_wide_t den) {
  lf_wide_t quot = num / den;
  return (num % den != 0 && num < 0) ? quot - 1 : quot;
}
static lf_wide_t lf_cdiv(lf_wide_t num, lf_wide_t den) {
  lf_wide_t quot = num / den;
  return (num % den != 0 && num > 0) ? quot + 1 : quot;
}
/* x mod modulus in [0, modulus) */
static UV lf_mod(lf_wide_t x, UV modulus) {
  lf_wide_t rem = x % (lf_wide_t)modulus;
  return (UV)((rem < 0) ? rem + (lf_wide_t)modulus : rem);
}
static UV lf_mod_iv(IV x, UV prime) {
  UV rem = lf_abs(x) % prime;
  return (x < 0 && rem != 0) ? prime - rem : rem;
}

/* ---- the run: forms to test, and the results so far ---- */

typedef struct lf_filt_s {
  UV magic;               /* floor(UV_MAX / q) */
  uint32_t q, lo_mod;     /* prime, and (window low) mod q */
  const uint64_t* bits;   /* bit r set iff m == r (mod q) makes some form divisible by q */
} lf_filt_t;

typedef struct {
  uint32_t num_forms;
  const mpu_linear_form_t* forms;   /* canonical, ascending: tested last to first */
  UV* vals;                         /* scratch for the form values */
  struct lf_filt_s* filt;           /* second-stage residue filters */
  size_t nfilt;
  UV filt_lo;
  int filt_on;
  lf_wide_t* exc;                   /* solutions the sieve cannot see */
  size_t num_exc, idx_exc, cap_exc;
  UV* list;
  size_t count, cap;
  UV limit;
  int stopped;
} lf_run_t;

static void lf_run_init(lf_run_t* run, uint32_t num_forms, UV limit) {
  run->num_forms = 0;  run->forms = NULL;
  run->exc = NULL;     run->num_exc = run->idx_exc = run->cap_exc = 0;
  run->filt = NULL;    run->nfilt = 0;  run->filt_lo = 0;  run->filt_on = 0;
  run->count = 0;      run->cap = 64;  run->limit = limit;  run->stopped = 0;
  New(0, run->list, run->cap, UV);
  New(0, run->vals, (num_forms > 0) ? num_forms : 1, UV);
}

static void lf_run_clear_scratch(lf_run_t* run) {
  Safefree(run->exc);
  Safefree(run->vals);
  Safefree(run->filt);
  run->filt = NULL;  run->nfilt = 0;
  run->exc = NULL;
  run->vals = NULL;
}

static int lf_pass1(UV val) {
  if (val <= LF_MAXSMALL) return is_prime(val);
  return (val & 1) && is_euler_plumb_pseudoprime(val);
}

/* Test m (all form values must lie in [2, UV_MAX]).  Returns 1 if all are prime. */
static int lf_filter_rejects(const lf_run_t* run, UV m) {
  const UV d = m - run->filt_lo;      /* window offset, exact in wrapping UV */
  size_t j;
  for (j = 0; j < run->nfilt; j++) {
    const lf_filt_t* f = &run->filt[j];
    UV r = d - (UV)(((lf_uwide_t)d * f->magic) >> BITS_PER_WORD) * f->q;
    if (r >= f->q) r -= f->q;
    r += f->lo_mod;
    if (r >= f->q) r -= f->q;
    if ((f->bits[r >> 6] >> (r & 63)) & 1) return 1;
  }
  return 0;
}

static int lf_is_solution(lf_run_t* run, UV m) {
  uint32_t i;
  if (run->filt_on && lf_filter_rejects(run, m)) return 0;
  for (i = run->num_forms; i-- > 0; ) {
    run->vals[i] = (UV)run->forms[i].a * m + (UV)run->forms[i].b;
    if (!lf_pass1(run->vals[i])) return 0;
  }
  for (i = run->num_forms; i-- > 0; )
    if (run->vals[i] > LF_MAXSMALL && !is_almost_extra_strong_lucas_pseudoprime(run->vals[i], 1))
      return 0;
  return 1;
}

/* Store m.  Returns 1 once limit is reached. */
static int lf_report(lf_run_t* run, lf_wide_t m) {
  if (!run->stopped) {
    if (run->count >= run->cap) { run->cap *= 2;  Renew(run->list, run->cap, UV); }
    run->list[run->count++] = (UV)m;
    run->stopped = (run->count >= run->limit);
  }
  return run->stopped;
}

/* Report m, preceded by any exceptional solutions below it. */
static int lf_emit(lf_run_t* run, lf_wide_t m) {
  while (run->idx_exc < run->num_exc && run->exc[run->idx_exc] < m)
    if (lf_report(run, run->exc[run->idx_exc++]))
      return 1;
  return lf_report(run, m);
}

/* Test every m in [lo, hi].  Returns 1 if stopped. */
static int lf_scan(lf_run_t* run, lf_wide_t lo, lf_wide_t hi) {
  lf_wide_t m;
  for (m = lo; m <= hi; m++)
    if (lf_is_solution(run, (UV)m) && lf_report(run, m)) return 1;
  return 0;
}

/* ---- range clamping ---- */

/* Cut [*lo_bound, *hi_bound] to the m where every form lies in [2, UV_MAX].
 * Returns 0 if no m remains.  *trimmed is set if the UV_MAX bound (not the
 * lower bound of 2) removed any m that would otherwise have been considered. */
static int lf_clamp(uint32_t num_forms, const mpu_linear_form_t* forms,
                    lf_wide_t* lo_bound, lf_wide_t* hi_bound, int* trimmed) {
  lf_wide_t clamp_lo = *lo_bound, clamp_hi = *hi_bound, uv_lo, uv_hi, abs_coeff, bound_val;
  uint32_t i;

  *trimmed = 0;
  for (i = 0; i < num_forms; i++) {
    if (forms[i].a == 0) {
      if (forms[i].b < 2) return 0;
      continue;
    }
    abs_coeff = (lf_wide_t)lf_abs(forms[i].a);
    if (forms[i].a > 0) {
      bound_val = lf_cdiv((lf_wide_t)2 - (lf_wide_t)forms[i].b, abs_coeff);
      if (bound_val > clamp_lo) clamp_lo = bound_val;
    } else {
      bound_val = lf_fdiv((lf_wide_t)forms[i].b - 2, abs_coeff);
      if (bound_val < clamp_hi) clamp_hi = bound_val;
    }
  }
  if (clamp_lo > clamp_hi) return 0;

  uv_lo = clamp_lo;  uv_hi = clamp_hi;
  for (i = 0; i < num_forms; i++) {
    if (forms[i].a == 0) continue;
    abs_coeff = (lf_wide_t)lf_abs(forms[i].a);
    if (forms[i].a > 0) {
      bound_val = lf_fdiv(LF_UMAX - (lf_wide_t)forms[i].b, abs_coeff);
      if (bound_val < uv_hi) uv_hi = bound_val;
    } else {
      bound_val = lf_cdiv((lf_wide_t)forms[i].b - LF_UMAX, abs_coeff);
      if (bound_val > uv_lo) uv_lo = bound_val;
    }
  }
  *trimmed = (uv_lo > clamp_lo || uv_hi < clamp_hi);
  *lo_bound = uv_lo;  *hi_bound = uv_hi;
  return uv_lo <= uv_hi;
}

/* ---- sieve state ---- */

typedef struct {
  uint32_t prime;
  uint32_t num_res;     /* |S_p| */
  uint32_t* res;        /* sorted admissible residues mod prime */
  double score;         /* selectivity */
} lf_prime_t;

typedef struct {
  size_t first, num_primes;   /* primes seq[first .. first+num_primes-1] */
  unsigned char* bits;        /* bit i is set iff i mod p is in S_p for every p */
} lf_table_t;

typedef struct {
  uint32_t num_forms;
  mpu_linear_form_t* forms;   /* Canonical forms this state is for */
  UV last_prime;              /* Largest prime evaluated so far */
  lf_prime_t** ready;         /* Evaluated, not yet ranked: by descending score */
  size_t num_ready, cap_ready;
  lf_prime_t** seq;           /* Primes in descending score (ties by size) */
  size_t num_seq, cap_seq;
  size_t num_wheel;           /* seq[0..num_wheel-1] are in the wheel */
  size_t num_used;            /* seq[0..num_used-1] sieve the current window */
  UV mod;                     /* Wheel modulus M */
  UV* res;                    /* Sorted admissible residues mod M */
  size_t num_res;
  uint32_t obstruction;       /* A prime that excludes every residue, or 0 */
  lf_table_t* tabs;           /* Tables built for the current wheel */
  size_t num_tabs, cap_tabs;
  struct lf_filt_s* filt;     /* Second-stage filters for seq[filt_first ..] */
  uint64_t* filt_bits;
  size_t nfilt, filt_first;
  int filt_valid;
} lf_state_t;

static void lf_clear_tables(lf_state_t* state) {
  size_t i;
  for (i = 0; i < state->num_tabs; i++) Safefree(state->tabs[i].bits);
  state->num_tabs = 0;
}

static void lf_prime_free(lf_prime_t* entry) {
  Safefree(entry->res);
  Safefree(entry);
}

static void lf_state_free(lf_state_t* state) {
  size_t i;
  if (state == NULL) return;
  for (i = 0; i < state->num_ready; i++) lf_prime_free(state->ready[i]);
  for (i = 0; i < state->num_seq; i++)   lf_prime_free(state->seq[i]);
  lf_clear_tables(state);
  Safefree(state->ready);  Safefree(state->seq);  Safefree(state->tabs);
  Safefree(state->res);    Safefree(state->forms);
  Safefree(state->filt);   Safefree(state->filt_bits);
  Safefree(state);
}

static lf_state_t* lf_state_new(uint32_t num_forms, const mpu_linear_form_t* forms) {
  lf_state_t* state;
  Newz(0, state, 1, lf_state_t);
  state->num_forms = num_forms;
  New(0, state->forms, num_forms, mpu_linear_form_t);
  memcpy(state->forms, forms, num_forms * sizeof(mpu_linear_form_t));
  state->last_prime = 1;
  state->mod = 1;
  New(0, state->res, 1, UV);
  state->res[0] = 0;
  state->num_res = 1;
  return state;
}

/* The admissible residues of prime, or NULL if no residue of m is excluded. */
static lf_prime_t* lf_make_prime(const lf_state_t* state, uint32_t prime) {
  lf_prime_t* entry;
  unsigned char* forbidden;
  uint32_t i, out_idx, num_forbidden = 0;

  Newz(0, forbidden, prime, unsigned char);
  for (i = 0; i < state->num_forms; i++) {
    UV coeff_a = lf_mod_iv(state->forms[i].a, prime), coeff_b, residue;
    if (coeff_a == 0) continue;
    coeff_b = lf_mod_iv(state->forms[i].b, prime);
    residue = mulmod((coeff_b == 0) ? 0 : prime - coeff_b, modinverse(coeff_a, prime), prime);
    if (!forbidden[residue]) { forbidden[residue] = 1;  num_forbidden++; }
  }
  if (num_forbidden == 0) { Safefree(forbidden);  return NULL; }

  New(0, entry, 1, lf_prime_t);
  entry->prime = prime;
  entry->num_res = prime - num_forbidden;
  New(0, entry->res, (entry->num_res > 0) ? entry->num_res : 1, uint32_t);
  for (i = 0, out_idx = 0; i < prime; i++)
    if (!forbidden[i]) entry->res[out_idx++] = i;
  Safefree(forbidden);
  entry->score = (entry->num_res == 0) ? 2e9
               : (entry->num_res == 1) ? 1e9 - (double)prime
               : log((double)prime / entry->num_res) / log((double)entry->num_res);
  return entry;
}

/* Next prime in rank order.  A prime p forbids at most num_forms residues, so
 * it scores at most log(p/(p-num_forms))/log(p-num_forms), decreasing in p;
 * evaluate primes until that bound falls below the best score waiting in ready. */
static lf_prime_t* lf_pull(lf_state_t* state) {
  lf_prime_t* entry;
  size_t i;

  for (;;) {
    UV next_p = next_prime(state->last_prime);
    double bound;
    if (next_p == 0 || next_p >= LF_MAX_PRIME) break;
    bound = ((lf_wide_t)next_p <= (lf_wide_t)state->num_forms + 1) ? 2e9
          : log((double)next_p / (double)(next_p - state->num_forms))
            / log((double)(next_p - state->num_forms));
    if (state->num_ready > 0 && bound <= state->ready[0]->score) break;
    state->last_prime = next_p;
    entry = lf_make_prime(state, (uint32_t)next_p);
    if (entry == NULL) continue;
    LF_PUSH(state->ready, state->num_ready, state->cap_ready, lf_prime_t*, entry);
    for (i = state->num_ready - 1; i > 0 && state->ready[i - 1]->score < entry->score; i--)
      state->ready[i] = state->ready[i - 1];
    state->ready[i] = entry;
  }
  if (state->num_ready == 0) return NULL;
  entry = state->ready[0];
  state->num_ready--;
  memmove(state->ready, state->ready + 1, state->num_ready * sizeof(lf_prime_t*));
  return entry;
}

/* The idx-th best prime (NULL if there are no more). */
static lf_prime_t* lf_prime_at(lf_state_t* state, size_t idx) {
  while (state->num_seq <= idx) {
    lf_prime_t* entry = lf_pull(state);
    if (entry == NULL) return NULL;
    LF_PUSH(state->seq, state->num_seq, state->cap_seq, lf_prime_t*, entry);
  }
  return state->seq[idx];
}

/* ---- wheel ---- */

/* Multiply the wheel by prime cand_prime.  x = base_res + M*bucket is
 * admissible iff bucket == sigma - rho (mod p) for some sigma = s/M and
 * rho = base_res/M (mod p), s in S_p.  Filling each bucket in order of
 * base_res gives the new residues already sorted. */
static void lf_wheel_extend(lf_state_t* state, const lf_prime_t* cand_prime) {
  const uint32_t prime = cand_prime->prime, num_res = cand_prime->num_res;
  const uint32_t mod_inv = (uint32_t)modinverse(state->mod % prime, prime);
  const size_t prev_len = state->num_res;
  uint32_t *sigma, rho, bucket;
  size_t *rho_cnt, *off, i, k, sum;
  UV* new_res;

  New(0, sigma, num_res, uint32_t);
  Newz(0, rho_cnt, prime, size_t);
  Newz(0, off, prime, size_t);
  for (k = 0; k < num_res; k++)
    sigma[k] = (uint32_t)mulmod(cand_prime->res[k], mod_inv, prime);
  for (i = 0; i < prev_len; i++)
    rho_cnt[mulmod(state->res[i] % prime, mod_inv, prime)]++;
  for (rho = 0; rho < prime; rho++) {            /* bucket sizes */
    if (rho_cnt[rho] == 0) continue;
    for (k = 0; k < num_res; k++)
      off[(sigma[k] >= rho) ? sigma[k] - rho : sigma[k] + prime - rho] += rho_cnt[rho];
  }
  for (bucket = 0, sum = 0; bucket < prime; bucket++) {  /* sizes -> offsets */
    size_t count = off[bucket];
    off[bucket] = sum;
    sum += count;
  }

  New(0, new_res, prev_len * num_res, UV);
  for (i = 0; i < prev_len; i++) {
    UV base_res = state->res[i];
    rho = (uint32_t)mulmod(base_res % prime, mod_inv, prime);
    for (k = 0; k < num_res; k++) {
      bucket = (sigma[k] >= rho) ? sigma[k] - rho : sigma[k] + prime - rho;
      new_res[off[bucket]++] = base_res + state->mod * bucket;
    }
  }
  Safefree(sigma);  Safefree(rho_cnt);  Safefree(off);
  Safefree(state->res);
  state->res = new_res;
  state->num_res = prev_len * num_res;
  state->mod *= prime;
  state->num_wheel++;
  lf_clear_tables(state);
}

/* Add the best primes to the wheel while the candidates saved outweigh the
 * cost of a bigger wheel. */
static void lf_grow_wheel(lf_state_t* state, double width) {
  const double work = LF_WHEEL_WORK_SCALE * ((state->num_forms >= 8) ? 16.0 + state->num_forms : 15.0);

  while (state->num_res > 0) {
    const lf_prime_t* cand_prime = lf_prime_at(state, state->num_wheel);
    if (cand_prime == NULL) break;
    if (cand_prime->num_res == 0) {              /* Every m is excluded by cand_prime->prime */
      state->obstruction = cand_prime->prime;
      state->num_wheel++;
      Safefree(state->res);  state->res = NULL;  state->num_res = 0;
      lf_clear_tables(state);
      break;
    }
    if (state->mod > LF_MAX_MOD / cand_prime->prime
        || state->num_res > MPU_LF_MAX_RESIDUES / cand_prime->num_res) break;
    if ((double)state->mod * cand_prime->prime * cand_prime->num_res
        >= width * work * (cand_prime->prime - cand_prime->num_res)) break;
    lf_wheel_extend(state, cand_prime);
  }
}

/* ---- bit tables ---- */

static const unsigned char* lf_table_bits(lf_state_t* state, size_t first,
                                          size_t num_primes, uint32_t period) {
  lf_table_t table;
  size_t i, nbytes = ((size_t)period + 7) >> 3;

  for (i = 0; i < state->num_tabs; i++)
    if (state->tabs[i].first == first && state->tabs[i].num_primes == num_primes)
      return state->tabs[i].bits;

  table.first = first;  table.num_primes = num_primes;
  New(0, table.bits, nbytes, unsigned char);
  memset(table.bits, 0xFF, nbytes);
  for (i = first; i < first + num_primes; i++) {
    const lf_prime_t* entry = state->seq[i];
    uint32_t rem, res_idx = 0;
    UV pos;
    for (rem = 0; rem < entry->prime; rem++) {
      if (res_idx < entry->num_res && entry->res[res_idx] == rem) {
        res_idx++;
        continue;
      }
      for (pos = rem; pos < period; pos += entry->prime)
        table.bits[pos >> 3] &= (unsigned char)~(1U << (pos & 7));
    }
  }
  LF_PUSH(state->tabs, state->num_tabs, state->cap_tabs, lf_table_t, table);
  return table.bits;
}

/* Group the primes after the wheel into tables with period <= 5 * the
 * expected number of candidates.  Returns the number of tables. */
static size_t lf_build_tables(lf_state_t* state, double width,
                              uint32_t* periods, const unsigned char** tables) {
  size_t idx = state->num_wheel, num_tables = 0;
  double cand;

  state->num_used = state->num_wheel;
  if (state->num_res == 0) return 0;
  if (state->num_tabs > LF_MAX_CACHED_TABLES) lf_clear_tables(state);
  cand = width * (double)state->num_res / (double)state->mod;

  while (num_tables < LF_MAX_TABLES) {
    double max_period = cand * 5.0, pass = 1.0;
    uint32_t period = 1;
    size_t count = 0;
    const lf_prime_t* entry;

    if (max_period > (double)LF_MAX_TABLE_PERIOD) max_period = (double)LF_MAX_TABLE_PERIOD;
    while ((entry = lf_prime_at(state, idx + count)) != NULL
           && (double)period * entry->prime <= max_period) {
      period *= entry->prime;
      pass *= (double)entry->num_res / entry->prime;
      count++;
    }
    if (count == 0 || pass > 0.9) break;
    periods[num_tables] = period;
    tables[num_tables++] = lf_table_bits(state, idx, count, period);
    idx += count;
    cand *= pass;
  }
  state->num_used = idx;
  return num_tables;
}

/* ---- scanning ---- */

static int lf_cmp_wide(const void* pa, const void* pb) {
  lf_wide_t a = *(const lf_wide_t*)pa;
  lf_wide_t b = *(const lf_wide_t*)pb;
  return (a < b) ? -1 : (a > b) ? 1 : 0;
}

/* Collect solutions in [lo_bound, hi_bound] where some form value equals prime.
 * Uses wrapping UV arithmetic against the window's form value bounds (all in
 * [2, UV_MAX]) to avoid double-width division. */
static void lf_find_exceptions_for_prime(lf_run_t* run, uint32_t prime,
                                         lf_wide_t lo_bound, lf_wide_t hi_bound) {
  uint32_t j;
  for (j = 0; j < run->num_forms; j++) {
    UV coeff_a_uv = (UV)run->forms[j].a;
    UV coeff_b_uv = (UV)run->forms[j].b;
    UV abs_a, min_v, max_v, diff;
    lf_wide_t m;

    if (run->forms[j].a > 0) {
      abs_a = coeff_a_uv;
      min_v = coeff_a_uv * (UV)lo_bound + coeff_b_uv;
      max_v = coeff_a_uv * (UV)hi_bound + coeff_b_uv;
      if ((UV)prime < min_v || (UV)prime > max_v) continue;
      diff = (UV)prime - min_v;
    } else {
      abs_a = lf_abs(run->forms[j].a);
      max_v = coeff_a_uv * (UV)lo_bound + coeff_b_uv;
      min_v = coeff_a_uv * (UV)hi_bound + coeff_b_uv;
      if ((UV)prime < min_v || (UV)prime > max_v) continue;
      diff = max_v - (UV)prime;
    }
    if (diff % abs_a != 0) continue;
    m = lo_bound + (lf_wide_t)(diff / abs_a);
    if (!lf_is_solution(run, (UV)m)) continue;
    LF_PUSH(run->exc, run->num_exc, run->cap_exc, lf_wide_t, m);
  }
}

/* Second stage: the next primes in rank order, applied to each candidate m by
 * one reduction and a bit lookup (independent of the number of forms). */
static void lf_build_filter(lf_run_t* run, lf_state_t* state, lf_wide_t lo_bound, double cand) {
  size_t t;

  run->nfilt = 0;
  if (state->num_res == 0 || cand < LF_FILTER_MIN_CAND) return;
  if (!state->filt_valid || state->filt_first != state->num_used) {
    size_t nf = 0, nwords = 0;
    const lf_prime_t* e;
    uint64_t* bits;

    Safefree(state->filt);  Safefree(state->filt_bits);
    state->filt = NULL;  state->filt_bits = NULL;  state->nfilt = 0;
    state->filt_first = state->num_used;  state->filt_valid = 1;
    while (nf < LF_FILTER_MAX && (e = lf_prime_at(state, state->num_used + nf)) != NULL) {
      if (e->prime > LF_FILTER_MAX_PRIME || e->num_res == 0
          || (e->prime - e->num_res) * LF_FILTER_MIN_FRAC < e->prime) break;
      nwords += (e->prime + 63) >> 6;
      nf++;
    }
    if (nf > 0) {
      New(0, state->filt, nf, lf_filt_t);
      Newz(0, state->filt_bits, nwords, uint64_t);
      bits = state->filt_bits;
      for (t = 0; t < nf; t++) {
        uint32_t r, j = 0, q;
        e = state->seq[state->num_used + t];
        q = e->prime;
        for (r = 0; r < q; r++) {                       /* forbidden = not admissible */
          if (j < e->num_res && e->res[j] == r) { j++;  continue; }
          bits[r >> 6] |= (uint64_t)1 << (r & 63);
        }
        state->filt[t].magic = UV_MAX / q;
        state->filt[t].q = q;
        state->filt[t].bits = bits;
        bits += (q + 63) >> 6;
      }
      state->nfilt = nf;
    }
  }
  if (state->nfilt == 0) return;
  /* The window-dependent part is a private copy so the cached one stays valid. */
  Safefree(run->filt);                    /* sized for this window's filter, which may differ */
  New(0, run->filt, state->nfilt, lf_filt_t);
  for (t = 0; t < state->nfilt; t++) {
    run->filt[t] = state->filt[t];
    run->filt[t].lo_mod = (uint32_t)lf_mod(lo_bound, state->filt[t].q);
  }
  run->nfilt = state->nfilt;
  run->filt_lo = (UV)lo_bound;
}

/* Solutions in [lo_bound, hi_bound] where some form value equals a sieving prime. */
static void lf_find_exceptions(lf_run_t* run, const lf_state_t* state,
                               lf_wide_t lo_bound, lf_wide_t hi_bound) {
  size_t i, n;

  run->num_exc = run->idx_exc = 0;
  if (state->obstruction) {
    lf_find_exceptions_for_prime(run, state->obstruction, lo_bound, hi_bound);
  } else {
    for (i = 0; i < state->num_used + run->nfilt; i++)
      lf_find_exceptions_for_prime(run, state->seq[i]->prime, lo_bound, hi_bound);
  }
  if (run->num_exc > 1) {
    qsort(run->exc, run->num_exc, sizeof(lf_wide_t), lf_cmp_wide);
    for (i = 1, n = 1; i < run->num_exc; i++)
      if (run->exc[i] != run->exc[n - 1])
        run->exc[n++] = run->exc[i];
    run->num_exc = n;
  }
}

/* First index with arr[i] >= target. */
static size_t lf_lower(const UV* arr, size_t count, UV target) {
  size_t lo = 0, hi = count;
  while (lo < hi) {
    size_t mid = lo + ((hi - lo) >> 1);
    if (arr[mid] < target) lo = mid + 1;  else hi = mid;
  }
  return lo;
}

/* Scan [lo_bound, hi_bound] period by period: m = base + wheel_res with base a multiple of wheel_mod. */
static int lf_scan_wheel(lf_run_t* run, const lf_state_t* state, size_t num_tables,
                         const uint32_t* periods, const unsigned char* const* tables,
                         lf_wide_t lo_bound, lf_wide_t hi_bound) {
  const UV wheel_mod = state->mod;
  const UV* res = state->res;
  lf_wide_t base = lo_bound - (lf_wide_t)lf_mod(lo_bound, wheel_mod);
  uint32_t table_rem[LF_MAX_TABLES], table_step[LF_MAX_TABLES];
  uint32_t table_cur[LF_MAX_TABLES];
  UV table_last[LF_MAX_TABLES];
  size_t i = (base < lo_bound) ? lf_lower(res, state->num_res, (UV)(lo_bound - base)) : 0;
  size_t j, idx_hi;

  for (j = 0; j < num_tables; j++) {
    table_rem[j] = (uint32_t)lf_mod(base, periods[j]);
    table_step[j] = (uint32_t)(wheel_mod % periods[j]);
  }
  for (;;) {
    lf_wide_t rem = hi_bound - base;
    int last = (rem < (lf_wide_t)wheel_mod);

    /* Residues ascend, so each table's index advances by the gap since it was
     * last consulted: an add and a conditional subtract, not a division. */
    for (j = 0; j < num_tables; j++) { table_cur[j] = table_rem[j];  table_last[j] = 0; }
    idx_hi = last ? lf_lower(res, state->num_res, (UV)rem + 1) : state->num_res;
    for (; i < idx_hi; i++) {
      UV wheel_res = res[i];
      for (j = 0; j < num_tables; j++) {
        UV gap = wheel_res - table_last[j];
        uint32_t period = periods[j], idx;
        if (gap >= period) gap %= period;
        idx = table_cur[j] + (uint32_t)gap;
        if (idx >= period) idx -= period;
        table_cur[j] = idx;  table_last[j] = wheel_res;
        if (!((tables[j][idx >> 3] >> (idx & 7)) & 1)) break;
      }
      if (j == num_tables) {
        lf_wide_t m = base + (lf_wide_t)wheel_res;
        if (lf_is_solution(run, (UV)m) && lf_emit(run, m)) return 1;
      }
    }
    if (last) return 0;
    i = 0;
    base += wheel_mod;
    for (j = 0; j < num_tables; j++) {
      table_rem[j] += table_step[j];
      if (table_rem[j] >= periods[j]) table_rem[j] -= periods[j];
    }
  }
}

/* Sieve one window [lo_bound, hi_bound] where all forms are in [2, UV_MAX].
 * *done is set if no solution can lie above hi_bound.  Returns 1 if stopped. */
static int lf_sieve(lf_run_t* run, lf_state_t* state, lf_wide_t lo_bound, lf_wide_t hi_bound,
                    int* done) {
  uint32_t periods[LF_MAX_TABLES];
  const unsigned char* tables[LF_MAX_TABLES];
  double width = (double)(hi_bound - lo_bound) + 1.0;
  UV max_sieve_prime = 0;
  size_t i, num_tables;

  lf_grow_wheel(state, width);
  num_tables = lf_build_tables(state, width, periods, tables);
  lf_build_filter(run, state, lo_bound, (state->num_res > 0) ? width * (double)state->num_res / (double)state->mod : 0.0);
  lf_find_exceptions(run, state, lo_bound, hi_bound);

  for (i = 0; i < state->num_used; i++)
    if (state->seq[i]->prime > max_sieve_prime) max_sieve_prime = state->seq[i]->prime;
  MPUverbose(1, "linear_forms sieve: res=%lu tables=%lu P=%lu\n",
             (unsigned long)state->num_res, (unsigned long)num_tables,
             (unsigned long)max_sieve_prime);

  run->filt_on = 1;
  if (state->num_res > 0
      && lf_scan_wheel(run, state, num_tables, periods, tables, lo_bound, hi_bound))
    { run->filt_on = 0; return 1; }
  run->filt_on = 0;
  while (!run->stopped && run->idx_exc < run->num_exc)
    if (lf_report(run, run->exc[run->idx_exc++]))
      return 1;

  /* If a prime p excludes every m, a solution needs a form value equal to p. */
  if (state->obstruction) {
    *done = 1;
    for (i = 0; i < run->num_forms && *done; i++) {
      lf_wide_t coeff_a = run->forms[i].a, coeff_b = run->forms[i].b;
      lf_wide_t obs_m = (coeff_a > 0)
                      ? lf_fdiv((lf_wide_t)state->obstruction - coeff_b, coeff_a)
                      : lf_fdiv(coeff_b - (lf_wide_t)state->obstruction, -coeff_a);
      if (obs_m > hi_bound) *done = 0;
    }
  } else {
    *done = 0;
  }
  return 0;
}

/* ---- the sieve kept between calls (like the other caches; not with threads) ---- */

#if !defined(USE_ITHREADS) && !defined(MPU_LF_NO_GLOBAL_CACHE)
static lf_state_t* lf_cached = NULL;
static lf_state_t* lf_cache_take(void) {
  lf_state_t* state = lf_cached;
  lf_cached = NULL;
  return state;
}
static void lf_cache_put(lf_state_t* state) {
  lf_state_free(lf_cached);
  lf_cached = state;
}
void sieve_linear_forms_clear_cache(void) {
  lf_state_free(lf_cached);
  lf_cached = NULL;
}
#else
static lf_state_t* lf_cache_take(void) { return NULL; }
static void lf_cache_put(lf_state_t* state) { lf_state_free(state); }
void sieve_linear_forms_clear_cache(void) { }
#endif

static lf_state_t* lf_acquire(lf_state_t** state_ptr, uint32_t num_forms,
                              const mpu_linear_form_t* forms) {
  lf_state_t* state = *state_ptr;
  if (state != NULL
      && (state->num_forms != num_forms || memcmp(state->forms, forms, num_forms * sizeof(*forms)) != 0)) {
    lf_state_free(state);
    state = NULL;
  }
  if (state == NULL) state = lf_state_new(num_forms, forms);
  return *state_ptr = state;
}

/* ---- search ---- */

static int lf_cmp_form(const void* pa, const void* pb) {
  const mpu_linear_form_t *lhs = (const mpu_linear_form_t*)pa;
  const mpu_linear_form_t *rhs = (const mpu_linear_form_t*)pb;
  UV abs_a1 = lf_abs(lhs->a), abs_a2 = lf_abs(rhs->a);
  UV abs_b1 = lf_abs(lhs->b), abs_b2 = lf_abs(rhs->b);
  if (abs_a1 != abs_a2) return (abs_a1 < abs_a2) ? -1 : 1;
  if (abs_b1 != abs_b2) return (abs_b1 < abs_b2) ? -1 : 1;
  if (lhs->a != rhs->a) return (lhs->a < rhs->a) ? -1 : 1;
  if (lhs->b != rhs->b) return (lhs->b < rhs->b) ? -1 : 1;
  return 0;
}

static void lf_search_sieve(lf_run_t* run, lf_state_t* state,
                            lf_wide_t lo_bound, lf_wide_t hi_bound,
                            int incremental, int* done) {
  const lf_wide_t max_span = (lf_wide_t)1 << (BITS_PER_WORD - 1);
  lf_wide_t cur_lo = lo_bound, win_end, span = LF_FIRST_WINDOW;

  *done = 0;
  while (!(*done) && !run->stopped) {
    int final = 0;
    if (incremental) {
      if (hi_bound - cur_lo >= span - 1) {
        win_end = cur_lo + (span - 1);
        if (win_end == hi_bound) final = 1;
      } else {
        win_end = hi_bound;
        final = 1;
      }
      if (span < max_span) span *= 2;
    } else {
      win_end = hi_bound;
      final = 1;
    }
    lf_sieve(run, state, cur_lo, win_end, done);
    if (final) break;
    cur_lo = win_end + 1;
  }
}

/* Search clamped [lo_bound, hi_bound] where every form lies in [2, UV_MAX].
 * *done is set if there can be no solutions above hi_bound. */
static void lf_search(lf_run_t* run, lf_wide_t lo_bound, lf_wide_t hi_bound,
                      uint32_t num_forms, const mpu_linear_form_t* forms,
                      int incremental, lf_state_t** state_ptr, int* done) {
  mpu_linear_form_t* active_forms;
  lf_wide_t cand = 0;
  uint32_t i, num_active = 0;
  int have_cand = 0;

  *done = 0;
  New(0, active_forms, num_forms, mpu_linear_form_t);

  /* A constant must be prime.  If g = gcd(a,b) > 1, a*m+b is prime only when
   * it equals g, which happens for at most one m; every other form is then
   * checked at that m. */
  for (i = 0; i < num_forms; i++) {
    UV gcd_val;
    lf_wide_t q;
    if (forms[i].a == 0) {
      if (!is_prime((UV)forms[i].b)) goto none;
      continue;
    }
    gcd_val = gcd_ui(lf_abs(forms[i].a), lf_abs(forms[i].b));
    if (gcd_val == 1) { active_forms[num_active++] = forms[i];  continue; }
    if (!is_prime(gcd_val)) goto none;
    q = (lf_wide_t)gcd_val - forms[i].b;
    if (q % forms[i].a != 0) goto none;
    q /= forms[i].a;
    if (have_cand && q != cand) goto none;
    cand = q;
    have_cand = 1;
  }

  if (have_cand) {
    *done = (cand <= hi_bound);
    if (cand >= lo_bound && cand <= hi_bound) {
      uint32_t n = 0;
      for (i = 0; i < num_forms; i++)
        if (forms[i].a != 0) active_forms[n++] = forms[i];
      run->num_forms = n;
      run->forms = active_forms;
      if (lf_is_solution(run, (UV)cand)) lf_report(run, cand);
    }
  } else if (num_active == 0) {
    lf_wide_t m;
    for (m = lo_bound; m <= hi_bound; m++)
      if (lf_report(run, m)) break;
  } else {
    uint32_t uniq = 1;
    qsort(active_forms, num_active, sizeof(mpu_linear_form_t), lf_cmp_form);
    for (i = 1; i < num_active; i++)
      if (lf_cmp_form(&active_forms[i], &active_forms[uniq - 1]) != 0)
        active_forms[uniq++] = active_forms[i];
    run->num_forms = num_active = uniq;
    run->forms = active_forms;
    if (hi_bound - lo_bound < LF_TINY_WIDTH) {
      lf_scan(run, lo_bound, hi_bound);
    } else {
      lf_search_sieve(run, lf_acquire(state_ptr, num_active, active_forms),
                      lo_bound, hi_bound, incremental, done);
    }
  }
  Safefree(active_forms);
  return;

none:
  *done = 1;
  Safefree(active_forms);
}

static UV* lf_collect(lf_wide_t lo_bound, lf_wide_t hi_bound, uint32_t num_forms,
                      const mpu_linear_form_t* forms, UV limit, UV* numret, int* status) {
  lf_run_t run;
  lf_state_t* state;
  int trimmed, incremental, done;

  if (numret == NULL || (num_forms > 0 && forms == NULL)) {
    if (numret != NULL) *numret = 0;
    if (status != NULL) *status = MPU_LF_BADARG;
    return NULL;
  }
  lf_run_init(&run, num_forms, limit);
  if (num_forms == 0 || limit == 0 || lo_bound > hi_bound) {
    lf_run_clear_scratch(&run);
    *numret = 0;
    if (status != NULL) *status = MPU_LF_OK;
    return run.list;
  }
  if (!lf_clamp(num_forms, forms, &lo_bound, &hi_bound, &trimmed)) {
    lf_run_clear_scratch(&run);
    if (trimmed) {
      Safefree(run.list);
      *numret = 0;
      if (status != NULL) *status = MPU_LF_OVERFLOW;
      return NULL;
    }
    *numret = 0;
    if (status != NULL) *status = MPU_LF_OK;
    return run.list;
  }
  if (trimmed) {
    Safefree(run.list);
    lf_run_clear_scratch(&run);
    *numret = 0;
    if (status != NULL) *status = MPU_LF_OVERFLOW;
    return NULL;
  }

  incremental = (limit != UV_MAX && (lf_wide_t)limit <= hi_bound - lo_bound);
  state = lf_cache_take();
  lf_search(&run, lo_bound, hi_bound, num_forms, forms, incremental, &state, &done);
  lf_cache_put(state);
  lf_run_clear_scratch(&run);
  *numret = (UV)run.count;
  if (status != NULL) *status = run.stopped ? MPU_LF_STOPPED : MPU_LF_OK;
  return run.list;
}

IV* sieve_linear_forms(IV beg, IV end, uint32_t num_forms, const mpu_linear_form_t* forms,
                       UV limit, UV* numret, int* status) {
  return (IV*)lf_collect(beg, end, num_forms, forms, limit, numret, status);
}

UV* sieve_linear_forms_uv(UV beg, UV end, uint32_t num_forms, const mpu_linear_form_t* forms,
                          UV limit, UV* numret, int* status) {
  return lf_collect(beg, end, num_forms, forms, limit, numret, status);
}

/* Search windows of doubling width so the wheel is sized only as needed. */
int find_first_linear_form_prime(IV start, uint32_t num_forms, const mpu_linear_form_t* forms,
                                 IV* result) {
  lf_run_t run;
  lf_state_t* state;
  lf_wide_t cur_lo = start, cur_hi = (lf_wide_t)IV_MAX;
  int trimmed, rc, done;

  if (result == NULL || (num_forms > 0 && forms == NULL)) return MPU_LF_BADARG;
  if (num_forms == 0) { *result = start;  return MPU_LF_OK; }
  if (!lf_clamp(num_forms, forms, &cur_lo, &cur_hi, &trimmed))
    return trimmed ? MPU_LF_OVERFLOW : MPU_LF_NONE;

  lf_run_init(&run, num_forms, 1);
  state = lf_cache_take();
  lf_search(&run, cur_lo, cur_hi, num_forms, forms, 1, &state, &done);
  lf_cache_put(state);

  if (run.count > 0)                                     { *result = (IV)run.list[0];  rc = MPU_LF_OK; }
  else if (done)                                         { rc = MPU_LF_NONE; }
  else if (trimmed || cur_hi == (lf_wide_t)IV_MAX)       { rc = MPU_LF_OVERFLOW; }
  else                                                   { rc = MPU_LF_NONE; }

  Safefree(run.list);
  lf_run_clear_scratch(&run);
  return rc;
}

#endif /* LF_HAVE_WIDE */