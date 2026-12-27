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
 * itself prime.  Those values are <= max_sieve_prime, so they lie within a
 * short run at either end of the range, which is scanned directly.  Only the
 * middle part is sieved.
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
#define LF_MAX_PRIME         ((UV)1 << 30)
#define LF_TINY_WIDTH        24                              /* Scan directly */
#define LF_MAXSMALL          997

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

typedef struct {
  uint32_t num_forms;
  const mpu_linear_form_t* forms;   /* canonical, ascending: tested last to first */
  UV* vals;                         /* scratch for the form values */
  UV* list;
  size_t count, cap;
  UV limit;
  int stopped;
} lf_run_t;

static void lf_run_init(lf_run_t* run, uint32_t num_forms, UV limit) {
  run->num_forms = 0;  run->forms = NULL;
  run->count = 0;  run->cap = 64;  run->limit = limit;  run->stopped = 0;
  New(0, run->list, run->cap, UV);
  New(0, run->vals, (num_forms > 0) ? num_forms : 1, UV);
}

static int lf_pass1(UV val) {
  if (val <= LF_MAXSMALL) return is_prime(val);
  return (val & 1) && is_euler_plumb_pseudoprime(val);
}

/* Test m.  Store it if every form is prime.  Returns 1 once limit is reached. */
static int lf_check(lf_run_t* run, UV m) {
  uint32_t i;
  for (i = run->num_forms; i-- > 0; ) {
    run->vals[i] = (UV)run->forms[i].a * m + (UV)run->forms[i].b;
    if (!lf_pass1(run->vals[i])) return 0;
  }
  for (i = run->num_forms; i-- > 0; )
    if (run->vals[i] > LF_MAXSMALL && !is_almost_extra_strong_lucas_pseudoprime(run->vals[i], 1))
      return 0;
  if (run->count >= run->cap) { run->cap *= 2;  Renew(run->list, run->cap, UV); }
  run->list[run->count++] = m;
  return run->stopped = (run->count >= run->limit);
}

/* Test every m in [lo, hi].  Returns 1 if stopped. */
static int lf_scan(lf_run_t* run, lf_wide_t lo, lf_wide_t hi) {
  lf_wide_t m;
  for (m = lo; m <= hi; m++)
    if (lf_check(run, (UV)m)) return 1;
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
  size_t num_used;            /* seq[0..num_used-1] sieved the last call */
  UV mod;                     /* Wheel modulus M */
  UV* res;                    /* Sorted admissible residues mod M */
  size_t num_res;
  lf_table_t* tabs;           /* Tables built for the current wheel */
  size_t num_tabs, cap_tabs;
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
  const double work = (state->num_forms >= 8) ? 16.0 + state->num_forms : 15.0;

  while (state->num_res > 0) {
    const lf_prime_t* cand_prime = lf_prime_at(state, state->num_wheel);
    if (cand_prime == NULL) break;
    if (cand_prime->num_res == 0) {              /* Every m is excluded by cand_prime->prime */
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
  UV table_rem[LF_MAX_TABLES], table_step[LF_MAX_TABLES];
  size_t i, j, idx_lo, idx_hi;

  for (j = 0; j < num_tables; j++) {
    table_rem[j] = lf_mod(base, periods[j]);
    table_step[j] = wheel_mod % periods[j];
  }
  for (;;) {
    lf_wide_t rem = hi_bound - base;
    UV base_uv = (UV)base;

    idx_lo = (base < lo_bound) ? lf_lower(res, state->num_res, (UV)(lo_bound - base)) : 0;
    idx_hi = (rem < (lf_wide_t)wheel_mod) ? lf_lower(res, state->num_res, (UV)rem + 1) : state->num_res;
    for (i = idx_lo; i < idx_hi; i++) {
      UV wheel_res = res[i];
      for (j = 0; j < num_tables; j++) {
        UV table_idx = (table_rem[j] + wheel_res) % periods[j];
        if (!((tables[j][table_idx >> 3] >> (table_idx & 7)) & 1)) break;
      }
      if (j == num_tables && lf_check(run, base_uv + wheel_res)) return 1;
    }
    if (rem < (lf_wide_t)wheel_mod) return 0;
    base += wheel_mod;
    for (j = 0; j < num_tables; j++) {
      table_rem[j] += table_step[j];
      if (table_rem[j] >= periods[j]) table_rem[j] -= periods[j];
    }
  }
}

/* Sieve [lo_bound, hi_bound], a range where all forms are in [2, UV_MAX].
 * *done is set if no solution can lie above hi_bound. */
static int lf_sieve(lf_run_t* run, lf_state_t* state, lf_wide_t lo_bound, lf_wide_t hi_bound,
                    int* done) {
  uint32_t periods[LF_MAX_TABLES];
  const unsigned char* tables[LF_MAX_TABLES];
  double width = (double)(hi_bound - lo_bound) + 1.0;
  lf_wide_t low_edge_end = lo_bound - 1, high_edge_start = hi_bound + 1, mid_lo, mid_hi, bound_val;
  UV max_sieve_prime = 0;
  size_t i, num_tables;
  int has_neg = 0;

  lf_grow_wheel(state, width);
  num_tables = lf_build_tables(state, width, periods, tables);
  for (i = 0; i < state->num_used; i++)
    if (state->seq[i]->prime > max_sieve_prime) max_sieve_prime = state->seq[i]->prime;

  /* Only m with some form value <= max_sieve_prime can equal a sieving prime:
   * m <= low_edge_end for increasing forms or m >= high_edge_start for decreasing ones. */
  for (i = 0; i < run->num_forms; i++) {
    lf_wide_t coeff_a = run->forms[i].a, coeff_b = run->forms[i].b;
    if (coeff_a > 0) {
      bound_val = lf_fdiv((lf_wide_t)max_sieve_prime - coeff_b, coeff_a);
      if (bound_val > low_edge_end) low_edge_end = bound_val;
    } else {
      bound_val = lf_cdiv(coeff_b - (lf_wide_t)max_sieve_prime, -coeff_a);
      if (bound_val < high_edge_start) high_edge_start = bound_val;
      has_neg = 1;
    }
  }
  MPUverbose(1, "linear_forms sieve: res=%lu tables=%lu P=%lu\n",
             (unsigned long)state->num_res, (unsigned long)num_tables,
             (unsigned long)max_sieve_prime);
  *done = (state->num_res == 0 && low_edge_end <= hi_bound && !has_neg);

  if (low_edge_end >= lo_bound
      && lf_scan(run, lo_bound, (low_edge_end < hi_bound) ? low_edge_end : hi_bound)) return 1;
  mid_lo = (low_edge_end + 1 > lo_bound) ? low_edge_end + 1 : lo_bound;
  mid_hi = (high_edge_start - 1 < hi_bound) ? high_edge_start - 1 : hi_bound;
  if (state->num_res > 0 && mid_lo <= mid_hi
      && lf_scan_wheel(run, state, num_tables, periods, tables, mid_lo, mid_hi)) return 1;
  if (high_edge_start < mid_lo) high_edge_start = mid_lo;
  if (high_edge_start <= hi_bound && lf_scan(run, high_edge_start, hi_bound)) return 1;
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

/* Add to `run` the solutions in [lo_bound, hi_bound].  *done is set if there
 * can be no solutions above hi_bound (so a search for the first one can stop). */
static int lf_search(lf_run_t* run, lf_wide_t lo_bound, lf_wide_t hi_bound, uint32_t num_forms,
                     const mpu_linear_form_t* forms, lf_state_t** state_ptr, int* done) {
  mpu_linear_form_t* active_forms;
  lf_wide_t cand = 0;
  uint32_t i, num_active = 0;
  int trimmed, have_cand = 0, rc = MPU_LF_OK;

  *done = 0;
  if (num_forms == 0 || run->limit == 0 || lo_bound > hi_bound) return MPU_LF_OK;
  if (!lf_clamp(num_forms, forms, &lo_bound, &hi_bound, &trimmed)) {
    if (trimmed) return MPU_LF_OVERFLOW;
    *done = 1;
    return MPU_LF_OK;
  }
  if (trimmed) return MPU_LF_OVERFLOW;

  /* A constant must be prime.  If g = gcd(a,b) > 1, a*m+b is prime only when
   * it equals g, which happens for at most one m; every other form is then
   * checked at that m. */
  New(0, active_forms, num_forms, mpu_linear_form_t);
  for (i = 0; i < num_forms && !have_cand; i++) {
    UV gcd_val;
    if (forms[i].a == 0) {
      if (!is_prime((UV)forms[i].b)) goto none;
      continue;
    }
    gcd_val = gcd_ui(lf_abs(forms[i].a), lf_abs(forms[i].b));
    if (gcd_val == 1) { active_forms[num_active++] = forms[i];  continue; }
    cand = (lf_wide_t)gcd_val - forms[i].b;
    if (!is_prime(gcd_val) || cand % forms[i].a != 0) goto none;
    cand /= forms[i].a;
    have_cand = 1;
  }

  run->num_forms = num_forms;
  run->forms = forms;
  if (have_cand) {
    *done = (cand <= hi_bound);
    if (cand >= lo_bound && cand <= hi_bound) lf_check(run, (UV)cand);
  } else if (num_active == 0) {
    lf_scan(run, lo_bound, hi_bound);           /* Only prime constants */
  } else {
    uint32_t uniq = 1;
    qsort(active_forms, num_active, sizeof(mpu_linear_form_t), lf_cmp_form);
    for (i = 1; i < num_active; i++)
      if (lf_cmp_form(&active_forms[i], &active_forms[uniq - 1]) != 0)
        active_forms[uniq++] = active_forms[i];
    run->num_forms = num_active = uniq;
    run->forms = active_forms;
    if (hi_bound - lo_bound < LF_TINY_WIDTH)
      lf_scan(run, lo_bound, hi_bound);
    else
      lf_sieve(run, lf_acquire(state_ptr, num_active, active_forms), lo_bound, hi_bound, done);
  }
  Safefree(active_forms);
  return rc;

none:
  *done = 1;
  Safefree(active_forms);
  return rc;
}

static UV* lf_collect(lf_wide_t lo_bound, lf_wide_t hi_bound, uint32_t num_forms,
                      const mpu_linear_form_t* forms, UV limit, UV* numret, int* status) {
  lf_run_t run;
  lf_state_t* state;
  int rc, done;

  if (numret == NULL || (num_forms > 0 && forms == NULL)) {
    if (numret != NULL) *numret = 0;
    if (status != NULL) *status = MPU_LF_BADARG;
    return NULL;
  }
  lf_run_init(&run, num_forms, limit);
  state = lf_cache_take();
  rc = lf_search(&run, lo_bound, hi_bound, num_forms, forms, &state, &done);
  lf_cache_put(state);
  Safefree(run.vals);
  if (rc < 0) {
    Safefree(run.list);
    *numret = 0;
    if (status != NULL) *status = rc;
    return NULL;
  }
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

/* Search windows of doubling width so the wheel is reused. */
int find_first_linear_form_prime(IV start, uint32_t num_forms, const mpu_linear_form_t* forms,
                                 IV* result) {
  const lf_wide_t max_span = (lf_wide_t)1 << (BITS_PER_WORD - 2);
  lf_run_t run;
  lf_state_t* state;
  lf_wide_t cur_lo = start, cur_hi = (lf_wide_t)IV_MAX, max_end, win_end, span = 1023;
  int trimmed, rc, done;

  if (result == NULL || (num_forms > 0 && forms == NULL)) return MPU_LF_BADARG;
  if (num_forms == 0) { *result = start;  return MPU_LF_OK; }
  if (!lf_clamp(num_forms, forms, &cur_lo, &cur_hi, &trimmed))
    return trimmed ? MPU_LF_OVERFLOW : MPU_LF_NONE;
  max_end = cur_hi;

  lf_run_init(&run, num_forms, 1);
  state = lf_cache_take();
  for (;;) {
    win_end = (max_end - cur_lo > span) ? cur_lo + span : max_end;
    rc = lf_search(&run, cur_lo, win_end, num_forms, forms, &state, &done);
    if (rc < 0) break;
    if (run.count > 0)    { *result = (IV)run.list[0];  rc = MPU_LF_OK;  break; }
    if (done)             { rc = MPU_LF_NONE;  break; }
    if (win_end == max_end) {
      rc = (trimmed || max_end == (lf_wide_t)IV_MAX) ? MPU_LF_OVERFLOW : MPU_LF_NONE;
      break;
    }
    cur_lo = win_end + 1;
    if (span < max_span) span = 2 * span + 1;
  }
  lf_cache_put(state);
  Safefree(run.list);
  Safefree(run.vals);
  return rc;
}

#endif /* LF_HAVE_WIDE */
