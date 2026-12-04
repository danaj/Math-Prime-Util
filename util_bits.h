#ifndef MPU_UTIL_BITS_H
#define MPU_UTIL_BITS_H

#include "ptypes.h"

/* I think uint32_t is a better return type, but we follow GCC's prototype.
 *
 * log2floor(n) gives the location of the first set bit (starting from left)
 * ctz(n)       gives the number of times n is divisible by 2
 * clz(n)       gives the number of zeros on the left
 */
#if defined(__GNUC__) && 100*__GNUC__ + __GNUC_MINOR >= 304
 #if BITS_PER_WORD == 64
  #define ctz(n)        ((n) ?    __builtin_ctzll(n) : 64)
  #define clz(n)        ((n) ?    __builtin_clzll(n) : 64)
  #define log2floor(n)  ((n) ? 63-__builtin_clzll(n) : 0)
 #else
  #define ctz(n)        ((n) ?    __builtin_ctzl(n) : 32)
  #define clz(n)        ((n) ?    __builtin_clzl(n) : 32)
  #define log2floor(n)  ((n) ? 31-__builtin_clzl(n) : 0)
 #endif

 /* For MSC, we need to use _BitScanForward and _BitScanReverse.  The way to
  * get to them has changed, so we're going to only use them on new systems.
  * The 64-bit intrinsics are unavailable on x86 even with a 64-bit UV.
  * The performance of these functions are not super critical.
  * What is:  popcnt, mulmod, and muladd.
  */
#elif defined(_MSC_VER) && _MSC_VER >= 1400 && !defined(__clang__) && \
      !defined(_WIN32_WCE) && (BITS_PER_WORD == 32 || defined(_M_X64))
 #include <intrin.h>
 static MAYBE_UNUSED int ctz(UV n) {
   unsigned long tz = 0;
   #if BITS_PER_WORD == 64
    if (_BitScanForward64(&tz, n)) return (int)tz; else return 64;
   #else
    if (_BitScanForward(&tz, n))   return (int)tz; else return 32;
   #endif
 }
 static MAYBE_UNUSED int log2floor(UV n) {
   unsigned long lz = 0;
   #if BITS_PER_WORD == 64
    if (_BitScanReverse64(&lz, n)) return (int)lz; else return 0;
   #else
    if (_BitScanReverse(&lz, n))   return (int)lz; else return 0;
   #endif
 }
#else
 /* Index a nonzero mask made of contiguous low ones.  Kim Walisch's
  * n ^ (n-1) transform lets ctz use the same lookup as log2floor. */
 static INLINE int _debruijn_index(UV mask) {
   #if BITS_PER_WORD == 64
    static const unsigned char index[64] = {
        0,47, 1,56,48,27, 2,60, 57,49,41,37,28,16, 3,61, 54,58,35,52,50,42,21,44,
       38,32,29,23,17,11, 4,62, 46,55,26,59,40,36,15,53, 34,51,20,43,31,22,10,45,
       25,39,14,33,19,30, 9,24, 13,18, 8,12, 7, 6, 5,63 };
    return index[(UV)(mask * UVCONST(0x03F79D71B4CB0A89)) >> 58];
   #else
    static const unsigned char index[32] = {
        0, 9, 1,10,13,21, 2,29, 11,14,16,18,22,25, 3,30,
        8,12,20,28,15,17,24, 7, 19,27,23, 6,26, 5, 4,31 };
    return index[(UV)(mask * UVCONST(0x07C4ACDD)) >> 27];
   #endif
 }
 static MAYBE_UNUSED int ctz(UV n) {
   return n ? _debruijn_index(n ^ (n-1)) : BITS_PER_WORD;
 }
 static MAYBE_UNUSED int log2floor(UV n) {
   n |= n >> 1;   n |= n >> 2;   n |= n >> 4;   n |= n >> 8;   n |= n >> 16;
   #if BITS_PER_WORD == 64
    n |= n >> 32;
   #endif
   return _debruijn_index(n | 1);
 }
#endif

#if !defined(clz)
 #define clz(n)  ( (n) ? BITS_PER_WORD-1-log2floor(n) : BITS_PER_WORD )
#endif

/* GCC 3.4 - 4.1 has broken 64-bit popcount.
 * GCC 4.2+ can generate awful code when it doesn't have asm (GCC bug 36041).
 * When the asm is present (e.g. compile with -march=native on a platform that
 * has them, like Nahelem+), then it is almost as fast as manually written asm.
 */
#if defined(__POPCNT__) && defined(__GNUC__) && 100*__GNUC__ + __GNUC_MINOR__ >= 402
 #if BITS_PER_WORD == 64
   #define popcnt(b)  __builtin_popcountll(b)
 #else
   #define popcnt(b)  __builtin_popcount(b)
 #endif
#else
 static MAYBE_UNUSED int popcnt(UV b) {
   b -= (b >> 1) & (UV_MAX/3);                         /* 0x5555... */
   b = (b & (UV_MAX/5)) + ((b >> 2) & (UV_MAX/5));     /* 0x3333... */
   b = (b + (b >> 4)) & (UV_MAX/17);                   /* 0x0f0f... */
   return (UV)(b * (UV_MAX/255)) >> (BITS_PER_WORD-8); /* 0x0101... */
 }
#endif

#endif
