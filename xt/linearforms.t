#!/usr/bin/env perl
use strict;
use warnings;

use Test::More;
use Math::Prime::Util qw/sieve_linear_forms
                         is_prime is_prob_prime
                         addint subint mulint muladdint powint cmpint
                         vecprod/;
require Math::Prime::Util::PP;

sub strs { [ map { "$_" } @_ ] }

sub brute_small {
  my($lo,$hi,$forms) = @_;

  # Compute with the PP algorithm
  return [Math::Prime::Util::PP::sieve_linear_forms($lo, $hi, $forms)];

  # Brute-force (slow)
  my @out;
  M: for my $m ($lo .. $hi) {
    for my $f (@$forms) {
      next M unless is_prime($f->[0]*$m + $f->[1]);
    }
    push @out, $m;
  }
  return \@out;
}

# Least m >= 1 such that all linear forms are prime (doubles search range).
sub find_first {
  my($forms) = @_;
  my($lo,$hi) = (1, 1 << 10);
  while (1) {
    my @sol = sieve_linear_forms($lo, $hi, $forms, 1);
    return $sol[0] if @sol;
    ($lo,$hi) = (addint($hi, 1), mulint(2, $hi));
  }
}

# Least k >= 1 such that (multiple*r)*k + alpha is prime for all r = 1..n.
sub f {
  my($n, $multiple, $alpha) = @_;
  $multiple = 1 unless defined $multiple;
  $alpha    = 1 unless defined $alpha;
  return find_first([map { [mulint($multiple, $_), $alpha] } 1 .. $n]);
}

# True iff a*m + b is prime for every [a, b] in $forms.
sub is_solution {
  my($m, $forms) = @_;
  my @vals;
  for my $form (@$forms) {
    my $v = muladdint($form->[0], $m, $form->[1]);
    return 0 if !is_prob_prime($v);
    push @vals, $v;
  }
  for my $v (@vals) {
    return 0 if !is_prime($v);
  }
  return 1;
}

# Arbitrary-precision reference brute-force implementation.
sub brute {
  my($lo, $hi, $forms) = @_;
  my @forms = map { [addint($_->[0], 0), addint($_->[1], 0)] } @$forms;
  my($m, $end, @sol) = (addint($lo, 0), addint($hi, 0));
  while (cmpint($m, $end) <= 0) {
    push @sol, "$m" if is_solution($m, \@forms);
    $m = addint($m, 1);
  }
  return \@sol;
}

# Least Chernick's universal Carmichael number with n prime factors.
sub chernick_carmichael {
  my($n) = @_;
  my $v       = $n > 4 ? $n - 4 : 0; # 2^v | m: substitute m = 2^v * m'
  my $scale   = powint(2, $v);
  my $forms   = [map { [mulint($_, $scale), 1] }
                 (6, 12, map { mulint(9, powint(2, $_)) } 1 .. $n - 2)];
  my $m_prime = find_first($forms);
  return vecprod(map { addint(mulint($_->[0], $m_prime), 1) } @$forms);
}


is_deeply( [sieve_linear_forms(1,100,[[1,1],[2,1]])],
           [1,2,6,18,30,36,78,96], "m+1, 2m+1" );
is_deeply( [sieve_linear_forms(1,1000,[[3,1],[1,1],[2,1]],3)],
           [2,6,36], "limit, forms in any order" );
is( scalar sieve_linear_forms(1,1000,[[1,1],[2,1],[3,1]]), 10, "scalar context" );
is_deeply( [sieve_linear_forms(1,1000,[[1,1]],0)], [], "limit 0" );
is_deeply( [sieve_linear_forms(1,20,[[1,1]],2)], [1,2], "limit smaller than count" );
is( scalar(() = sieve_linear_forms(1,100,[[1,0]],undef)), 25, "undef limit" );
is_deeply( [sieve_linear_forms(10,5,[[1,0]])], [], "reversed range" );

# Basic linear polynomials & prime constellations
is_deeply( [sieve_linear_forms(1, 41, [[1, 41]])],
           [2, 6, 12, 18, 20, 26, 30, 32, 38], "m+41" );
is_deeply( [sieve_linear_forms(1, 50, [[1, 1]])],
           [1, 2, 4, 6, 10, 12, 16, 18, 22, 28, 30, 36, 40, 42, 46], "m+1" );
is_deeply( [sieve_linear_forms(1, 1000, [[1, 1], [2, 1], [3, 1]])],
           [2, 6, 36, 210, 270, 306, 330, 336, 600, 726], "km+1, k=1..3" );
is_deeply( [sieve_linear_forms(1, 10000, [[1, 1], [2, 1], [3, 1], [4, 1]])],
           [330, 1530, 3060, 4260, 4950, 6840], "km+1, k=1..4" );
is_deeply( [sieve_linear_forms(1, 12000, [[1, 1], [2, 1], [3, 1], [4, 1], [5, 1]])],
           [10830], "km+1, k=1..5" );
is_deeply( [sieve_linear_forms(9538620, 9993270, [[1, 1], [2, 1], [3, 1], [4, 1], [5, 1]])],
           [9538620, 9780870, 9783060, 9993270], "km+1, k=1..5 exact endpoints" );
is_deeply( [sieve_linear_forms(9538620 + 1, 9993270, [[1, 1], [2, 1], [3, 1], [4, 1], [5, 1]])],
           [9780870, 9783060, 9993270], "km+1, k=1..5 excluding lower endpoint" );
is_deeply( [sieve_linear_forms(1, 1000, [[1, -1], [2, -1], [3, -1]])],
           [4, 6, 24, 30, 84, 90, 174, 234, 240, 294, 420, 660, 954], "km-1, k=1..3" );
is_deeply( [sieve_linear_forms(1, 10000, [[1, -1], [2, -1], [3, -1], [4, -1]])],
           [6, 90, 1410, 1890], "km-1, k=1..4" );
is_deeply( [sieve_linear_forms(1, 500, [[2, -1], [4, -1], [6, -1]])],
           [2, 3, 12, 15, 42, 45, 87, 117, 120, 147, 210, 330, 477], "2km-1, k=1..3" );
is_deeply( [sieve_linear_forms(1, 500, [[2, 1], [4, 3], [8, 7]])],
           [2, 5, 20, 44, 89, 179, 254, 359], "2m+1, 4m+3, 8m+7" );
is_deeply( [sieve_linear_forms(1, 500, [[2, -1], [4, -1], [8, -1]])],
           [3, 6, 21, 45, 90, 180, 255, 360], "2m-1, 4m-1, 8m-1" );
is_deeply( [sieve_linear_forms(1, 500, [[2, -1], [4, -1], [8, -1], [16, -1]])],
           [3, 45, 90, 180, 255], "2m-1, 4m-1, 8m-1, 16m-1" );
is_deeply( [sieve_linear_forms(1, 500, [[17, 1], [23, 5]])],
           [18, 24, 66, 126, 186, 216, 378, 384, 426], "17m+1, 23m+5" );
is_deeply( [sieve_linear_forms(1, 500, [[17, 4], [15, -8], [19, 2]])],
           [5, 9, 11, 65, 75, 105, 125, 159, 191, 221, 231, 291, 341, 369, 419, 461, 471, 479],
           "17m+4, 15m-8, 19m+2" );
is_deeply( [sieve_linear_forms(1, 500, [[17, 4], [15, +8], [19, 2]])],
           [5, 11, 45, 65, 105, 159, 161, 189, 221, 275, 291, 299, 431, 479],
           "17m+4, 15m+8, 19m+2" );

is_deeply( [sieve_linear_forms('-100000000000000000',20,[[1,0],[1,2]])],
           [3,5,11,17], "huge negative start" );
is_deeply( [sieve_linear_forms(1_000_000, 1_000_010, [[1, -1_000_000]])],
           [1_000_002, 1_000_003, 1_000_005, 1_000_007], "large negative offset" );
is_deeply( [sieve_linear_forms(-20,20,[[-1,0]])],
           [-19,-17,-13,-11,-7,-5,-3,-2], "negative a" );
is_deeply( [sieve_linear_forms(-5,5,[[2,4],[1,2]])], [], "gcd(a,b) > 1 with no solutions" );
is_deeply( [sieve_linear_forms(-5,5,[[2,4],[1,3]])], [-1], "gcd(a,b) > 1" );
is_deeply( [sieve_linear_forms(1,100,[[1,0],[1,2],[1,-2]])], [5],
           "inadmissible with one solution" );
is_deeply( [sieve_linear_forms(600,603,[[0,2]])], [600..603], "constant prime" );
is_deeply( [sieve_linear_forms(600,603,[[0,4]])], [], "constant composite" );

# Wheel exceptions, interval endpoints, order invariance, and signed ranges.
is_deeply( [sieve_linear_forms(1,100,[[1,0],[1,1]])], [2], "sieve-prime exception" );
is_deeply( [sieve_linear_forms(2,11,[[1,0],[1,1]])], [2],
           "sieve-prime exception at exact lower bound" );
is_deeply( [sieve_linear_forms(11,17,[[1,0],[1,2]])],
           [11,17], "exact endpoints in tiny range" );
is_deeply( [sieve_linear_forms(11,107,[[1,0],[1,2]])],
           [11,17,29,41,59,71,101,107], "exact endpoints in sieved range" );
is_deeply( [sieve_linear_forms(1,100,[[1,0],[1,1],[1,2]])], [],
           "immediate wheel collapse when S_3 is empty" );
is_deeply( [sieve_linear_forms(6,500,[[1,0],[1,6],[1,12],[1,18],[1,24]])], [],
           "immediate wheel collapse when S_5 is empty" );
my $forms = [[3,1],[1,1],[2,1]];
is_deeply( [sieve_linear_forms(1,1000,$forms)],
           [sieve_linear_forms(1,1000,[[1,1],[2,1],[3,1]])], "form permutation" );
my $negative_forms = [[-1,0],[-2,-1]];
is_deeply( [sieve_linear_forms(-300,-1,$negative_forms)],
           brute_small(-300,-1,$negative_forms), "negative range and coefficients" );
is_deeply( strs(sieve_linear_forms(1,100,[[1,0],[1,2],[1,6]])),
           brute(1,100,[[1,0],[1,2],[1,6]]), "brute cross-check: m, m+2, m+6" );
is_deeply( strs(sieve_linear_forms(-50,50,[[-3,7],[2,-1],[5,4]])),
           brute(-50,50,[[-3,7],[2,-1],[5,4]]), "brute cross-check: signed mixed forms" );
is_deeply( strs(sieve_linear_forms(1,100,[[-1,50],[1,10]])),
           brute(1,100,[[-1,50],[1,10]]), "form crossing zero inside interval" );
my $chain = [[1,0],[2,1],[4,3],[8,7],[16,15]];
is_deeply( [sieve_linear_forms(1,2000,$chain)],
           brute_small(1,2000,$chain), "Cunningham chain" );
is( find_first([[1,0],[2,1],[4,3],[8,7],[16,15],[32,31]]), 89,
    "least Cunningham chain of 1st kind of length 6" );
is( find_first([[1,0],[2,-1],[4,-3],[8,-7],[16,-15]]), 1531,
    "least Cunningham chain of 2nd kind of length 5" );
my $quad = [[1,-6],[1,-2],[1,2],[1,6]];
is_deeply( [sieve_linear_forms(10,5000,$quad)],
           brute_small(10,5000,$quad), "symmetric prime quadruplets" );
my $sext = [[1,-8],[1,-6],[1,-2],[1,2],[1,6],[1,8]];
is_deeply( strs(sieve_linear_forms(10,10000,$sext)),
           brute(10,10000,$sext), "symmetric prime sextuplets" );

{ # OEIS A088250, A088651, A372238
  my @tests = ( [ 1, 1, [1,1,2,330,10830,25410,512820,512820]],
                [ 1,-1, [3,3,4,6,6,154770,2894220,2894220]],
                [ 9, 1, [2,2,4,170,9860,23450,56980,56980]] );
  for my $t (@tests) {
    my($mult, $b, $exp) = @$t;
    my @got = map { sieve_linear_forms(0, 2*$exp->[$_-1], [map { [$mult*$_,$b] } 1..$_], 1) }
              1 .. @$exp;
    is_deeply( \@got, $exp, "least m with $mult*i*m+($b) prime for i=1..n" );
  }
}

# Additional OEIS / doubling-search sequence checks
is_deeply( [map { f($_, 2, -1) } 1 .. 8],
           [2, 2, 2, 3, 3, 77385, 1447110, 1447110], "OEIS A124492" );
is_deeply( [map { f($_, 2, +1) } 1 .. 8],
           [1, 1, 1, 165, 5415, 12705, 256410, 256410], "OEIS A071576" );
is_deeply( [map { f($_, $_, +1) } 1 .. 8],
           [1, 1, 2, 765, 2166, 4235, 73260, 2780085], "least k: i^2*k+1 prime for i=1..n" );
is_deeply( [map { f($_, $_, -1) } 1 .. 8],
           [3, 2, 2, 3225, 18, 25795, 413460, 7505190], "least k: i^2*k-1 prime for i=1..n" );
is_deeply( [map { f($_, $_, -13) } 1 .. 6],
           [15, 8, 6, 15, 24, 2800], "least k: i^2*k-13 prime for i=1..n" );
is_deeply( [map { f($_, $_, +13) } 1 .. 6],
           [4, 12, 10, 90, 18, 40705], "least k: i^2*k+13 prime for i=1..n" );
is_deeply( [map { f($_, $_, -23) } 1 .. 6],
           [25, 13, 10, 255, 6, 5], "least k: i^2*k-23 prime for i=1..n" );
is_deeply( [map { f($_, $_, +23) } 1 .. 6],
           [6, 9, 10, 60, 48, 13300], "least k: i^2*k+23 prime for i=1..n" );
is_deeply( [map { f($_, 1, +23) } 1 .. 6],
           [6, 18, 30, 210, 240, 79800], "least k: i*k+23 prime for i=1..n" );
is_deeply( [map { f($_, 1, -23) } 1 .. 8],
           [25, 26, 30, 30, 30, 30, 142380, 1319010], "least k: i*k-23 prime for i=1..n" );
is_deeply( [map { f($_, 1, +101) } 1 .. 6],
           [2, 6, 96, 180, 3990, 1683990], "least k: i*k+101 prime for i=1..n" );
is_deeply( [map { f($_, 1, -101) } 1 .. 6],
           [103, 104, 104, 240, 3630, 78540], "least k: i*k-101 prime for i=1..n" );
is_deeply( [sieve_linear_forms(1, 1_000, [[2, 1], [4, 1], [6, 1]])],
           [1, 3, 18, 105, 135, 153, 165, 168, 300, 363, 585, 618, 648, 765, 828],
           "OEIS A124408" );
is_deeply( [sieve_linear_forms(1, 10_000, [[2, 1], [4, 1], [6, 1], [8, 1]])],
           [165, 765, 1530, 2130, 2475, 3420, 5415, 7695, 9060],
           "OEIS A124409" );
is_deeply( [sieve_linear_forms(1, 100_000, [[2, 1], [4, 1], [6, 1], [8, 1], [10, 1]])],
           [5415, 12705, 13020, 44370, 82950, 98280],
           "OEIS A124410" );
is_deeply( [sieve_linear_forms(1, 1_000_000, [[2, 1], [4, 1], [6, 1], [8, 1], [10, 1], [12, 1]])],
           [12705, 13020, 105525, 256410, 966840],
           "OEIS A124411" );

is_deeply( [sieve_linear_forms(4, 1000, [[1,0],[1,2],[1,4]], 1)], [], "inadmissible: none" );
is_deeply( [sieve_linear_forms(2, 1000, [[1,0],[1,2],[1,4]], 1)], [3], "inadmissible: last one" );
is_deeply( [sieve_linear_forms(0, 1000,[[1,0],[-1,0]], 1)], [], "opposing signs: none" );
is_deeply( [sieve_linear_forms(0, 1000, [[1,0],[0,9]], 1)], [], "constant composite: none" );
is_deeply( [sieve_linear_forms(1, 1000, [[1009,1009]], 1)], [], "composite gcd: none" );
is_deeply( [sieve_linear_forms(-1000, 1000, [[1,0]], 1)], [2], "negative start" );

# Above 2^64: compare with is_prime directly
{
  my $lo = powint(10,25);
  my $hi = addint($lo, 3000);
  my @exp = grep { is_prime($_) && is_prime(addint($_,2)) }
            map { addint($lo,$_) } 0 .. 3000;
  is_deeply( strs(sieve_linear_forms($lo,$hi,[[1,0],[1,2]])), strs(@exp),
             "twin primes above 2^64" );
}

# Native m whose form values exceed 2^64
{
  my $a = powint(10,18);
  my @exp = grep { is_prime(addint(mulint($a,$_),1)) } 1 .. 500;
  is_deeply( strs(sieve_linear_forms(1,500,[[$a,1]])), strs(@exp),
             "form values above 2^64" );
}

# Multi-precision offsets (a*m + b > 2^64, then m > 2^64) and negative bounds
{
  my $T1 = [[6, "340282366920938463463374607431768211457"],
            [12, "340282366920938463463374607431768211457"]];
  my $T2 = [[1, 1], [2, 1], [6, 1], [8, 1]];
  my $T3 = [[2, "1000000000000000000000000000057"], [4, 1], [6, 5]];
  my $T4 = [map { [mulint($_, "1000000007"), 1] } 1 .. 4];
  my $A  = "1000000000000000000000000000000";
  my $B  = addint($A, 3000);
  my $E  = "18446744073709551616"; # 2^64

  is_deeply( strs(sieve_linear_forms(1, 2000, $T1)),
             brute(1, 2000, $T1), "multi-precision offset > 2^128" );
  is_deeply( strs(sieve_linear_forms(1, 5000, $T4)),
             brute(1, 5000, $T4), "multi-precision scaled forms" );
  is_deeply( strs(sieve_linear_forms($A, $B, [[1, 1], [1, 3]])),
             brute($A, $B, [[1, 1], [1, 3]]), "twin-like forms at 10^30" );
  is_deeply( strs(sieve_linear_forms($A, $B, $T2)),
             brute($A, $B, $T2), "4-form scan at 10^30" );
  is_deeply( strs(sieve_linear_forms($E, addint($E, 2000), $T3)),
             brute($E, addint($E, 2000), $T3), "mixed large offset at 2^64" );
  is_deeply( strs(sieve_linear_forms('-1000000000000000000500', '-1000000000000000000000', [[-1, 0], [-1, 2]])),
             brute('-1000000000000000000500', '-1000000000000000000000', [[-1, 0], [-1, 2]]),
             "large negative multi-precision bounds" );
}

# Deep wheel & bit-table cascade (10-16 forms) and Chernick Carmichael numbers
is( f(10, 1, 1), '434491727670', "OEIS A088250(10)" );
is( f(11, 1, 1), '1893245380950', "OEIS A088250(11)" );
is_deeply(
  strs(sieve_linear_forms('340282366920938463463374607431768211457',
                          '340282366920938463463374607431768221456',
                          [[1, 0], [1, 2]])),
  ['340282366920938463463374607431768213887',
   '340282366920938463463374607431768214757'],
  "twin primes above 2^128"
);
is_deeply(
  [sieve_linear_forms(1, 10_000, [[1, 0], [1, '340282366920938463463374607431768211456']])],
  [421, 463, 757, 1783, 3301, 3907, 4201, 5647, 6067, 6337, 7933, 7963, 9547],
  "native m with 2^128 offset"
);
is_deeply(
  strs(sieve_linear_forms(subint('78977932125503', 1_000_000),
                          addint('78977932125503', 1_000_000),
                          [[1, 0], map { [1, 4 * $_ * ($_ + 1)] } 1 .. 14])),
  ['78977932125503'],
  "15-form deep wheel"
);
is_deeply(
  strs(sieve_linear_forms('10000000000000000000',
                          '10000000000000001000',
                          [[1, 0], map { [1, 4 * $_ * ($_ + 1)] } 1 .. 15])),
  [],
  "16-form deep wheel with no solutions"
);
is_deeply( strs(map { chernick_carmichael($_) } 3 .. 5),
           ['1729', '63973', '26641259752490421121'],
           "least Chernick Carmichael numbers (n = 3..5)" );

# Two-limb radix-2^48 ('pair') wheel expansion on 64-bit Perl (32-bit wheel on 32-bit Perl)
{
  my $primorial_19 = 9699690; # 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19
  my $pair_forms   = [[1, 0], map { [1, $primorial_19 * $_] } 1 .. 20];
  my $A            = '10000000000000000000000'; # 10^22
  my $B            = addint($A, 2000);
  is_deeply( strs(sieve_linear_forms($A, $B, $pair_forms)),
             brute($A, $B, $pair_forms), "multi-precision 21-form scan" );
}

ok( !eval { sieve_linear_forms(1,10,[]); 1 }, "empty form list croaks" );
ok( !eval { sieve_linear_forms(1,10,[[1]]); 1 }, "malformed form croaks" );
ok( !eval { sieve_linear_forms(1,10,5); 1 }, "non-arrayref croaks" );
ok( !eval { sieve_linear_forms(1,10,[[1,0]],-1); 1 }, "negative limit croaks" );

done_testing();
