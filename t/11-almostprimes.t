#!/usr/bin/env perl
use strict;
use warnings;

use Test::More;
use Math::Prime::Util qw/almost_primes
                         almost_prime_count almost_prime_count_approx
                         almost_prime_count_lower almost_prime_count_upper
                         nth_almost_prime nth_almost_prime_approx
                         nth_almost_prime_lower nth_almost_prime_upper
                         addint subint mulint divint powint cmpint
                        /;

my $extra = defined $ENV{EXTENDED_TESTING} && $ENV{EXTENDED_TESTING};
my $usexs = Math::Prime::Util::prime_get_config->{'xs'};
my $use64 = ~0 > 4294967295;

plan tests =>   1   # generating
              + 1   # counting
              + 1   # nth
              + 1   # limits
              + 1;  # approx

subtest 'generate almost primes', sub {

  is_deeply([map{almost_primes(0,$_)}0,1,100000],[[],[1],[1]],"almost_primes(0,n)");

  my @small_kaps = (
    [1],
    [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113],
    [4,6,9,10,14,15,21,22,25,26,33,34,35,38,39,46,49,51,55,57,58,62,65,69,74,77,82,85,86,87],
    [8,12,18,20,27,28,30,42,44,45,50,52,63,66,68,70,75,76,78,92,98,99,102,105,110,114,116,117,124,125],
    [16,24,36,40,54,56,60,81,84,88,90,100,104,126,132,135,136,140,150,152,156,184,189,196,198,204,210,220,225,228],
    [32,48,72,80,108,112,120,162,168,176,180,200,208,243,252,264,270,272,280,300,304,312,368,378,392,396,405,408,420,440],
  );

  for my $k (0..5) {
    my $kap = $small_kaps[$k];
    is_deeply(almost_primes($k,$kap->[-1]), $kap, "small $k-almost-primes");
  }

  my @res = ( [ 8,3,qw/06 14 22 23 31 36 45/],
              [ 8,4,qw/05 10 11 12 18 24 25 28 29 30 33 38 43 46 47/],
              [ 8,5,qw/02 21 50/],
              [13,3,qw/01 09 13 14 21 22 27 31 33 36 39 42 43/],
              [13,4,qw/03 04 07 11 17 28 29 38 45/],
              [13,5,qw/02 05 06 10 18 20 23 26 30 34 46 50/], );
  for my $rdata (@res) {
    my($E,$k,@suffix) = @$rdata;
    next unless $extra || $E == (~0 > 1e13 ? 13 : 8);
    my $prefix = '1' . '0' x ($E-2);
    my $got = almost_primes($k, $prefix.'00', $prefix.'50');
    my $exp = [map { $prefix.$_ } @suffix];
    is_deeply($got, $exp, "almost_primes($k, 10^$E + 0, 10^$E + 50)");
  }
};


###### Test almost_prime_count
subtest 'counting almost primes', sub {
  my @counts_at_1e6 = (1,78498,210035,250853,198062,124465,68963,35585,17572,8491,4016,1878,865,400,179,79,35,14,7,2,0);
  is_deeply([map { almost_prime_count($_, 1e6) } 0..20], \@counts_at_1e6, "k-almost prime counts at 1000000 for k=1..20");
  is_deeply([map { almost_prime_count($_, 0) } 0..20], [(0) x 21],
            "all almost-prime counts are zero at n=0");

  is(almost_prime_count(17,1e9), 38537, "There are 38537 17-almost-primes <= 1,000,000,000");

  is_deeply([map{almost_prime_count($_,206)}1..10],[46,67,48,26,12,4,2,0,0,0],"almost_prime_count_approx n=206, k 1..10");

  is(almost_prime_count(10,1024),1,"almost_prime_count(10,1024) = 1");

  is_deeply([map { almost_prime_count($_->[0], $_->[1]) } ([3,8], [2,4], [1,2])],
            [1,1,1], "almost_prime_count handles reduced k=0 cases");

  for my $sub (qw/almost_prime_count almost_prime_count_approx almost_prime_count_lower almost_prime_count_upper/) {
    eval { no strict 'refs'; &{$sub}(-2, 100); };
    like($@, qr/non-negative integer/, "$sub rejects negative k");
  }
};

###### Test nth_almost_prime
subtest 'nth almost prime', sub {
  is(nth_almost_prime(1,2), 3, "2nd 1-almost-prime is 3");
  is(nth_almost_prime(2,34), 95, "34th 2-almost-prime is 94");
  is(nth_almost_prime(3,456), 1802, "456th 3-almost-prime is 1802");

  is(nth_almost_prime(2,4), 10, "4th 2-almost-prime is 10");
  is(nth_almost_prime(3,4), 20, "4th 3-almost-prime is 20");
  is(nth_almost_prime(4,4), 40, "4th 4-almost-prime is 40");

  # Include long gaps before and after the initial estimate.
  for my $ref ([3,4830,18854], [4,5678,31382], [5,2996,28976],
               [5,67890,558246], [6,10000,162712], [7,8650,268500],
               [12,10000,9108000], [24,5555,"21678243840"]) {
    my($k,$i,$x) = @$ref;
    is("".nth_almost_prime($k,$i), "$x", "exact $i-th $k-almost-prime");
    ok(nth_almost_prime_lower($k,$i) <= $x && nth_almost_prime_upper($k,$i) >= $x,
       "nth bounds enclose $i-th $k-almost-prime");
  }

  is("".nth_almost_prime(100,3), "2852213850513516153367582212096", "nth_almost_prime with k=100 n=3");

  for my $sub (qw/nth_almost_prime nth_almost_prime_approx nth_almost_prime_lower nth_almost_prime_upper/) {
    eval { no strict 'refs'; &{$sub}(-2, 5); };
    like($@, qr/non-negative integer/, "$sub rejects negative k");
  }
};

###### Test limits
subtest 'limits', sub {
  is( cmp_kap(3,59643,234618), 234618, "3-almost prime limits for 59643" );
  is( cmp_kap(32,12,"26843545600"), "26843545600", "32-almost prime limits for 12" );

  my @small_semiprime_counts = map { almost_prime_count(2,$_) } 0 .. 255;
  is_deeply([map { almost_prime_count_lower(2,$_) } 0 .. 255],
            \@small_semiprime_counts, "small 2-almost-prime lower bounds are exact");
  is_deeply([map { almost_prime_count_upper(2,$_) } 0 .. 255],
            \@small_semiprime_counts, "small 2-almost-prime upper bounds are exact");

  # Counts from xt/almost-primes-big.pl, beyond the native tables.
  for my $ref ([41,65,137840687], [43,75,"44841770229"], [40,80,"13897815765484"]) {
    my($k,$e,$c) = @$ref;
    my $n = powint(2,$e);
    my $lo = almost_prime_count_lower($k,$n);
    my $hi = almost_prime_count_upper($k,$n);
    ok($lo <= $c && $hi >= $c, "bounds for k=$k at 2^$e");
    ok($lo >= 0.95*$c && $hi <= 1.05*$c, "bounds within 5% for k=$k at 2^$e");
    ok(nth_almost_prime_lower($k,$c) <= $n && nth_almost_prime_upper($k,addint($c,1)) > $n,
       "nth bounds on either side of 2^$e for k=$k");
  }

  # Inverting a count bound used to convert large indices to scientific
  # notation.  Check the inequalities at the returned endpoints.
  for my $e (22, $extra ? (400) : ()) {
    my $i = powint(10,$e);
    my $lo = nth_almost_prime_lower(12,$i);
    my $hi = nth_almost_prime_upper(12,$i);
    ok($lo <= $hi && almost_prime_count_upper(12,subint($lo,1)) < $i &&
       almost_prime_count_lower(12,$hi) >= $i, "inverting count bounds at index 10^$e");
  }
  if ($extra) {
    # Each integer from 1 through n occurs in exactly one class.
    my $n = powint(2,200);
    my($lo,$hi) = (0,0);
    for my $k (0..200) {
      $lo = addint($lo,almost_prime_count_lower($k,$n));
      $hi = addint($hi,almost_prime_count_upper($k,$n));
    }
    ok($lo <= $n && $n <= $hi, "bounds enclose the sum of all counts at 2^200");
  }
};

###### Test approx
subtest 'approx', sub {
  is(almost_prime_count_approx(0,0), 0,
     "almost_prime_count_approx returns a literal zero");
  is_deeply([map { almost_prime_count_approx(2,$_) } 0 .. 255],
            [map { almost_prime_count(2,$_) } 0 .. 255],
            "small 2-almost-prime approximations are exact");

  is(approx_in_range(3,59643,234618), 234618, "approx 59643-th 3-almost prime)");
  is(approx_in_range(32,12,"26843545600"), "26843545600", "approx 12-th 32-almost prime");
  is(approx_in_range(63,2011,"4742290407621132288000"), "4742290407621132288000", "approx 2011-th 63-almost prime");
  is(approx_in_range(150,4557,"1546066063123731041156388276406165606486610280448"), "1546066063123731041156388276406165606486610280448", "approx 4557-th 150-almost prime (49 digits)");

  my @aptests = (
    [1,46,199],
    [2,67,206],
    [3,48,195],
    [4,26,204],
  );
  for my $aap (@aptests) {
    my($k, $n, $count) = @$aap;
    is( approx_in_range($k,$n,$count), $count, "small approx $k-almost prime");
  }

  # Exact (k, index, value) triples away from the interpolation points.
  for my $ref ([3,2909679,11927559], [4,651205430,3053453315],
               [6,483288772,"5033164815"], [8,1857146269,"59592671248"],
               [12,2107155802,"953482739200"], [26,104418,"1288473411584"]) {
    my($k,$c,$x) = @$ref;
    cmp_closeto(almost_prime_count_approx($k,$x), $c, $c/200, "count within 0.5% for k=$k at $x");
    cmp_closeto(nth_almost_prime_approx($k,$c), $x, $x/200, "inverse within 0.5% for k=$k at $c");
  }

  # A change of formula or word size should not introduce a step.
  for my $e (20,32,40,48,64) {
    my $n = powint(2,$e);
    for my $k (4,6,11) {
      my($a,$b,$c) = map { almost_prime_count_approx($k,addint($n,$_)) } -1,0,1;
      ok($a <= $b && $b <= $c && subint($c,$a) <= 2, "smooth count for k=$k at 2^$e");
      my($u,$v,$w) = map { nth_almost_prime_approx($k,addint($b,$_)) } -1,0,1;
      ok($u < $v && $v < $w, "increasing inverse for k=$k near 2^$e");
    }
  }

  my $x = powint(10,400);
  my $a = almost_prime_count_approx(6,$x);
  my $b = nth_almost_prime_approx(6,$a);
  ok(cmpint($a,divint($x,100)) > 0 && cmpint($a,$x) < 0, "count beyond floating-point range");
  ok(cmpint($b,divint(mulint($x,9999),10000)) >= 0 &&
     cmpint($b,divint(mulint($x,10001),10000)) <= 0, "bigint inverse round trip");
};



sub cmp_closeto {
  my $got = shift;
  my $expect = shift;
  my $tolerance = shift;
  my $message = shift;
  cmp_ok( abs($got - $expect), '<=', $tolerance, $message );
}

sub cmp_kap {
  my($k,$n,$rn) = @_;
  return 'nth lower' unless nth_almost_prime_lower($k,$n) <= $rn;
  return 'nth upper' unless nth_almost_prime_upper($k,$n) >= $rn;
  return 'pc lower' unless almost_prime_count_lower($k,$rn) <= $n;
  return 'pc upper' unless almost_prime_count_upper($k,$rn) >= $n;
  $rn;
}

sub approx_in_range {
  my($k,$n,$rn) = @_;
  my $arn = nth_almost_prime_approx($k,$n);
  my $an  = almost_prime_count_approx($k,$rn);
  my $div = $usexs ? 20 : 4;
  $div *= 0.3 if $k > 2 && $n < 60;
  $div *= 0.5 if $k > 3;
  return 'nth approx too low' if "$arn" < ($rn-$rn/$div);
  return 'nth approx too high' if "$arn" > ($rn+$rn/$div);
  return 'count approx too low' if "$an" < ($n-$n/$div);
  return 'count approx too high' if "$an" > ($n+$n/$div);
  $rn;
}
