#!/usr/bin/env perl
use strict;
use warnings;

use Test::More;
use Math::Prime::Util qw/semi_primes
                         semiprime_count semiprime_count_approx
                         nth_semiprime nth_semiprime_approx
                         addint subint divint powint cmpint/;

my $extra = defined $ENV{EXTENDED_TESTING} && $ENV{EXTENDED_TESTING};
my $usexs = Math::Prime::Util::prime_get_config->{'xs'};
my $use64 = ~0 > 4294967295;

my @small_semis = (4,6,9,10,14,15,21,22,25,26,33,34,35,38,39,46,49,51,55,57,58,62,65,69,74,77,82,85,86,87,91,93,94,95);

my %small_range = (
  "11 to 13" => [],
  "10 to 10" => [10],
  "10 to 11" => [10],
  "10 to 12" => [10],
  "10 to 13" => [10],
  "10 to 14" => [10,14],
  "5 to 16" => [6,9,10,14,15],
  "4 to 11" => [4,6,9,10],
  "3 to 11" => [4,6,9,10],
  "2 to 11" => [4,6,9,10],
  "1 to 11" => [4,6,9,10],
  "0 to 11" => [4,6,9,10],
  "26 to 33" => [26,33],
  "25 to 34" => [25,26,33,34],
  "184279943 to 184280038" => [184279943,184279969,184280038],
  "184279944 to 184280037" => [184279969],
  "8589990147 to 8589990167" => [8589990149,8589990157,8589990166],
);

my %small_semis = (
    1234 =>   4497,
   12345 =>  51019,
  123456 => 573355,
);

my %big_semis = (
          "2147483648" =>         "14540737711",
       "4398046511104" =>      "36676111297003",
  "100000000000000000" => "1030179406403917981",
  "288230376151711744" => "3027432768282284351",
);

my %small_counts = (
    1234 =>   363,
   12345 =>  3217,
  123456 => 28589,
);
my %range_counts = (
  "1000000 to 1000100" => 25,
  "1000000000 to 1000000100" =>     14,   # iterate
  "1000000000 to 1000010000" =>   1567,   # sieve
  "1000000000 to 1001000000" => 155612,   # count
  "18446744073709551615 to 18446744073709551617" => 1,
);

my %big_counts = (
             "100000000" =>           "17427258",
          "100000000000" =>        "13959990342",
       "100000000000000" =>     "11715902308080",
  "10000000000000000000" => "932300026230174178",
  "18446744073709551616" => "1701748900850019777",
);

plan tests => 2
            + scalar(keys %small_range)
            + scalar(keys %small_semis)
            + scalar(keys %small_counts)
            + scalar(keys %range_counts)
            + scalar(keys %big_counts)
            + scalar(keys %big_semis)
            + 9;

is_deeply( semi_primes($small_semis[-1]), \@small_semis, "semi_primes($small_semis[-1])" );

is_deeply(
  [semi_primes(0), semi_primes(0,0), semi_primes(0,3), semi_primes(5,0)],
  [[], [], [], []],
  "semi_primes returns empty for zero, low, and reversed bounds"
);
is_deeply(
  [semiprime_count(0), semiprime_count(0,0),
   semiprime_count(0,3), semiprime_count(5,0)],
  [0, 0, 0, 0],
  "semiprime_count returns zero for zero, low, and reversed bounds"
);
is_deeply(
  [map { semiprime_count_approx($_) } 0 .. 623],
  [map { semiprime_count($_) } 0 .. 623],
  "semiprime_count_approx is exact through 623"
);
is_deeply([map { nth_semiprime_approx($_) } 0 .. 190],
          [undef, @{semi_primes(623)}], "nth_semiprime_approx for small indices");

{
  my @tp = map { nth_semiprime($_) } 1 .. scalar(@small_semis);
  is_deeply( \@tp, \@small_semis, "nth_semiprime for small values" );
}

while (my($range, $expect) = each (%small_range)) {
  my($low,$high) = $range =~ /(\d+) to (\d+)/;
  is_deeply( semi_primes($low, $high), $expect, "semi_primes($low,$high) should return [@{$expect}]");
}

while (my($n, $spc) = each (%small_counts)) {
  is( semiprime_count($n), $spc, "semiprime_count($n) = $spc");
}
while (my($range, $count) = each (%range_counts)) {
  SKIP: {
    my($low,$high) = $range =~ /(\d+) to (\d+)/;
    skip "skip PP semiprime_count($low,$high)", 1 if !$usexs && $low > 1000000 && ($high-$low+1) > 1000;
    is_deeply( semiprime_count($low, $high), $count, "semiprime_count($low,$high) = $count");
  }
}

while (my($n, $nth) = each (%small_semis)) {
  SKIP: {
    skip "skip PP nth_semiprime($n)",1 unless $n < 10000 || $usexs || $extra;
    is( nth_semiprime($n), $nth, "nth_semiprime($n) = $nth");
  }
}


while (my($n, $spc) = each (%big_counts)) {
  cmp_closeto( semiprime_count_approx($n), $spc, 0.5 * sqrt($n), "semiprime_count_approx($n) ~ $spc");
}

while (my($n, $nth) = each (%big_semis)) {
  cmp_closeto( nth_semiprime_approx($n), $nth, 2 * sqrt($nth), "nth_semiprime_approx($n) ~ $nth");
}

subtest 'semiprime estimate transitions' => sub {
  # Sample far enough apart to resolve both sides even with double NVs.
  for my $b (qw(632 9385 136411 4610076 66358000 440590000 2557200000
                53032001000 1151076796431 20416501389724 165815501587300
                953038830319448 20019396133340433 192558867109258424
                1757883874953032448 17293822569102704640 18446744073709551616)) {
    my $d = 16 + int($b / 1e11);
    my($lo,$hi) = (subint($b,$d), addint($b,$d));
    my($l,$m,$h) = map { semiprime_count_approx($_) } ($lo,$b,$hi);
    ok($l < $m && $m < $h && $h-$l <= $d, "count increases smoothly around $b");
    my $x = nth_semiprime_approx($m);
    ok($lo <= $x && $x <= $hi, "inverse stays in the interval around $b");

    if ($usexs && $use64 && $b > 1e16) {
      # Above the precision of a double, check consecutive inputs too.
      my $prev = $l;
      my $bad;
      for my $i (1 .. 1024) {
        my $v = semiprime_count_approx($lo+$i);
        if ($v < $prev || $v > $prev+1) { $bad = $lo+$i; last; }
        $prev = $v;
      }
      ok(!defined $bad, "no downward or skipped steps near $b")
        or diag "step at $bad";
    }
  }
  if ($extra) {
    my $n = powint(10,400);
    my $x = nth_semiprime_approx($n);
    my $q = divint($x,$n);
    ok($q > 100 && $q < 150, 'inverse beyond the double range');
    my $delta = subint(semiprime_count_approx($x),$n);
    ok(cmpint(abs($delta),powint(10,388)) <= 0, 'large bigint count and inverse agree');
  }
};

SKIP: {
  skip "native semiprime boundaries require XS", 2 unless $usexs;
  my($maxsemi,$above,$uvmax,$maxidxm1) = $use64
    ? qw/18446744073709551601 18446744073709551602 18446744073709551615
         1701748900850019776/
    : qw/4294967294 4294967295 4294967295 658662064/;
  is_deeply( semi_primes($above,$uvmax), [],
             "semi_primes above the largest native semiprime is empty" );
  my $approx = nth_semiprime_approx($maxidxm1);
  my $acount = semiprime_count_approx($approx);
  my $bracketed = $acount == $maxidxm1
                ? semiprime_count_approx($approx-1) < $maxidxm1
                : $approx < $maxsemi && $acount < $maxidxm1
                  && semiprime_count_approx($approx+1) > $maxidxm1;
  # The unconstrained approximation can exceed the native integer range.
  my $saturated = $approx == $maxsemi && $acount < $maxidxm1;
  ok( $approx > 0 && $approx <= $maxsemi && ($bracketed || $saturated),
      "near-maximum nth_semiprime approximation brackets or saturates" );
}

SKIP: {
  skip "large native semiprime range requires 64-bit XS", 1
    unless $usexs && $use64;
  is_deeply(
    semi_primes("20019396133340429", "20019396133340431"), [],
    "semi_primes across a former drop in the count approximation"
  );
}

SKIP: {
  skip "skip large PP nth_semiprime",1 unless $extra && $usexs && Math::Prime::Util::prime_get_config->{'maxbits'} > 32;
  # More than one interpolation needed
  is( nth_semiprime(12479400000), 89102597117, "nth_semiprime(12479400000) = 89102597117" );
}

sub cmp_closeto {
  my $got = shift;
  my $expect = shift;
  my $tolerance = shift;
  my $message = shift;
  my $diff = $got > $expect ? $got-$expect : $expect-$got;
  # $diff might be a bigint and might not compare correctly (!)
  ok("$diff" <= $tolerance, "$message (got $got)");
}
