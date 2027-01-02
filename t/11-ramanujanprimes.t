#!/usr/bin/env perl
use strict;
use warnings;

use Test::More;
use Math::Prime::Util qw/ramanujan_primes nth_ramanujan_prime is_ramanujan_prime
                         nth_ramanujan_prime_upper nth_ramanujan_prime_lower
                         nth_ramanujan_prime_approx
                         ramanujan_prime_count_upper ramanujan_prime_count_lower
                         ramanujan_prime_count_approx
                         prime_count_lower prime_count_upper subint rshiftint/;

my $usexs = Math::Prime::Util::prime_get_config->{'xs'};
my $extra = defined $ENV{EXTENDED_TESTING} && $ENV{EXTENDED_TESTING};

my @a104272 = (2, 11, 17, 29, 41, 47, 59, 67, 71, 97, 101, 107, 127, 149, 151, 167, 179, 181, 227, 229, 233, 239, 241, 263, 269, 281, 307, 311, 347, 349, 367, 373, 401, 409, 419, 431, 433, 439, 461, 487, 491, 503, 569, 571, 587, 593, 599, 601, 607, 641, 643, 647, 653, 659, 677, 719, 727, 739, 751, 769, 809, 821, 823, 827, 853, 857, 881, 937, 941, 947, 967, 983);

my %small_range = (
  "2 to 2" => [2],
  "2 to 3" => [2],
  "3 to 3" => [],
  "182 to 226" => [],
  "11 to 16" => [11],
  "11 to 17" => [11,17],
  "11 to 18" => [11,17],
  "11 to 19" => [11,17],
  "11 to 20" => [11,17],
  "10 to 11" => [11],
  "11 to 29" => [11,17,29],
  "3 to 11" => [11],
  "2 to 11" => [2,11],
  "1 to 11" => [2,11],
  "0 to 11" => [2,11],
  "599 to 599" => [599],
  "10000 to 10100" => [10061,10067,10079,10091,10093],
);

plan tests => 1 + scalar(keys %small_range) + 2 + 1 + 2 + 3 + 3 + 1 + 2 + 1 + 2;

is_deeply( ramanujan_primes($a104272[-1]), \@a104272, "ramanujan_primes($a104272[-1])" );

while (my($range, $expect) = each (%small_range)) {
  my($low,$high) = $range =~ /(\d+) to (\d+)/;
  is_deeply( ramanujan_primes($low, $high), $expect, "ramanujan_primes($low,$high) should return [@{$expect}]");
}

my @smalla = grep { $_ < ($usexs ? 1000 : 500) } @a104272;

is_deeply(
  [ nth_ramanujan_prime(0), nth_ramanujan_prime_lower(0),
    nth_ramanujan_prime_upper(0), nth_ramanujan_prime_approx(0) ],
  [ undef, undef, undef, undef ],
  "zeroth Ramanujan prime and bounds are undefined"
);

{
  my @rp;
  push @rp, nth_ramanujan_prime($_) for 1 .. scalar(@smalla);
  is_deeply( \@rp, \@smalla, "nth_ramanujan_prime(1 .. ".scalar(@smalla).")");
  if ($usexs) {
    is( nth_ramanujan_prime(123456), 3657037, "The 123,456th Ramanujan prime is 3657037" );
  } else {
    is( nth_ramanujan_prime(1234), 24043, "The 1,234th Ramanujan prime is 24043" );
  }
}

{
  my @rp;
  for (0 .. $smalla[-1]) {
    push @rp, $_ if is_ramanujan_prime($_);
  }
  is_deeply( \@rp, \@smalla, "is_ramanujan_prime( 0 .. ".scalar(@smalla).")");
}

is(nth_ramanujan_prime(997), 19379, "997th Ramanujan prime is 19379");
SKIP: {
  skip "Without XS, Ramanujan primes are slow",1 unless $usexs || $extra;
  is(nth_ramanujan_prime(23744), 617759, "Rn[23744] is 617759");
}

is_deeply( [map{cmp_rn($_+1,$a104272[$_])} 0..$#a104272], \@a104272, "small ramanujan prime limits" );
is(cmp_rn(59643,1673993), 1673993, "ramanujan prime limits for 59643");
is(cmp_rn(5964377,225792607), 225792607, "ramanujan prime limits for 5964377");

is(approx_in_range(85,1151,.04), 1151, "ramanujan prime approx for 85");
is(approx_in_range(59643,1673993,.002), 1673993, "ramanujan prime approx for 59643");
is(approx_in_range(5964377,225792607,.002), 225792607, "ramanujan prime approx for 5964377");

subtest 'small Ramanujan estimates' => sub {
  is_deeply([map { nth_ramanujan_prime_approx($_) } 1..23], [@a104272[0..22]],
            "first Ramanujan prime approximations are exact");
  if (!$usexs) {
    my @r = map { nth_ramanujan_prime_approx($_) } 80..96;
    ok(!(grep { $r[$_] <= $r[$_-1] } 1..$#r),
       "PP inverse stays ordered where the same count occurs several times");
  }
};

subtest 'bigint Ramanujan estimates' => sub {
  my $x = '1000000000000000012345';
  my $h = rshiftint($x,1);
  my $c = ramanujan_prime_count_approx($x);
  # The old estimate exceeded even the upper bound for pi(x)-pi(x/2).
  my $upper = subint(prime_count_upper($x),prime_count_lower($h));
  ok($c > 1e19 && $c <= $upper, "count near 10^21 within the prime-difference limit");
  if ($extra || Math::Prime::Util::prime_get_config->{'gmp'}) {
    my $a = nth_ramanujan_prime_approx($c);
    ok(abs("$a"/$x - 1) < 1e-9, "bigint Ramanujan inverse round trip");
  }
};

SKIP: {
  skip "Large interpolation regression requires 64-bit XS", 1
    unless $usexs && Math::Prime::Util::prime_get_config->{'maxbits'} > 32;
  my $n = '10691088545596292';
  my $x = nth_ramanujan_prime_approx($n);
  my $count = ramanujan_prime_count_approx($x);
  ok($count == $n || ($count < $n && ramanujan_prime_count_approx($x+1) > $n),
     "ramanujan prime approx returns the lower side if the count skips the target");
}

SKIP: {
  skip "UV_MAX bound fallback requires XS", 2 unless $usexs;
  my $uvmax = Math::Prime::Util::prime_get_config->{'maxbits'} > 32
            ? "18446744073709551615" : "4294967295";
  my $lo = Math::Prime::Util::divint(
             Math::Prime::Util::prime_count_lower($uvmax), 3);
  my $hi = Math::Prime::Util::rshiftint(
             Math::Prime::Util::prime_count_upper($uvmax), 1);
  is(ramanujan_prime_count_lower($uvmax), $lo,
     "ramanujan prime count lower at UV_MAX");
  is(ramanujan_prime_count_upper($uvmax), $hi,
     "ramanujan prime count upper at UV_MAX");
}

sub cmp_rn {
  my($n,$rn) = @_;
  return 'nth lower' unless nth_ramanujan_prime_lower($n) <= $rn;
  return 'nth upper' unless nth_ramanujan_prime_upper($n) >= $rn;
  return 'pc lower' unless ramanujan_prime_count_lower($rn) <= $n;
  return 'pc upper' unless ramanujan_prime_count_upper($rn) >= $n;
  $rn;
}

sub approx_in_range {
  my($n,$rn,$pct) = @_;
  my $arn = nth_ramanujan_prime_approx($n);
  my $an  = ramanujan_prime_count_approx($rn);
  return 'nth approx too low' if "$arn" < ($rn-$rn*$pct);
  return 'nth approx too high' if "$arn" > ($rn+$rn*$pct);
  return 'count approx too low' if "$an" < ($n-$n*$pct);
  return 'count approx too high' if "$an" > ($n+$n*$pct);
  $rn;
}
