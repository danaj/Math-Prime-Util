#!/usr/bin/env perl
use strict;
use warnings;

use Test::More;
use Config;
use Math::Prime::Util qw/primes nth_prime nth_twin_prime
                         nth_prime_lower nth_prime_upper
                         nth_prime_approx nth_twin_prime_approx
                         nth_semiprime is_semiprime
                         inverse_li inverse_li_nv
                         vecsample/;

my $use64 = Math::Prime::Util::prime_get_config->{'maxbits'} > 32;
my $usexs = Math::Prime::Util::prime_get_config->{'xs'};
my $extra = defined $ENV{EXTENDED_TESTING} && $ENV{EXTENDED_TESTING};

my $nsmallprimes = 1000;
my $nth_small_prime = 7919;  # nth_prime(1000)

my %pivals32 = (
                  1 => 0,
                 10 => 4,
                100 => 25,
               1000 => 168,
              10000 => 1229,
             100000 => 9592,
            1000000 => 78498,
);

#  Powers of 10: http://oeis.org/A006988/b006988.txt
#  Powers of  2: http://oeis.org/A033844/b033844.txt
my %nthprimes32 = (
                  1 => 2,
                 10 => 29,
                100 => 541,
               1000 => 7919,
              10000 => 104729,
             100000 => 1299709,
            1000000 => 15485863,
           10000000 => 179424673,
          100000000 => 2038074743,
  # Some values that estimate right around the value
            6305537 => 110040379,
            6305538 => 110040383,
            6305539 => 110040391,
            6305540 => 110040407,
            6305541 => 110040467,
            6305542 => 110040499,
            6305543 => 110040503,
);
my %nthprimes64 = (
         1000000000 => 22801763489,
        10000000000 => 252097800623,
       100000000000 => 2760727302517,
      1000000000000 => 29996224275833,
     10000000000000 => 323780508946331,
    100000000000000 => 3475385758524527,
#   1000000000000000 => 37124508045065437,
#  10000000000000000 => 394906913903735329,
# 100000000000000000 => 4185296581467695669,
);
if ($usexs || $extra) {
  $nthprimes64{  "1000000000000000"} =   "37124508045065437";
  $nthprimes64{ "10000000000000000"} =  "394906913903735329";
  $nthprimes64{"100000000000000000"} = "4185296581467695669";
}
my %nthprimes_small = map { $_ => $nthprimes32{$_} }
                      grep { ($_ <= 10_000_000) || $extra }
                      keys %nthprimes32;

my @small_primes = (undef, @{primes($nth_small_prime)});

my %ntpcs = (
             5 =>                   29,
            50 =>                 1487,
           500 =>                32411,
          5000 =>               557519,
         50000 =>              8264957,
        500000 =>            115438667,
       5000000 =>           1523975909,
      50000000 =>          19358093939,
     500000000 =>         239211160649,
);

my @nthsemi = (
               [       1234,        4497],
               [      12345,       51019],
               [     123456,      573355],
);
push @nthsemi, [    1234567,     6365389] if $usexs || $extra;
push @nthsemi, [   12345678,    69914722] if $usexs || $extra;
push @nthsemi, [  123456789,   760797011] if $usexs && $extra;
push @nthsemi, [ 1234567890,  8214915893] if $usexs && $extra && $use64;
push @nthsemi, [ 8589934592, 60662588879] if $usexs && $extra && $use64;
push @nthsemi, [17179869184,123806899739] if $usexs && $extra && $use64;

plan tests => 1   # nth_prime
            + 1   # nth_prime lower/upper/approx
            + 1   # nth_twin_prime and approx
            + 1   # nth_semiprime
            + 1   # inverse_li and inverse_li_nv
            + 0;

subtest 'nth_prime', sub {

  is(nth_prime(0), undef, "nth_prime(0) = undef");

  my @pri100 = @{primes(541)};  # First 100 primes
  my @nth100 = map { nth_prime($_) } 1 .. 100;
  is_deeply(\@nth100, \@pri100, "nth_prime(1..100)");

  is_deeply([map { nth_prime($_) } 1229,1230,9592,9593,78498,78499],
            [9973,10007,99991,100003,999983,1000003],
            "nth_prime(n) results around 10k, 100k, 1M");

  is_deeply([map { nth_prime($_) } 6305537, 6305540, 6305543],
            [110040379,110040407,110040503],
            "nth_prime(6305537, 6305540, 6305543)");

  is_deeply([map { nth_prime($_) } 1000,10000,100000,1000000,10000000],
            [7919,104729,1299709,15485863,179424673],
            "nth_prime(n) 1k,10k,100k,1M,10M");

  SKIP: {
    skip "native nth_prime exact-estimate regression", 1 unless $usexs;
    is(nth_prime(55834886), 1103587319,
       "nth_prime returns an estimated lower limit that is the nth prime");
  }

  # Test an nth prime value that uses the binary-search-on-R(n) algorithm
  SKIP: {
    # TODO: Can we use the NV R to solve this with PP?
    skip "nth_prime(21234567890) for 64-bit XS EXTENDED_TESTING", 1 unless $extra && $use64 && $usexs;
    is( nth_prime(21234567890), 551990503367, "nth_prime(21234567890)" );
  }
};

subtest 'nth_prime upper/lower/approx', sub {
  while (my($n, $nth) = each (%nthprimes32)) {
    cmp_ok(nth_prime_upper($n),'>=',$nth, "nth_prime($n) <= upper estimate");
    cmp_ok(nth_prime_lower($n),'<=',$nth, "nth_prime($n) >= lower estimate");

    my $okpct = ($n >= 775) ? 1 : 2;
    cmp_within(nth_prime_approx($n), $nth, $okpct, "nth_prime_approx($n)");
  }
  if ($use64) {
    while (my($n, $nth) = each (%nthprimes64)) {
      cmp_ok(nth_prime_upper($n),'>=',$nth, "nth_prime($n) <= upper estimate");
      cmp_ok(nth_prime_lower($n),'<=',$nth, "nth_prime($n) >= lower estimate");
      cmp_within(nth_prime_approx($n), $nth, .001, "nth_prime_approx($n)");
    }
  }

  my $maxindex   = $use64 ? '425656284035217743' : '203280221';
  my $maxindexp1 = $use64 ? '425656284035217744' : '203280222';
  my $maxprime   = $use64 ? '18446744073709551557' : '4294967291';
  cmp_ok(nth_prime_lower($maxindex),'<=',$maxprime, "nth_prime_lower(maxindex) <= maxprime");
  cmp_ok(nth_prime_upper($maxindex),'>=',$maxprime, "nth_prime_upper(maxindex) >= maxprime");
  cmp_ok(nth_prime_lower($maxindexp1),'>=',nth_prime_lower($maxindex), "nth_prime_lower(maxindex+1) >= nth_prime_lower(maxindex)");
  SKIP: {
    skip "64-bit XS nth_prime_approx boundary", 3 unless $usexs && $use64;
    # R(2^64-1) = 425656284014012122.70696... .  In binary64 these
    # two inputs coincide and the inverse can round up to 2^64.
    for my $n (qw/425656284014012122 425656284014012123/) {
      cmp_ok(nth_prime_approx($n), '>', $n, "inverse R does not wrap at $n");
    }
    is("".nth_prime_approx($maxindex), "18446744073709551615",
       "nth_prime_approx(maxindex) saturates at UV_MAX");
  }
};

####################################
subtest 'nth_twin_prime and approx', sub {
  is( nth_twin_prime(0), undef, "nth_twin_prime(0) = undef" );
  is( nth_twin_prime(17), 239, "239 = 17th twin prime" );
  is( nth_twin_prime(1234), 101207, "101207 = 1234'th twin prime" );

  SKIP: {
    skip "64-bit XS twin-prime table boundary", 1 unless $usexs && $use64;
    is("".nth_twin_prime("12866256871"), "8000000000537",
       "nth_twin_prime skips the preceding table interval");
  }

  while (my($n, $nthtpc) = each (%ntpcs)) {
    cmp_within(nth_twin_prime_approx($n), $nthtpc, 2, "nth_twin_prime_approx($n)");
  }
};

####################################
subtest 'nth_semiprime', sub {
  is( nth_semiprime(0), undef, "nth_semiprime(0) = undef" );

  my $range = $extra ? 10000 : 500;
  my @semiprimes = grep { is_semiprime($_) } 0 .. $range;

  # If we wanted deterministic:
  #    my @samples = map { ($_ * 29) % scalar(@semiprimes) } 0 .. 99;
  my @samples = vecsample(100, 0 .. $#semiprimes);
  my @nth_semis = map { nth_semiprime(1+$_) } @samples;
  is_deeply(\@nth_semis, [@semiprimes[@samples]],
            "nth_semiprime(1 .. ".scalar(@semiprimes).") (100 samples)");

  foreach my $L (@nthsemi) {
    my($n,$nthsemi) = @$L;
    is( nth_semiprime($n), $nthsemi, "nth_semiprime($n) = $nthsemi" );
  }
};

####################################
subtest 'inverse_li and inverse_li_nv', sub {
  is_deeply(
    [ map { inverse_li($_) } 0 .. 50 ],
    [qw/0 2 3 5 6 8 10 12 15 18 21 24 27 30 34 37 41 45 49 53 57 61 65 69 73 78 82 86 91 95 100 105 109 114 119 123 128 133 138 143 148 153 158 163 168 173 179 184 189 194 199/],
    "inverse_li: Li^-1(0..50)"
  );
  # Arb verifies li(k-1) < n <= li(k) for each pair.  The three inputs
  # just below 10^12 exercise rounding in XS, PP and GMP li as an NV.
  for my $pair (
    [qw/1000000000       22801627415/],
    [qw/346065646691     10000000026371/],  # li(k-1) is just below n
    [qw/346065646932     10000000033584/],  # li(k) is just above n
    [qw/859638383392     25651209689229/],  # li(k) - n is about 1.76e-7
    [qw/999999999501     29996219454760/],
    [qw/999999999968     29996219469251/],
    [qw/999999999998     29996219470182/],
    [qw/1000000000000    29996219470245/],
    [qw/1000000000001    29996219470276/],
    [qw/1000000000000000 37124507851936145/],
    [qw/87042243386091256 3630592341834907196/],
  ) {
    my($n,$k) = @$pair;
    is("".inverse_li($n), $k, "inverse_li($n) distinguishes adjacent integers");
  }
  {
    require Math::BigFloat;
    my $oldacc = Math::BigFloat->accuracy;
    Math::BigFloat->accuracy(10);
    my $got;
    {
      local $Math::Prime::Util::_GMPfunc{"li"} = 0;
      $got = "".inverse_li("1100000000000");
    }
    Math::BigFloat->accuracy($oldacc);
    is($got, "33104436907042",
       "PP inverse_li is exact and ignores global Math::BigFloat accuracy");
  }
  SKIP: {
    skip "extended large inverse_li series", 1 unless $extra && $use64;
    local $Math::Prime::Util::_GMPfunc{"li"} = 0;
    is("".inverse_li("1" . "0" x 80),
       "18844022416372637964706578482119317307161920748467460578975668612761459942569065796",
       "inverse_li convergent series reaches its tolerance");
  }
  SKIP: {
    skip "extended inverse_li beyond binary64 range", 1 unless $extra;
    is("".inverse_li("1" . "0" x 310),
       "7193783723227916218951124851485028444536763709047233277165882933076161163563500" .
       "8037146542031429912762121282660779115434576146487318056136725395240387358213668" .
       "8740780812719096034495322855263365664699222107987398751453801436907545422060974" .
       "2424402706934301327865255207454749563780631603552352588746237402213681580771",
       "inverse_li can seed Newton beyond the binary64 range");
  }

  my @invli_nv = (
    [0,                 1.45136923488338,  1e-10],
    [0.1,               1.48992165248084,  1e-10],
    [1,                 1.96904748922475,  1e-10],
    [1.668,             2.50064638079738,  1e-10],
    [4,                 5.60927669305089,   .001],
    [64.2731216921018,  277,                .001],
    [40000,             478956.000953764,   .001],
    [1234567890123,     37301814610592.3,   .1],
  );
  for my $v (@invli_nv) {
    my($x, $expect, $tolerance) = @$v;
    cmp_closeto(inverse_li_nv($x), $expect, $tolerance,
                "inverse_li_nv($x)");
  }
  SKIP: {
    skip "native inverse li near 6.1e15", 2 unless $usexs;
    # li(6.1e15) = 172721542258564.516495... .  These two estimates
    # used to cross in the wrong direction in binary64.
    cmp_ok(inverse_li_nv(172721542258564), '<', 6.1e15, "inverse li below 6.1e15");
    cmp_ok(inverse_li_nv(172721542258565), '>', 6.1e15, "inverse li above 6.1e15");
  }
  SKIP: {
    my $x = '2.535e305';
    skip "requires a binary64 or wider exponent range", 1 unless (0.0+$x)*0 == 0;
    cmp_ok(abs(inverse_li_nv($x) / 1.796759273259845857e308 - 1),
           '<=', 1e-12, "inverse_li_nv when the seed overflows binary64 but the result fits");
  }
  if ($Config{'nvtype'} eq 'double') {
    ok(!eval { inverse_li_nv('2.537e305'); 1 } &&
       $@ =~ /result is outside native floating-point range/,
       "inverse_li_nv rejects a result beyond binary64 range");
  }
  if ($Config{'nvtype'} eq '__float128') {
    cmp_ok(abs(inverse_li_nv('1e400') / (0.0+'9.268647636235199236e402') - 1),
           '<=', 1e-12, "inverse_li_nv accepts values beyond binary64 range in quadmath");
    ok(!eval { inverse_li_nv('1.05e4928'); 1 } &&
       $@ =~ /result is outside native floating-point range/,
       "inverse_li_nv rejects a result beyond quadmath range");
  }
  for my $x (-1, "NaN", "Inf") {
    ok(!eval { inverse_li_nv($x); 1 } &&
       $@ =~ /finite non-negative real number/,
       "inverse_li_nv rejects $x");
  }
};

sub cmp_closeto {
  my($got, $expect, $tolerance, $message) = @_;
  cmp_ok(abs($got - $expect), '<=', $tolerance, $message);
}

sub cmp_within {
  my($got, $exp, $tolpct, $mess) = @_;

  my $diffok = 0.01 * $tolpct * abs("$exp") + 0.5;
  my($diff)  = map { 0.0+"$_" } ($got > $exp ? $got-$exp : $exp-$got);
  my $diffstr = ($got == $exp) ? "0" : ($got > $exp) ? "+$diff" : "-$diff";

  ok($diff <= $diffok, "$mess =~ $exp ($diffstr)")
    or diag "$mess got $got with diff $diff > $diffok";
}
