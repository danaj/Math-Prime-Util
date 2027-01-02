#!/usr/bin/env perl
use strict;
use warnings;

# TODO: These tolerances are too tight for NV = float.

use Test::More;
use Config;
use Math::Prime::Util qw/ExponentialIntegral LogarithmicIntegral
                         RiemannR RiemannZeta LambertW/;

my $infinity = 20**20**20;

# We can check using Pari/GP:  -real(eint1(-x))
my %eivals = (
         -10 =>  -0.00000415696892968532438,
        -0.5 =>  -0.55977359477616,
        -0.1 =>  -1.8229239584193906660809,
      -0.001 =>  -6.33153936413615,
    -0.00001 => -10.9357198000436956,
 -0.00000001 => -17.843465089050832587,
 0.693147180559945 => 1.0451637801174927848446,           # log2
         1   =>  1.8951178163559367554665,
         1.5 =>  3.3012854491297978379574,
         2   =>  4.9542343560018901633795,
         5   =>  40.185275355803177455091,
         10  =>  2492.2289762418777591384,
         12  =>  14959.532666397528852292,
         20  =>  25615652.664056588820481,
         40  =>  6039718263611241.5783592,
         41  =>  16006649143245041.110700,
         79  =>  2.61362206325045575150640392249037e+32,
        710  =>  3.150915688206201214938641191687680520546e+305,
);

my %livals = (  # In pari these are:  -eint1(-log($n))
              0 =>  0,
           1.01 => -4.0229586739299358695031,
              2 =>  1.0451637801174927848446,
             10 =>  6.1655995047872979375230,
             24 =>  11.200315795232698830550,
           1000 =>  177.60965799015222668764,
         100000 =>  9629.8090010507982050343,
      100000000 =>  5762209.3754480314675691,
     4294967295 =>  203284081.95454158906409,
   10000000000 =>  455055614.58662307560953,
  100000000000 =>  4118066400.6216115150394,
          1e60 =>  7.291408921503191900242427108042848947022e57,
);

# Values from T. R. Nicely for comparison
my %rvals = (
           1.01 =>  1.0060697180622924796117,
              2 =>  1.5410090161871318832885,
             10 =>  4.5645831410050902398658,
           1000 =>  168.35944628116734806491,
        1000000 =>  78527.399429127704858870,
       10000000 =>  664667.44756474776798535,
     4294967295 =>  203280697.51326064541983,
    10000000000 =>  455050683.30684692446315,
18446744073709551615 => 4.25656284014012122706963685602e17,
          1e60 => 7.291408921503191900242427108035502747572e57,
);

my %rzvals = (
            2   =>  0.6449340668482264364724151666,
            2.5 =>  0.3414872572509171797567696934,
            4.5 =>  0.0547075107614542640229672890,
            7   =>  0.0083492773819228268397975498,
            8.5 =>  0.0028592508824156277133439825,
           20.6 =>  0.0000006293391573578212882457,
);

my %lamvals = (
            "-0.367879441171443" => -1,
            "-0.3678794411714423215955237701614608674458" => -1,
            "-.1" => -0.11183255915896296483356945682026584227264536229126586332968,
            0 => 0,
            0.3678794411714423215955237701614608674458 => 0.278464542761073795109358739022980155439470898229676526861772,
            1 => 0.567143290409783872999968662210355549753815787186512508135131,
            10 => 1.7455280027406993830743012648753899115,
            10000 => 7.2318460380933727064756185001412538839,
            100000000000 => 22.227122734961075624690200512898589272,
            18446744073709551615 => 40.656266572498926634921823566267328254,
);


plan tests => 3 + 6 + 6 + 1
              + scalar(keys(%eivals))
              + scalar(keys(%livals))
              + scalar(keys(%rvals))
              + scalar(keys(%rzvals))
              + scalar(keys(%lamvals))
              + 1 # Real functions at precision and range boundaries
              + 4 # LambertW branch point and quadmath range
              + 1
              ;

eval { LogarithmicIntegral(-1); };
like($@, qr/invalid/i, "li(-1) is invalid");
eval { RiemannR(0); };
like($@, qr/invalid/i, "R(0) is invalid");
eval { RiemannR(-1); };
like($@, qr/invalid/i, "R(-1) is invalid");

cmp_ok( ExponentialIntegral(0),         '<=',-$infinity, "Ei(0) is -infinity");
cmp_ok( ExponentialIntegral(-$infinity),'==', 0,         "Ei(-inf) is 0" );
cmp_ok( ExponentialIntegral($infinity), '>=', $infinity, "Ei(inf) is infinity");

cmp_ok( LogarithmicIntegral(0),         '==', 0,         "li(0) is 0");
cmp_ok( LogarithmicIntegral(1),         '<=',-$infinity, "li(1) is -infinity");
cmp_ok( LogarithmicIntegral($infinity), '>=', $infinity, "li(inf) is infinity");

eval { LambertW("-0.3678794411715"); };
like($@, qr/x must be >= -1\/e/, "LambertW rejects values below branch margin");
cmp_ok( LambertW($infinity), '>=', $infinity, "LambertW(inf) is infinity");
cmp_ok( RiemannR($infinity), '>=', $infinity, "R(inf) is infinity");
cmp_ok( RiemannZeta($infinity), '==', 0, "Zeta(inf) is 0");
my $nan = $infinity-$infinity;
my $zeta_nan = RiemannZeta($nan);
ok($zeta_nan != $zeta_nan, "Zeta(NaN) is NaN");
my $lambert_nan = LambertW($nan);
ok($lambert_nan != $lambert_nan, "LambertW(NaN) is NaN");

# Example used in Math::Cephes
cmp_closeto( ExponentialIntegral(2.2), 5.732614700, 1e-06, "Ei(2.2)");

while (my($n, $ein) = each (%eivals)) {
  cmp_closeto( ExponentialIntegral($n), $ein, 0.00000001 * abs($ein), "Ei($n) ~= $ein");
}
while (my($n, $lin) = each (%livals)) {
  cmp_closeto( LogarithmicIntegral($n), $lin, 0.00000001 * abs($lin), "li($n) ~= $lin");
}

while (my($n, $rin) = each (%rvals)) {
  cmp_closeto( RiemannR($n), $rin, 0.00000001 * abs($rin), "R($n) ~= $rin");
}

while (my($n, $zin) = each (%rzvals)) {
  cmp_closeto( RiemannZeta($n), $zin, 0.00000001 * abs($zin), "Zeta($n) ~= $zin");
}
while (my($n, $lin) = each (%lamvals)) {
  # Machines with long double will be a little different near -1/e
  cmp_closeto( LambertW($n), $lin, 0.0000001 * abs($lin), "LambertW($n) ~= $lin");
}

my $xs = Math::Prime::Util::prime_get_config->{'xs'};
subtest 'Riemann R and zeta at precision and range boundaries' => sub {
  # Independent values from Arb, using the Gram series for R.
  is(RiemannR(1), 1, 'R at the removable singularity of (x-1)/log(x)');
  SKIP: {
    skip 'Testing native li and R', 4 unless $xs;
    # Adapted from primecount #63.  MPU uses li(x) without subtracting li(2).
    cmp_closeto(LogarithmicIntegral(6.1e15), 172721542258564.51649549563142,
                0.125, 'li near an integer crossing');
    cmp_closeto(RiemannR(6.1e15), 172721539970112.36840104873030,
                0.125, 'R near an integer crossing');
    cmp_closeto(RiemannR(1e20)/2.220819602556027015401217592e18, 1,
                1e-14, 'R above the native integer range');
    cmp_closeto(LogarithmicIntegral(1e31)/1.421150973480809320141514079e29, 1,
                1e-14, 'large li');
  }
  cmp_closeto(RiemannR(0.5), 0.66352623811245742122967887591,
              1e-14, 'R below 1 includes the alternating terms');
  require Math::BigFloat;
  my $b = Math::BigFloat->new('0.0625');
  $b->accuracy(20);
  cmp_closeto(RiemannR($b), Math::BigFloat->new('0.22160773329201974023'),
              1e-19, 'R compensates for cancellation in BigFloat');
  is($b->accuracy(), 20, 'R preserves the input accuracy');
  SKIP: {
    skip 'GMP riemannr unavailable', 1 unless Math::Prime::Util::prime_get_config()->{gmp} >= 41;
    my $tiny = Math::BigFloat->new('1e-64', 40);
    cmp_closeto(RiemannR($tiny), Math::BigFloat->new('6.83294205949641647607298349042763918934e-6'),
                1e-43, 'GMP R preserves significant digits after cancellation');
  }
  SKIP: {
    skip 'Math::BigRat unavailable', 1 unless eval { require Math::BigRat; 1 };
    my $r = Math::BigRat->new('1/16');
    $r->accuracy(20);
    cmp_closeto(RiemannR($r), Math::BigFloat->new('0.22160773329201974023'),
                1e-19, 'R accepts a non-integral BigRat');
  }
  SKIP: {
    skip 'Extended cancellation check', 1 unless $ENV{EXTENDED_TESTING};
    cmp_closeto(RiemannR(2**-64), 0.00024735104911999028711525675583,
                3e-18, 'R of a small scalar');
  }
  SKIP: {
    my $d = 2**-60;
    skip 'Need XS with enough bits to resolve the pole', 3
      unless $xs && 1 + $d/4 > 1;
    for my $s (-1,1) {
      cmp_closeto($s*$d*RiemannZeta(1 + $s*$d), 1, 1e-14,
                  "zeta at 1 + ($s * 2^-60)");
    }
    cmp_ok(RiemannR(1 + $d), '>', 1, 'R preserves the increment above 1');
  }
  SKIP: {
    skip 'Need XS with binary128 scalar precision', 1
      unless $xs && 1 + 2**-110 > 1;
    # Subtract the pole to check the constant term, Euler's gamma minus 1.
    cmp_closeto(RiemannZeta(1 + 2**-60) - 2**60, -0.42278433509846713939,
                3e-15, 'zeta retains its constant term next to the pole');
  }
  SKIP: {
    my $tiny = 2**-1100;
    my $large = 1e200 * 1e200;
    skip 'Need XS and a wider exponent range', 3
      unless $xs && $tiny > 0 && $large/2 < $large;
    cmp_closeto(RiemannZeta(1100)/$tiny, 1, 1e-14, 'zeta(1100) - 1 is near 2^-1100');
    cmp_closeto(RiemannR($large)/$large, 0.00108691759602045495673338203,
                2e-17, 'R of a finite value near 1e400');
    cmp_closeto(LambertW($large), 914.21597036265132526, 1e-11,
                'LambertW of a finite value beyond binary64 range');
  }
};

SKIP: {
  skip "Testing the native LambertW implementation", 1 unless $xs;
  # This input is exactly representable in binary64.  References from PARI/GP.
  my $x = '-0.367879441171442278513126211691997013986110687255859375';
  cmp_closeto(LambertW($x), -0.99999998469574587150482869393934215, 2e-16,
             "LambertW of the first binary64 value above -1/e");
}
SKIP: {
  skip "Testing quadmath LambertW", 3 unless $xs && $Config{'nvtype'} eq '__float128';
  cmp_closeto(LambertW('-0.3676910400390625'), -0.96833251202271975393069495109084701, 2e-33,
             "LambertW retains quad precision near -1/e");
  cmp_closeto(LambertW('1e400'), 914.21597036265132525583096075576279134, 2e-30,
             "LambertW of a huge finite quadmath input");
  my $tiny = '1e-400' + 0;
  cmp_ok(LambertW($tiny), '==', $tiny, "LambertW of a tiny nonzero quadmath input");
}

# Put at end to not hit bug in pre-0.53 MPU::GMP
{
  my($n,$ein) = (170, 4.00120321792254728767739056606721e+71);
  cmp_closeto( ExponentialIntegral($n), $ein, 0.00000001 * abs($ein), "Ei($n) ~= $ein");
}



sub cmp_closeto {
  my $got = shift;
  my $expect = shift;
  my $tolerance = shift;
  my $message = shift;
  cmp_ok( abs($got - $expect), '<=', $tolerance, $message );
}
