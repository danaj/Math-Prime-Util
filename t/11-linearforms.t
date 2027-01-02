#!/usr/bin/env perl
use strict;
use warnings;

use Test::More;
use Math::Prime::Util qw/sieve_linear_forms sieve_linear_forms_next
                         is_prime addint subint mulint powint vecprod/;
require Math::Prime::Util::PP;

my $usexs = Math::Prime::Util::prime_get_config()->{'xs'};

# Reference implementation: test every m with is_prime.
sub brute {
  my($lo, $hi, $forms) = @_;

  # Compute with the PP algorithm
  return [Math::Prime::Util::PP::sieve_linear_forms($lo, $hi, $forms)];

  # Brute-force (slow)
  my @sol;
  for (my $m = $lo; $m <= $hi; $m = addint($m,1)) {
    push @sol, "$m"
      unless grep { !is_prime(addint(mulint($_->[0],$m),$_->[1])) } @$forms;
  }
  return \@sol;
}
sub S { [ map { "$_" } &sieve_linear_forms(@_) ] }   # strings, for comparison
sub first_m { sieve_linear_forms_next(0, [@_ == 1 ? @{$_[0]} : @_]) }

# Least m >= 1 such that (mult*i)*m + alpha is prime for i = 1 .. n
sub f {
  my($n, $mult, $alpha) = @_;
  return sieve_linear_forms_next(0, [ map { [mulint($mult,$_), $alpha] } 1 .. $n ]);
}

# Basic linear polynomials and prime constellations
is_deeply( S(1,41,[[1,41]]), [2,6,12,18,20,26,30,32,38], "m+41" );
is_deeply( S(1,50,[[1,1]]), [1,2,4,6,10,12,16,18,22,28,30,36,40,42,46], "m+1" );
is_deeply( S(1,100,[[1,1],[2,1]]), [1,2,6,18,30,36,78,96], "m+1, 2m+1" );
is_deeply( S(1,1000,[[1,1],[2,1],[3,1]]), [2,6,36,210,270,306,330,336,600,726], "3 forms" );
is_deeply( S(1,10000,[map {[$_,1]} 1..4]), [330,1530,3060,4260,4950,6840], "4 forms" );
is_deeply( S(1,12000,[map {[$_,1]} 1..5]), [10830], "5 forms" );
is_deeply( S(9538620,9993270,[map {[$_,1]} 1..5]), [9538620,9780870,9783060,9993270], "5 forms, endpoints" );
is_deeply( S(9538621,9993270,[map {[$_,1]} 1..5]), [9780870,9783060,9993270], "5 forms, lower endpoint excluded" );
is_deeply( S(1,1000,[map {[$_,-1]} 1..3]), [4,6,24,30,84,90,174,234,240,294,420,660,954], "-1, 3 forms" );
is_deeply( S(1,10000,[map {[$_,-1]} 1..4]), [6,90,1410,1890], "-1, 4 forms" );
is_deeply( S(1,500,[[2,-1],[4,-1],[6,-1]]), [2,3,12,15,42,45,87,117,120,147,210,330,477], "2m-1, 4m-1, 6m-1" );
is_deeply( S(1,500,[[2,1],[4,3],[8,7]]), [2,5,20,44,89,179,254,359], "Cunningham chain, 1st kind" );
is_deeply( S(1,500,[[2,-1],[4,-1],[8,-1]]), [3,6,21,45,90,180,255,360], "2^k m - 1, 3 forms" );
is_deeply( S(1,500,[[2,-1],[4,-1],[8,-1],[16,-1]]), [3,45,90,180,255], "2^k m - 1, 4 forms" );
is_deeply( S(1,500,[[17,1],[23,5]]), [18,24,66,126,186,216,378,384,426], "17m+1, 23m+5" );
is_deeply( S(1,500,[[17,4],[15,-8],[19,2]]),
           [5,9,11,65,75,105,125,159,191,221,231,291,341,369,419,461,471,479], "17m+4, 15m-8, 19m+2" );
is_deeply( S(1,500,[[17,4],[15,8],[19,2]]),
           [5,11,45,65,105,159,161,189,221,275,291,299,431,479], "17m+4, 15m+8, 19m+2" );

# Large negative offset, constant forms, non-coprime forms
is_deeply( S(1000000,1000010,[[1,-1000000]]), [1000002,1000003,1000005,1000007], "large negative offset" );
is_deeply( S(600,603,[[0,2]]), [600..603], "constant prime" );
is_deeply( S(600,603,[[0,4]]), [], "constant composite" );
is_deeply( S(-5,5,[[2,4],[1,2]]), [], "gcd(a,b) > 1 and no solution" );
is_deeply( S(-5,5,[[2,4],[1,3]]), [-1], "gcd(a,b) > 1 and one solution" );

# OEIS sequences
is_deeply( [map { f($_,1,1)  } 1..8], [1,1,2,330,10830,25410,512820,512820], "A088250" );
is_deeply( [map { f($_,1,-1) } 1..8], [3,3,4,6,6,154770,2894220,2894220], "A088651" );
is_deeply( [map { f($_,9,1)  } 1..8], [2,2,4,170,9860,23450,56980,56980], "A372238" );
is_deeply( [map { f($_,2,-1) } 1..8], [2,2,2,3,3,77385,1447110,1447110], "A124492" );
is_deeply( [map { f($_,2,1)  } 1..8], [1,1,1,165,5415,12705,256410,256410], "A071576" );
is_deeply( [map { f($_,$_,1)  } 1..8], [1,1,2,765,2166,4235,73260,2780085], "n*i*m+1" );
is_deeply( [map { f($_,$_,-1) } 1..8], [3,2,2,3225,18,25795,413460,7505190], "n*i*m-1" );
is_deeply( [map { f($_,$_,-13) } 1..6], [15,8,6,15,24,2800], "n*i*m-13" );
is_deeply( [map { f($_,$_,13)  } 1..6], [4,12,10,90,18,40705], "n*i*m+13" );
is_deeply( [map { f($_,$_,-23) } 1..6], [25,13,10,255,6,5], "n*i*m-23" );
is_deeply( [map { f($_,$_,23)  } 1..6], [6,9,10,60,48,13300], "n*i*m+23" );
is_deeply( [map { f($_,1,23)   } 1..6], [6,18,30,210,240,79800], "i*m+23" );
is_deeply( [map { f($_,1,-23)  } 1..8], [25,26,30,30,30,30,142380,1319010], "i*m-23" );
is_deeply( [map { f($_,1,101)  } 1..6], [2,6,96,180,3990,1683990], "i*m+101" );
is_deeply( [map { f($_,1,-101) } 1..6], [103,104,104,240,3630,78540], "i*m-101" );
is_deeply( S(1,1000,[map {[2*$_,1]} 1..3]),
           [1,3,18,105,135,153,165,168,300,363,585,618,648,765,828], "A124408" );
is_deeply( S(1,10000,[map {[2*$_,1]} 1..4]),
           [165,765,1530,2130,2475,3420,5415,7695,9060], "A124409" );
is_deeply( S(1,100000,[map {[2*$_,1]} 1..5]),
           [5415,12705,13020,44370,82950,98280], "A124410" );
is_deeply( S(1,1000000,[map {[2*$_,1]} 1..6]),
           [12705,13020,105525,256410,966840], "A124411" );

# Sieving primes that are themselves values of a form, and cross-checks
is_deeply( S(1,100,[[1,0],[1,1]]), [2], "form value equal to a sieving prime" );
is_deeply( S(1,100,[[1,0],[1,2],[1,6]]), brute(1,100,[[1,0],[1,2],[1,6]]), "triplets" );
is_deeply( S(-50,50,[[-3,7],[2,-1],[5,4]]), brute(-50,50,[[-3,7],[2,-1],[5,4]]), "mixed signs" );

# Multi-precision
SKIP: {
  skip "Slow without XS", 6 unless $usexs;
  my $T1 = [[6,"340282366920938463463374607431768211457"],
            [12,"340282366920938463463374607431768211457"]];
  my $T2 = [[1,1],[2,1],[6,1],[8,1]];
  my $T3 = [[2,"1000000000000000000000000000057"],[4,1],[6,5]];
  my $T4 = [map { [mulint($_,'1000000007'),1] } 1..4];
  my $A  = "1000000000000000000000000000000";
  my $B  = addint($A,3000);
  my $E  = "18446744073709551616";    # 2^64

  is_deeply( S(1,150,$T1), brute(1,150,$T1), "form constants above 2^128" );
  is_deeply( S(100000,100100,[$T1->[0]]), brute(100000,100100,[$T1->[0]]),
             "form constant above 2^128, solutions" );
  is_deeply( S(1,5000,$T4), brute(1,5000,$T4), "form values above 2^64" );
  is_deeply( S($A,$B,[[1,1],[1,3]]), brute($A,$B,[[1,1],[1,3]]), "m above 2^64, twins" );
  is_deeply( S($A,$B,$T2), brute($A,$B,$T2), "m above 2^64, 4 forms" );
  is_deeply( S($E,addint($E,2000),$T3), brute($E,addint($E,2000),$T3), "m near 2^64" );
}

# Deep wheel and tables
SKIP: {
  skip "Slow without XS", 2 unless $usexs;
  is( f(10,1,1), '434491727670', "A088250(10)" );
  is( f(11,1,1), '1893245380950', "A088250(11)" );
}
is_deeply( S('340282366920938463463374607431768211457','340282366920938463463374607431768221456',[[1,0],[1,2]]),
           ['340282366920938463463374607431768213887','340282366920938463463374607431768214757'],
           "twin primes above 2^128" );
is_deeply( S(1,10000,[[1,0],[1,'340282366920938463463374607431768211456']]),
           [421,463,757,1783,3301,3907,4201,5647,6067,6337,7933,7963,9547], "2^128 offset" );
is_deeply( S(subint('78977932125503',1000000), addint('78977932125503',1000000),
             [[1,0], map { [1,4*$_*($_+1)] } 1..14]),
           ['78977932125503'], "15 forms" );
is_deeply( S(1,1000,[[1,1],[2,1],[3,1]],3), [2,6,36], "limit" );
is_deeply( S(1,20,[[1,1]],2), [1,2], "limit, tiny range" );
is_deeply( S(1,1000,[[1,1]],0), [], "limit 0" );
is_deeply( S(1,20,[[1,1]],undef), [1,2,4,6,10,12,16,18], "undef limit" );
is_deeply( S('10000000000000000000','10000000000000001000',
             [[1,0], map { [1,4*$_*($_+1)] } 1..15]), [], "16 forms, no solutions" );
is( scalar sieve_linear_forms(1,1000,[map {[$_,1]} 1..3]), 10, "scalar context counts" );

# Empty ranges, wheel collapse, endpoints, ordering
is_deeply( S(10,5,[[1,1]]), [], "empty when lo > hi" );
is_deeply( S(1,100,[[1,0],[1,1],[1,2]]), [], "mod 3 admits nothing" );
is_deeply( S(6,500,[[1,0],[1,6],[1,12],[1,18],[1,24]]), [], "mod 5 admits nothing" );
is_deeply( S(1,100,[[1,0],[1,2],[1,-2]]), [5], "inadmissible, but 5 is a solution" );
is_deeply( S(11,17,[[1,0],[1,2]]), [11,17], "endpoints, tiny range" );
is_deeply( S(11,107,[[1,0],[1,2]]), [11,17,29,41,59,71,101,107], "endpoints, sieved range" );
is_deeply( S(2,11,[[1,0],[1,1]]), [2], "sieving prime at the lower bound" );
is_deeply( S(1,1000,[[3,1],[1,1],[2,1]]), S(1,1000,[[1,1],[2,1],[3,1]]), "form order" );
is_deeply( S(1,100,[[1,1],[1,1],[2,1]]), S(1,100,[[1,1],[2,1]]), "duplicate forms" );

# Negative ranges and coefficients
is_deeply( S(-300,-1,[[-1,0],[-2,-1]]), brute(-300,-1,[[-1,0],[-2,-1]]), "negative interval" );
is_deeply( S(1,100,[[-1,50],[1,10]]), brute(1,100,[[-1,50],[1,10]]), "form crossing zero" );
is_deeply( S('-1000000000000000000500','-1000000000000000000000',[[-1,0],[-1,2]]),
           brute('-1000000000000000000500','-1000000000000000000000',[[-1,0],[-1,2]]),
           "large negative bounds" );
is_deeply( S('-100000000000000000',20,[[1,0],[1,2]]), [3,5,11,17], "huge negative start" );
is_deeply( S(-20,20,[[-1,0]]), [-19,-17,-13,-11,-7,-5,-3,-2], "negative a" );

# Cunningham chains and symmetric constellations
is_deeply( S(1,2000,[[1,0],[2,1],[4,3],[8,7],[16,15]]),
           brute(1,2000,[[1,0],[2,1],[4,3],[8,7],[16,15]]), "Cunningham, 1st kind, length 5" );
is( first_m([[1,0],[2,1],[4,3],[8,7],[16,15],[32,31]]), 89, "least Cunningham chain, 1st kind, length 6" );
is( first_m([[1,0],[2,-1],[4,-3],[8,-7],[16,-15]]), 1531, "least Cunningham chain, 2nd kind, length 5" );
is_deeply( S(10,5000,[[1,-6],[1,-2],[1,2],[1,6]]),
           brute(10,5000,[[1,-6],[1,-2],[1,2],[1,6]]), "symmetric quadruplets" );
is_deeply( S(10,10000,[[1,-8],[1,-6],[1,-2],[1,2],[1,6],[1,8]]),
           brute(10,10000,[[1,-8],[1,-6],[1,-2],[1,2],[1,6],[1,8]]), "symmetric sextuplets" );

# Least Chernick universal Carmichael numbers with n prime factors (A033502)
sub chernick {
  my $n = shift;
  my $scale = powint(2, $n > 4 ? $n-4 : 0);
  my $forms = [ map { [mulint($_,$scale),1] } (6, 12, map { mulint(9,powint(2,$_)) } 1..$n-2) ];
  my $m = sieve_linear_forms_next(0, $forms);
  return vecprod(map { addint(mulint($_->[0],$m),1) } @$forms);
}
is_deeply( [map { chernick($_) } 3..5], ['1729','63973','26641259752490421121'], "Chernick Carmichael numbers" );

# 21 forms, far too many to complete in a wheel
SKIP: {
  skip "Slow without XS", 1 unless $usexs;
  my $forms = [[1,0], map { [1, 9699690*$_] } 1..20];
  my $A = '10000000000000000000000';
  is_deeply( S($A,addint($A,2000),$forms), brute($A,addint($A,2000),$forms), "21 forms, multi-precision" );
}

# No solution exists
is( sieve_linear_forms_next(3,[[1,0],[1,2],[1,4]]), undef, "inadmissible: none" );
is( sieve_linear_forms_next(2,[[1,0],[1,2],[1,4]]), 3, "inadmissible: the last one" );
is( sieve_linear_forms_next(0,[[1,0],[-1,0]]), undef, "opposing signs: none" );
is( sieve_linear_forms_next(0,[[1,0],[0,9]]), undef, "composite constant: none" );
is( sieve_linear_forms_next(0,[[1009,1009]]), undef, "composite gcd: none" );
is( sieve_linear_forms_next(0,[[2,6],[1,0]]), undef, "gcd > 1, solution below start: none" );
is( sieve_linear_forms_next(-1000,[[1,0]]), 2, "negative start" );
is( sieve_linear_forms_next(0,[[0,7]]), 1, "only a prime constant" );

# Above 2^64
{
  my $lo = powint(10,25);
  my @exp = grep { is_prime(addint($_,2)) } grep { is_prime($_) } map { addint($lo,$_) } 0 .. 3000;
  is_deeply( S($lo,addint($lo,3000),[[1,0],[1,2]]), [map {"$_"} @exp], "twin primes above 2^64" );
  is( "".sieve_linear_forms_next($lo,[[1,0],[1,2]]), "$exp[0]", "next twin above 2^64" ) if @exp;
}
{
  my $a = powint(10,18);
  my @exp = grep { is_prime(addint(mulint($a,$_),1)) } 1..500;
  is_deeply( S(1,500,[[$a,1]]), [map {"$_"} @exp], "form values above 2^64, one form" );
}

# Errors
ok( !eval { sieve_linear_forms(1,10,[]); 1 }, "empty form list croaks" );
ok( !eval { sieve_linear_forms(1,10,[[1]]); 1 }, "malformed form croaks" );
ok( !eval { sieve_linear_forms(1,10,5); 1 }, "non-arrayref croaks" );
ok( !eval { sieve_linear_forms(1,10,[[1,0]],-1); 1 }, "negative limit croaks" );

done_testing();
