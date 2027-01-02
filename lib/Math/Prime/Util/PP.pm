package Math::Prime::Util::PP;
use strict;
use warnings;
use Carp qw/carp croak confess/;
use Scalar::Util qw/looks_like_number refaddr reftype/;

BEGIN {
  $Math::Prime::Util::PP::AUTHORITY = 'cpan:DANAJ';
  $Math::Prime::Util::PP::VERSION = '0.76';
}

our $BIGINTVERSION = 0.0;
BEGIN {
  do { require Math::BigInt;  Math::BigInt->import(try=>"GMP,GMPz,LTM,Pari"); }
    unless defined $Math::BigInt::VERSION;
  $BIGINTVERSION = $Math::BigInt::VERSION;
  $BIGINTVERSION =~ s/^(\d+)\.(\d+).*/$1.$2/;
}

# The Pure Perl versions of all the Math::Prime::Util routines.
#
# Some of these will be relatively similar in performance, some will be
# very slow in comparison.
#
# Most of these are pretty simple.  Also, you really should look at the C
# code for more detailed comments, including references to papers.

BEGIN {
  use constant MPU_MAXBITS     => (~0 == 4294967295) ? 32 : 64;
  use constant MPU_64BIT       => MPU_MAXBITS == 64;
  use constant MPU_32BIT       => MPU_MAXBITS == 32;
 #use constant MPU_MAXPARAM    => MPU_32BIT ? 4294967295 : 18446744073709551615;
 #use constant MPU_MAXDIGITS   => MPU_32BIT ? 10 : 20;
  use constant MPU_MAXPRIME    => MPU_32BIT ? 4294967291 : 18446744073709551557;
  use constant MPU_MAXPRIMEIDX => MPU_32BIT ?  203280221 :  425656284035217743;
  use constant MPU_HALFWORD    => MPU_32BIT ? 65536 : 4294967296;
  use constant UVPACKLET       => MPU_32BIT ? 'L' : 'Q';
  use constant MPU_INFINITY    => (65535 > 0+'inf') ? 20**20**20 : 0+'inf';
  use constant INTMAX          => ~0;
  use constant INTMIN          => MPU_32BIT ? -2147483648 : -9223372036854775808;
  use constant SINTMAX         => (INTMAX >> 1);
  use constant B_PRIM235       => Math::BigInt->new("30");
  use constant PI_TIMES_8      => 25.13274122871834590770114707;
  use constant MAX_RANDOM_BITS => 4294967295;
  use constant MAX_RANDOM_DIGITS => 4294967295;
  use constant MAX_BIT_INDEX   => 4294967295;
}

# TODO: Change this whole file to use this / tobigint
our $_BIGINT;
*_BIGINT = \$Math::Prime::Util::_BIGINT;


# By using these aliases, we call into the main code instead of
# to the PP function.
#
# If we have turned off XS, then this will call the PPFE or direct function.
# This might be the same, but if the PPFE does input validation it will
# be slower (albeit every call will be validated).
#
# Otherwise, we'll go to the XS function, which will either handle it
# directly (e.g. we've broken down the input into smaller values which
# the XS code can handle), or call the GMP backend, otherwise call here.
#
# For the usual case where we have XS, this is significantly faster.  The
# aliases make the code here much easier to read.  An alternate
# implementation would be to make the perl subs here use a pp_{...} prefix.


*tobigint = \&Math::Prime::Util::_to_bigint;
*maybetobigint = \&Math::Prime::Util::_maybe_bigint;
*maybetobigintall = \&Math::Prime::Util::_maybe_bigint_allargs;
*_bigint_to_int = \&Math::Prime::Util::_bigint_to_int;
*getconfig = \&Math::Prime::Util::prime_get_config;

BEGIN {  # These should happen at compile time to take advantage of custom ops
*canonicalized_integer = \&Math::Prime::Util::_canonicalized_integer;
*canonicalize_integers = \&Math::Prime::Util::_canonicalize_integers;
*validate_integer = \&Math::Prime::Util::_validate_integer;
*validate_integer_nonneg = \&Math::Prime::Util::_validate_integer_nonneg;
*validate_integer_positive = \&Math::Prime::Util::_validate_integer_positive;
*validate_integer_abs = \&Math::Prime::Util::_validate_integer_abs;
*Maddint = \&Math::Prime::Util::addint;
*Msubint = \&Math::Prime::Util::subint;
*Mmulint = \&Math::Prime::Util::mulint;
*Mdivint = \&Math::Prime::Util::divint;
*Mmodint = \&Math::Prime::Util::modint;
*Mcdivint = \&Math::Prime::Util::cdivint;
*Mpowint = \&Math::Prime::Util::powint;
*Madd1int = \&Math::Prime::Util::add1int;
*Msub1int = \&Math::Prime::Util::sub1int;
*Mis_odd = \&Math::Prime::Util::is_odd;
*Mis_even = \&Math::Prime::Util::is_even;
*Mcmpint = \&Math::Prime::Util::cmpint;
*Mkronecker = \&Math::Prime::Util::kronecker;
# Mis_square
*Mdrand = \&Math::Prime::Util::drand;
*Mirand32 = \&Math::Prime::Util::irand32;
*Mirand64 = \&Math::Prime::Util::irand64;
}

*Mtoint = \&Math::Prime::Util::toint;
*Mmuladdint = \&Math::Prime::Util::muladdint;
*Mmulsubint = \&Math::Prime::Util::mulsubint;
*Mabsint = \&Math::Prime::Util::absint;
*Msqrtint = \&Math::Prime::Util::sqrtint;
*Mrootint = \&Math::Prime::Util::rootint;
*Mlogint = \&Math::Prime::Util::logint;
*Mnegint = \&Math::Prime::Util::negint;
*Mlshiftint = \&Math::Prime::Util::lshiftint;
*Mrshiftint = \&Math::Prime::Util::rshiftint;
*Mdivrem  = \&Math::Prime::Util::divrem;
*Mtdivrem = \&Math::Prime::Util::tdivrem;
*Mfloor_sum = \&Math::Prime::Util::floor_sum;

*Maddmod = \&Math::Prime::Util::addmod;
*Msubmod = \&Math::Prime::Util::submod;
*Mmulmod = \&Math::Prime::Util::mulmod;
*Mdivmod = \&Math::Prime::Util::divmod;
*Mpowmod = \&Math::Prime::Util::powmod;
*Minvmod = \&Math::Prime::Util::invmod;
*Mrootmod = \&Math::Prime::Util::rootmod;
*Mmuladdmod = \&Math::Prime::Util::muladdmod;
*Mmulsubmod = \&Math::Prime::Util::mulsubmod;

*Mgcd = \&Math::Prime::Util::gcd;
*Mlcm = \&Math::Prime::Util::lcm;
*Mgcdext = \&Math::Prime::Util::gcdext;
*Mfactor = \&Math::Prime::Util::factor;
*Mfactor_exp = \&Math::Prime::Util::factor_exp;
*Mtrial_factor = \&Math::Prime::Util::trial_factor;
*Mdivisors = \&Math::Prime::Util::divisors;
*Mdivisor_sum = \&Math::Prime::Util::divisor_sum;
*Mis_prob_prime = \&Math::Prime::Util::is_prob_prime;
*Mis_prime = \&Math::Prime::Util::is_prime;
*Mis_semiprime = \&Math::Prime::Util::is_semiprime;
*Mis_prime_power = \&Math::Prime::Util::is_prime_power;
*Mis_power = \&Math::Prime::Util::is_power;
*Mis_square_free = \&Math::Prime::Util::is_square_free;
*Mis_congruent = \&Math::Prime::Util::is_congruent;
*Mis_divisible = \&Math::Prime::Util::is_divisible;
*Mchinese = \&Math::Prime::Util::chinese;
*Mvaluation = \&Math::Prime::Util::valuation;
*Mmoebius = \&Math::Prime::Util::moebius;
*Mmertens = \&Math::Prime::Util::mertens;
*Mtotient = \&Math::Prime::Util::euler_phi;
*Mfactorial = \&Math::Prime::Util::factorial;
*Mfalling_factorial = \&Math::Prime::Util::falling_factorial;
*Mprimorial = \&Math::Prime::Util::primorial;
*Mpn_primorial = \&Math::Prime::Util::pn_primorial;
*Mbinomial = \&Math::Prime::Util::binomial;
*Mstirling = \&Math::Prime::Util::stirling;
*Mpowersum = \&Math::Prime::Util::powersum;
*Murandomm = \&Math::Prime::Util::urandomm;
*Murandomb = \&Math::Prime::Util::urandomb;
*Mnext_prime = \&Math::Prime::Util::next_prime;
*Mprev_prime = \&Math::Prime::Util::prev_prime;
*Mprime_count = \&Math::Prime::Util::prime_count;
*Mlucasumod = \&Math::Prime::Util::lucasumod;
*Mznorder = \&Math::Prime::Util::znorder;
*Mhclassno = \&Math::Prime::Util::hclassno;
*Mlegendre_phi = \&Math::Prime::Util::legendre_phi;

*Mvecall = \&Math::Prime::Util::vecall;
*Mvecany = \&Math::Prime::Util::vecany;
*Mvecnone = \&Math::Prime::Util::vecnone;
*Mvecsum = \&Math::Prime::Util::vecsum;
*Mvecprod = \&Math::Prime::Util::vecprod;
*Mvecuniq = \&Math::Prime::Util::vecuniq;
*Mvecmin = \&Math::Prime::Util::vecmin;
*Mvecmax = \&Math::Prime::Util::vecmax;
*Mvecfirst = \&Math::Prime::Util::vecfirst;
*Mvecsort = \&Math::Prime::Util::vecsort;
*Mvecsorti = \&Math::Prime::Util::vecsorti;
*Mvecslide = \&Math::Prime::Util::vecslide;
*Mtoset = \&Math::Prime::Util::toset;
*Msetinsert = \&Math::Prime::Util::setinsert;
*Msetcontains = \&Math::Prime::Util::setcontains;
*Msetunion = \&Math::Prime::Util::setunion;
*Msetintersect = \&Math::Prime::Util::setintersect;

*Mfromdigits = \&Math::Prime::Util::fromdigits;
*Mtodigits = \&Math::Prime::Util::todigits;
*Mtodigitstring = \&Math::Prime::Util::todigitstring;

*Mprimes = \&Math::Prime::Util::primes;
*Mfordivisors = \&Math::Prime::Util::fordivisors;
*Mforprimes = \&Math::Prime::Util::forprimes;
*MLi = \&Math::Prime::Util::LogarithmicIntegral;
*Mprime_omega = \&Math::Prime::Util::prime_omega;
*Mnth_prime_upper = \&Math::Prime::Util::nth_prime_upper;
*Mprime_power_count = \&Math::Prime::Util::prime_power_count;
*Msemiprime_count = \&Math::Prime::Util::semiprime_count;

BEGIN {
if (defined $Math::Prime::Util::GMP::VERSION && $Math::Prime::Util::GMP::VERSION >= 0.53) {
  *Saddint = \&Math::Prime::Util::GMP::addint;
  *Ssubint = \&Math::Prime::Util::GMP::subint;
  *Smulint = \&Math::Prime::Util::GMP::mulint;
  *Sdivint = \&Math::Prime::Util::GMP::divint;
  *Spowint = \&Math::Prime::Util::GMP::powint;
  *Surandomm = \&Math::Prime::Util::GMP::urandomm;
} else {
  *Saddint = \&Math::Prime::Util::addint;
  *Ssubint = \&Math::Prime::Util::subint;
  *Smulint = \&Math::Prime::Util::mulint;
  *Sdivint = \&Math::Prime::Util::divint;
  *Spowint = \&Math::Prime::Util::powint;
  *Surandomm = \&Math::Prime::Util::urandomm;
}
}

sub _upgrade_to_float {
  do { require Math::BigFloat; Math::BigFloat->import(); }
    if !defined $Math::BigFloat::VERSION;
  Math::BigFloat->new(@_);
}

# Get the accuracy of variable x, or the max default from BigInt/BigFloat
# One might think to use ref($x)->accuracy() but numbers get upgraded and
# downgraded willy-nilly, and it will do the wrong thing from the user's
# perspective.
sub _find_big_acc {
  my($x) = @_;
  my $b;

  $b = $x->accuracy() if ref($x) =~ /^Math::Big/;
  return $b if defined $b;

  my($i,$f);
  $i = Math::BigInt->accuracy();
  $f = defined $Math::BigFloat::VERSION ? Math::BigFloat->accuracy() : undef;
  return (($i > $f) ? $i : $f)   if defined $i && defined $f;
  return $i if defined $i;
  return $f if defined $f;

  $i = Math::BigInt->div_scale();
  $f = defined $Math::BigFloat::VERSION ? Math::BigFloat->div_scale() : undef;
  return (($i > $f) ? $i : $f)   if defined $i && defined $f;
  return $i if defined $i;
  return $f if defined $f;
  return 18;
}

# Only used by RiemannZeta.  TODO: refactor to remove this.
sub _bfdigits {
  my($wantbf, $xdigits) = (0, 17);
  if (defined $bignum::VERSION || ref($_[0]) =~ /^Math::Big/) {
    do { require Math::BigFloat; Math::BigFloat->import(); }
      if !defined $Math::BigFloat::VERSION;
    if (ref($_[0]) eq 'Math::BigInt') {
      my $xacc = ($_[0])->accuracy();
      $_[0] = Math::BigFloat->new($_[0]);
      ($_[0])->accuracy($xacc) if $xacc;
    }
    $_[0] = Math::BigFloat->new("$_[0]") if ref($_[0]) ne 'Math::BigFloat';
    $wantbf = _find_big_acc($_[0]);
    $xdigits = $wantbf;
  }
  ($wantbf, $xdigits);
}


# Be careful optimizing this without consideration.
# When XS is enabled, this is never used.
#
# Most paths use this as if it were:
#   canonicalized_result() with good internal input we just want to shape
# but some paths use this as if it were:
#   validated_result() with user input to be validated + canonicalized
#
# What we have here is conservative, with only one fast path for small ints.
#
sub _canonicalized_integer {
  my $n = $_[0];
  if (defined $n) {
    return 0+$n if !ref($n) && $n =~ /\A[+-]?\d{1,9}\z/;
    validate_integer($n);
    $n = tobigint($n) if ref($n);
  }
  $n;
}

sub _validate_integer {
  my($n) = @_;
  croak "Parameter must be defined" if !defined $n;

  my $refn = ref($n);

  if (!$refn) {   # Typical case, an integer or string
    croak "Parameter '$n' must be an integer"
      if $n eq '' || ($n =~ tr/0123456789//c && $n !~ /^([+-]?)\d+\z/);
    substr($_[0],0,1,'') if $1 && (substr($n,0,1) eq '+' || $n eq '-0');
    $_[0] = maybetobigint($n) if $n >= INTMAX || $n <= INTMIN;
    $_[0] = 0 + $_[0] unless ref($_[0]);
  } elsif ($refn eq 'Math::BigInt') {
    croak "Parameter '$n' must be an integer" unless $n->is_int;
    if ($n->is_negative) { $_[0]=_bigint_to_int($_[0]) if $n >= INTMIN; }
    else                 { $_[0]=_bigint_to_int($_[0]) if $n <= INTMAX; }
  } elsif (defined $_BIGINT && $refn eq $_BIGINT) {
    $_[0] = _bigint_to_int($_[0]) if $n <= INTMAX && $n >= INTMIN;
  } else {
    $_[0] = "$_[0]";
    return _validate_integer($_[0]);
  }
  $_[0]->upgrade(undef) if ref($_[0]) eq 'Math::BigInt' && $_[0]->upgrade();
  1;
}
sub _validate_integer_nonneg {
  my($n) = @_;
  croak "Parameter must be defined" if !defined $n;

  my $refn = ref($n);

  if (!$refn) {   # Typical case, an integer or string
    croak "Parameter '$n' must be a non-negative integer"
      if $n eq '' || ($n =~ tr/0123456789//c && $n !~ /^(\+?)\d+\z/) || $n < 0;
    substr($_[0],0,1,'') if $1 && substr($n,0,1) eq '+';
    # If probably a bigint, do the upgrade, then verify for edge cases.
    $_[0] = maybetobigint($n) if $n >= INTMAX;
    $_[0] = 0 + $_[0] unless ref($_[0]);
  } elsif ($refn eq 'Math::BigInt') {
    croak "Parameter '$n' must be a non-negative integer"
      if !$n->is_int || $n->is_negative;
    $_[0] = _bigint_to_int($_[0]) if $n <= INTMAX;
  } elsif (defined $_BIGINT && $refn eq $_BIGINT) {
    croak "Parameter '$n' must be a non-negative integer" if $n < 0;
    $_[0] = _bigint_to_int($_[0]) if $n <= INTMAX;
  } else {
     $_[0] = "$_[0]";
     return _validate_integer_nonneg($_[0]);
  }
  $_[0]->upgrade(undef) if ref($_[0]) eq 'Math::BigInt' && $_[0]->upgrade();
  1;
}
sub _validate_integer_positive {
  _validate_integer($_[0]);
  croak "Parameter '$_[0]' must be a positive integer"
    if "$_[0]" < 1;
  1;
}
sub _validate_integer_abs {
  if (ref($_[0])) {
    $_[0] = -$_[0] if $_[0] < 0;
  } else {
    $_[0] =~ s/^-// if defined $_[0] && $_[0] =~ /^-/;
  }
  _validate_integer($_[0]);
}

sub _is_aref {
  my $type = reftype($_[0]);
  defined($type) && $type eq 'ARRAY';
}
sub _is_href {
  my $type = reftype($_[0]);
  defined($type) && $type eq 'HASH';
}
sub _is_cref {
  my $type = reftype($_[0]);
  defined($type) && $type eq 'CODE';
}
sub _is_sref {
  my $type = reftype($_[0]);
  # Return true if we can write a scalar in it, regardless of current contents.
  defined($type) && ($type eq 'SCALAR' || $type eq 'REF');
}

sub _try_real_gmp_func {
  my($fref, $ver, $x) = @_;
  return undef unless defined $Math::Prime::Util::GMP::VERSION &&
                      $Math::Prime::Util::GMP::VERSION >= $ver;

  # For Math::BigInt input we could return Mtoint($str), FP, or full BigFloat.

  if (!ref($x) || ref($x) eq 'Math::BigInt') {
    my $fr = 0.0 + $fref->($x, 40);  # enough for full long double
    return $fr if !ref($x) || ($fr < 1e15 && $fr > -1e15);
  }
  my $dig = _find_big_acc($x);
  if (ref($x) && ref($x) ne 'Math::BigFloat') {
    $dig = length($x) > $dig  ?  length($x)  :  $dig;
  }
  my $str = $fref->($x, $dig);
  return _upgrade_to_float($str);
}

sub _binary_search {
  my($n, $lo, $hi, $sub, $exitsub) = @_;
  while ($lo < $hi) {
    my $mid = $lo + int(($hi-$lo) >> 1);
    return $mid if defined $exitsub && $exitsub->($n,$lo,$hi);
    if ($sub->($mid) < $n) { $lo = $mid+1; }
    else                   { $hi = $mid;   }
  }
  return $lo-1;
}

################################################################################

sub _truncate_bigfloat_to_string {
  my $ns;
  if (Math::BigFloat->can('bint')) { $ns = $_[0]->copy->bint->bstr; }
  elsif ($_[0]->{sign} eq '+')     { $ns = $_[0]->copy->bfloor->bstr; }
  else                             { $ns = $_[0]->copy->bceil->bstr; }
  $ns =~ s/\.0*$//;
  return $ns;
}

sub toint {
  croak "toint: requires an argument" unless @_;
  my($n) = @_;
  return 0 unless defined $n && length("$n");   # undef and "" return 0
  my $ns = "$n";

  if (ref($n)) {
    $n = _truncate_bigfloat_to_string($n) if ref($n) eq 'Math::BigFloat';
  } else {
    $ns =~ s/\A[ \t\r\n\f\x0b]+//;
    $ns =~ s/[ \t\r\n\f\x0b]+\z//;
    croak "toint: '$ns' is not a valid number" unless length($ns);

    if (index($ns, '_') >= 0) {
      my $digit = $ns =~ /\A[+-]?0[xX]/ ? '[0-9A-Fa-f]' :
                  $ns =~ /\A[+-]?0[oO]/ ? '[0-7]' :
                  $ns =~ /\A[+-]?0[bB]/ ? '[01]' : '[0-9]';
      1 while $ns =~ s/($digit)_($digit)/$1$2/g;
      croak "toint: '$ns' is not a valid number" if index($ns, '_') >= 0;
    }
    $n = $ns;

    if ($ns =~ /\A([+-]?)0[xX]([0-9a-fA-F]+)\z/) {
      my($sign, $digits) = ($1, $2);
      my $r = fromdigits($digits, 16);
      return $sign eq '-' ? negint($r) : $r;
    }
    if ($ns =~ /\A([+-]?)0[bB]([01]+)\z/) {
      my($sign, $digits) = ($1, $2);
      my $r = fromdigits($digits, 2);
      return $sign eq '-' ? negint($r) : $r;
    }
    if ($ns =~ /\A([+-]?)0[oO]([0-7]+)\z/) {
      my($sign, $digits) = ($1, $2);
      my $r = fromdigits($digits, 8);
      return $sign eq '-' ? negint($r) : $r;
    }
    croak "toint: '$ns' is not a valid number"
      if $ns =~ /\A[+-]?0[xXbBoO]/;

    # Be careful with int($ns) on non-NV input, as it is limited to NV's
    # precision.  We should be able to use 1 << _nvmantbits() as the unsigned
    # threshold, but for various reasons we are being very conservative.
    # In XS we can safely and efficiently discover the full values.
    if ($ns !~ tr/0-9//c) {
      my $max = MPU_32BIT ?  4294967295 :  70368744177664;  # 2^46
      return int($ns) if $n < $max;
    } elsif ($ns =~ /\A[-]\d+\z/) {
      my $min = MPU_32BIT ? -2147483648 : -35184372088832;  # -2^45
      return int($ns) if $n > $min;
    } else {
      croak "toint: '$ns' is not a valid number"
        if ($ns =~ /\A[+-]?(?:[0-9]|\.)/ || $ns =~ /\A[+-]?\z/) &&
           $ns !~ /\A[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\z/;
      $n = _truncate_bigfloat_to_string(_upgrade_to_float($ns));
    }
  }
  croak "toint: '$ns' is not a valid number" if $n =~ tr/-0-9//c;
  validate_integer($n);
  if (ref($n)) {
    Math::Prime::Util::_load_bigint() unless defined $_BIGINT;
    $n = tobigint($n) if ref($n) ne $_BIGINT;
  }
  $n;
}

sub _fromhex {
  my($hstr) = @_;
  $hstr =~ s/^0+//;
  return 0 unless length($hstr);
  return hex($hstr) if length($hstr) <= 8;
  if (MPU_MAXBITS >= 64 && length($hstr) <= 16) {
    my $lo = hex(substr($hstr,-8,8,''));
    return (hex($hstr) << 32) | $lo;
  }
  tobigint("0x$hstr");
}
sub _frombytes {
  my($bytes) = @_;
  if (defined $_BIGINT) {
    if ($_BIGINT eq 'Math::GMPz') {
      my $r = Math::GMPz::Rmpz_init();
      Math::GMPz::Rmpz_import($r, length($bytes), 1, 1, 1, 0, $bytes);
      return $r;
    }
    return Math::BigInt->from_bytes($bytes)
      if $_BIGINT eq 'Math::BigInt' && Math::BigInt->can('from_bytes');
  }
  return _fromhex(unpack("H*", $bytes));
}

################################################################################
################################################################################

my $_precalc_size = 2;
our @_primes_small = (0,2);
my $_prime_count_small;
sub _sieve_prime_list {
  my($limit) = @_;
  my $sieveref = _sieve_erat_string($limit);
  my $primes = [0,2];
  push @$primes, 2*pos($$sieveref)-1 while $$sieveref =~ m/0/g;
  $primes;
}
{
  my $_init_precalc_size = 5003;
  _register_free_sub(sub {
    undef $_prime_count_small;
    if ($_precalc_size > $_init_precalc_size) {
      my $primes = _sieve_prime_list($_init_precalc_size);
      # Publish the replacement array storage and its limit together.
      ($_precalc_size, *_primes_small) = ($_init_precalc_size, $primes);
    }
  });
  _expand_prime_cache($_init_precalc_size);
}
sub _expand_prime_cache {
  my($N) = @_;
  if ($N > $_precalc_size) {
    if ($_primes_small[-1] < 7) {
      @_primes_small = (0,2);
      my $sieveref = _sieve_erat_string($N);
      push @_primes_small, 2*pos($$sieveref)-1 while $$sieveref =~ m/0/g;
    } else {
      my($lo,$hi) = ($_primes_small[-1] + 2, $N | 0x1);
      my($BASE, $sieveref) = ($lo-2, _sieve_segment($lo, $hi));
      push @_primes_small, $BASE+2*pos($$sieveref) while $$sieveref =~ m/0/g;
    }
    $_precalc_size = $N;
  }
  return $_primes_small[-1];
}


my @_prime_next_small = (
   2,2,3,5,5,7,7,11,11,11,11,13,13,17,17,17,17,19,19,23,23,23,23,
   29,29,29,29,29,29,31,31,37,37,37,37,37,37,41,41,41,41,43,43,47,
   47,47,47,53,53,53,53,53,53,59,59,59,59,59,59,61,61,67,67,67,67,67,67,71);

# For wheel-30
#my @_prime_indices = (1, 7, 11, 13, 17, 19, 23, 29);
#my @_nextwheel30 = (1,7,7,7,7,7,7,11,11,11,11,13,13,17,17,17,17,19,19,23,23,23,23,29,29,29,29,29,29,1);
#my @_prevwheel30 = (29,29,1,1,1,1,1,1,7,7,7,7,11,11,13,13,13,13,17,17,19,19,19,19,23,23,23,23,23,23);
my @_wheeladvance30 = (1,6,5,4,3,2,1,4,3,2,1,2,1,4,3,2,1,2,1,4,3,2,1,6,5,4,3,2,1,2);
my @_wheelretreat30 = (1,2,1,2,3,4,5,6,1,2,3,4,1,2,1,2,3,4,1,2,1,2,3,4,1,2,3,4,5,6);

sub _tiny_prime_count {
  my($n) = @_;
  return if $n >= $_primes_small[-1];
  my $j = $#_primes_small;
  my $i = 1 + ($n >> 4);
  while ($i < $j) {
    my $mid = ($i+$j)>>1;
    if ($_primes_small[$mid] <= $n) { $i = $mid+1; }
    else                            { $j = $mid;   }
  }
  return $i-1;
}
sub _small_prime_list {
  my $primes = \@_primes_small;
  if ($primes->[-1] < 16381) {  # Largest prime at or below 16383.
    $primes = _sieve_prime_list(16384);
    ($_precalc_size, *_primes_small) = (16384, $primes) if $_precalc_size < 16384;
  }
  $primes;
}
sub _small_prime_counts {
  my $counts = $_prime_count_small;
  return $counts if defined $counts;

  my $primes = _small_prime_list();
  my @counts;
  my($pc, $pi) = (0, 1);
  for my $i (0 .. 16383) {
    if ($pi <= $#$primes && $primes->[$pi] == $i) {
      $pc++;
      $pi++;
    }
    $counts[$i] = $pc;
  }
  $counts = \@counts;
  $_prime_count_small = $counts;
  $counts;
}

sub _is_prime7 {  # n must not be divisible by 2, 3, or 5
  my($n) = @_;

  $n = _bigint_to_int($n) if ref($n) && $n <= INTMAX;

  if (ref($n)) {
    # Check div by 7,11,13,17,19,23,29;  then by 31,37,...,109,113
    return 0 unless Mgcd($n,215656441) == 1;
    return 0 unless Mgcd($n,'4885866070719029716366506343847722513') == 1;
    return 0 unless _miller_rabin_2($n);
    if (Mcmpint($n,"18446744073709551615") <= 0) {
      return is_almost_extra_strong_lucas_pseudoprime($n) ? 2 : 0;
    }
    return is_extra_strong_lucas_pseudoprime($n) ? 1 : 0;
  }

  if ($n < 61*61) {
    foreach my $i (qw/7 11 13 17 19 23 29 31 37 41 43 47 53 59/) {
      return 2 if $i*$i > $n;
      return 0 if !($n % $i);
    }
    return 2;
  }

  return 0 if !($n %  7) || !($n % 11) || !($n % 13) || !($n % 17) ||
              !($n % 19) || !($n % 23) || !($n % 29) || !($n % 31) ||
              !($n % 37) || !($n % 41) || !($n % 43) || !($n % 47) ||
              !($n % 53) || !($n % 59);

  # We could do:
  #   return is_strong_pseudoprime($n, (2,299417)) if $n < 19471033;
  # or:
  #   foreach my $p (@_primes_small[18..168]) {
  #     last if $p > $limit;
  #     return 0 unless $n % $p;
  #   }
  #   return 2;

  if ($n <= 1_500_000) {
    my $limit = int(sqrt($n));
    my $i = 61;
    while (($i+30) <= $limit) {
      return 0 unless ($n% $i    ) && ($n%($i+ 6)) &&
                      ($n%($i+10)) && ($n%($i+12)) &&
                      ($n%($i+16)) && ($n%($i+18)) &&
                      ($n%($i+22)) && ($n%($i+28));
      $i += 30;
    }
    for my $inc (6,4,2,4,2,4,6,2) {
      last if $i > $limit;
      return 0 if !($n % $i);
      $i += $inc;
    }
    return 2;
  }

  if ($n < 154639673381) {   # BPSW seems to be faster after this
    # Deterministic set of Miller-Rabin tests.  If the MR routines can handle
    # bases greater than n, this can be simplified.  This covers all 64-bit
    # inputs, even though we restrict it to smaller inputs for performance.
    my @b;
    # n > 1_000_000 because of the previous block.
    if    ($n <         19471033) {@b=(2,299417)}
    elsif ($n <         38010307) {@b=(2,9332593)}
    elsif ($n <        316349281) {@b=(11000544,31481107)}             # 2 bases
    elsif ($n <       4759123141) {@b=(2,7,61)}
    elsif ($n <     154639673381) {@b=(15,176006322,4221622697)}       # 3 bases
    elsif ($n <   47636622961201) {@b=(2,2570940,211991001,3749873356)}# 4 bases
    elsif ($n < 3770579582154547) {@b=(2,2570940,880937,610386380,4130785767)}
    else                          {@b=(2,325,9375,28178,450775,9780504,1795265022)}
    return is_strong_pseudoprime($n, @b)  ?  2  :  0;
  }

  # Inlined BPSW
  return 0 unless _miller_rabin_2($n);
  return is_almost_extra_strong_lucas_pseudoprime($n) ? 2 : 0;
}

sub is_prime {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n < 2;

  if (ref($n) eq 'Math::BigInt') {
    # This is faster with Math::BigInt, but not with the other classes.
    return 0 unless Math::BigInt::bgcd($n, B_PRIM235)->is_one;
  } else {
    if ($n < 7) { return ($n == 2) || ($n == 3) || ($n == 5) ? 2 : 0; }
    return 0 if !($n % 2) || !($n % 3) || !($n % 5);
  }
  return _is_prime7($n);
}

# is_prob_prime is the same thing for us.
*is_prob_prime = \&is_prime;

# BPSW probable prime.  No composites are known to have passed this test
# since it was published in 1980, though we know infinitely many exist.
# It has also been verified that no 64-bit composite will return true.
# Slow since it's all in PP and uses bigints.
sub _is_bpsw_prime {
  my($n) = @_;
  return ($n==2 || $n==3 || $n==5) ? 2 : 0  if $n < 7;
  return 0 unless $n % 2;
  return 0 unless _miller_rabin_2($n);
  if ($n <= 18446744073709551615) {
    return is_almost_extra_strong_lucas_pseudoprime($n) ? 2 : 0;
  }
  return is_extra_strong_lucas_pseudoprime($n) ? 1 : 0;
}
sub is_bpsw_prime {
  my($n) = @_;
  validate_integer($n);
  return _is_bpsw_prime($n);
}

# Possible sieve storage:
#   1) vec with mod-30 wheel:   8 bits  / 30
#   2) vec with mod-2 wheel :  15 bits  / 30
#   3) str with mod-30 wheel:   8 bytes / 30
#   4) str with mod-2 wheel :  15 bytes / 30
#
# It looks like using vecs is about 2x slower than strs, and the strings also
# let us do some fast operations on the results.  E.g.
#   Count all primes:
#      $count += $$sieveref =~ tr/0//;
#   Loop over primes:
#      foreach my $s (split("0", $$sieveref, -1)) {
#        $n += 2 + 2 * length($s);
#        .. do something with the prime $n
#      }
#
# We're using method 4, though sadly it is memory intensive relative to the
# other methods.  I will point out that it is 30-60x less memory than sieves
# using an array, and the performance of this function is over 10x that
# of naive sieves.

sub _sieve_erat_string {
  my($end) = @_;
  $end-- if ($end & 1) == 0;
  my $s_end = $end >> 1;

  my $whole = int( $s_end / 15);   # Prefill with 3 and 5 already marked.
  croak "Sieve too large" if $whole > 1_145_324_612;  # ~32 GB string
  my $sieve = '100010010010110' . '011010010010110' x $whole;
  substr($sieve, $s_end+1) = '';   # Ensure we don't make too many entries
  my ($n, $limit) = ( 7, int(sqrt($end)) );
  while ( $n <= $limit ) {
    for (my $s = ($n*$n) >> 1; $s <= $s_end; $s += $n) {
      substr($sieve, $s, 1) = '1';
    }
    do { $n += 2 } while substr($sieve, $n>>1, 1);
  }
  return \$sieve;
}

# TODO: this should be integrated with prime_precalc
{
  my $primary_size_limit = 15000;
  my $primary_sieve_size = 0;
  my $primary_sieve_ref;
  sub _sieve_erat {
    my($end) = @_;

    return _sieve_erat_string($end) if $end > $primary_size_limit;

    if ($primary_sieve_size == 0) {
      $primary_sieve_size = $primary_size_limit;
      $primary_sieve_ref = _sieve_erat_string($primary_sieve_size);
    }
    my $sieve = substr($$primary_sieve_ref, 0, ($end+1)>>1);
    return \$sieve;
  }
  _register_free_sub(sub {
    ($primary_sieve_size, $primary_sieve_ref) = (0,'');
  });
}


sub _sieve_segment {
  my($beg,$end,$limit) = @_;
  $beg = _bigint_to_int($beg) if ref($beg) && $beg <= INTMAX;
  $end = _bigint_to_int($end) if ref($end) && $end <= INTMAX;
  croak "Internal error: segment beg is even" if ($beg % 2) == 0;
  croak "Internal error: segment end is even" if ($end % 2) == 0;
  croak "Internal error: segment end < beg" if $end < $beg;
  croak "Internal error: segment beg should be >= 3" if $beg < 3;
  my $range = int( ($end - $beg) / 2 ) + 1;

  # Prefill with 3 and 5 already marked, and offset to the segment start.
  my $whole = int( ($range+14) / 15);
  my $startp = ($beg % 30) >> 1;
  my $sieve = substr('011010010010110', $startp) . '011010010010110' x $whole;
  # Set 3 and 5 to prime if we're sieving them.
  substr($sieve,0,2) = '00' if $beg == 3;
  substr($sieve,0,1) = '0'  if $beg == 5;
  # Get rid of any extra we added.
  substr($sieve, $range) = '';

  # If the end value is below 7^2, then the pre-sieve is all we needed.
  return \$sieve if $end < 49;

  my $sqlimit = Msqrtint($end);
  $limit = $sqlimit if !defined $limit || $sqlimit < $limit;
  # For large value of end, it's a huge win to just walk primes.

  my($p, $s, $primesieveref) = (7-2, 3, _sieve_erat($limit));
  my $sieve_end = ($end - $beg) >> 1;
  while ( (my $nexts = 1 + index($$primesieveref, '0', $s)) > 0 ) {
    $p += 2 * ($nexts - $s);
    $s = $nexts;
    my $p2 = $p*$p;

    if ($p2 < $beg) {  # Make p2 the next odd multiple of p >= beg
      if ($beg < 2**49) {
        my $f = int(($beg+$p-1)/$p);
        $p2 = $p * ($f + (1-($f&1)));
      } else {
        my $f = Mcdivint($beg,$p);
        $p2 = Mmulint($p, $f + (1-($f&1)));
      }
    }

    # Large bases and small segments often don't hit the segment at all.
    next if $p2 > $end;

    # Inner loop marking multiples of p, divide by 2 to keep loop simpler.
    for ($p2 = ($p2 - $beg) >> 1;  $p2 <= $sieve_end;  $p2 += $p) {
      substr($sieve, $p2, 1) = '1';
    }
  }
  \$sieve;
}

sub _parse_k_args {   # caller must validate n after
  my $name = shift;
  my $defk = shift;
  croak "$name: expected (n) or (n,k)" if @_ != 1 && @_ != 2;
  my($n, $k) = @_;
  if (@_ == 1) {
    $k = $defk;
  } else {
    validate_integer_nonneg($k);
  }
  ($n, $k);
}
sub _parse_powerfree_args {   # caller must validate n after
  my $name = $_[0];
  my($n, $k) = _parse_k_args(@_);
  croak "$name: k must be <= 4294967295" if $k > 4294967295;
  ($n, $k);
}

sub _parse_base_args {   # caller must validate n after
  my $name = shift;
  my $maxb = shift;
  croak "$name: expected (n) or (n,base)" if @_ != 1 && @_ != 2;
  my($n, $b) = @_;
  if (@_ == 1) {
    $b = 10;
  } else {
    validate_integer_nonneg($b);
    croak "$name: invalid base: $b" if $b < 2 || ($maxb && $b > $maxb);
  }
  ($n, $b);
}

sub _parse_range_args {
  my $name = shift;
  my $defbeg = shift;
  croak "$name: expected hi or lo,hi" if @_ != 1 && @_ != 2;
  my($beg, $end) = @_;
  if (@_ == 1) {
    ($beg,$end) = ($defbeg, $beg);
  } else {
    validate_integer_nonneg($beg);
    $beg = $defbeg if $beg < $defbeg;
  }
  validate_integer_nonneg($end);
  ($beg, $end);
}

sub _parse_factor_args {
  my $name = shift;
  my $noptargs = shift;
  croak "$name: expected n and up to $noptargs optional arguments"
    if @_ < 1 || @_ > 1+$noptargs;
  my $n = shift;
  validate_integer_nonneg($n);
  my (@A) = @_;
  validate_integer_nonneg($_) for @A;
  return (canonicalized_integer($n),@A);
}


sub trial_primes {
  my($low,$high) = _parse_range_args("trial_primes",2,@_);
  return if $low > $high;
  my @primes;

  # For a tiny range, just use next_prime calls
  if (($high-$low) < 1000) {
    $low-- if $low >= 2;
    my $curprime = Mnext_prime($low);
    while ($curprime <= $high) {
      push @primes, $curprime;
      $curprime = Mnext_prime($curprime);
    }
    return \@primes;
  }

  # Sieve to 10k then BPSW test
  push @primes, 2  if ($low <= 2) && ($high >= 2);
  push @primes, 3  if ($low <= 3) && ($high >= 3);
  push @primes, 5  if ($low <= 5) && ($high >= 5);
  $low = 7 if $low < 7;
  $low++ if ($low % 2) == 0;
  $high-- if ($high % 2) == 0;
  my $sieveref = _sieve_segment($low, $high, 10000);
  my $n = $low-2;
  while ($$sieveref =~ m/0/g) {
    my $p = $n+2*pos($$sieveref);
    push @primes, $p if _miller_rabin_2($p) && is_extra_strong_lucas_pseudoprime($p);
  }
  return \@primes;
}

sub primes {
  my($low,$high) = _parse_range_args("primes",2,@_);
  my $sref = [];
  return $sref if ($low > $high) || ($high < 2);
  {
    # Keep this array alive if a signal handler replaces the cache during grep.
    my $cached = \@_primes_small;
    return [grep { $_ >= $low && $_ <= $high } @$cached]
      if $high <= $cached->[-1];
  }

  if ($Math::Prime::Util::_GMPfunc{"sieve_primes"} && $Math::Prime::Util::GMP::VERSION >= 0.34) {
    my @pr = Math::Prime::Util::GMP::sieve_primes($low, $high, 0);
    return ref($high) ? [maybetobigintall(@pr)] : \@pr;
  }

  # At some point even the pretty-fast pure perl sieve is going to be a
  # dog, and we should move to trials.  This is typical with a small range
  # on a large base.  More thought on the switchover should be done.
  return trial_primes($low, $high) if ref($low)  eq 'Math::BigInt'
                                   || ref($high) eq 'Math::BigInt'
                                   || ($low > 1_000_000_000_000 && ($high-$low) < int($low/1_000_000));

  push @$sref, 2  if ($low <= 2) && ($high >= 2);
  push @$sref, 3  if ($low <= 3) && ($high >= 3);
  push @$sref, 5  if ($low <= 5) && ($high >= 5);
  $low = 7 if $low < 7;
  $low++ if ($low % 2) == 0;
  $high-- if ($high % 2) == 0;
  return $sref if $low > $high;

  my($n,$sieveref);
  if ($low == 7) {
    $n = 0;
    $sieveref = _sieve_erat($high);
    substr($$sieveref,0,3,'111');
  } else {
    $n = $low-1;
    $sieveref = _sieve_segment($low,$high);
  }
  push @$sref, $n+2*pos($$sieveref)-1 while $$sieveref =~ m/0/g;
  $sref;
}

sub sieve_range {
  my($n, $width, $depth) = @_;
  validate_integer_nonneg($n);
  validate_integer_nonneg($width);
  validate_integer_nonneg($depth);
  croak "sieve_range: width must fit in native unsigned integer" if ref($width);
  croak "sieve_range: depth must fit in native unsigned integer" if ref($depth);
  return wantarray ? () : 0 if $width == 0;

  my @candidates;
  my $start = $n;

  if ($n < 5) {
    push @candidates, (2-$n) if $n <= 2 && $n+$width-1 >= 2;
    push @candidates, (3-$n) if $n <= 3 && $n+$width-1 >= 3;
    push @candidates, (4-$n) if $n <= 4 && $n+$width-1 >= 4 && $depth < 2;
    $start = 5;
    $width -= ($start - $n);
  }

  return scalar(@candidates) + (($width > 0) ? $width : 0)
    if !wantarray && $depth < 2;
  return @candidates, map {$start+$_-$n } 0 .. $width-1 if $depth < 2;
  if (!wantarray && $depth < 5) {
    my $count = scalar(@candidates);
    if ($width > 0) {
      for my $i (0 .. $width-1) {
        my $v = $start + $i;
        $count++ if ($v & 1) && ($depth < 3 || ($v % 3));
      }
    }
    return $count;
  }
  return @candidates, map { $_ - $n }
                      grep { ($_ & 1) && ($depth < 3 || ($_ % 3)) }
                      map { $start+$_ }
                      0 .. $width-1                     if $depth < 5;

  if (!($start & 1)) { $start++; $width--; }
  $width-- if !($width&1);
  return @candidates if $width < 1;

  my $sieveref = _sieve_segment($start, $start+$width-1, $depth);
  my $offset = $start - $n - 2;
  if (!wantarray) {
    my $count = scalar(@candidates);
    $count++ while $$sieveref =~ m/0/g;
    return $count;
  }
  while ($$sieveref =~ m/0/g) {
    push @candidates, $offset + (pos($$sieveref) << 1);
  }
  return @candidates;
}

sub sieve_prime_cluster {
  my($lo,$hi,@cl) = @_;
  my $_verbose = getconfig()->{'verbose'};
  validate_integer_nonneg($lo);
  validate_integer_nonneg($hi);

  return @{Mprimes($lo,$hi)} if scalar(@cl) == 0;

  for my $i (0 .. $#cl) {
    validate_integer_nonneg($cl[$i]);
    croak "sieve_prime_cluster: values must be even" if $cl[$i] & 1;
    croak "sieve_prime_cluster: values must be increasing" if $i > 0 && $cl[$i] <= $cl[$i-1];
  }
  shift @cl if $cl[0] == 0;
  return @{Mprimes($lo,$hi)} if scalar(@cl) == 0;

  return maybetobigintall(
             Math::Prime::Util::GMP::sieve_prime_cluster($lo,$hi,@cl)
         ) if $Math::Prime::Util::_GMPfunc{"sieve_prime_cluster"} && $cl[-1] <= 2147483647;

  unshift @cl, 0;
  my($p,$sievelim,@p) = (17, 3000);
  if (defined $_BIGINT && (ref($lo) || ref($hi))) {
    ($lo,$hi) = map {tobigint($_)} ($lo,$hi) if ref($lo) ne $_BIGINT || ref($hi) ne $_BIGINT;
  }
  $p = 13 if ($hi-$lo) < 50_000_000;
  $p = 11 if ($hi-$lo) <  1_000_000;
  $p =  7 if ($hi-$lo) <     20_000 && $lo < INTMAX;

  # Add any cases under our sieving point.
  if ($lo <= $sievelim) {
    $sievelim = $hi if $sievelim > $hi;
    for my $n (@{Mprimes($lo,$sievelim)}) {
      my $ac = 1;
      for my $ci (1 .. $#cl) {
        if (!Mis_prime($n+$cl[$ci])) { $ac = 0; last; }
      }
      push @p, $n if $ac;
    }
    $lo = Mnext_prime($sievelim);
  }
  return @p if $lo > $hi;

  # Compute acceptable residues.
  my $pr = Mprimorial($p);
  my $startpr = Mmodint($lo,$pr);

  my @acc = grep { ($_ & 1) && $_%3 }  ($startpr .. $startpr + $pr - 1);
  for my $c (@cl) {
    if ($p >= 7) {
      @acc = grep { (($_+$c)%3) && (($_+$c)%5) && (($_+$c)%7) } @acc;
    } else {
      @acc = grep { (($_+$c)%3)  && (($_+$c)%5) } @acc;
    }
  }
  for my $c (@cl) {
    @acc = grep { Mgcd($_+$c,$pr) == 1 } @acc;
  }
  @acc = map { $_-$startpr } @acc;

  print "cluster sieve using ",scalar(@acc)," residues mod $pr\n" if $_verbose;
  return @p if scalar(@acc) == 0;

  # Prepare table for more sieving.
  my @mprimes = @{Mprimes( $p+1, $sievelim)};
  my(@lorem,@vprem);
  for my $pidx (0..$#mprimes) {
    my $p = $mprimes[$pidx];
    $lorem[$pidx] = Mmodint($lo,$p);
    for my $c (@cl) {
      $vprem[$pidx]->[ ($p-($c%$p)) % $p ] = 1;
    }
  }

  # Walk the range in primorial chunks, doing primality tests.
  my($nummr, $numlucas) = (0,0);
  while ($lo <= $hi) {

    my @racc = @acc;

    # Make sure we don't do anything past the limit
    if (($lo+$acc[-1]) > $hi) {
      my $max = Msubint($hi,$lo);
      @racc = grep { $_ <= $max } @racc;
    }

    # Sieve more values using native math
    for my $pidx (0 .. $#mprimes) {
      my $p = $mprimes[$pidx];
      my $rem = $lorem[$pidx];
      @racc = grep { !$vprem[$pidx]->[ ($rem+$_) % $p ] } @racc;
      last unless scalar(@racc);
    }

    # Do final primality tests.
    if ($lo < 1e13) {
      for my $r (@racc) {
        my($good, $p) = (1, $lo + $r);
        for my $c (@cl) {
          $nummr++;
          if (!Mis_prime($p+$c)) { $good = 0; last; }
        }
        push @p, $p if $good;
      }
    } else {
      for my $r (@racc) {
        my($good, $p) = (1, $lo + $r);
        for my $c (@cl) {
          $nummr++;
          if (!_miller_rabin_2($p+$c)) { $good = 0; last; }
        }
        next unless $good;
        for my $c (@cl) {
          $numlucas++;
          if (!Math::Prime::Util::is_extra_strong_lucas_pseudoprime($p+$c)) { $good = 0; last; }
        }
        push @p, $p if $good;
      }
    }

    $lo += $pr;
    if ($lo <= $hi) { # update native remainders
      $lorem[$_] = ($lorem[$_] + $pr) % $mprimes[$_] for 0..$#mprimes;
    }
  }
  print "cluster sieve ran $nummr MR and $numlucas Lucas tests\n" if $_verbose;
  @p;
}

################################################################################
# Linear forms: values of m where f_i(m) = a_i*m + b_i is prime for every
# [a_i, b_i] in a list.
#
# Algebraically:
#   1. Restrict m to the closed interval where every f_i(m) >= 2.
#   2. Eliminate constant forms and non-coprime forms (gcd(a, b) > 1).
#   3. For each prime p <= depth, compute the forbidden residue set
#        B_p = { -b_i * a_i^(-1) mod p : p does not divide a_i }
#      and surviving count |S_p| = p - |B_p|:
#        - |S_p| = 0: obstructed (no m with every f_i(m) > p can survive).
#        - |S_p| = 1: deterministic (m == r_p mod p); combine via CRT into the
#                     affine lattice m = c + M*t.
#        - 2 <= |S_p| < p: sieving prime; pull B_p back along t -> c + M*t as
#                     B'_p = { (r - c) * M^(-1) mod p : r in B_p }.
#   4. Partition [lo, hi] into the disjoint union
#        [lo, mid_lo - 1] U [mid_lo, mid_hi] U [mid_hi + 1, hi]
#      where [mid_lo, mid_hi] is where every f_i(m) > max_sieve_prime.  Test
#      the boundary intervals directly (they hold values equal to sieving
#      primes) and bit-sieve the middle interval over the lattice t.

# Precomputed set-bit positions (0..7) for each byte value.
my @_LF_SET_BITS = map {
  my $byte = $_;
  [grep { $byte & (1 << $_) } 0 .. 7];
} 0 .. 255;

# Compare two validated integers without floating-point rounding on plain
# decimal strings larger than native word size.  Returns -1, 0, or 1.
sub _lf_cmp {
  my ($x, $y) = @_;
  return Msubint($x, $y) <=> 0;
}

# Validate and deduplicate the list of [coeff, const] linear forms.
sub _lf_forms {
  my ($name, $forms) = @_;
  croak "$name: expected array reference" unless ref($forms) eq 'ARRAY';
  croak "$name: at least one [a,b] form is required" unless @$forms;
  croak "$name: too many forms" if @$forms > 997;

  my (@unique_forms, %seen);
  for my $form (@$forms) {
    croak "$name: each form must be an [a,b] array reference"
      unless ref($form) eq 'ARRAY' && @$form == 2;
    my ($coeff, $const) = @$form;
    validate_integer($coeff);
    validate_integer($const);
    push @unique_forms, [$coeff, $const] unless $seen{"$coeff,$const"}++;
  }
  return \@unique_forms;
}

# Intersect [lo, hi] (hi undef = unbounded) with the half-lines where every
# form satisfies coeff*m + const >= $min_val (default 2).
# Returns an empty list if the intersection is empty.
sub _lf_clamp {
  my ($lo, $hi, $forms, $min_val) = @_;
  $min_val = 2 unless defined $min_val;

  for my $form (@$forms) {
    my ($coeff, $const) = @$form;
    if ($coeff == 0) {
      return if _lf_cmp($const, $min_val) < 0;
    } elsif ($coeff > 0) {
      # coeff*m + const >= min_val  <=>  m >= ceil((min_val - const) / coeff)
      my $min_m = Mcdivint(Msubint($min_val, $const), $coeff);
      $lo = $min_m if _lf_cmp($min_m, $lo) > 0;
    } else {
      # coeff*m + const >= min_val  <=>  m <= floor((const - min_val) / (-coeff))
      my $max_m = Mdivint(Msubint($const, $min_val), Mnegint($coeff));
      $hi = $max_m if !defined $hi || _lf_cmp($max_m, $hi) < 0;
    }
  }
  return if defined $hi && _lf_cmp($lo, $hi) > 0;
  return ($lo, $hi);
}

# Order forms once to minimize expected primality-test cost c_i / (1 - p_i):
# test shorter digit lengths first (much smaller c_i), breaking ties by larger
# magnitude (slightly smaller prime probability p_i).
sub _lf_order_forms {
  my ($forms, $lo) = @_;
  return @$forms if @$forms <= 1;

  my @scored;
  for my $form (@$forms) {
    my $abs_str = "" . Mmuladdint($form->[0], $lo, $form->[1]);
    $abs_str =~ s/^-//;
    push @scored, [length($abs_str), $abs_str, $form];
  }
  return map { $_->[2] } sort {
    $a->[0] <=> $b->[0] || $b->[1] cmp $a->[1]
  } @scored;
}

# Directly test every m in bounded [lo, hi] using lazy incremental evaluation.
# Returns 1 if $found requested an early stop, 0 otherwise.
sub _lf_direct {
  my ($lo, $hi, $forms, $found) = @_;
  my @ordered = _lf_order_forms($forms, $lo);
  my @coeffs  = map { $_->[0] } @ordered;
  my @consts  = map { $_->[1] } @ordered;
  my (@vals, @last_m);

  for (my $m = $lo; _lf_cmp($m, $hi) <= 0; $m = Maddint($m, 1)) {
    my $all_prime = 1;
    for my $i (0 .. $#ordered) {
      my $val;
      if (!defined $vals[$i]) {
        $val = Mmuladdint($coeffs[$i], $m, $consts[$i]);
      } else {
        my $step = Msubint($m, $last_m[$i]);
        $val = ($step == 1)
          ? Maddint($vals[$i], $coeffs[$i])
          : Mmuladdint($coeffs[$i], $step, $vals[$i]);
      }
      $vals[$i]   = $val;
      $last_m[$i] = $m;
      unless (Mis_prime($val)) {
        $all_prime = 0;
        last;
      }
    }
    return 1 if $all_prime && $found->($m);
  }
  return 0;
}

# Classify primes <= $depth against coprime forms (gcd(coeff, const) == 1).
# Returns (\@patterns, \@stride_congs, $collapsed_prime):
#   - \@patterns:        [$prime, \@bad_residues] with 2 <= surviving < $prime
#   - \@stride_congs:    [$allowed_residue, $prime] where exactly 1 survives
#   - $collapsed_prime:  defined when some prime forbids every residue of m
sub _lf_patterns {
  my ($forms, $depth) = @_;
  my (@patterns, @stride_congs);

  for my $prime (@{Mprimes($depth)}) {
    my $p = ("" . $prime) + 0;
    my $bad_seen  = '';
    my $bad_count = 0;
    my @bad;
    # Self-inverses mod p: 1^(-1) == 1 and (-1)^(-1) == -1.
    my %inv_cache = (1 => 1, ($p - 1) => $p - 1);

    for my $form (@$forms) {
      my $coeff_mod = Mmodint($form->[0], $prime);
      next unless $coeff_mod;
      my $const_mod = Mmodint($form->[1], $prime);
      my $bad_res;
      if ($const_mod == 0) {
        $bad_res = 0;
      } else {
        my $neg_const = Msubint($prime, $const_mod);
        my $inv = $inv_cache{$coeff_mod};
        unless (defined $inv) {
          $inv = $inv_cache{$coeff_mod} = Minvmod($coeff_mod, $prime);
        }
        $bad_res = ("" . Mmulmod($neg_const, $inv, $prime)) + 0;
      }

      next if vec($bad_seen, $bad_res, 1);
      vec($bad_seen, $bad_res, 1) = 1;
      push @bad, $bad_res;
      return ([], [], $prime) if ++$bad_count == $p;
    }

    next unless $bad_count;
    if ($bad_count == $p - 1) {
      my $allowed = 0;
      $allowed++ while vec($bad_seen, $allowed, 1);
      push @stride_congs, [$allowed, $prime];
    } else {
      push @patterns, [$p, \@bad];
    }
  }
  return (\@patterns, \@stride_congs, undef);
}

# Combine single-residue congruences m == r (mod p) via CRT into m == c (mod M).
sub _lf_stride {
  my ($stride_congs) = @_;
  my ($offset, $stride) = (0, 1);
  for my $cong (@$stride_congs) {
    my ($residue, $prime) = @$cong;
    if ($stride == 1) {
      $offset = $residue;
      $stride = $prime;
    } else {
      $offset = Mchinese([$offset, $stride], [$residue, $prime]);
      $stride = Mmulint($stride, $prime);
    }
  }
  return ($offset, $stride);
}

# Pull forbidden m-residues back along the affine bijection m = c + M*t:
#   t == (r - c) * M^(-1) (mod p).
# Every prime in @$patterns is coprime to M (primes dividing M were absorbed
# into @stride_congs), so M^(-1) mod p always exists.
sub _lf_remap_patterns {
  my ($patterns, $offset, $stride) = @_;
  my @remapped;
  for my $entry (@$patterns) {
    my ($prime, $bad_list) = @$entry;
    my $offset_mod = ("" . Mmodint($offset, $prime)) + 0;
    my $inv_stride = Minvmod(Mmodint($stride, $prime), $prime);
    my @new_bad = map {
      # Keep difference in [0, $prime - 1] without negative modulo or overflow.
      my $diff = ($_ >= $offset_mod) ? $_ - $offset_mod : $_ + ($prime - $offset_mod);
      ("" . Mmulmod($diff, $inv_stride, $prime)) + 0;
    } @$bad_list;
    push @remapped, [$prime, \@new_bad];
  }
  return \@remapped;
}

# Build a $prime-byte LSB-first bitmask (period 8*$prime bits) aligned to
# residue $phase (mod $prime): bit i is 1 iff ($phase + i) mod $prime is allowed.
# Precondition: $prime is odd, so gcd(8, $prime) == 1 and the period is exact.
sub _lf_build_prime_mask {
  my ($prime, $bad_list, $phase) = @_;
  $phase = 0 unless defined $phase;
  my $total_bits = $prime << 3;
  my $mask;

  if (@$bad_list > ($prime >> 1)) {
    my $is_bad = '';
    vec($is_bad, $_, 1) = 1 for @$bad_list;
    $mask = "\x00" x $prime;
    for my $res (0 .. $prime - 1) {
      next if vec($is_bad, $res, 1);
      my $first = ($res >= $phase) ? $res - $phase : $res + ($prime - $phase);
      for (my $bit = $first; $bit < $total_bits; $bit += $prime) {
        vec($mask, $bit, 1) = 1;
      }
    }
  } else {
    $mask = "\xFF" x $prime;
    for my $res (@$bad_list) {
      my $first = ($res >= $phase) ? $res - $phase : $res + ($prime - $phase);
      for (my $bit = $first; $bit < $total_bits; $bit += $prime) {
        vec($mask, $bit, 1) = 0;
      }
    }
  }
  return $mask;
}

# Rotate a $prime-byte LSB-first bitmask left (toward bit 0) by $shift bits (0..7).
sub _lf_rotate_mask {
  my ($base, $prime, $shift) = @_;
  return $base unless $shift;
  my @bytes  = unpack('C*', $base);
  my $rshift = 8 - $shift;
  my @rotated;
  $#rotated = $prime - 1;
  for my $i (0 .. $prime - 2) {
    $rotated[$i] = ($bytes[$i] >> $shift) | (($bytes[$i + 1] << $rshift) & 0xFF);
  }
  $rotated[$prime - 1] = ($bytes[$prime - 1] >> $shift) | (($bytes[0] << $rshift) & 0xFF);
  return pack('C*', @rotated);
}

# Segmented bit-sieve over [lo, hi] (hi undef = unbounded), assuming every form
# value in this range strictly exceeds every prime in @$patterns.
# Invokes $found->($m) for each solution; returns 1 if stopped early, else 0.
sub _lf_sieve {
  my ($lo, $hi, $forms, $patterns, $found, $wheel_cap) = @_;
  $wheel_cap = 6000 unless defined $wheel_cap;

  my $remaining = defined $hi ? Maddint(Msubint($hi, $lo), 1) : undef;
  return 0 if defined $remaining && _lf_cmp($remaining, 0) <= 0;

  my @ordered       = _lf_order_forms($forms, $lo);
  my @coeffs        = map { $_->[0] } @ordered;
  my @consts        = map { $_->[1] } @ordered;
  my $last_form_idx = $#ordered;

  # Compute initial phases once and merge the smallest primes into a wheel.
  # Every prime in @$patterns is odd (2 either collapses or enters CRT stride).
  my (@wheel_primes, @sieve_entries);
  my $wheel_mod = 1;
  for my $entry (@$patterns) {
    my ($prime, $bad_list) = @$entry;
    my $phase = ("" . Mmodint($lo, $prime)) + 0;
    if (!@sieve_entries && $prime <= int($wheel_cap / $wheel_mod)) {
      push @wheel_primes, [$prime, $bad_list, $phase];
      $wheel_mod *= $prime;
    } else {
      # [$prime, $bad_list, $phase, $base_mask, \@rotated_masks]
      push @sieve_entries, [$prime, $bad_list, $phase, undef, []];
    }
  }

  # Build one wheel period ($wheel_mod bytes = 8*$wheel_mod bits) aligned to $lo.
  my $wheel_once = "\xFF" x $wheel_mod;
  for my $wp (@wheel_primes) {
    my ($prime, $bad_list, $phase) = @$wp;
    $wheel_once &= _lf_build_prime_mask($prime, $bad_list, $phase) x int($wheel_mod / $prime);
  }

  my $max_seg_bytes = 16384;  # 131,072 candidates per segment (16 KiB bitmask)
  my $seg_bytes     = 128;    # Start at 1,024 candidates for quick early hits
  my $wheel_pos     = @wheel_primes ? 0 : $wheel_mod;
  my $max_reps      = int($max_seg_bytes / $wheel_mod);
  $max_reps = 1 if $max_reps < 1;
  my $wheel_reps = 1 + int(($seg_bytes - 1) / $wheel_mod);

  while (1) {
    my ($candidates, $batch_bytes, $batch_size);
    my $is_last = 0;

    if ($wheel_pos < $wheel_mod) {
      # Walk the first wheel period in growing chunks to avoid overshooting early hits.
      my $wheel_left = $wheel_mod - $wheel_pos;
      $batch_bytes = ($wheel_left < $seg_bytes) ? $wheel_left : $seg_bytes;
      $batch_size  = $batch_bytes << 3;
      if (defined $remaining && _lf_cmp($remaining, $batch_size) <= 0) {
        $batch_size  = ("" . $remaining) + 0;
        $batch_bytes = ($batch_size + 7) >> 3;
        $is_last     = 1;
      }
      $candidates = substr($wheel_once, $wheel_pos, $batch_bytes);
      $wheel_pos += $batch_bytes;
    } else {
      # Subsequent segments are multiples of 8*$wheel_mod, keeping wheel phase fixed.
      my $full_bytes = $wheel_reps * $wheel_mod;
      $batch_bytes   = $full_bytes;
      $batch_size    = $full_bytes << 3;
      my $need_slice = 0;
      if (defined $remaining && _lf_cmp($remaining, $batch_size) <= 0) {
        $batch_size  = ("" . $remaining) + 0;
        $batch_bytes = ($batch_size + 7) >> 3;
        $need_slice  = ($batch_bytes < $full_bytes);
        $is_last     = 1;
      }
      $candidates = $need_slice
        ? substr($wheel_once x $wheel_reps, 0, $batch_bytes)
        : ($wheel_once x $wheel_reps);
      if (!$is_last && $wheel_reps < $max_reps) {
        $wheel_reps *= 2;
        $wheel_reps = $max_reps if $wheel_reps > $max_reps;
      }
    }

    for my $entry (@sieve_entries) {
      my ($prime, $bad_list, $phase) = @$entry;
      # Sparse iff @$bad_list * $batch_size < 200 * $prime (written to avoid overflow).
      my $max_sparse = int((200 * $prime - 1) / $batch_size);
      if (@$bad_list <= $max_sparse) {
        for my $res (@$bad_list) {
          my $idx = ($res >= $phase) ? $res - $phase : $res + ($prime - $phase);
          for (; $idx < $batch_size; $idx += $prime) {
            vec($candidates, $idx, 1) = 0;
          }
        }
      } else {
        # Dense prime: AND a lazily cached byte-aligned bit rotation.
        my $shift    = $phase & 7;
        my $byte_off = $phase >> 3;
        my $rot      = $entry->[4][$shift];
        unless (defined $rot) {
          my $base = $entry->[3];
          unless (defined $base) {
            $base = $entry->[3] = _lf_build_prime_mask($prime, $bad_list);
          }
          $rot = $entry->[4][$shift] = _lf_rotate_mask($base, $prime, $shift);
        }
        my $repeats = 1 + int(($batch_bytes + $byte_off - 1) / $prime);
        $candidates &= substr($rot x $repeats, $byte_off, $batch_bytes);
      }

      if (!$is_last) {
        my $next_phase = $phase + ($batch_size % $prime);
        $entry->[2] = ($next_phase >= $prime) ? $next_phase - $prime : $next_phase;
      }
    }

    # Clear unused high bits in the final byte when $batch_size % 8 != 0.
    my $tail_bits = $batch_size & 7;
    if ($tail_bits) {
      substr($candidates, -1, 1) =
        chr(ord(substr($candidates, -1, 1)) & ((1 << $tail_bits) - 1));
    }

    # Test survivors using lazy per-segment bases (coeff*$lo + const).
    my @seg_bases;
    while ($candidates =~ /[^\x00]/g) {
      my $byte_idx    = pos($candidates) - 1;
      my $base_offset = $byte_idx << 3;
      for my $bit (@{$_LF_SET_BITS[ord(substr($candidates, $byte_idx, 1))]}) {
        my $offset    = $base_offset + $bit;
        my $all_prime = 1;
        for my $i (0 .. $last_form_idx) {
          my $base = defined $seg_bases[$i]
            ? $seg_bases[$i]
            : ($seg_bases[$i] = Mmuladdint($coeffs[$i], $lo, $consts[$i]));
          my $val = $offset ? Mmuladdint($coeffs[$i], $offset, $base) : $base;
          unless (Mis_prime($val)) {
            $all_prime = 0;
            last;
          }
        }
        if ($all_prime) {
          my $m = $offset ? Maddint($lo, $offset) : $lo;
          return 1 if $found->($m);
        }
      }
    }

    return 0 if $is_last;
    $lo        = Maddint($lo, $batch_size);
    $remaining = Msubint($remaining, $batch_size) if defined $remaining;
    $seg_bytes *= 2 if $seg_bytes < $max_seg_bytes;
  }
}

# Call $found->($m) for each solution m in [lo, hi] in ascending order until it
# returns true.  hi may be undef (unbounded).  Returns 1 if stopped early, else 0.
sub _lf_search {
  my ($lo, $hi, $forms, $found) = @_;
  ($lo, $hi) = _lf_clamp($lo, $hi, $forms) or return 0;

  # Reduce constant and non-coprime forms:
  #   - A constant form (coeff == 0) must itself be prime.
  #   - If g = gcd(coeff, const) > 1, then coeff*m + const is prime only when
  #     it equals g (with g prime), leaving at most one integer solution m.
  my @active_forms;
  for my $form (@$forms) {
    my ($coeff, $const) = @$form;
    if ($coeff == 0) {
      return 0 unless Mis_prime($const);
      next;
    }
    my $gcd = Mgcd($coeff, $const);
    if ($gcd == 1) {
      push @active_forms, $form;
      next;
    }
    my $diff = Msubint($gcd, $const);
    my ($num, $den) = $coeff < 0
      ? (Mnegint($diff), Mnegint($coeff))
      : ($diff, $coeff);
    return 0 unless Mis_prime($gcd) && Mmodint($num, $den) == 0;
    my $m = Mdivint($num, $den);
    return 0 if _lf_cmp($m, $lo) < 0 || (defined $hi && _lf_cmp($m, $hi) > 0);
    return _lf_direct($m, $m, $forms, $found);
  }

  # All forms were prime constants, so every m in [lo, hi] is a solution.
  if (!@active_forms) {
    for (my $m = $lo; !defined $hi || _lf_cmp($m, $hi) <= 0; $m = Maddint($m, 1)) {
      return 1 if $found->($m);
    }
    return 0;
  }

  my $width = defined $hi ? Maddint(Msubint($hi, $lo), 1) : undef;
  return _lf_direct($lo, $hi, \@active_forms, $found)
    if defined $width && _lf_cmp($width, 64) <= 0;

  my $depth;
  if (defined $width && _lf_cmp($width, 20000) < 0) {
    $depth = 100;
  } elsif (!defined $width || _lf_cmp($width, 500000) >= 0) {
    # Deeper sieving pays off when all values exceed 20 digits (costly Mis_prime).
    my $all_large = 1;
    for my $form (@active_forms) {
      if (length("" . Mmuladdint($form->[0], $lo, $form->[1])) <= 20) {
        $all_large = 0;
        last;
      }
    }
    $depth = $all_large ? 4000 : 1000;
  } else {
    $depth = 1000;
  }
  $depth = scalar(@active_forms) if @active_forms > $depth;

  my ($patterns, $stride_congs, $collapsed_prime) = _lf_patterns(\@active_forms, $depth);
  my $max_sieve_prime = defined $collapsed_prime ? $collapsed_prime : 0;
  if (@$patterns && $patterns->[-1][0] > $max_sieve_prime) {
    $max_sieve_prime = $patterns->[-1][0];
  }
  if (@$stride_congs && $stride_congs->[-1][1] > $max_sieve_prime) {
    $max_sieve_prime = $stride_congs->[-1][1];
  }

  # Isolate the interior where every form value exceeds $max_sieve_prime.
  # If empty, every m in [lo, hi] has some form <= P (with hi - lo <= 2P - 3).
  my ($mid_lo, $mid_hi) = _lf_clamp($lo, $hi, \@active_forms, Maddint($max_sieve_prime, 1));
  return _lf_direct($lo, $hi, \@active_forms, $found) unless defined $mid_lo;

  # 1. Low boundary: [lo, mid_lo - 1].
  if (_lf_cmp($mid_lo, $lo) > 0) {
    return 1 if _lf_direct($lo, Msubint($mid_lo, 1), \@active_forms, $found);
  }

  # 2. Interior: [mid_lo, mid_hi], reduced to the CRT lattice m = c + M*t.
  if (!defined $collapsed_prime) {
    my ($stride_offset, $stride) = _lf_stride($stride_congs);
    my $has_stride = ($stride > 1);
    my ($step_lo, $step_hi) = $has_stride
      ? (Mcdivint(Msubint($mid_lo, $stride_offset), $stride),
         defined $mid_hi ? Mdivint(Msubint($mid_hi, $stride_offset), $stride) : undef)
      : ($mid_lo, $mid_hi);

    if (!defined $step_hi || _lf_cmp($step_lo, $step_hi) <= 0) {
      my (@step_forms, $on_step_found);
      if ($has_stride) {
        @step_forms = map {
          [Mmulint($_->[0], $stride), Mmuladdint($_->[0], $stride_offset, $_->[1])]
        } @active_forms;
        $on_step_found = sub { $found->(Mmuladdint($stride, $_[0], $stride_offset)) };
      } else {
        @step_forms    = @active_forms;
        $on_step_found = $found;
      }

      my $step_width = defined $step_hi ? Maddint(Msubint($step_hi, $step_lo), 1) : undef;
      if (defined $step_width && _lf_cmp($step_width, 64) <= 0) {
        return 1 if _lf_direct($step_lo, $step_hi, \@step_forms, $on_step_found);
      } else {
        my $step_patterns = $has_stride
          ? _lf_remap_patterns($patterns, $stride_offset, $stride)
          : $patterns;
        my $wheel_cap = (defined $step_width && _lf_cmp($step_width, 20000) < 0) ? 400 : 6000;
        return 1 if _lf_sieve($step_lo, $step_hi, \@step_forms, $step_patterns, $on_step_found, $wheel_cap);
      }
    }
  }

  # 3. High boundary: [mid_hi + 1, hi].
  if (defined $hi && _lf_cmp($mid_hi, $hi) < 0) {
    return 1 if _lf_direct(Maddint($mid_hi, 1), $hi, \@active_forms, $found);
  }

  return 0;
}

sub sieve_linear_forms {
  my ($lo, $hi, $forms, $limit) = @_;
  validate_integer($lo);
  validate_integer($hi);
  validate_integer_nonneg($limit) if defined $limit;
  $forms = _lf_forms('sieve_linear_forms', $forms);

  my @results;
  if (_lf_cmp($lo, $hi) <= 0 && !(defined $limit && $limit == 0)) {
    _lf_search($lo, $hi, $forms, sub {
      push @results, $_[0];
      return defined $limit && @results >= $limit;
    });
  }
  return @results;
}

sub sieve_linear_forms_next {
  my ($n, $forms) = @_;
  validate_integer($n);
  $forms = _lf_forms('sieve_linear_forms_next', $forms);

  my $next;
  _lf_search(Maddint($n, 1), undef, $forms, sub {
    $next = $_[0];
    return 1;
  });
  return $next;
}

sub prime_powers {
  my($low,$high) = _parse_range_args("prime_powers",2,@_);

  if ($high > 1e18 || ($high-$low) < 10) {
    my $sref = [];
    while ($low <= $high) {
      push @$sref, $low if Mis_prime_power($low);
      $low = Madd1int($low);
    }
    return $sref;
  } else {
    my @powers;
    for my $k (2 .. Mlogint($high,2)) {
      my $P = Mpowint(2,$k);
      push @powers, $P if $P >= $low;
    }
    for my $k (2 .. Mlogint($high,3)) {
      my $P = Mpowint(3,$k);
      push @powers, $P if $P >= $low;
    }
    for my $k (2 .. Mlogint($high,5)) {
      my $rootn = Mrootint($high, $k);
      Mforprimes( sub {
        my $P = Mpowint($_,$k);
        push @powers, $P if $P >= $low;
      }, 5, $rootn);
    }
    push @powers, @{Mprimes($low,$high)};
    return Mvecsorti(\@powers);
  }
}

sub twin_primes {
  my($low,$high) = _parse_range_args("twin_primes",2,@_);
  my @tp;
  if ($Math::Prime::Util::_GMPfunc{"sieve_twin_primes"}) {
    @tp = Math::Prime::Util::GMP::sieve_twin_primes($low, $high);
  } else {
    @tp = sieve_prime_cluster($low, $high, 2);
  }
  return ref($high) ? [maybetobigintall(@tp)] : \@tp;
}

sub semi_primes {
  my($low,$high) = _parse_range_args("semi_primes",4,@_);
  return [] if $low > $high;
  my @sp;
  Math::Prime::Util::forsemiprimes(sub { push @sp,$_; }, $low, $high);
  \@sp;
}

# TODO: Port n_range_ramanujan_primes to replace this.
#       export it as a function
#
# For now, let's ignore it, this is only used for the PP.

sub _n_ramanujan_primes {
  my($n) = @_;
  return [] if $n <= 0;
  my $max = Mnth_prime_upper(int(48/19*$n)+1);
  my @L = (2, (0) x ($n-1));
  my $s = 1;
  for (my $k = 7; $k <= $max; $k += 2) {
    $s++ if Mis_prime($k);
    $L[$s] = $k+1 if $s < $n;
    $s-- if ($k&3) == 1 && Mis_prime(($k+1)>>1);
    $L[$s] = $k+2 if $s < $n;
  }
  \@L;
}

sub ramanujan_primes {
  my($low,$high) = _parse_range_args("ramanujan_primes",2,@_);
  return [] if ($low > $high) || ($high < 2);
  my $nn = Math::Prime::Util::prime_count_upper($high) >> 1;
  $nn = 1 if $nn < 1;
  my $L = _n_ramanujan_primes($nn);
  shift @$L while @$L && $L->[0] < $low;
  pop @$L while @$L && $L->[-1] > $high;
  $L;
}

sub is_ramanujan_prime {
  my($n) = @_;
  validate_integer($n);
  return 0+($n==2) if $n < 11;
  my $L = Math::Prime::Util::ramanujan_primes($n,$n);
  return (scalar(@$L) > 0) ? 1 : 0;
}

sub nth_ramanujan_prime {
  my($n) = @_;
  validate_integer_nonneg($n);
  return undef if $n <= 0;  ## no critic qw(ProhibitExplicitReturnUndef)
  my $L = _n_ramanujan_primes($n);
  return $L->[$n-1];
}

sub next_prime {
  my($n) = @_;
  validate_integer_nonneg($n);
  return $_prime_next_small[$n] if $n <= 0+$#_prime_next_small;
  # This turns out not to be faster.
  # return $_primes_small[1+_tiny_prime_count($n)] if $n < $_primes_small[-1];

  return tobigint(MPU_32BIT ? "4294967311" : "18446744073709551629") if !ref($n) && $n >= MPU_MAXPRIME;
  # n is now either 1) not bigint and < maxprime, or (2) bigint and >= uvmax

  do {
    $n += $_wheeladvance30[$n%30];
  } while !($n%7) || !_is_prime7($n);

  canonicalized_integer($n);
}

sub prev_prime {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,undef,undef,2,3,3,5,5,7,7,7,7)[$n] if $n <= 11;

  do {
    $n -= $_wheelretreat30[$n%30];
  } while !($n%7) || !_is_prime7($n);

  canonicalized_integer($n);
}

sub next_prime_power {
  my($n) = @_;
  validate_integer_abs($n);
  return (2,2,3,4,5,7,7,8,9)[$n] if $n <= 8;
  while (1) {
    $n = Madd1int($n);
    return $n if Mis_prime_power($n);
  }
}
sub prev_prime_power {
  my($n) = @_;
  validate_integer_abs($n);
  return (undef,undef,undef,2,3,4,5,5,7)[$n] if $n <= 8;
  while (1) {
    $n = Msub1int($n);
    return $n if Mis_prime_power($n);
  }
}

sub partitions {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "partitions: n must fit in native signed integer" if $n > SINTMAX;

  my $d = Msqrtint(Madd1int($n));
  my @pent = (1, map { (($_*(3*$_+1))>>1, (($_+1)*(3*$_+2))>>1) } 1 .. $d);
  my $bigpn = (~0 > 4294967295) ? 400 : 270;
  my($ZERO,$ONE) = map { $n >= $bigpn ? tobigint($_) : $_ } (0,1);
  my @part = ($ONE);
  foreach my $j (scalar @part .. $n) {
    my ($psum1, $psum2) = ($ZERO, $ZERO);
    my $k = 1;
    foreach my $p (@pent) {
      last if $p > $j;
      if ((++$k) & 2) { $psum1 += $part[ $j - $p ] }
      else            { $psum2 += $part[ $j - $p ] }
    }
    $part[$j] = $psum1 - $psum2;
  }
  canonicalized_integer($part[$n]);
}

sub partitionsq {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "partitionsq: n must fit in native signed integer" if $n > SINTMAX;
  # n = 462 exceeds 2^49 intermediates
  my($ZERO,$ONE) = $n < 462  ?  (0,1)  :  (tobigint(0),tobigint(1));
  my @part = ($ONE);
  for my $j (1..$n) {
    my($pos, $neg) = ($ZERO, $ZERO);
    my($i, $sign) = (1, 1);
    while ((my $a = ($i*(3*$i-1)) >> 1) <= $j) {
      my $b = ($i*(3*$i+1)) >> 1;
      if ($sign > 0) {
        $pos += $part[$j-$a];
        $pos += $part[$j-$b] if $b <= $j;
      } else {
        $neg += $part[$j-$a];
        $neg += $part[$j-$b] if $b <= $j;
      }
      # E(x²) correction: nonzero when j = 2*a or 2*b (j/2 is pentagonal)
      # sign of e₂(j) is opposite the recurrence sign
      if ($a*2 == $j || $b*2 == $j) {
        $sign > 0 ? $neg++ : $pos++;
      }
      $i++;  $sign = -$sign;
    }
    $part[$j] = $pos-$neg;
  }
  canonicalized_integer($part[$n]);
}


my @_lf63 = (0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,1,1,1,0,0,1,0,0,1,1,1,1,0,0,1,0,0,1,0,0,1,1,1,1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1,1,1,1,1,1,1,0,0);
my @_small_lucky = (undef,1,3,7,9,13,15,21,25,31,33,37,43,49,51,63,67,69,73,75,79,87,93,99,105,111,115,127,129,133,135,141,151,159,163,169,171,189,193,195);
my $_lucky_count_fitted_limit = "100000000000";
my $_nth_lucky_fitted_limit = 3790060378;

sub lucky_numbers {
  my($lo,$hi) = @_;
  if (defined $hi) { validate_integer_nonneg($lo); }
  else             { ($lo,$hi) = (1, $lo);         }
  validate_integer_nonneg($hi);
  return [] if $hi < $lo || $hi == 0;

  my @lucky;
  # This wheel handles the evens and every 3rd by a mod 6 wheel,
  # then uses the mask to skip every 7th and 9th remaining value.
  for (my $k = 1;  $k <= $hi;  $k += 6) {
    my $m63 = $k % 63;
    push @lucky, $k unless $_lf63[$m63];
    push @lucky, $k+2 unless $_lf63[$m63+2];
  }
  delete $lucky[-1] if $lucky[-1] > $hi;

  # Do the standard lucky sieve.
  for (my $k = 4; $k <= $#lucky && $lucky[$k]-1 <= $#lucky; $k++) {
    for (my $skip = my $index = $lucky[$k]-1;  $index <= $#lucky;  $index += $skip) {
      splice(@lucky, $index, 1);
    }
  }

  if ($lo > 1) { @lucky = grep { $_ >= $lo } @lucky; }

  \@lucky;
}

sub lucky_count {
  my($lo,$hi) = @_;
  if (defined $hi) { validate_integer_nonneg($lo); }
  else             { ($lo,$hi) = (1, $lo);         }
  validate_integer_nonneg($hi);
  return 0 if $hi < $lo || $hi == 0;

  # Return from our static data if very small.
  return scalar(grep { defined $_ && $_ >= $lo && $_ <= $hi } @_small_lucky) if $hi <= $_small_lucky[-1];

  # Trivial but slow way:
  # return scalar(@{Math::Prime::Util::lucky_numbers($lo, $hi)});

  $lo-- if $lo & 1;
  $hi++ if $hi & 1;
  my $lsize = 1 + lucky_count_upper($hi);
  my ($locount, $hicount) = ($lo >> 1, $hi >> 1);
  my $ln = Math::Prime::Util::lucky_numbers($lsize);
  shift @$ln;
  if ($lo <= 1) {
    $hicount -= int($hicount / $_) for @$ln;
  } else {
    for my $l (@$ln) {
      last if $l > $hicount;
      $locount -= int($locount / $l) if $l <= $lo;
      $hicount -= int($hicount / $l);
    }
  }
  return $hicount - $locount;
}
sub _simple_lucky_count_approx {
  my($n) = @_;
  $n = "$n" if ref($n);
  return 0 + ($n > 0) + ($n > 2) if $n < 7;
  return 0.9957 * $n/log($n) if $n <= 1000000;
  return (1.03670 - log($n)/299) * $n/log($n);
}
sub _simple_lucky_count_upper {
  my($n) = @_;
  $n = "$n" if ref($n);
  return 0 + ($n > 0) + ($n > 2) if $n < 7;
  return int(5 + 1.039 * $n/log($n)) if $n <= 7000;
  my $a = ($n < 10017000) ?   0.58003 - 3.00e-9 * ($n-7000)   : 0.55;
  return int($n/(1.065*log($n) - $a - 3.1/log($n) - 2.85/(log($n)*log($n))));
}
sub _simple_lucky_count_lower {
  my($n) = @_;
  my $approx = _simple_lucky_count_approx($n);
  my $est = $approx * (($n <= 10000) ? 0.9 : 0.99);
  int($est);
}
sub _lucky_bound_to_int {
  my($est, $upper) = @_;
  my $err = 1 + 1e-12 * abs($est);
  Mtoint($est + ($upper ? $err : -$err));
}
sub _nth_lucky_theorem_lower {
  my($n) = @_;
  $n = "$n" if ref($n);
  _lucky_bound_to_int($n * log($n), 0);
}
sub _nth_lucky_theorem_upper {
  my($n) = @_;
  return $_small_lucky[$n] if $n <= 3;
  $n = "$n" if ref($n);
  my $logn = log($n);
  my $loglogn = log($logn);
  my $extra = ($n <= 10000000) ? 1
            : 1.239 * $loglogn + 3.016;
  _lucky_bound_to_int(
      $n * ($logn + 0.5 * $loglogn * $loglogn + $extra), 1);
}
sub _lucky_count_from_nth_bound {
  my($n, $fnth) = @_;
  _binary_search($n, 1, Madd1int(Mdivint($n, 2)), $fnth);
}
sub lucky_count_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return scalar(grep { defined $_ && $_ <= $n } @_small_lucky) if $n <= $_small_lucky[-1];
  my($lo,$hi) = (_simple_lucky_count_lower($n), _simple_lucky_count_upper($n));
  _binary_search($n, $lo, $hi,
                 sub{Math::Prime::Util::nth_lucky_approx(shift)});
}
sub lucky_count_upper {
  my($n) = @_;
  validate_integer_nonneg($n);
  return scalar(grep { defined $_ && $_ <= $n } @_small_lucky) if $n <= $_small_lucky[-1];
  return _lucky_count_from_nth_bound($n, \&_nth_lucky_theorem_lower)
    if $n > $_lucky_count_fitted_limit;
  my $direct = _simple_lucky_count_upper($n);
  my $hi = $direct < $_nth_lucky_fitted_limit
         ? $direct : $_nth_lucky_fitted_limit;
  my $fnth = sub { Math::Prime::Util::nth_lucky_lower(shift) };
  return $direct if $n > $fnth->($hi);
  my $ret = 1 + _binary_search(
      $n, _simple_lucky_count_lower($n), $hi, $fnth);
  $ret < $direct ? $ret : $direct;
}
sub lucky_count_lower {
  my($n) = @_;
  validate_integer_nonneg($n);
  return scalar(grep { defined $_ && $_ <= $n } @_small_lucky) if $n <= $_small_lucky[-1];
  if ($n > $_lucky_count_fitted_limit) {
    my $ret = _lucky_count_from_nth_bound($n, \&_nth_lucky_theorem_upper);
    my $fitlimit = lucky_count_lower($_lucky_count_fitted_limit);
    return $ret < $fitlimit ? $fitlimit : $ret;
  }
  my $direct = _simple_lucky_count_lower($n);
  my $hi = _simple_lucky_count_upper($n);
  $hi = $_nth_lucky_fitted_limit if $hi > $_nth_lucky_fitted_limit;
  return $direct if $hi <= $direct;
  my $fnth = sub { Math::Prime::Util::nth_lucky_upper(shift) };
  my $ret = ($n > $fnth->($hi))
          ? $hi : _binary_search($n, $direct, $hi, $fnth);
  $ret > $direct ? $ret : $direct;
}

sub nth_lucky {
  my($n) = @_;
  validate_integer_nonneg($n);
  return $_small_lucky[$n] if $n <= 0+$#_small_lucky;
  my $k = $n-1;
  my $ln = lucky_numbers($n);
  shift @$ln;
  $k += int($k / ($_-1)) for reverse @$ln;
  2*$k+1;
}
sub nth_lucky_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return $_small_lucky[$n] if $n <= 0+$#_small_lucky;
  $n = "$n" if ref($n);
  my($logn, $loglogn, $mult) = (log($n), log(log($n)), 1);
  if ($n <= 80000) {
    my $c = ($n <= 10000) ? 0.2502 : 0.2581;
    $mult = $logn + 0.5 * $loglogn + $c * $loglogn * $loglogn;
  } else {
    my $c = ($n <=    10000) ? -0.0173 : ($n <=   100000) ? -0.0318 :
            ($n <=  1000000) ? -0.0384 : ($n <= 10000000) ? -0.0422 : -0.0440;
    $mult = $logn + (0.5 + $c) * $loglogn *$loglogn;
  }
  return int( $n * $mult + 0.5);
}
sub nth_lucky_upper {
  my($n) = @_;
  validate_integer_nonneg($n);
  return $_small_lucky[$n] if $n <= 0+$#_small_lucky;
  return _nth_lucky_theorem_upper($n) if $n > $_nth_lucky_fitted_limit;
  my $c = ($n <= 100) ? 1.05 : ($n <= 300) ? 1.03 : ($n <= 800) ? 1.01 : 1.0033;
  return 1 + int( $c * nth_lucky_approx($n) + 0.5 );
}
sub nth_lucky_lower {
  my($n) = @_;
  validate_integer_nonneg($n);
  return $_small_lucky[$n] if $n <= 0+$#_small_lucky;
  if ($n > $_nth_lucky_fitted_limit) {
    my $ret = _nth_lucky_theorem_lower($n);
    my $fitlimit = nth_lucky_lower($_nth_lucky_fitted_limit);
    return $ret < $fitlimit ? $fitlimit : $ret;
  }
  my $c = ($n <= 130) ? 0.985 : ($n <= 1000) ? 0.992 : 0.996;
  return int( $c * nth_lucky_approx($n) );
}

sub is_lucky {
  my($n) = @_;
  validate_integer($n);

  # Pretests
  return 0 if $n <= 0 || !($n % 2) || ($n % 6) == 5 || $_lf63[$n % 63];
  return 1 if $n < 45;

  # Really simple but slow:
  # return lucky_numbers($n)->[-1] == $n;

  my $upper = int(200 + 0.994 * $n / log($n));
  my $lucky = lucky_numbers($upper);
  my $pos = ($n+1) >> 1;
  my $i = 1;
  while (1) {
    my $l = ($i <= $#$lucky) ? $lucky->[$i++] : nth_lucky($i++);
    return 1 if $pos < $l;
    my $quo = int($pos / $l);
    return 0 if $pos == $quo * $l;
    $pos -= $quo;
  }
}

sub minimal_goldbach_pair {
  my($n) = @_;
  validate_integer_nonneg($n);
  return undef if $n < 4;
  return Mis_prime($n-2) ? 2 : undef  if $n == 4 || Mis_odd($n);
  my($p,$H)=(3,Mrshiftint($n));
  while ($p <= $H) {
    return $p if Mis_prime($n-$p);
    $p = next_prime($p);
  }
  undef;
}
sub goldbach_pair_count {
  my($n) = @_;
  validate_integer_nonneg($n);
  return 0 if $n < 4;
  return Mis_prime($n-2) ? 1 : 0  if $n == 4 || Mis_odd($n);
  my $s = 0;
  Mforprimes( sub {
    $s++ if Mis_prime($n-$_);
  }, Mrshiftint($n), $n-3);
  $s;
}
sub goldbach_pairs {
  my($n) = @_;
  return goldbach_pair_count($n) unless wantarray;
  validate_integer_nonneg($n);
  return () if $n < 4;
  return Mis_prime($n-2) ? (2) : ()  if $n == 4 || Mis_odd($n);
  my @L;
  Mforprimes( sub {
    push @L,$n-$_ if Mis_prime($n-$_);
  }, Mrshiftint($n), $n-3);
  reverse @L;
}


sub primorial {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "primorial: n must fit in native signed integer" if $n > SINTMAX;

  my @plist = @{Mprimes($n)};
  my $max = (MPU_32BIT) ? 29 : 53;

  # If small enough, multiply the small primes.
  if ($n < $max) {
    my $pn = 1;
    $pn *= $_ for @plist;
    return $pn;
  }

  # Otherwise, combine them as UVs, then combine using product tree.
  my $i = 0;
  while ($i < $#plist) {
    my $m = $plist[$i] * $plist[$i+1];
    if ($m <= INTMAX) { splice(@plist, $i, 2, $m); }
    else              { $i++;                      }
  }
  Mvecprod(@plist);
}

sub pn_primorial {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "pn_primorial: n must fit in native signed integer" if $n > SINTMAX;
  return (1,2,6,30,210,2310,30030,510510,9699690,223092870)[$n] if $n < 10;
  Mprimorial(nth_prime($n));
}

sub consecutive_integer_lcm {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "consecutive_integer_lcm: n must fit in native signed integer" if $n > SINTMAX;

  return (1,1,2)[$n] if $n <= 2;
  my @powers;
  for (my $p = 2; $p <= $n; $p = Mnext_prime($p)) {
    my($p_power, $pmin) = ($p, int($n/$p));
    $p_power = Mmulint($p_power,$p) while $p_power <= $pmin;
    push @powers, $p_power;
  }
  Mvecprod(@powers);
}

sub frobenius_number {
  my(@A) = @_;
  return undef if scalar(@A) == 0;
  validate_integer_positive($_) for @A;
  Mvecsorti(\@A);
  return -1 if $A[0] == 1;
  return undef if $A[0] <= 1 || scalar(@A) <= 1;
  croak "Frobenius number set must be coprime" unless Mgcd(@A) == 1;

  return Msubint(Mmulsubint($A[0],$A[1],$A[0]), $A[1]) if scalar(@A) == 2;

  # Basic Round Robin algorithm from Böcker and Lipták
  # https://bio.informatik.uni-jena.de/wp/wp-content/uploads/2024/01/BoeckerLiptak_FastSimpleAlgorithm_reprint_2007.pdf

  my $nlen = $A[0];
  my @N = (0, (undef) x ($nlen-1));
  for my $i (1 .. $#A) {
    { # Optimization 3, skip redundant bases
      my $ai = $A[$i];
      my $np = $N[Mmodint($ai,$nlen)];
      next if defined $np && $np <= $ai;
    }
    my $d = Mgcd($A[0], $A[$i]);
    my $nlend = Mdivint($nlen,$d);
    for my $r (0 .. $d-1) {
      my $n = ($r == 0) ? 0
            : Mvecmin(grep {defined} @N[map { $r+$_*$d } 0..$nlend]);
      if (defined $n) {
        if (Mmuladdint($A[$i], $nlend-1, $n) <= INTMAX) {
          for (1 .. $nlend-1) {
            $n += $A[$i];
            my $p = $n % $nlen;
            if (!defined $N[$p] || $N[$p] >= $n) {$N[$p]=$n;} else {$n=$N[$p];}
          }
        } else {
          for (1 .. $nlend-1) {
            $n = Maddint($n,$A[$i]);
            my $p = Mmodint($n,$nlen);
            if (!defined $N[$p] || $N[$p] >= $n) {$N[$p]=$n;} else {$n=$N[$p];}
          }
        }
      }
    }
  }
  my $max = Mvecmax(grep { defined } @N);
  $max -= $nlen if defined $max;
  $max;
}

sub jordan_totient {
  my($k, $n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);
  croak "jordan_totient: k must fit in a UV" if $k > INTMAX;

  return ($n == 1) ? 1 : 0  if $k == 0;
  return Mtotient($n)       if $k == 1;
  return ($n == 1) ? 1 : 0  if $n <= 1;

  my $totient = 1;
  foreach my $f (Mfactor_exp($n)) {
    my ($p, $e) = @$f;
    $p = Mpowint($p,$k);
    $totient = Mmulint($totient, $p-1);
    $totient = Mmulint($totient, $p) for 2 .. $e;
  }
  $totient;
}

sub euler_phi {
  return _euler_phi_range(@_) if scalar @_ > 1;
  my($n) = @_;
  validate_integer($n);
  return 0+($n==1) if $n <= 1;

  return maybetobigint(Math::Prime::Util::GMP::totient($n))
    if $Math::Prime::Util::_GMPfunc{"totient"};

  my ($t2, $tot) = (1,1);

  if ($n % 2 == 0) {
    my $totk = 0;
    while (($n % 4) == 0) { $n >>= 1;  $totk++; }
    $n >>= 1;
    $t2 = $totk < 32 ? 1 << $totk : Mlshiftint(1,$totk) if $totk > 0;
  }

  if ($n < INTMAX) {
    foreach my $f (Mfactor_exp($n)) {
      my ($p, $e) = @$f;
      $tot *= $p-1;
      $tot *= $p for 2 .. $e;
    }
   } else {
    foreach my $f (Mfactor_exp($n)) {
      my ($p, $e) = @$f;
      $tot = Mmulint($tot, $p-1);
      $tot = Mmulint($tot, $p) for 2 .. $e;
    }
   }
   Mmulint($t2, $tot);
}

sub inverse_totient {
  my($n) = @_;
  validate_integer_nonneg($n);

  return wantarray ? (1,2) : 2 if $n == 1;
  return wantarray ? () : 0 if $n < 1 || ($n & 1);

  if (Mis_prime($n >> 1)) {   # Coleman Remark 3.3 (Thm 3.1) and Prop 6.2
    my $np1 = Madd1int($n);
    return wantarray ? () : 0                      if !Mis_prime($np1);
    return wantarray ? ($np1, Mmulint($np1,2)) : 2 if $n >= 10;
  }

  if (!wantarray) {
    my %r = ( 1 => 1 );
    Mfordivisors(sub { my $d = $_;
      my $p = Madd1int($d);
      if (Mis_prime($p)) {
        my($dp,@sumi,@sumv) = ($d);
        foreach (0 .. Mvaluation($n, $p)) {
          Mfordivisors(sub { my $d2 = $_;
            if (defined $r{$d2}) { push @sumi, Mmulint($d2,$dp); push @sumv, $r{$d2}; }
          }, Mdivint($n,$dp));
          $dp = Mmulint($dp,$p);
        }
        $r{ $sumi[$_] } += $sumv[$_]  for 0 .. $#sumi;
      }
    }, $n);
    return (defined $r{$n}) ? $r{$n} : 0;
  }

  # To save memory, we split this into two steps.

  my $_verbose = getconfig()->{'verbose'};
  my %r = ( 1 => [1] );
  my %needed = ( $n => 0 );
  my @DIVINFO;

  # 1. For each divisor from 1 .. n, track which values are needed.
  for my $d (divisors($n)) {
    my $p = Madd1int($d);
    next unless Mis_prime($p);
    my @L;
    for my $v (0 .. Mvaluation($n, $p)) {
      my $pv = Mpowint($p, $v);
      my($dp,$pp) = map { Mmulint($_,$pv) } ($d,$p);
      Mfordivisors(sub { my $d2 = $_;
        my $F = Mmulint($d2,$dp);
        # In phase 2, we will look at the list in d2 to add to list in F.
        # If F isn't needed later then we ignore it completely.
        if (defined $needed{$F} && $needed{$F} < $d) {
          $needed{$d2} = $d unless defined $needed{$d2};
          push @L, [$d2,$pp,$F];
        }
      }, Mdivint($n, $dp));
    }
    push @DIVINFO, [$d, @L];
  }

  print "   ... inverse_totient phase 1 complete ...\n" if $_verbose;

  # 2. Process the divisors in reverse order.
  for my $dinfo (reverse @DIVINFO) {
    my($d,@L) = @$dinfo;
    my %todelete;
    my @T;
    # Multiply through by $pp
    for my $dset (@L) {
      if (defined $r{$dset->[0]}) {
        my($d2,$pp,$F) = @$dset;
        push @T, [$F, [map { Mmulint($pp,$_) } @{$r{$d2}}]];
        $todelete{$d2} = 1 if $needed{$d2} >= $d;
      }
    }
    # Delete intermediate data that isn't needed any more
    delete $r{$_} for keys %todelete;
    # Append the multiplied lists.
    push @{$r{$_->[0]}}, @{$_->[1]} for @T;
  }
  undef %needed;
  print "   ... inverse_totient phase 2 complete ...\n" if $_verbose;

  my $result = $r{$n};
  return () unless defined $result;
  Mvecsorti($result);
  return @$result;
}

sub _euler_phi_range {
  my($lo, $hi) = @_;
  validate_integer($lo);
  validate_integer($hi);

  return ($hi < $lo) ? 0 : Madd1int(Msubint($hi,$lo)) unless wantarray;
  return () if $hi < $lo;

  my @totients;
  while ($lo < 0 && $lo <= $hi) {
    push @totients, 0;
    $lo++;
  }
  return @totients if $hi < $lo;

  if ($hi > 2**30 || $hi-$lo < 100) {
    ($lo,$hi) = (tobigint($lo),tobigint($hi)) if $hi > 2**49;
    push @totients, euler_phi($lo++)  while $lo <= $hi;
  } else {
    my @tot = (0 .. $hi);
    foreach my $i (2 .. $hi) {
      next unless $tot[$i] == $i;
      $tot[$i] = $i-1;
      foreach my $j (2 .. int($hi / $i)) {
        $tot[$i*$j] -= $tot[$i*$j]/$i;
      }
    }
    splice(@tot, 0, $lo) if $lo > 0;
    push @totients, @tot;
  }
  @totients;
}

sub _sumtot {
  my($n, $cdata, $ecache) = @_;
  return $cdata->[$n] if $n <= 0+$#$cdata;
  return $ecache->{$n} if defined $ecache->{$n};

  my $sum = Mmulint($n, $n+1) >> 1;
  my $s = sqrtint($n);
  my $lim = Mdivint($n, $s+1);

  my($x, $nextx) = ($n, Mdivint($n,2));
  $sum -= Mmulint($x - $nextx, $cdata->[1]);
  for my $k (2 .. $lim) {
    ($x,$nextx) = ($nextx, Mdivint($n,$k+1));
    $sum -= ($x <= 0+$#$cdata) ? $cdata->[$x] : _sumtot($x, $cdata, $ecache);
    $sum -= Mmulint($x - $nextx,
                    ($k <= $#$cdata) ? $cdata->[$k] : _sumtot($k, $cdata, $ecache));
  }
  if ($s > $lim) {
    ($x,$nextx) = ($nextx, Mdivint($n,$s+1));
    $sum -= Mmulint($x - $nextx,
                    ($s <= 0+$#$cdata) ? $cdata->[$s] : _sumtot($s, $cdata, $ecache));
  }
  $ecache->{$n} = $sum;
  $sum;
}

sub sumtotient {
  my($n) = @_;
  validate_integer_nonneg($n);
  return $n if $n <= 2;

  if ($n < 900) {     # Simple linear sum for small values.
    my $sum = 0;
    $sum += $_ for Mtotient(1,$n);
    return $sum;
  }

  my $cbrt = Mrootint($n,3);
  my $csize = Mvecprod(4, $cbrt, $cbrt);
  $csize = 50_000_000 if $csize > 50_000_000;  # Limit memory use to ~2.5GB
  my @sumcache = Mtotient(0,$csize);
  $sumcache[$_] += $sumcache[$_-1] for 2 .. $csize;
  _sumtot($n, \@sumcache, {});
}

sub dedekind_psi {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n <= 0;
  my @P;
  for my $pe (Mfactor_exp($n)) {
    my($f,$e) = @$pe;
    if ($e == 1) {
      push @P, Madd1int($f);
    } else {
      my $T = Mpowint($f,$e-1);
      push @P, Mmuladdint($T, $f, $T);
    }
  }
  Mvecprod(@P);
}

sub prime_bigomega {
  my($n) = @_;
  validate_integer_abs($n);
  return scalar(Mfactor($n));
}
sub prime_omega {
  my($n) = @_;
  validate_integer_abs($n);
  return scalar(Mfactor_exp($n));
}

sub moebius {
  return _moebius_range(@_) if scalar @_ > 1;
  my($n) = @_;
  validate_integer_abs($n);
  return ($n == 1) ? 1 : 0  if $n <= 1;
  return 0 if ($n >= 49) && (!($n % 4) || !($n % 9) || !($n % 25) || !($n%49) );
  my @factors = Mfactor($n);
  foreach my $i (1 .. $#factors) {
    return 0 if $factors[$i] == $factors[$i-1];
  }
  return ((scalar @factors) % 2) ? -1 : 1;
}
sub is_square_free {
  return (Mmoebius($_[0]) != 0) ? 1 : 0;
}

sub is_odd {
  my($n) = @_;
  validate_integer($n);
  # Note:  If n is a Math::BigInt (Calc), then performance:
  #    0.25x  $n->is_odd()                           # method is fastest
  #    0.34x  (substr($n,-1,1) =~ tr/13579/13579/)   # Perl look at string
  #    0.46x  is_odd($n)                             # XS looks at the string
  #    1.0x   $n % 2 ? 1 : 0
  #    1.6x   $n & 1 : 1 : 0
  # Using LTM backend:
  #    0.21   $n->is_odd
  #    0.41   (substr($n,-1,1) =~ tr/13579/13579/)
  #    0.64   is_odd($n)
  #    0.9    $n & 1 ? 1 : 0
  #    1.0    $n % 2 ? 1 : 0
  #
  # Math::GMPz (30x faster baseline)
  #    0.23   Math::GMPz::Rmpz_odd_p($n)
  #    0.73   (substr($n,-1,1) =~ tr/13579/13579/)
  #    0.95   $n & 1 ? 1 : 0
  #    1.0    $n % 2 ? 1 : 0
  #    1.5    is_odd($n)
  my $R = ref($n);
  return $n->is_odd() ? 1 : 0 if $R eq 'Math::BigInt';
  return Math::GMPz::Rmpz_odd_p($n) ? 1 : 0 if $R eq 'Math::GMPz';
  return $n % 2 ? 1 : 0;
}
sub is_even {
  my($n) = @_;
  validate_integer($n);
  my $R = ref($n);
  return $n->is_even() ? 1 : 0 if $R eq 'Math::BigInt';
  return Math::GMPz::Rmpz_even_p($n) ? 1 : 0 if $R eq 'Math::GMPz';
  return $n % 2 ? 0 : 1;
}

sub is_divisible {
  my($n, @d) = @_;
  croak "is_divisible: missing divisor" unless @d;
  validate_integer_abs($n);
  for my $d (@d) {
    validate_integer_abs($d);
    if ($d == 0) { return 1 if $n == 0; }
    else         { return 1 if $n % $d == 0; }
  }
  0;
}
sub is_congruent {
  my($n,$c,$d) = @_;
  validate_integer($n);
  validate_integer($c);
  validate_integer_abs($d);
  if ($d != 0) {
    $n = Mmodint($n,$d) if $n < 0 || $n >= $d;
    $c = Mmodint($c,$d) if $c < 0 || $c >= $d;
  }
  return 0+($n == $c);
}

sub has_factors_above    { 1 - Math::Prime::Util::is_smooth($_[0], $_[1]); }
sub has_factors_below    { 1 - Math::Prime::Util::is_rough($_[0], $_[1]); }
sub has_no_factors_above { Math::Prime::Util::is_smooth($_[0], $_[1]); }
sub has_no_factors_below { Math::Prime::Util::is_rough($_[0], $_[1]); }

sub is_smooth {
  my($n, $k) = @_;
  validate_integer_abs($n);
  validate_integer_nonneg($k);

  return 1 if $n <= 1;
  return 0 if $k <= 1;
  return 1 if $n <= $k;

  if ($k <= 10000000) {
    my @f;
    while (1) {
      @f = Mtrial_factor($n, $k);
      last if scalar(@f) <= 1;
      return 0 if $f[-2] > $k;
      $n = $f[-1];
    }
    return 0 + ($f[0] <= $k);
  }

  return (Mvecnone(sub { $_ > $k }, Mfactor($n))) ? 1 : 0;
}
sub is_rough {
  my($n, $k) = @_;
  validate_integer_abs($n);
  validate_integer_nonneg($k);

  return 0+($k == 0) if $n == 0;
  return 1 if $n == 1 || $k <= 1;
  return 0 if $k > $n;
  return 0+($n >= 1) if $k == 2;

  if ($k < 50000) {
    my @f = Mtrial_factor($n, $k-1);
    return 0 + ($f[0] >= $k);
  }

  return (Mvecnone(sub { $_ < $k }, Mfactor($n))) ? 1 : 0;
}
sub is_powerful {
  my($n, $k) = _parse_k_args("is_powerful", 2, @_);
  validate_integer($n);
  return 0+($n==1) if $n <= 1;
  return 1 if $k <= 1;

  # First quick checks for inadmissibility.
  if ($k == 2) {
    return 0 if ($n%3)  == 0 && ($n%9) != 0;
    return 0 if ($n%5)  == 0 && ($n%25) != 0;
    return 0 if ($n%7)  == 0 && ($n%49) != 0;
    return 0 if ($n%11) == 0 && ($n%121) != 0;
  } else {
    return 0 if ($n%3)  == 0 && ($n%27) != 0;
    return 0 if ($n%5)  == 0 && ($n%125) != 0;
    return 0 if ($n%7)  == 0 && ($n%343) != 0;
    return 0 if ($n%11) == 0 && ($n%1331) != 0;
  }

  # Next, check and remove all primes under 149 with three 64-bit gcds.
  for my $GCD ("614889782588491410","3749562977351496827","4343678784233766587") {
    my $g = Mgcd($n, $GCD);
    if ($g != 1) {
      # Check anything that divides n also divides k times (and remove).
      my $gk = Mpowint($g, $k);
      return 0 if ($n % $gk) != 0;
      $n = Mdivint($n, $gk);
      # Now remove any possible further amounts of these divisors.
      $g = Mgcd($n, $g);
      while ($n > 1 && $g > 1) {
        $n = Mdivint($n, $g);
        $g = Mgcd($n, $g);
      }
      return 1 if $n == 1;
    }
  }

  # For small primes, check for perfect powers and thereby limit the search
  # to divisibiilty conditions on primes less than n^(1/(2k)).  This is
  # usually faster than full factoring.
  #
  # But ... it's possible this will take far too long (e.g. n=2^256+1).  So
  # limit to something reasonable.

  return 1 if $n == 1 || Mis_power($n) >= $k;
  return 0 if $n < Mpowint(149, 2*$k);

  my $lim_actual = Mrootint($n, 2*$k);
  my $lim_effect = ($lim_actual > 10000) ? 10000 : $lim_actual;

  if ($Math::Prime::Util::_GMPfunc{"trial_factor"}) {
    while (1) {
      my @fac = Math::Prime::Util::GMP::trial_factor($n, $lim_effect);
      last if scalar(@fac) <= 1;
      my $f = $fac[0];
      my $fk = ($k==2) ? $f*$f : Mpowint($f,$k);
      return 0 if ($n % $fk) != 0;
      $n = Mdivint($n, $fk);
      $n = Mdivint($n, $f) while !($n % $f);
      return 1 if $n == 1 || Mis_power($n) >= $k;
      return 0 if $n < $fk*$fk;
    }
  } else {
    Mforprimes( sub {
      my $pk = ($k==2) ? $_*$_ : Mpowint($_,$k);
      Math::Prime::Util::lastfor(),return if $n < $pk*$pk;
      if (($n%$_) == 0) {
        Math::Prime::Util::lastfor(),return if ($n % $pk) != 0;
        $n = Mdivint($n, $pk);
        $n = Mdivint($n, $_) while ($n % $_) == 0;
        Math::Prime::Util::lastfor(),return if $n == 1 || Mis_power($n) >= $k;
      }
    }, 149, $lim_effect);
  }
  return 1 if $n == 1 || Mis_power($n) >= $k;
  return 0 if $n <= Mpowint($lim_effect, 2*$k);

  # Taking too long.  Factor what is left.
  return (Mvecall(sub { $_->[1] >= $k }, Mfactor_exp($n))) ? 1 : 0;
}

sub _powerful_count_recurse {
  my($n, $k, $m, $r) = @_;
  my $lim = Mrootint(Mdivint($n, $m), $r);

  return $lim if $r <= $k;

  my $sum = 0;
  for my $i (1 .. $lim) {
    if (Mgcd($m,$i) == 1 && Mis_square_free($i)) {
      $sum += _powerful_count_recurse($n, $k, Mmulint($m,Mpowint($i,$r)), $r-1);
    }
  }
  $sum;
}

sub powerful_count {
  my($n, $k) = _parse_k_args("powerful_count", 2, @_);
  validate_integer($n);
  return 0+($n==1) if $n <= 1;
  return canonicalized_integer($n) if $k <= 1;

  if ($k == 2) {
    my $sum = 0;
    # Simple but very slow for n > 2^64.
    # Math::Prime::Util::forsquarefreeint(
    #   sub { $sum += Msqrtint(Mdivint($n,Mpowint($_,3))); },
    #   Mrootint($n,3)
    # );
    my($l,$j) = (0,Msqrtint($n));
    while ($j > 1) {
      my $k2 = Mrootint(Mdivint($n,Mmulint($j,$j)),3)+1;
      my $w = Math::Prime::Util::powerfree_count($k2-1,2);
      $sum += Mmulint($j,Msubint($w,$l));
      $l = $w;
      $j = Msqrtint(Mdivint($n,Mpowint($k2,3)));
    }
    $sum += Math::Prime::Util::powerfree_count(Mrootint($n,3)) - $l;
    return $sum;
  }

  _powerful_count_recurse($n, $k, 1, 2*$k-1);
}

sub nth_powerful {
  my($n, $k) = _parse_k_args("nth_powerful", 2, @_);
  validate_integer_nonneg($n);

  return undef if $n == 0;
  return canonicalized_integer($n) if $k <= 1 || $n <= 1;
  return Mpowint(2,$k) if $n == 2;
  return Mpowint(2,$k+1) if $n == 3;

  # For small n, we can generate k-powerful numbers rapidly.  But without
  # a reasonable upper limit, it's not clear how to effectively do it.
  # E.g. nth_powerful(100,60) = 11972515182562019788602740026717047105681

  my $lo = Mpowint(2, $k+1);
  my $hi = ~0;
  if ($k == 2) {
    my $n2 = Mmulint($n,$n);
    my $nc = Mdivint(Mmulint($n2,"100000000000000"),"472303430688484");
    my $npow = Mmulint($n,Mrootint($n2,3));
    $lo = Maddint($nc,Mdivint(Mmulint($npow,3),10));
    $hi = Maddint($nc,Mrshiftint($npow));
    $lo = $hi >> 1 if $lo > $hi;
  }
  # We should use some power estimate here.

  # hi could be too low.
  while (Math::Prime::Util::powerful_count($hi,$k) < $n) {
    $lo = Madd1int($hi);
    $hi = Mmulint($k, $hi);
  }

  # Simple binary search
  while ($lo < $hi) {
    my $mid = $lo + (($hi-$lo) >> 1);
    if (Math::Prime::Util::powerful_count($mid,$k) < $n) { $lo = $mid+1; }
    else                                                 { $hi = $mid; }
  }
  $hi;
}

sub _genpowerful {
  # uncoverable subroutine
  my($m, $r, $n, $k, $arr) = @_;
  if ($r < $k) { push @$arr, $m; return; }
  my $rootdiv = Mrootint(Mdivint($n, $m), $r);
  if ($r == $k) {
    push @$arr, Mmulint($m, Mpowint($_,$k))  for 1 .. $rootdiv;
  } else {
    for my $i (1 .. $rootdiv) {
      if (Mgcd($m,$i) == 1 && Mis_square_free($i)) {
        _genpowerful(Mmulint($m, Mpowint($i,$r)), $r-1, $n, $k, $arr);
      }
    }
  }
}

sub _sumpowerful {
  my($m, $r, $n, $k) = @_;
  return $m if $r < $k;

  my $rootdiv = Mrootint(Mdivint($n, $m), $r);

  return Mmulint($m, Mpowersum($rootdiv, $k))  if $r == $k;

  # Faster to generate the terms and add at the end
  my $R = $r-1;
  my @v = (_sumpowerful($m, $R, $n, $k));
  for my $i (2 .. $rootdiv) {
    next unless Mgcd($m,$i) == 1 && Mis_square_free($i);
    my $M = Mmulint($m, Mpowint($i,$r));
    push @v, $R == $k ? Mmulint($M,Mpowersum(Mrootint(Mdivint($n,$M),$k),$k))
                      : _sumpowerful($M, $R, $n, $k);
  }
  Mvecsum(@v);
}

sub _sumpowerful2 {
  my($n) = @_;
  my($lR,$lPS,@v) = (0,0);
  Math::Prime::Util::forsquarefreeint(sub {
    my $M = Mpowint($_,3);
    my $R = Msqrtint(Mdivint($n, $M));
    ($lR,$lPS) = ($R,Mpowersum($R,2)) if $R != $lR;
    push @v, Mmulint($M, $lPS);
  },Mrootint($n,3));
  Mvecsum(@v);
}

sub sumpowerful {
  my($n, $k) = _parse_k_args("sumpowerful", 2, @_);
  validate_integer($n);
  return 0+($n==1) if $n <= 1;
  return Mrshiftint(Mmulint($n,Madd1int($n))) if $k <= 1;

  return _sumpowerful2($n) if $k == 2;

  # Alternate method for testing.
  # my @a;  _genpowerful(1, 2*$k-1, $n, $k, \@a);  return Mvecsum(@a);

  return _sumpowerful(1, 2*$k-1, $n, $k);
}


# Generate k-powerful numbers.  See Trizen, Feb 2020 and Feb 2024

sub _pcg {
  my($lo, $hi, $k, $m, $r, $pn) = @_;
  my($beg,$end) = (1, Mrootint(Mdivint($hi,$m), $r));

  if ($r <= $k) {
    if ($lo > $m) {
      my $lom = Mcdivint($lo,$m);
      if ( ($lom >> $r) == 0) {
        $beg = 2;
      } else {
        $beg = Mrootint($lom,$r);
        $beg = Madd1int($beg) if Mpowint($beg,$r) != $lom;
      }
    }
    push @$pn, Mmulint($m,Mpowint($_,$r)) for ($beg .. $end);
    return;
  }

  for my $v ($beg .. $end) {
    _pcg($lo, $hi, $k, Mmulint($m,Mpowint($v,$r)), $r-1, $pn)
       if Mgcd($m,$v) == 1 && Mis_square_free($v);
  }
}
sub powerful_numbers {
  my($lo, $hi, $k) = (1,undef,2);
  if    (@_ == 1) { ($hi)        = @_; }
  elsif (@_ == 2) { ($lo,$hi)    = @_; }
  elsif (@_ == 3) { ($lo,$hi,$k) = @_; }
  else { croak "powerful_numbers: expected (hi), (lo,hi), or (lo,hi,k)"; }
  validate_integer_nonneg($lo);
  validate_integer_nonneg($hi);
  validate_integer_nonneg($k);

  $lo = 1 if $lo < 1;
  return [] if $hi < $lo;
  return [$lo .. $hi] if $k <= 1 && Mcmpint($hi, SINTMAX) <= 0;

  my $pn = [];
  if ($k <= 1) {
    while (Mcmpint($lo,$hi) <= 0) {
      push @$pn, $lo;
      $lo = Madd1int($lo);
    }
    return $pn;
  }
  return $lo == 1 ? [1] : [] if $k > Mlogint($hi,2);
  _pcg($lo, $hi, $k, 1, 2*$k-1, $pn);
  Mvecsorti($pn);
}

sub is_powerfree {
  my($n, $k) = _parse_powerfree_args("is_powerfree", 2, @_);
  validate_integer_abs($n);

  return (($n == 1) ? 1 : 0)  if $k < 2 || $n <= 1;
  #return 1 if $n < Mpowint(2,$k);
  return 1 if $n < 4;
  return 1 if $k > Mlogint($n,2);

  if ($k == 2) {
    return 0 if !($n % 4) || !($n % 9) || !($n % 25);
    return 1 if $n < 49;   # 7^2
  } elsif ($k == 3) {
    return 0 if !($n % 8) || !($n % 27) || !($n % 125);
    return 1 if $n < 343;  # 7^3
  }

  # return (Mvecall(sub { $_->[1] < $k }, Mfactor_exp($n))) ? 1 : 0;
  for my $pe (Mfactor_exp($n)) {
    return 0 if $pe->[1] >= $k;
  }
  1;
}

sub powerfree_count {
  my($n, $k) = _parse_powerfree_args("powerfree_count", 2, @_);
  validate_integer($n);
  return 0+($n==1) if $n <= 1;
  return (($n >= 1) ? 1 : 0)  if $k < 2;
  return $n if $k > Mlogint($n,2);

  my $count = 0;
  my $nk = Mrootint($n, $k);

  # If we can do everything native, do that.
  if ($n < SINTMAX && $nk < 20000) {
    use integer;
    my @mu = Mmoebius(0, $nk);
    foreach my $i (2 .. $nk) {
      $count += $mu[$i] * $n/($i**$k) if $mu[$i];
    }
    return Maddint($count,$n);
  } elsif ($n < SINTMAX && $nk < 1e8) {
    # Split out the trailing n/i^k = 1, saves memory and time if large enough.
    use integer;
    my $L1 = Mrootint($n/2,$k);
    my @mu = Mmoebius(0, $L1);
    foreach my $i (2 .. $L1) {
      $count += $mu[$i] * $n/($i**$k) if $mu[$i];
    }
    #@mu = Mmoebius($L1+1, $nk);   my $c1 = 0;   $c1 += $_ for @mu;
    my $c1 = Mmertens(Madd1int($L1), $nk);
    return Mvecsum($count,$c1,$n);
  }

  # Simple way.  All the bigint math kills performance.
  # Math::Prime::Util::forsquarefree(
  #   sub {
  #     my $t = Mdivint($n, Mpowint($_, $k));
  #     $count = (scalar(@_) & 1) ? Msubint($count,$t) : Maddint($count,$t);
  #   },
  #   2, $nk
  # );

  # Optimization 1:  pull out all the ranges at the end with small constant
  #                  multiplications.
  # Optimization 2:  Use GMP basic arithmetic functions if possible, saving
  #                  all the bigint object overhead.  Can be 10x faster.

  my $A = Mmulint(4,Msqrtint($nk));
  $A = $nk if $A > $nk;
  my $lastlo = Mrootint(Mdivint($n,$A),$k);
  my $native_mertens = getconfig()->{'xs'} && $nk <= INTMAX;
  my @C;

  Math::Prime::Util::forsquarefree(
    sub {
      $count = (scalar(@_) & 1)
             ? Ssubint($count, Sdivint($n, Spowint($_, $k)))
             : Saddint($count, Sdivint($n, Spowint($_, $k)));
    },
    2, $lastlo
  );
  my $hi = $nk;
  for my $i (2 .. $A) {
    my $lo = Mrootint(Mdivint($n,$i),$k);
    if ($lo < $hi) {
      my $c = 0;
      if ($native_mertens || ($nk > 4294967296 && $i < 15)) {
        $c = Mmertens(Madd1int($lo), $hi);
      } else {
        $c += $_ for Mmoebius(Madd1int($lo), $hi);
      }
      push @C, $c * ($i-1);
      @C = (Mvecsum(@C)) if scalar(@C) > 100000;  # Save/restrict memory.
    }
    $hi = $lo;
  }
  my $ctot = Mvecsum(@C); # Can typically be done in native math.
  Mvecsum($count, $n, $ctot);
}

sub nth_powerfree {
  my($n, $k) = _parse_powerfree_args("nth_powerfree", 2, @_);
  validate_integer_nonneg($n);

  return undef if $n == 0 || $k < 2;
  return $n if $n < 4;
  return $n if $k > Mlogint($n,2);

  # 1. zm is the zeta multiplier (float), qk is the expected value (integer).
  my($zm, $qk);
  if ($n <= 2**52) {
    $zm = ($k == 2) ? 1.644934066848226 : 1.0 + RiemannZeta($k);
  } else {
    do { require Math::BigFloat; Math::BigFloat->import(); }
      if !defined $Math::BigFloat::VERSION;
    require Math::Prime::Util::ZetaBigFloat;
    my $acc = length("$n")+10;
    my $bk = Math::BigFloat->new($k);  $bk->accuracy($acc);
    $zm = Math::Prime::Util::ZetaBigFloat::RiemannZeta($bk)->badd(1)->numify;
  }
  my $verbose = getconfig()->{'verbose'};

  $qk = Mtoint($zm * "$n");
  print "nth_powerfree: zm $zm  qk $qk\n" if $verbose;

  my($count, $diff);
  # In practice this converges very rapidly, usually needing only one iteration.
  for my $iter (1 .. 10) {
    # 2. Get the actual count at qk and the difference from our goal.
    $count = Math::Prime::Util::powerfree_count($qk,$k);
    $diff = ($count >= $n)  ?  $count-$n  :  $n-$count;
    print "nth_powerfree: iter $iter, count $count diff $diff\n" if $verbose;
    last if $diff <= 300 || $iter == 10;  # Threshold could be improved.

    # 3. If not close, update the estimate using the expected density zm.
    my $delta = Mtoint($zm * "$diff");
    $qk = $count > $n  ?  Msubint($qk,$delta)  :  Maddint($qk,$delta);
  }
  print "nth_powerfree: $qk, moving down to a powerfree number\n" if $verbose;

  # 4. Make sure we're on a powerfree number.
  $qk-- while !Math::Prime::Util::is_powerfree($qk,$k);
  print "nth_powerfree: $qk, need to move ",abs($n-$count)," steps\n" if $verbose;

  # 5. Walk forward or backward to next/prev powerfree number.
  my $adder = ($count < $n) ? 1 : -1;
  while ($count != $n) {
    do { $qk += $adder; } while !Math::Prime::Util::is_powerfree($qk,$k);
    $count += $adder;
  }
  $qk;
}

sub powerfree_sum {
  my($n, $k) = _parse_powerfree_args("powerfree_sum", 2, @_);
  validate_integer($n);
  return 0 if $n < 1;
  return 1 if $n == 1 || $k < 2;
  return _T($n) if $k > Mlogint($n,2);

  my $sum = 0;
  my($ik, $nik, $T);
  Math::Prime::Util::forsquarefree(
    sub {
      $ik = Mpowint($_, $k);
      $nik = Mdivint($n, $ik);
      $T = Mrshiftint(Mmulint($nik, Madd1int($nik)));
      $sum = (scalar(@_) & 1) ? Msubint($sum, Mmulint($ik,$T)) :
                                Mmuladdint($ik, $T, $sum);
    },
    Mrootint($n, $k)
  );
  $sum;
}

sub powerfree_part {
  my($n, $k) = _parse_powerfree_args("powerfree_part", 2, @_);
  validate_integer($n);
  my $negmul = 1;
  if ($n < 0) {
    $negmul = -1;
    $n = Mnegint($n);
  }
  return $negmul if $n == 1;
  return 0 if $k < 2 || $n == 0;
  return $negmul == 1 ? $n : Mnegint($n) if $k > Mlogint($n,2);

  #return Mvecprod(map { Mpowint($_->[0], $_->[1] % $k) } Mfactor_exp($n));

  # Rather than build with k-free section, we will remove excess powers
  my $P = $n;
  for my $pe (Mfactor_exp($n)) {
    $P = Mdivint($P, Mpowint($pe->[0], $pe->[1] - ($pe->[1] % $k)))
      if $pe->[1] >= $k;
  }
  $P = Mnegint($P) unless $negmul == 1;
  $P;
}

sub _T {
  my($n) = @_;
  return $n < 65536 ? ($n*($n+1))>>1 : Mrshiftint(Mmulint($n, Madd1int($n)));
}
sub _fprod {
  my($n,$k) = @_;
  Mvecprod(map { 1 - Mpowint($_->[0], $k) } Mfactor_exp($n));
}

sub powerfree_part_sum {
  my($n, $k) = _parse_powerfree_args("powerfree_part_sum", 2, @_);
  validate_integer($n);
  return 0 if $n < 1;
  return 1 if $n == 1 || $k < 2;
  return _T($n) if $k > Mlogint($n,2);

  my @A = (_T($n));
  for my $i (2 .. Mrootint($n,$k)) {
    push @A, Mmulint(_fprod($i,$k), _T(Mdivint($n, Mpowint($i, $k))));
    @A = (Mvecsum(@A)) if @A >= 16384;
  }
  Mvecsum(@A);
}

sub squarefree_kernel {
  my($n) = @_;
  validate_integer($n);
  return Mnegint(Mlcm(Mfactor(Mnegint($n)))) if $n < 0;
  Mlcm(Mfactor($n));
}

sub is_perfect_power {
  my($n) = @_;
  validate_integer($n);
  if ($n < 0) {
    my $res = Mis_power(Mnegint($n));
    return ($n == -1 || ($res > 2 && (($res & ($res-1)) != 0)))  ?  1  :  0;
  }
  return (1,1,0,0,1,0,0,0,1,1)[$n] if $n <= 9;
  return (Mis_power($n) > 1) ? 1 : 0;
}

sub _perfect_power_count {
  my($n) = @_;
  return 0+($n>=1)+($n>=4) if $n < 8;
  #return maybetobigint(Math::Prime::Util::GMP::perfect_power_count($n))
  #  if $Math::Prime::Util::_GMPfunc{"perfect_power_count"};
  my @T = (1);

  my $log2n = Mlogint($n,2);
  for my $k (2 .. $log2n) {
    my $m = Mmoebius($k);
    next if $m == 0;
    push @T, Mmulint(-$m, Msub1int(Mrootint($n,$k)));
  }
  Mvecsum(@T);
}
sub perfect_power_count {
  my($lo,$hi) = @_;
  if (defined $hi) { validate_integer_nonneg($lo); }
  else             { ($lo,$hi) = (1, $lo);         }
  validate_integer_nonneg($hi);
  return 0 if $hi < $lo || $hi == 0;
  return _perfect_power_count($hi) - (($lo <= 1) ? 0 : _perfect_power_count($lo-1));
}

sub perfect_power_count_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  _perfect_power_count($n);
}
sub perfect_power_count_lower {
  my($n) = @_;
  validate_integer_nonneg($n);
  _perfect_power_count($n);
}
sub perfect_power_count_upper {
  my($n) = @_;
  validate_integer_nonneg($n);
  _perfect_power_count($n);
}

sub _next_perfect_power {
  my($n, $only_oddpowers) = @_;
  croak "_npp must have positive n" if $n < 0;

  return 1 if $n == 0;
  return ($only_oddpowers ? 8 : 4) if $n == 1;

  my $log2n = Mlogint($n,2);
  my $kinit = $only_oddpowers ? 3 : 2;
  my $kinc  = $only_oddpowers ? 2 : 1;

  my $best = Mpowint(Madd1int(Mrootint($n,$kinit)),$kinit);
  for (my $k = $kinit+$kinc; $k <= 1+$log2n; $k += $kinc) {
    my $r = Mrootint($n,$k);
    my $c = Mpowint(Madd1int($r),$k);
    $best = $c if $c < $best && $c > $n;
  }
  $best;
}
sub _prev_perfect_power {
  my($n, $only_oddpowers) = @_;
  croak "_ppp must have positive n" if $n < 0;

  return 0 + ($n>1) - ($n==0) if $n <= 4;
  return $only_oddpowers ? 1 : 4 if $n <= 8;

  my $log2n = Mlogint($n,2);
  my $kinit = $only_oddpowers ? 3 : 2;
  my $kinc  = $only_oddpowers ? 2 : 1;

  my $best = 8;
  for (my $k = $kinit; $k <= $log2n; $k += $kinc) {
    my $r = Mrootint($n,$k);
    if ($r > 1) {
      my $c = Mpowint($r,$k);
      $c = Mpowint(Msub1int($r),$k) if $c >= $n;
      $best = $c if $c > $best && $c < $n;
    }
  }
  $best;
}

sub next_perfect_power {
  my($n) = @_;
  validate_integer($n);

  return 0 + ($n>=0) - ($n<-1)  if $n < 1 && $n >= -4;

  return Mnegint( _prev_perfect_power( Mnegint($n), 1 ) )  if $n < 0;
  _next_perfect_power($n, 0);
}

sub prev_perfect_power {
  my($n) = @_;
  validate_integer($n);

  return 0 + ($n>1) - ($n==0)  if $n <= 4 && $n >= 0;

  return Mnegint( _next_perfect_power( Mnegint($n), 1 ) )  if $n < 0;
  _prev_perfect_power($n, 0);
}


sub nth_perfect_power_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,1,4,8,9,16,25,27)[$n] if $n < 8;

  # See  https://www.emis.de/journals/JIS/VOL15/Jakimczuk/jak29.pdf
  # See  https://www.researchgate.net/publication/268998744_Sums_of_perfect_powers

  # This is more accurate and about 200x faster than using BigFloat.
  if ($n > 2**32 && $Math::Prime::Util::_GMPfunc{"powreal"}) {
    *Gaddreal = \&Math::Prime::Util::GMP::addreal;
    *Gmulreal = \&Math::Prime::Util::GMP::mulreal;
    *Gpowreal = \&Math::Prime::Util::GMP::powreal;
    my $d = 2 * length($n) + 2;
    my $pp = Gmulreal($n,$n,$d);
    $pp = Gaddreal($pp, Gmulreal(13/3 ,Gpowreal($n, 4/3 ,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal(32/15,Gpowreal($n,16/15,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal(-2   ,Gpowreal($n, 5/3 ,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal(-2   ,Gpowreal($n, 7/5 ,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal(-2   ,Gpowreal($n, 9/7 ,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal( 2   ,Gpowreal($n,12/10,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal(-2   ,Gpowreal($n,13/11,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal(-2   ,Gpowreal($n,15/13,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal( 2   ,Gpowreal($n,16/14,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal( 2   ,Gpowreal($n,17/15,$d),$d),$d);
    $pp = Gaddreal($pp, Gmulreal(-0.48,Gpowreal($n,19/17,$d),$d),$d);
    $pp = Gaddreal($pp, -1.5,$d);
    $pp =~ s/\..*//;
    return Mtoint("$pp");
  }

  # Without this upgrade, it will return non-integers.
  $n = _upgrade_to_float($n) if $n > 2**32;

  if (!ref($n)) {
    my $pp = $n*$n  +  (13/3)*$n**(4/3)  +  (32/15)*$n**(16/15);
    $pp += -2*$n**( 5/ 3) + -2*$n**( 7/ 5);
    $pp += -2*$n**( 9/ 7) +  2*$n**(12/10);
    $pp += -2*$n**(13/11) + -2*$n**(15/13);
    $pp +=  2*$n**(16/14) +  2*$n**(17/15);
    $pp -= 0.48*$n**(19/17);
    return Mtoint($pp - 1.5);
  }

  # Taking roots is very expensive with Math::BigFloat, so minimize.
  my $n143 = $n->copy->broot(143);
  my $n105 = $n->copy->broot(105);

  my $n15 = $n105->copy->bpow(7);
  my $n13  = $n143->copy->bpow(11);
  my $n11  = $n143->copy->bpow(13);
  my $n7  = $n105->copy->bpow(15);
  my $n5  = $n105->copy->bpow(21);
  my $n3  = $n105->copy->bpow(35);

  my $pp = $n*$n  +  (13/3)*$n*$n3 +  (32/15)*$n*$n15;
  $pp += -2*$n*$n3**2   + -2*$n*$n5**2;
  $pp += -2*$n*$n7**2   +  2*$n*$n5;
  $pp += -2*$n*$n11**2  + -2*$n*$n13**2;
  $pp +=  2*$n*$n7      +  2*$n*$n15**2;
  $pp -= 0.48*$n*$n143**16.82352941176470588;  # close to 2/17
  $pp -= 1.5;
  $pp = $pp->as_int();
  Mtoint($pp);
}

sub nth_perfect_power_lower {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,1,4,8,9,16,25,27)[$n] if $n < 8;
  $n = _upgrade_to_float($n) if ref($n) || $n > 2**32;

  my $pp = $n*$n  +  (13/3)*$n**(4/3)  +  (32/15)*$n**(16/15);
  $pp += -2*$n**( 5/ 3) + -2*$n**( 7/ 5);
  $pp += -2*$n**( 9/ 7) +  2*$n**(12/10);
  $pp += -2*$n**(13/11) + -2*$n**(15/13);
  $pp += 1.5;
  Mtoint($pp);
}
sub nth_perfect_power_upper {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,1,4,8,9,16,25,27)[$n] if $n < 8;
  $n = _upgrade_to_float($n) if ref($n) || $n > 2**32;

  my $pp = $n*$n  +  (13/3)*$n**(4/3)  +  (32/15)*$n**(16/15);
  $pp += -2*$n**( 5/ 3) + -2*$n**( 7/ 5);
  $pp += -2*$n**( 9/ 7) +  2*$n**(12/10);
  $pp +=  2*$n**(16/14);
  $pp -= 3.5;
  Mtoint($pp);
}

sub nth_perfect_power {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,1,4,8,9,16,25,27)[$n] if $n < 8;
  my($g,$c,$apn,$gn);

  $gn = 1;
  $g = $apn = nth_perfect_power_approx($n);
  $c = _perfect_power_count($g);
  while ($n != $c && abs($n-$c) > 1000) {
    $g += $apn - nth_perfect_power_approx($c);
    $c = _perfect_power_count($g);
    last if $gn++ >= 20;
  }
  if ($c >= $n) {
    for ($g = Math::Prime::Util::prev_perfect_power($g+1);  $c > $n;  $c--) {
      $g = Math::Prime::Util::prev_perfect_power($g);
    }
  } else {
    for ( ; $c < $n; $c++) {
      $g = Math::Prime::Util::next_perfect_power($g);
     }
  }
  $g;
}

sub _prime_power_count {
  my($n) = @_;
  return (0,0,1,2,3,4)[$n] if $n <= 5;
  Mvecsum(
    map { Mprime_count( Mrootint($n, $_)) }  1 .. Mlogint($n,2)
  );
}
sub prime_power_count {
  my($lo,$hi) = @_;
  if (defined $hi) { validate_integer_nonneg($lo); }
  else             { ($lo,$hi) = (2, $lo);         }
  validate_integer_nonneg($hi);
  return 0 if $hi < $lo || $hi == 0;
  return _prime_power_count($hi) - (($lo <= 2) ? 0 : _prime_power_count($lo-1));
}
sub prime_power_count_lower {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (0,0,1,2,3,4)[$n] if $n <= 5;
  Mvecsum(
    map { Math::Prime::Util::prime_count_lower( Mrootint($n, $_)) }  1 .. Mlogint($n,2)
  );
}
sub prime_power_count_upper {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (0,0,1,2,3,4)[$n] if $n <= 5;
  Mvecsum(
    map { Math::Prime::Util::prime_count_upper( Mrootint($n, $_)) }  1 .. Mlogint($n,2)
  );
}
sub prime_power_count_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (0,0,1,2,3,4)[$n] if $n <= 5;
  Mvecsum(
    map { Math::Prime::Util::prime_count_approx( Mrootint($n, $_)) }  1 .. Mlogint($n,2)
  );
}

sub _simple_nth_prime_power_upper {
  my($n) = @_;
  Mnth_prime_upper($n);
}
sub _simple_nth_prime_power_lower {
  my $n = shift;
  return nth_prime_lower(int(0.65*$n)) if $n < 90;
  # Multiplying a BigInt by 0.98 can produce NaN.
  my $p = Math::Prime::Util::nth_prime_lower($n);
  Msubint(Mdivint(Mmulint(49,$p),50),400);
}

# Locate adjacent integers with count(lo) < n <= count(hi).  The
# prime-power count is close to li(x), and the Ramanujan estimate to
# li(x)-li(x/2).  Use the reciprocal derivative for the first correction
# and integer secant steps thereafter.  Only the count determines which
# side of the target a point belongs to.
sub _invert_prime_estimate {
  my($n,$which) = @_;
  my $ram = $which eq 'ramanujan';
  my $count = $ram              ? \&Math::Prime::Util::ramanujan_prime_count_approx
            : $which eq 'lower' ? \&Math::Prime::Util::prime_power_count_upper
            : $which eq 'upper' ? \&Math::Prime::Util::prime_power_count_lower
            :                     \&Math::Prime::Util::prime_power_count_approx;
  my $target = $ram ? Maddint($n,$n) : $n;
  # Only the initial estimate needs a logarithm.  Avoid converting a
  # large integer to NV, including when it is outside the NV range.
  my $x = $target < 1e15
        ? Mtoint(Math::Prime::Util::inverse_li_nv(0+"$target")+0.5)
        : Math::Prime::Util::inverse_li($target);
  my $len = length("$x");
  my $l = ($len <= 15) ? log(0+"$x")
                       : log(substr("$x",0,15)) + ($len-15)*log(10);
  my $spacing = $ram ? 2*$l*($l-log(2))/($l-2*log(2)) : $l;
  my $width = int(3*$spacing)+1;
  my($lo,$hi,$chi,$prev,$prevd);
  for (my $i = 0; ; $i++) {
    my $c = $count->($x);
    my $d = Msubint($n,$c);
    # The difference of the two prime counts need not be monotone.
    # Any match near our estimate is useful for the Ramanujan inverse.
    return $x if $ram && $d == 0;
    if ($d > 0) { $lo = $x; }
    else        { ($hi,$chi) = ($x,$c); }
    my $gap = defined $lo && defined $hi ? Msubint($hi,$lo) : undef;
    last if defined $gap && $gap == 1;

    my $next;
    if ($i == 0) {
      # Keep the residual out of floating point even for huge indices.
      $next = Maddint($x,Mdivint(Mmulint($d,int($spacing*1e9)),1_000_000_000));
    } elsif ($i < 10 && $d != $prevd) {
      $next = Maddint($x,Mdivint(Mmulint($d,Msubint($x,$prev)),Msubint($prevd,$d)));
    }
    # On a plateau the previous point may still be far away.  Look a
    # few spacings to the other side, expanding as needed, then bisect.
    if (!defined $next || (defined $lo && $next <= $lo)
                       || (defined $hi && $next >= $hi) || $next < 0) {
      if (defined $gap && ($gap <= $width || $i >= 10)) {
        $next = Maddint($lo,Mrshiftint($gap,1));
      } else {
        $next = $d > 0 ? Maddint($x,$width)
              : $width < $x ? Msubint($x,$width) : 0;
        $width = Maddint($width,$width);
      }
    }
    ($prev,$prevd,$x) = ($x,$d,$next);
  }
  return $lo if $which eq 'lower';
  return $hi if $which eq 'upper';
  return $chi == $n ? $hi : $lo;  # use the lower side for a skipped count
}

sub nth_prime_power_lower {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,2,3,4,5,7,8,9)[$n] if $n < 8;
  return _invert_prime_estimate($n,'lower') if $n > MPU_MAXPRIMEIDX;
  my($lo,$hi) = (_simple_nth_prime_power_lower($n), _simple_nth_prime_power_upper($n));
  _binary_search($n, $lo, $hi,
                 sub{Math::Prime::Util::prime_power_count_upper(shift)});
}
sub nth_prime_power_upper {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,2,3,4,5,7,8,9)[$n] if $n < 8;
  return _invert_prime_estimate($n,'upper') if $n > MPU_MAXPRIMEIDX;
  my($lo,$hi) = (_simple_nth_prime_power_lower($n), _simple_nth_prime_power_upper($n));
  1+_binary_search($n, $lo, $hi,
                   sub{Math::Prime::Util::prime_power_count_lower(shift)});
}
sub nth_prime_power_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,2,3,4,5,7,8,9)[$n] if $n < 8;
  _invert_prime_estimate($n,'power');
}
sub nth_prime_power {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,2,3,4,5,7,8,9)[$n] if $n < 8;

  # The approximation is usually very close.
  my $apn = Math::Prime::Util::nth_prime_power_approx($n);
  my $guess = $apn;
  my $count = Mprime_power_count($guess);
  my $miss  = ($count >= $n) ? Msubint($count,$n) : Msubint($n,$count);
  # Refine the guess.  This typically converges very quickly.
  for (1 .. 10) {
    last if $miss <= 800;
    my $adjust = Msubint($apn, Math::Prime::Util::nth_prime_power_approx($count));
    last if $adjust == 0;
    my $newguess = Maddint($guess,$adjust);
    last if $newguess == $guess || $newguess < 2;
    $guess = $newguess;
    $count = Mprime_power_count($guess);
    $miss  = ($count >= $n) ? Msubint($count,$n) : Msubint($n,$count);
  }
  # Walk using prev/next.
  if ($miss <= 10_000) {
    my $steps = 0+$miss;
    if ($count >= $n) {
      $guess = Math::Prime::Util::prev_prime_power(Madd1int($guess));
      $guess = Math::Prime::Util::prev_prime_power($guess) while $steps--;
    } else {
      $guess = Math::Prime::Util::next_prime_power($guess) while $steps--;
    }
    return $guess;
  }

  # Just in case we weren't able to get the approx method to converge.
  # Keep the inverse interpolation here.  We don't expect it to be used.
  my($lo,$hi) = (_simple_nth_prime_power_lower($n), _simple_nth_prime_power_upper($n));
  _inverse_interpolate($lo, $hi, $n, 0,
                       sub { Mprime_power_count($_[1]) });
}


sub smooth_count {
  my($n, $k) = @_;
  validate_integer_nonneg($n);
  validate_integer_nonneg($k);
  return 0 if $n < 1;
  return 1 if $k <= 1;
  return canonicalized_integer($n) if $k >= $n;

  my $sum = 1 + Mlogint($n,2);
  if ($k >= 3) {
    my $n3 = Mdivint($n, 3);
    while ($n3 > 3) {
      $sum += 1 + Mlogint($n3,2);
      $n3 = Mdivint($n3, 3);
    }
    $sum += $n3;
  }
  if ($k >= 5) {
    my $n5 = Mdivint($n, 5);
    while ($n5 > 5) {
      $sum += 1 + Mlogint($n5,2);
      my $n3 = Mdivint($n5, 3);
      while ($n3 > 3) {
        $sum += 1 + Mlogint($n3,2);
        $n3 = Mdivint($n3, 3);
      }
      $sum += $n3;
      $n5 = Mdivint($n5, 5);
    }
    $sum += $n5;
  }
  my $p = 7;
  while ($p <= $k) {
    my $np = Mdivint($n, $p);
    $sum += ($p >= $np) ? $np : Math::Prime::Util::smooth_count($np, $p);
    $p = Mnext_prime($p);
  }
  $sum;
}

sub rough_count {
  my($n, $k) = @_;
  validate_integer_nonneg($n);
  validate_integer_nonneg($k);
  return canonicalized_integer($n) if $k <= 2;
  return Msubint($n,Mrshiftint($n)) if $k == 3;
  Mlegendre_phi($n, Mprime_count($k-1));
}


# Recursive almost primes from Trizen.
sub _genkap {
  my($A, $B, $k, $m, $p, $cb) = @_;
  if ($k == 1) {
    Mforprimes( sub {
      $cb->(Mmulint($m, $_));
    }, Mvecmax($p, Mcdivint($A, $m)), Mdivint($B, $m));
  } else {
    my $s = Mrootint(Mdivint($B, $m), $k);
    while ($p <= $s) {
      my $t = mulint($m, $p);
      _genkap($A, $B, $k-1, $t, $p, $cb)
        if Mcdivint($A, $t) <= Mdivint($B, $t);  # Faster for tight ranges
      $p = next_prime($p);
    }
  }
}

sub _generate_almost_primes {
  my($A, $B, $k, $cb) = @_;
  $A = Mvecmax($A, Mpowint(2, $k));
  _genkap($A, $B, $k, 1, 2, $cb)  if $A <= $B;
}


sub almost_primes {
  croak "almost_primes: expected k and 1 or 2 integers" if @_ != 2 && @_ != 3;
  my $k = shift;
  validate_integer_nonneg($k);
  my($low,$high) = _parse_range_args("almost_primes",1,@_);

  if ($k == 0) { return ($low <= 1 && $high >= 1) ? [1] : [] }
  if ($k == 1) { return Mprimes($low,$high); }
  # Don't call this, we could end up back here
  #if ($k == 2) { return Math::Prime::Util::semi_primes($low,$high); }

  my $minlow = Mpowint(2,$k);
  $low = $minlow if $low < $minlow;
  return [] if $low > $high;
  my @ap;

  if ($low > 1e9) {
    #while ($low <= $high) {
    #  push @ap, $low if is_almost_prime($k, $low);
    #  $low = add1int($low);
    #}
    Math::Prime::Util::forfactored(sub { push @ap,$_ if scalar(@_) == $k }, $low, $high);
    return \@ap;
  }

  _generate_almost_primes($low, $high, $k, sub { push @ap,$_[0]; });
  Mvecsorti(\@ap);
}

sub _rec_omega_primes {
  my($k, $lo, $hi, $m, $p, $opl) = @_;
  my $s = Mrootint(Mdivint($hi, $m), $k);
  foreach my $q (@{Mprimes($p, $s)}) {
    next if $m % $q == 0;
    for (my $v = Mmulint($m, $q); $v <= $hi ; $v = Mmulint($v, $q)) {
      if ($k == 1) {
        push @$opl, $v  if $v >= $lo;
      } else {
        _rec_omega_primes($k-1,$lo,$hi,$v,$q,$opl)  if Mmulint($v,$q) <= $hi;
      }
    }
  }
}

sub omega_primes {
  croak "omega_primes: expected k and 1 or 2 integers" if @_ != 2 && @_ != 3;
  my $k = shift;
  validate_integer_nonneg($k);
  my($low,$high) = _parse_range_args("omega_primes",1,@_);

  if ($k == 0) { return ($low <= 1 && $high >= 1) ? [1] : [] }
  if ($k == 1) { return Math::Prime::Util::prime_powers($low,$high); }

  $low = Mvecmax($low, Mpn_primorial($k));
  return [] if $low > $high;

  my $opl = [];

  if ($high-$low > 1000000000 || ($k >= 10 && $high-$low > 10000000)) {
    # Recursive method from trizen
    _rec_omega_primes($k, $low, $high, 1, 2, $opl);
    Mvecsorti($opl);
  } else {
    # Simple iteration
    while ($low <= $high) {
      push @$opl, $low if Mprime_omega($low) == $k;
      $low++;
    }
  }
  $opl;
}

sub is_semiprime {
  my($n) = @_;
  validate_integer($n);
  return 0+($n == 4) if $n < 6;
  if ($n > 15) {
    return 0 if ($n %  4) == 0 || ($n %  6) == 0 || ($n %  9) == 0
             || ($n % 10) == 0 || ($n % 14) == 0 || ($n % 15) == 0;
  }
  return Mis_prob_prime(Mdivint($n,2)) ? 1 : 0 if ($n % 2) == 0;
  return Mis_prob_prime(Mdivint($n,3)) ? 1 : 0 if ($n % 3) == 0;
  return Mis_prob_prime(Mdivint($n,5)) ? 1 : 0 if ($n % 5) == 0;

  return (scalar(Mfactor($n)) == 2) ? 1 : 0;
}

sub is_almost_prime {
  my($k, $n) = @_;
  validate_integer_nonneg($k);
  validate_integer($n);

  return 0 if $n <= 0;
  return 0+($n==1) if $k == 0;
  return (Mis_prime($n) ? 1 : 0) if $k == 1;
  return Mis_semiprime($n) if $k == 2;
  return 0 if ref($k) ? $k > Mlogint($n, 2) : ($n >> $k) == 0;

  return 0+Math::Prime::Util::GMP::is_almost_prime($k,$n)
    if $Math::Prime::Util::_GMPfunc{"is_almost_prime"} && !ref($k);

  return (scalar(Mfactor($n)) == $k) ? 1 : 0;
}
sub is_chen_prime {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n < 2;
  my $n2 = Maddint($n,2);
  return 0+!!(Mis_prime($n) && (Mis_prime($n2) || Mis_semiprime($n2)));
}
sub next_chen_prime {
  my($n) = @_;
  validate_integer_nonneg($n);
  $n = Mnext_prime($n);
  while (1) {
    my $n2 = Maddint($n,2);
    return $n if Mis_prime($n2) || Mis_semiprime($n2);
    $n = Mnext_prime($n2);
  }
}

sub is_omega_prime {
  my($k, $n) = @_;
  validate_integer_nonneg($k);
  validate_integer($n);
  return 0 if $n <= 0;

  return 0+($n==1) if $k == 0;

  return (Mprime_omega($n) == $k) ? 1 : 0;
}

sub is_safe_prime {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n < 0;
  if ($n < 23) { return ($n == 5 || $n == 7 || $n == 11) ? 1 : 0; }
  my $n210 = Mmodint($n,210);
  return 0 if $n210 % 6 != 5;
  return 0 if $n210 % 5 == 0 || $n210 % 7 == 0;
  return 0 if $n210 % 10 == 1 || $n210 % 14 == 1;
  return 0 unless Mis_prime(Mrshiftint($n));
  return 0 unless Mis_prime($n);
  1;
}

sub _is_higgs {   # input p is assumed to be prime
  my($p) = @_;
  my $p8 = $p % 8;
  return 0 if $p8 == 1;
  return $p == 83 ? 0 : 1 if $p < 103;
  my $N = ($p-1) >> (1 + ($p8 == 5));
  foreach my $F (Mfactor_exp($N)) {
    my($f,$e) = @$F;
    return 0 if $e > 2 || !_is_higgs($f);
  }
  1;
}
sub is_higgs_prime {
  my($n) = @_;
  validate_integer($n);
  return 0+($n>=2)  if $n <= 3;
  return 0 unless (0,0,0,1,0,1,0,1)[$n % 8];
  return 0 unless Mis_prime($n);
  _is_higgs($n);
}

sub is_practical {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n <= 0;

  return $n==1?1:0 if $n % 2;
  return 1 if ($n & ($n-1)) == 0;
  return 0 if ($n % 6) && ($n % 20) && ($n % 28) && ($n % 88) && ($n % 104) && ($n % 16);

  my $prod = 1;
  my @pe = Mfactor_exp($n);
  for my $i (1 .. $#pe) {
    my($f,$e) = @{$pe[$i-1]};
    my $fmult = $f + 1;
    if ($e >= 2) {
      my $pke = $f;
      for (2 .. $e) {
        $pke = Mmulint($pke, $f);
        $fmult = Maddint($fmult, $pke);
      }
    }
    $prod = Mmulint($prod, $fmult);
    return 0 if $pe[$i]->[0] > (1 + $prod);
  }
  1;
}

sub is_delicate_prime {
  my($n, $b) = _parse_base_args("is_delicate_prime", SINTMAX, @_);
  validate_integer($n);

  return 0 if $n < 0;
  return 0 if $b == 10 && $n < 100;   # Easy shown.
  return 1 if $b ==  3 && $n == 2;
  return 0 unless Mis_prime($n);

  if ($b == 10) {
    # String replacement method.  Faster in Perl.
    my $ndigits = length($n);
    for my $d (0 .. $ndigits-1) {
      my $N = "$n";
      my $dold = substr($N,$d,1);
      for my $dnew (0 .. 9) {
        next if $dnew == $dold;
        if ($d == 0 && $dnew == 0) {  # Leading zeros
          (my $T = substr($N,1)) =~ s/^0*//;
          return 0 if Mis_prime($T);
        } else {
          substr($N,$d,1) = $dnew;
          return 0 if Mis_prime($N);
        }
      }
    }
  } else {
    # Using todigitstring is slightly faster for bases < 10, but this is
    # decent and works for all 32-bit bases.
    # This is faster than Stamm's algorithm (in Perl, for possible bigints).
    my $D = [Mtodigits($n, $b)];
    for my $d (0 .. $#$D) {
      my $dold = $D->[$d];
      for my $dnew (0 .. $b-1) {
        next if $dnew == $dold;
        $D->[$d] = $dnew;
        return 0 if Mis_prime(Mfromdigits($D,$b));
      }
      $D->[$d] = $dold;
    }
  }
  1;
}

sub _totpred {
  my($n, $maxd) = @_;
  return 0 if $maxd <= 1 || Mis_odd($n);
  return 1 if ($n & ($n-1)) == 0;
  $n >>= 1;
  return 1 if $n == 1 || ($n < $maxd && Mis_prime(2*$n+1));
  for my $d (Mdivisors($n)) {
    last if $d >= $maxd;
    my $p = ($d < (INTMAX >> 2))  ?  ($d << 1) + 1 :
            Madd1int(Mlshiftint($d));
    next unless Mis_prime($p);
    my $r = Mdivint($n,$d);
    while (1) {
      return 1 if $r == $p || _totpred($r, $d);
      my($Q,$R) = Mdivrem($r,$p);
      last if $R != 0;
      $r = $Q;
    }
  }
  0;
}
sub is_totient {
  my($n) = @_;
  validate_integer($n);
  return 0+($n==1) if $n <= 1;
  return _totpred($n,$n);
}


sub _moebius_range {
  my($lo, $hi) = @_;
  validate_integer($lo);
  validate_integer($hi);
  return ($hi < $lo) ? 0 : Madd1int(Msubint($hi,$lo)) unless wantarray;
  return () if $hi < $lo;
  return moebius($lo) if $lo == $hi;
  if ($lo < 0) {
    if ($hi < 0) {
      return reverse(_moebius_range(-$hi,-$lo));
    } else {
      return (reverse(_moebius_range(1,-$lo)), _moebius_range(0,$hi));
    }
  }
  my @mu;
  if ($hi > 2**32) {
    ($lo,$hi) = (tobigint($lo),tobigint($hi)) if $hi > 2**49;
    push @mu, moebius($lo++)  while $lo <= $hi;
    return @mu;
  }
  for (my $i = $lo; $i <= $hi; $i++) { push @mu, 1; }
  $mu[0] = 0 if $lo == 0;
  my($p, $sqrtn) = (2, Msqrtint($hi));
  while ($p <= $sqrtn) {
    my $i = $p * $p;
    $i = $i * int($lo/$i) + (($lo % $i)  ? $i : 0)  if $i < $lo;
    while ($i <= $hi) {
      $mu[$i-$lo] = 0;
      $i += $p * $p;
    }
    $i = $p;
    $i = $i * int($lo/$i) + (($lo % $i)  ? $i : 0)  if $i < $lo;
    while ($i <= $hi) {
      $mu[$i-$lo] *= -$p;
      $i += $p;
    }
    $p = Mnext_prime($p);
  }
  for (my $i = $lo; $i <= $hi; $i++) {
    my $m = $mu[$i-$lo];
    $m *= -1 if abs($m) != $i;
    $mu[$i-$lo] = ($m>0) - ($m<0);
  }
  return @mu;
}

sub _omertens {
  my($n) = @_;
  # This is the most basic Deléglise and Rivat algorithm.  u = n^1/2
  # and no segmenting is done.  Their algorithm uses u = n^1/3, breaks
  # the summation into two parts, and calculates those in segments.  Their
  # computation time growth is half of this code.
  return $n if $n <= 1;
  my $u = int(sqrt($n));
  my @mu = (0, Mmoebius(1, $u)); # Hold values of mu for 0-u
  my $musum = 0;
  my @M = map { $musum += $_; } @mu;     # Hold values of M for 0-u
  my $sum = $M[$u];
  foreach my $m (1 .. $u) {
    next if $mu[$m] == 0;
    my $inner_sum = 0;
    my $lower = int($u/$m) + 1;
    my $last_nmk = int($n/($m*$lower));
    my ($denom, $this_k, $next_k) = ($m, 0, int($n/($m*1)));
    for my $nmk (1 .. $last_nmk) {
      $denom += $m;
      $this_k = int($n/$denom);
      next if $this_k == $next_k;
      ($this_k, $next_k) = ($next_k, $this_k);
      $inner_sum += $M[$nmk] * ($this_k - $next_k);
    }
    $sum -= $mu[$m] * $inner_sum;
  }
  return $sum;
}

sub _rmertens {
  my($n, $Mref, $Href, $size) = @_;
  return $Mref->[$n] if $n <= $size;
  return $Href->{$n} if exists $Href->{$n};
  my $s = Msqrtint($n);
  my $ns = int($n/($s+1));

  my ($nk, $nk1) = ($n, Mrshiftint($n));
  my $SUM = Msubint(1,Msubint($nk,$nk1));
  my @S;
  foreach my $k (2 .. $ns) {
    ($nk, $nk1) = ($nk1, Mdivint($n,$k+1));
    push @S, ($nk <= $size) ? $Mref->[$nk]
                            : _rmertens($nk, $Mref, $Href, $size);
    push @S, $Mref->[$k] * ($nk - $nk1);
  }
  push @S, Mmulint($Mref->[$s], Mdivint($n,$s) - $ns) if $s > $ns;
  $SUM = Msubint($SUM, Mvecsum(@S));

  $Href->{$n} = $SUM;
  $SUM;
}

sub mertens {
  my($lo, $hi) = _parse_range_args("mertens", 1, @_);
  return 0 if $lo > $hi;
  return Mmoebius($lo) if $lo == $hi;
  return Mvecsum(Mmoebius($lo, $hi)) if Msubint($hi, $lo) < 10;

  if ($hi < 20000) {
    my $sum = _omertens($hi);
    $sum -= _omertens(Msub1int($lo)) if $lo > 1;
    return $sum;
  }

  # Larger size would be faster, but more memory.
  my $size = (Mrootint($hi, 3)**2) >> 2;
  $size = Msqrtint($hi) if $size < Msqrtint($hi);

  my @M = (0);
  push @M, $M[-1] + $_ for Mmoebius(1, $size);

  my %seen;
  my $sum = _rmertens($hi, \@M, \%seen, $size);
  $sum = Msubint($sum, _rmertens(Msub1int($lo), \@M, \%seen, $size))
    if $lo > 1;
  return $sum;
}


sub ramanujan_sum {
  my($k,$n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);
  return 0 if $k < 1 || $n <  1;
  my $g = Mdivint($k,Mgcd($k,$n));
  my $m = Mmoebius($g);
  return $m if $m == 0 || $k == $g;
  Mmulint($m, Mdivint(Mtotient($k),Mtotient($g)));
}

sub liouville {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (scalar Mfactor($n)) & 1  ?  -1  :  1;
}

sub sumliouville {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (0,1,0,-1,0,-1,0,-1,-2,-1,0,-1,-2,-3,-2,-1)[$n] if $n < 16;

  # Build the Mertens lookup info once.
  my $sqrtn = Msqrtint($n);
  my $size = (Mrootint($n, 3)**2) >> 2;
  $size = $sqrtn if $size < $sqrtn;
  my %seen;
  my @M = (0);
  push @M, $M[-1] + $_ for Mmoebius(1, $size);

  # L(n) = sum[k=1..sqrt(n)](Mertens(n/(k^2)))
  my $L = 0;
  for my $k (1 .. $sqrtn) {
    #my $nk = Mdivint($n, Mmulint($k,$k));
    my $nk = int($n/($k*$k));
    return Mvecsum($L, $sqrtn, -$k, 1) if $nk == 1;
    $L = Maddint($L,($nk <= $size) ? $M[$nk] : _rmertens($nk,\@M,\%seen,$size));
  }
  return $L;
}

# Exponential of Mangoldt function (A014963).
# Return p if n = p^m [p prime, m >= 1], 1 otherwise.
sub exp_mangoldt {
  my($n) = @_;
  validate_integer_nonneg($n);
  return 1 if $n <= 1;
  if (Mis_prime_power($n, \my $p)) {
    return $p;
  }
  1;
}

sub carmichael_lambda {
  my($n) = @_;
  validate_integer_nonneg($n);
  return Mtotient($n) if $n < 8;                 # = phi(n) for n < 8
  return Mrshiftint($n,2) if ($n & ($n-1)) == 0; # = phi(n)/2 = n/4 for 2^k, k>2

  my @pe = Mfactor_exp($n);
  $pe[0]->[1]-- if $pe[0]->[0] == 2 && $pe[0]->[1] > 2;

  Mlcm( map { Mmulint(Mpowint($_->[0],$_->[1]-1),$_->[0]-1) } @pe );
}

sub is_cyclic {
  my($n) = @_;
  validate_integer($n);

  return 0+($n > 0) if $n < 4;
  return 0 if ($n % 2) == 0;
  return 0 if (!($n % 9) || !($n%25) || !($n%49) || !($n%121));
  return 0 if (!($n %21) || !($n%39) || !($n%55) || !($n%57) || !($n%93));

  return 1 if Mgcd($n,Mtotient($n)) == 1;
  0;
}

sub is_carmichael {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n < 561 || ($n % 2) == 0;

  # This works fine, but very slow
  # return !is_prime($n) && ($n % carmichael_lambda($n)) == 1;

  return 0 if (!($n % 9) || !($n % 25) || !($n%49) || !($n%121));

  # Check Korselt's criterion for small divisors
  my $fn = $n;
  for my $a (5,7,11,13,17,19,23,29,31,37,41,43) {
    if (($fn % $a) == 0) {
      return 0 if (($n-1) % ($a-1)) != 0;   # Korselt
      $fn = Mdivint($fn,$a);
      return 0 unless $fn % $a;             # not square free
    }
  }
  return 0 if Mpowmod(2, $n-1, $n) != 1;

  # After pre-tests, it's reasonably likely $n is a Carmichael number or prime

  # Use probabilistic test if too large to reasonably factor.
  if (length($fn) > 50) {
    return 0 if Mis_prime($n);
    for my $t (13 .. 150) {
      my $a = $_primes_small[$t];
      my $gcd = Mgcd($a, $fn);
      if ($gcd == 1) {
        return 0 if Mpowmod($a, $n-1, $n) != 1;
      } else {
        return 0 if $gcd != $a;              # Not square free
        return 0 if (($n-1) % ($a-1)) != 0;  # factor doesn't divide
        $fn = Mdivint($fn,$a);
      }
    }
    return 1;
  }

  # Verify with factoring.
  my @pe = Mfactor_exp($n);
  return 0 if scalar(@pe) < 3;
  for my $pe (@pe) {
    return 0 if $pe->[1] > 1 || (($n-1) % ($pe->[0]-1)) != 0;
  }
  1;
}

sub is_quasi_carmichael {
  my($n) = @_;
  validate_integer_nonneg($n);

  return 0 if $n < 35;
  return 0 if (!($n % 4) || !($n % 9) || !($n % 25) || !($n%49) || !($n%121));

  my @pe = Mfactor_exp($n);
  # Not quasi-Carmichael if prime
  return 0 if scalar(@pe) < 2;
  # Not quasi-Carmichael if not square free
  for my $pe (@pe) {
    return 0 if $pe->[1] > 1;
  }
  my @f = map { $_->[0] } @pe;
  my $nbases = 0;
  if ($n < 2000) {
    # In theory for performance, but mainly keeping to show direct method.
    my $lim = $f[-1];
    $lim = Mcdivint($n-$lim*$lim,$lim);
    for my $b (1 .. $f[0]-1) {
      my $nb = $n - $b;
      $nbases++ if Mvecall(sub { $nb % ($_-$b) == 0 }, @f);
    }
    if (scalar(@f) > 2) {
      for my $b (1 .. $lim-1) {
        my $nb = $n + $b;
        $nbases++ if Mvecall(sub { $nb % ($_+$b) == 0 }, @f);
      }
    }
  } else {
    my($spf,$lpf) = ($f[0], $f[-1]);
    if (scalar(@f) == 2) {
      foreach my $d (Mdivisors(Msub1int(Mdivint($n,$spf)))) {
        last if Mcmpint($d,$spf) >= 0;
        my $k = Msubint($spf,$d);
        my $p = Msubint($n,$k);
        $nbases++ if Mvecall(sub {
          my $j = Msubint($_,$k);
          Mcmpint($j,0) != 0 && Mis_divisible($p,$j);
        }, @f);
      }
    } else {
      foreach my $d (Mdivisors(Mmulint($lpf,Msub1int(Mdivint($n,$lpf))))) {
        my $k = Msubint($lpf,$d);
        next if Mcmpint($k,0) == 0 || Mcmpint($k,$spf) >= 0;
        my $p = Msubint($n,$k);
        $nbases++ if Mvecall(sub {
          my $j = Msubint($_,$k);
          Mcmpint($j,0) != 0 && Mis_divisible($p,$j);
        }, @f);
      }
    }
  }
  $nbases;
}

sub is_pillai {
  my($p) = @_;
  validate_integer($p);
  return 0 if $p < 23;
  return 0 unless $p % 2 && $p % 3 && $p % 5 && $p % 7;

  my $pm1 = $p-1;
  my $nfac = 5040 % $p;
  for (my $n = 8; $n < $p; $n++) {
    $nfac = Mmulmod($nfac, $n, $p);
    return $n if $nfac == $pm1 && ($p % $n) != 1;
  }
  0;
}

sub is_fundamental {
  my($n) = @_;
  validate_integer($n);
  my $neg = ($n < 0);
  $n = -$n if $neg;
  my $r = $n & 15;
  if ($r) {
    my $r4 = $r & 3;
    if (!$neg) {
      return (($r ==  4) ? 0 : Mis_square_free($n >> 2)) if $r4 == 0;
      return Mis_square_free($n) if $r4 == 1;
    } else {
      return (($r == 12) ? 0 : Mis_square_free($n >> 2)) if $r4 == 0;
      return Mis_square_free($n) if $r4 == 3;
    }
  }
  0;
}

sub divisor_sum {
  croak "divisor_sum: expected (n), (n,k), or (n,sub)" if @_ < 1 || @_ > 2;
  my($n, $k) = @_;
  validate_integer_nonneg($n);
  if (@_ == 1) {
    $k = 1;
  } elsif (_is_cref($k)) {
    my $sum = 0;
    Mfordivisors(sub { $sum += $k->($_); }, $n);
    return $sum;
  } else {
    validate_integer_nonneg($k);
  }
  return 0 if $n == 0;
  return 1 if $n == 1;

  return maybetobigint(Math::Prime::Util::GMP::sigma($n, $k))
    if $Math::Prime::Util::_GMPfunc{"sigma"} && !ref($k);

  my @factors = Mfactor_exp($n);

  return Mvecprod(map { $_->[1]+1 } @factors) if $k == 0;

  my @prod;

  if ($k == 1) {
    foreach my $f (@factors) {
      my ($p, $e) = @$f;
      if ($e == 1) {
        push @prod, $p+1;
      } elsif ($e == 2 && $p < 65536) {
        push @prod, ($p+1) + $p * $p;
      } else {
        push @prod, Mvecsum($p+1, map { Mpowint($p,$_) } 2..$e);
      }
    }
  } else {
    foreach my $f (@factors) {
      my ($p, $e) = @$f;
      my $pk = Mpowint($p,$k);
      if ($e == 1) {
        push @prod, Madd1int($pk);
      } else {
        push @prod, Mvecsum(Madd1int($pk), map { Mpowint($pk,$_) } 2..$e);
      }
    }
  }
  return $prod[0] if @prod == 1;
  if ($k == 1 && $n < 845404560) {   # divisor_sum(n) < 2^32
    my $r = 1;
    $r *= $_ for @prod;
    return $r;
  }
  return Mmulint($prod[0],$prod[1]) if @prod == 2;
  Mvecprod(@prod);
}

sub aliquot_sum {
  my($n) = @_;
  validate_integer_nonneg($n);
  return 0 if $n <= 1;
  my @factors = Mfactor_exp($n);
  if (@factors == 1) {
    my($p,$e) = @{$factors[0]};
    my($pke,$fmult) = (1,1);
    while ($e-- > 1) {
      $pke = Mmulint($pke,$p);
      $fmult = Maddint($fmult,$pke);
    }
    return $fmult;
  }
  my @prod;
  foreach my $f (@factors) {
    my($p,$e) = @$f;
    my($pke,$fmult) = ($p,Madd1int($p));
    while ($e-- > 1) {
      $pke = Mmulint($pke,$p);
      $fmult = Maddint($fmult,$pke);
    }
    push @prod, $fmult;
  }
  Msubint(Mvecprod(@prod),$n);
}

sub abundance {
  my($n) = @_;
  validate_integer_nonneg($n);
  Msubint(aliquot_sum($n),$n);
}

sub _sigma0_from_factor_list {
  return 1 unless @_;
  my($tau, $e, $last) = (1, 0, undef);
  for my $f (@_) {
    if (defined $last && $f == $last) {
      $e++;
    } else {
      $tau *= $e+1 if defined $last;
      ($last, $e) = ($f, 1);
    }
  }
  $tau * ($e+1);
}

sub _sigma0_possible_from_nfactors {
  my($nf, $k) = @_;
  return $k == 1 if $nf == 0;
  return 0 if $k < $nf+1;
  return 1 if $nf >= 30;
  $k <= (1 << $nf);
}

sub _inverse_sigma0_generate {
  my($k, $low, $high, $want_list) = @_;
  my(@result, %divs, %minsum);
  my $count = 0;
  my $recurse;
  $recurse = sub {
    my($n, $pmin, $rem) = @_;
    if ($rem == 1) {
      if ($n >= $low) { $want_list ? push(@result,$n) : ($count=Madd1int($count)); }
      return;
    }

    my $D = $divs{$rem} ||= [grep { $_ >= 2 } Mdivisors($rem)];
    if (@$D == 1) {  # The final exponent is rem-1 for one prime.
      my $e = $rem - 1;
      my $minpow = ($n >= $low) ? 1 : Mcdivint($low,$n);
      my $maxpow = Mdivint($high,$n);
      my $plo = ($e == 1) ? $minpow : Math::Prime::Util::crootint($minpow,$e);
      my $phi = ($e == 1) ? $maxpow : Mrootint($maxpow,$e);
      $plo = $pmin if $plo < $pmin;
      return if $plo > $phi;
      if ($want_list) {
        push @result, map { Mmulint($n, Mpowint($_,$e)) } @{Mprimes($plo,$phi)};
      } else {
        $count = Maddint($count, Mprime_count($plo,$phi));
      }
      return;
    }
    my $maxpow = Mdivint($high,$n);
    for my $d (@$D) {
      my($e, $nextrem) = ($d-1, Mdivint($rem,$d));
      if (!defined $minsum{$nextrem}) {
        $minsum{$nextrem} = 0;
        $minsum{$nextrem} += $_-1 for Mfactor($nextrem);
      }
      my $phi = Mrootint($maxpow, $e+$minsum{$nextrem});
      next if $pmin > $phi;
      Mforprimes( sub {
        my $v = Mmulint($n, Mpowint($_,$e));
        $recurse->($v, Madd1int($_), $nextrem);
      }, $pmin, $phi);
    }
  };
  $recurse->(1, 2, $k);
  undef $recurse;
  if ($want_list) {
    @result = Mvecsort(@result) if @result > 1;
    return \@result;
  }
  $count;
}

sub inverse_sigma0_count {
  croak "inverse_sigma0_count: expected k and 1 or 2 integers" if @_ != 2 && @_ != 3;
  my $k = shift;
  validate_integer_nonneg($k);
  my($low,$high) = _parse_range_args("inverse_sigma0_count",1,@_);

  return 0 if $k == 0 || $high < 1;
  return ($low <= 1 && $high >= 1) ? 1 : 0 if $k == 1;
  return Mprime_count($low,$high) if $k == 2;
  $low = 1 if $low < 1;
  return 0 if $low > $high;
  return 0 if $k > $high;
  return _inverse_sigma0_generate($k,$low,$high,0)
    if !ref($k) && $low <= Mdivint($high,2);
  my $count = 0;
  Math::Prime::Util::forfactored(sub {
    my $nf = @_;
    $count++ if _sigma0_possible_from_nfactors($nf, $k)
             && _sigma0_from_factor_list(@_) == $k;
  }, $low, $high);
  $count;
}

sub inverse_sigma0 {
  croak "inverse_sigma0: expected k and 1 or 2 integers" if @_ != 2 && @_ != 3;
  my $k = shift;
  validate_integer_nonneg($k);
  my($low,$high) = _parse_range_args("inverse_sigma0",1,@_);

  return [] if $k == 0 || $high < 1;
  return ($low <= 1 && $high >= 1) ? [1] : [] if $k == 1;
  return Mprimes($low,$high) if $k == 2;
  $low = 1 if $low < 1;
  return [] if $low > $high;
  return [] if $k > $high;
  return _inverse_sigma0_generate($k,$low,$high,1)
    if !ref($k) && $low <= Mdivint($high,2);
  my @result;
  Math::Prime::Util::forfactored(sub {
    my $nf = @_;
    push @result, $_ if _sigma0_possible_from_nfactors($nf, $k)
                     && _sigma0_from_factor_list(@_) == $k;
  }, $low, $high);
  \@result;
}

sub prime_signature {
  my($n) = @_;
  validate_integer_nonneg($n);
  if ($n < 4) {
    if (wantarray) { return ($n==1) ? () : (1); }
    else           { return ($n==1) ? 0 : 2; };
  }
  my @S = reverse Mvecsort(map { $_->[1] } Mfactor_exp($n));
  return @S if wantarray;
  Mvecprod(map { Mpowint($_primes_small[1+$_],$S[$_]) } 0..$#S);
}

sub sopfr {
  my($n) = @_;
  validate_integer_nonneg($n);
  Mvecsum(Mfactor($n));
}

sub sopf {
  my($n) = @_;
  validate_integer_nonneg($n);
  Mvecsum(Mvecuniq(Mfactor($n)));
}

#############################################################################
#                       Lehmer prime count
#
#my @_s0 = (0);
#my @_s1 = (0,1);
#my @_s2 = (0,1,1,1,1,2);
#my @_s3 = (0,1,1,1,1,1,1,2,2,2,2,3,3,4,4,4,4,5,5,6,6,6,6,7,7,7,7,7,7,8);
#my @_s4 = (0,1,1,1,1,1,1,1,1,1,1,2,2,3,3,3,3,4,4,5,5,5,5,6,6,6,6,6,6,7,7,8,8,8,8,8,8,9,9,9,9,10,10,11,11,11,11,12,12,12,12,12,12,13,13,13,13,13,13,14,14,15,15,15,15,15,15,16,16,16,16,17,17,18,18,18,18,18,18,19,19,19,19,20,20,20,20,20,20,21,21,21,21,21,21,21,21,22,22,22,22,23,23,24,24,24,24,25,25,26,26,26,26,27,27,27,27,27,27,27,27,28,28,28,28,28,28,29,29,29,29,30,30,30,30,30,30,31,31,32,32,32,32,33,33,33,33,33,33,34,34,35,35,35,35,35,35,36,36,36,36,36,36,37,37,37,37,38,38,39,39,39,39,40,40,40,40,40,40,41,41,42,42,42,42,42,42,43,43,43,43,44,44,45,45,45,45,46,46,47,47,47,47,47,47,47,47,47,47,48);
my(@_s3,@_s4);
my @_pred5 = (1,0,1,2,3,4,5,0,1,2,3,0,1,0,1,2,3,0,1,0,1,2,3,0,1,2,3,4,5,0);

sub _tablephi_big {
  my($x, $a) = @_;
  if    ($a == 0) { return $x; }
  elsif ($a == 1) { return Msubint($x, Mdivint($x,2)); }
  elsif ($a == 2) { return Maddint(Msubint(Msubint($x, Mdivint($x,2)), Mdivint($x,3)), Mdivint($x,6)); }
  elsif ($a == 3) { return Maddint(Mmulint(8, Mdivint($x,30)), $_s3[0+Mmodint($x,30)]); }

  my $x4 = Maddint(Mmulint(48, Mdivint($x,210)), $_s4[0+Mmodint($x,210)]);
  if ($a == 4) { return $x4; }

  my $xp = Mdivint($x,11);
  my $xp4 = Maddint(Mmulint(48,Mdivint($xp,210)), $_s4[0+Mmodint($xp,210)]);
  if ($a == 5) { return Msubint($x4, $xp4); }

  my $xq = Mdivint($x,13);
  my $xq4 = Maddint(Mmulint(48,Mdivint($xq,210)), $_s4[0+Mmodint($xq,210)]);
  my $xqp = Mdivint($xq,11);
  my $xqp4= Maddint(Mmulint(48,Mdivint($xqp,210)), $_s4[0+Mmodint($xqp,210)]);
  return Maddint(Msubint(Msubint($x4, $xp4), $xq4), $xqp4);
}

sub _tablephi {
  my($x, $a) = @_;
  return _tablephi_big($x,$a) if ref($x) || $x > 562949953421312;
  if ($a == 0) { return $x; }
  elsif ($a == 1) { return $x-int($x/2); }
  elsif ($a == 2) { return $x-int($x/2) - int($x/3) + int($x/6); }
  elsif ($a == 3) { return  8 * int($x /  30) + $_s3[$x %  30]; }
  elsif ($a == 4) { return 48 * int($x / 210) + $_s4[$x % 210]; }
  elsif ($a == 5) { my $xp = int($x/11);
                    return ( (48 * int($x   / 210) + $_s4[$x   % 210]) -
                             (48 * int($xp  / 210) + $_s4[$xp  % 210]) ); }
  else            { my ($xp,$x2) = (int($x/11),int($x/13));
                    my $x2p = int($x2/11);
                    return ( (48 * int($x   / 210) + $_s4[$x   % 210]) -
                             (48 * int($xp  / 210) + $_s4[$xp  % 210]) -
                             (48 * int($x2  / 210) + $_s4[$x2  % 210]) +
                             (48 * int($x2p / 210) + $_s4[$x2p % 210]) ); }
}

sub legendre_phi {
  my ($x, $a, $primes) = @_;
  validate_integer_nonneg($x);
  validate_integer_nonneg($a);
  if ($#_s3 == -1) {
    @_s3 = (0,1,1,1,1,1,1,2,2,2,2,3,3,4,4,4,4,5,5,6,6,6,6,7,7,7,7,7,7,8);
    @_s4 = (0,1,1,1,1,1,1,1,1,1,1,2,2,3,3,3,3,4,4,5,5,5,5,6,6,6,6,6,6,7,7,8,8,8,8,8,8,9,9,9,9,10,10,11,11,11,11,12,12,12,12,12,12,13,13,13,13,13,13,14,14,15,15,15,15,15,15,16,16,16,16,17,17,18,18,18,18,18,18,19,19,19,19,20,20,20,20,20,20,21,21,21,21,21,21,21,21,22,22,22,22,23,23,24,24,24,24,25,25,26,26,26,26,27,27,27,27,27,27,27,27,28,28,28,28,28,28,29,29,29,29,30,30,30,30,30,30,31,31,32,32,32,32,33,33,33,33,33,33,34,34,35,35,35,35,35,35,36,36,36,36,36,36,37,37,37,37,38,38,39,39,39,39,40,40,40,40,40,40,41,41,42,42,42,42,42,42,43,43,43,43,44,44,45,45,45,45,46,46,47,47,47,47,47,47,47,47,47,47,48);
  }
  return canonicalized_integer(_tablephi($x,$a)) if $a <= 6;
  return 0+($x>0) if $a >= Math::Prime::Util::prime_count_upper($x); # Huge $a
  $primes = Mprimes(Mnth_prime_upper($a+1)) unless defined $primes;
  return ($x > 0 ? 1 : 0) if $x < $primes->[$a];

  my $sum = 0;
  my $bigx = ref($x) || $x > 562949953421312;
  my %vals = ( $x => 1 );
  while ($a > 6) {
    my $primea = $primes->[$a-1];
    my %newvals;
    while (my($v,$c) = each %vals) {
      my $sval;
      if ($bigx) {
        $sval = Mdivint($v, $primea);
        $sval = Msubint($sval, $_pred5[0+Mmodint($sval,30)]);
      } else {
        $sval = int($v / $primea);
        $sval = $sval - $_pred5[$sval % 30]; # Reduce sval to one with same phi.
      }
      if ($sval < $primea) {
        $sum -= $c;
      } else {
        $newvals{$sval} -= $c;
      }
    }
    # merge newvals into vals
    while (my($v,$c) = each %newvals) {
      $vals{$v} += $c;
      delete $vals{$v} if $vals{$v} == 0;
    }
    $a--;
  }
  my @T = ($sum);
  while (my($v,$c) = each %vals) {
    my $term = _tablephi($v, $a);
    $term = Mmulint($c, $term) if $c != 1;
    push @T, $term;
  }
  Mvecsum(@T);
}

sub _sieve_prime_count {
  my($high) = @_;
  return (0,0,1,2,2,3,3)[$high] if $high < 7;
  $high-- unless ($high % 2);
  return 1 + ${_sieve_erat($high)} =~ tr/0//;
}

sub _count_with_sieve {
  my ($sref, $low, $high) = @_;
  ($low, $high) = (2, $low) if !defined $high;
  my $count = 0;
  if   ($low < 3) { $low = 3; $count++; }
  else            { $low |= 1; }
  $high-- unless ($high % 2);
  return $count if $low > $high;
  my $sbeg = $low >> 1;
  my $send = $high >> 1;

  if ( !defined $sref || $send >= length($$sref) ) {
    # outside our range, so call the segment siever.
    my $seg_ref = _sieve_segment($low, $high);
    return $count + $$seg_ref =~ tr/0//;
  }
  return $count + substr($$sref, $sbeg, $send-$sbeg+1) =~ tr/0//;
}

sub _lehmer_pi {
  my($x) = @_;
  return _sieve_prime_count($x) if $x < 1_000;

  my $z = Msqrtint($x);
  my $a = _lehmer_pi(Msqrtint($z));
  my $b = _lehmer_pi($z);
  my $c = _lehmer_pi(Mrootint($x,3));

  # Generate at least b primes.
  my $bth_prime_upper = ($b <= 10) ? 29 : int("$b"*(log("$b")+log(log("$b")))) + 1;
  my $primes = Mprimes( $bth_prime_upper );

  my $sum = Mmulint(Mvecsum($b,$a,-2),Mvecsum($b,-$a,1)) >> 1;
  $sum += legendre_phi($x, $a, $primes);

  # Get a big sieve for our primecounts.  The C code compromises with either
  # b*10 or x^3/5, as that cuts out all the inner loop sieves and about half
  # of the big outer loop counts.
  # Our sieve count isn't nearly as optimized here, so error on the side of
  # more primes.  This uses a lot more memory but saves a lot of time.
  my $sref = _sieve_erat( Mdivint(Mdivint($x,$primes->[$a]),5) );

  my ($lastw, $lastwpc) = (0,0);
  foreach my $i (reverse $a+1 .. $b) {
    my $w = int($x / $primes->[$i-1]);
    $lastwpc += _count_with_sieve($sref,$lastw+1, $w);
    $lastw = $w;
    $sum -= $lastwpc;
    #$sum -= _count_with_sieve($sref,$w);
    if ($i <= $c) {
      my $bi = _count_with_sieve($sref,int(sqrt($w)+0.5));
      foreach my $j ($i .. $bi) {
        $sum = $sum - _count_with_sieve($sref,int($w / $primes->[$j-1])) + $j - 1;
      }
    }
  }
  $sum;
}
#############################################################################


sub prime_count {
  my($low,$high) = @_;
  if (defined $high) { validate_integer_nonneg($low); }
  else               { ($low,$high) = (2, $low);      }
  validate_integer_nonneg($high);

  return 0 if $high < 2 || $low > $high;
  if (!ref($low) && !ref($high) && $high <= 16383) {
    my $counts = _small_prime_counts();
    return $counts->[$high] if $low <= 2;
    return $counts->[$high] - $counts->[$low-1];
  }

  return maybetobigint(Math::Prime::Util::GMP::prime_count($low,$high))
    if $Math::Prime::Util::_GMPfunc{"prime_count"}
    && (ref($high) || ($high-$low) < int($low/1_000_000));

  my $count = 0;
  $count++ if ($low <= 2) && ($high >= 2);   # Count 2
  $low = 3 if $low < 3;
  $low++ if ($low % 2) == 0;   # Make low go to odd number.
  $high-- if ($high % 2) == 0; # Make high go to odd number.
  return $count if $low > $high;

  if (   ref($low) || ref($high)
      || ($high-$low) < 10
      || ($high-$low) < int($low/100_000_000_000) ) {
    # Trial primes seems best.  Needs some tuning.
    my $curprime = Mnext_prime($low-1);
    while ($curprime <= $high) {
      $count++;
      $curprime = Mnext_prime($curprime);
    }
    return $count;
  }

  # TODO: Needs tuning
  if ($high > 50_000) {
    if ( ($high / ($high-$low+1)) < 100 ) {
      $count += _lehmer_pi($high);
      $count -= ($low == 3) ? 1 : _lehmer_pi($low-1);
      return $count;
    }
  }

  return (_sieve_prime_count($high) - 1 + $count) if $low == 3;

  my $sieveref = _sieve_segment($low,$high);
  $count += $$sieveref =~ tr/0//;
  return $count;
}


sub nth_prime {
  my($n) = @_;
  validate_integer_nonneg($n);

  return undef if $n <= 0;  ## no critic qw(ProhibitExplicitReturnUndef)
  return $_primes_small[$n] if $n <= 0+$#_primes_small;

  $n = _upgrade_to_float($n) if ref($n) || $n > MPU_MAXPRIMEIDX || $n > 2**45;

  my $prime = 0;
  my $count = 1;
  my $start = 3;

  my $logn = log($n);
  my $loglogn = log($logn);
  my $nth_prime_upper = ($n <= 10) ? 29 : int($n*($logn + $loglogn)) + 1;
  if ($nth_prime_upper > 100000) {
    # Use fast Lehmer prime count combined with lower bound to get close.
    my $nth_prime_lower = int($n * ($logn + $loglogn - 1.0 + (($loglogn-2.10)/$logn)));
    $nth_prime_lower-- unless $nth_prime_lower % 2;
    $count = _lehmer_pi($nth_prime_lower);
    $start = $nth_prime_lower + 2;
  }

  {
    # Make sure incr is an even number.
    my $incr = ($n < 1000) ? 1000 : ($n < 10000) ? 10000 : 100000;
    my $sieveref;
    while (1) {
      $sieveref = _sieve_segment($start, $start+$incr);
      my $segcount = $$sieveref =~ tr/0//;
      last if ($count + $segcount) >= $n;
      $count += $segcount;
      $start += $incr+2;
    }
    # Our count is somewhere in this segment.  Need to look for it.
    $prime = $start - 2;
    while ($count < $n) {
      $prime += 2;
      $count++ if !substr($$sieveref, ($prime-$start)>>1, 1);
    }
  }
  $prime;
}

# The nth prime will be less or equal to this number
sub nth_prime_upper {
  my($n) = @_;
  validate_integer_nonneg($n);

  return undef if $n <= 0;  ## no critic qw(ProhibitExplicitReturnUndef)
  return $_primes_small[$n] if $n <= 0+$#_primes_small;

  $n = _upgrade_to_float($n) if ref($n) || $n > MPU_MAXPRIMEIDX || $n > 2**45;

  my $flogn  = log($n);
  my $flog2n = log($flogn);  # Note distinction between log_2(n) and log^2(n)

  my $upper;
  if      ($n >= 46254381) {  # Axler 2017 Corollary 1.2
    $upper = $n * ( $flogn  +  $flog2n-1.0  +  (($flog2n-2.00)/$flogn)  -  (($flog2n*$flog2n - 6*$flog2n + 10.667)/(2*$flogn*$flogn)) );
  } elsif ($n >=  8009824) {  # Axler 2013 page viii Korollar G
    $upper = $n * ( $flogn  +  $flog2n-1.0  +  (($flog2n-2.00)/$flogn)  -  (($flog2n*$flog2n - 6*$flog2n + 10.273)/(2*$flogn*$flogn)) );
  } elsif ($n >=  688383) {   # Dusart 2010 page 2
    $upper = $n * ( $flogn  +  $flog2n - 1.0 + (($flog2n-2.00)/$flogn) );
  } elsif ($n >=  178974) {   # Dusart 2010 page 7
    $upper = $n * ( $flogn  +  $flog2n - 1.0 + (($flog2n-1.95)/$flogn) );
  } elsif ($n >=   39017) {   # Dusart 1999 page 14
    $upper = $n * ( $flogn  +  $flog2n - 0.9484 );
  } elsif ($n >=       6) {   # Modified Robin 1983, for 6-39016 only
    $upper = $n * ( $flogn  +  0.6000 * $flog2n );
  } else {
    $upper = $n * ( $flogn  +  $flog2n );
  }

  Mtoint($upper + 1.0);
}

# The nth prime will be greater than or equal to this number
sub nth_prime_lower {
  my($n) = @_;
  validate_integer_nonneg($n);

  return undef if $n <= 0;  ## no critic qw(ProhibitExplicitReturnUndef)
  return $_primes_small[$n] if $n <= 0+$#_primes_small;

  $n = _upgrade_to_float($n) if ref($n) || $n > MPU_MAXPRIMEIDX || $n > 2**45;

  my $flogn  = log($n);
  my $flog2n = log($flogn);  # Note distinction between log_2(n) and log^2(n)

  # Dusart 1999 page 14, for all n >= 2
  #my $lower = $n * ($flogn + $flog2n - 1.0 + (($flog2n-2.25)/$flogn));
  # Dusart 2010 page 2, for all n >= 3
  #my $lower = $n * ($flogn + $flog2n - 1.0 + (($flog2n-2.10)/$flogn));
  # Axler 2013 page viii Korollar I, for all n >= 2
  #my $lower = $n * ($flogn + $flog2n-1.0 + (($flog2n-2.00)/$flogn) - (($flog2n*$flog2n - 6*$flog2n + 11.847)/(2*$flogn*$flogn)) );
  # Axler 2017 Corollary 1.4
  my $lower = $n * ($flogn + $flog2n-1.0 + (($flog2n-2.00)/$flogn) - (($flog2n*$flog2n - 6*$flog2n + 11.508)/(2*$flogn*$flogn)) );

  my $plower = Mtoint($lower + 0.999999999);
  # We clamp to the max UV representable.
  if (MPU_32BIT) {
    $plower = 4294967291 if $n >= 203280221 && $plower < 4294967291;
  } else {
    $plower = 18446744073709551557 if $n >= 425656284035217743 && $plower < 18446744073709551557;
  }
  $plower;
}

sub inverse_li_nv {
  my($n) = @_;
  my $nstr = defined($n) ? "$n" : '';
  croak "inverse_li_nv: x must be a finite non-negative real number"
    if !defined($n) || !looks_like_number($nstr) || $nstr =~ /(?:inf|nan)/i;
  $n = 0.0 + (ref($n) ? $nstr : $n);
  croak "inverse_li_nv: x must be a finite non-negative real number"
    if $n < 0.0 || $n*0 != 0;

  my $t;
  if ($n < 2.719) {
    $t = 2.0 + ($n >= 1.668);
  } else {
    my $L = log($n);
    $t = $n * ($L + log($L));
    $t = $n * $L if $t == MPU_INFINITY;  # The larger estimate can overflow.
  }

  # Iterate Halley's method until error term grows
  my $old_term = MPU_INFINITY;
  foreach (1 .. 10000) {
    last if $t*0 != 0;
    my $dn = MLi($t) - $n;
    $dn = 0.0 + "$dn" if ref($dn);
    my $term = $dn * log($t) / (1.0 + ($dn/$t)/2);
    last if abs($term) >= abs($old_term);
    $old_term = $term;
    $t -= $term;
    last if abs($term) < 1e-6;
  }
  croak "inverse_li_nv: result is outside native floating-point range"
    if $t*0 != 0;
  $t;
}

# Keep the decimal result of GMP's real functions out of native floats.
sub _log_bigfloat {
  my($x, $acc) = @_;
  return _upgrade_to_float(Math::Prime::Util::GMP::logreal("$x", $acc), $acc)
    if $Math::Prime::Util::_GMPfunc{"logreal"} && $Math::Prime::Util::GMP::VERSION >= 0.53;
  return _upgrade_to_float("$x", $acc)->blog(undef, $acc);
}

# Integer inverses and prime count bounds need absolute accuracy even
# when the result has many more digits than BigFloat's default scale.
sub _li_bigfloat_value {
  my($x, $acc) = @_;
  my $workacc = $acc + 5;
  my $logx = _log_bigfloat($x, $workacc);

  if ($Math::Prime::Util::_GMPfunc{"li"} &&
      $Math::Prime::Util::GMP::VERSION >= 0.53) {
    return (_upgrade_to_float(Math::Prime::Util::GMP::li("$x", $workacc), $workacc), $logx);
  }

  return (_ei_bigfloat($logx, $workacc, $x), $logx);
}

sub inverse_li {
  my($n) = @_;
  validate_integer_nonneg($n);

  return (0,2,3,5,6,8)[$n] if $n <= 5;

  no warnings 'once';
  local $Math::BigFloat::accuracy = undef;
  local $Math::BigFloat::precision = undef;

  my $digits = length("$n");
  my $acc = $digits + 20;
  my $t;
  if ($digits < 300) {
    my $est = Math::Prime::Util::inverse_li_nv(0.0 + "$n");
    if ($n <= 1_000_000_000_000 && !getconfig()->{'xs'}) {
      # As in checked_inverse_li, leave room for rounding error at
      # both endpoints.  This includes GMP li converted to an NV.
      my $k = int($est) + 1;
      my $nv = 0.0 + "$n";
      my $guard = 64 * 2**-52 * $nv;
      return Mtoint($k) if MLi($k-1) < $nv-$guard && MLi($k) > $nv+$guard;
    }
    $t = Mtoint($est + 0.5);
  } else {
    # Seed Newton without converting the whole integer to an NV.
    my $l = log(substr("$n",0,15)) + ($digits-15) * log(10);
    $t = Mtoint(_upgrade_to_float("$n", $acc)->bmul($l + log($l)));
  }
  my $target = _upgrade_to_float("$n", $acc);

  # Newton's correction is measured in units of the integer argument.
  # Since li'(t) = 1/log(t) decreases, li(t)-li(t-1) > 1/log(t)
  # and li(t+1)-li(t) > 1/(2 log(t)) for t >= 2.  In these cases the
  # current evaluation alone identifies the ceiling.
  while (1) {
    my($li, $logt) = _li_bigfloat_value($t, $acc);
    my $move = $li->bsub($target)->bmul($logt);
    if ($move > -1 && $move < 1) {
      return $t if $move >= 0;
      $t = Maddint($t, 1);
      return $t if $move > -0.5;
      # Otherwise check t+1 on the next iteration.
    } else {
      $t = Msubint($t, _truncate_bigfloat_to_string($move));
    }
  }
}
sub _inverse_R {
  # uncoverable subroutine
  my($n) = @_;
  validate_integer_nonneg($n);

  return (0,2,3,5,6,8)[$n] if $n <= 5;
  $n = _upgrade_to_float($n) if ref($n) || $n > MPU_MAXPRIMEIDX || $n > 2**45;
  my $t = $n * log($n);

  # Iterate Halley's method until error term grows
  my $old_term = MPU_INFINITY;
  foreach (1 .. 10000) {
    my $dn = Math::Prime::Util::RiemannR($t) - $n;
    my $term = $dn * log($t) / (1.0 + $dn/(2*$t));
    last if abs($term) >= abs($old_term);
    $old_term = $term;
    $t -= $term;
    last if abs($term) < 1e-6;
  }
  Mtoint( ref($t) ? $t->bceil->bstr : $t+0.99999 );
}

sub nth_prime_approx {
  my($n) = @_;
  validate_integer_nonneg($n);

  return undef if $n <= 0;  ## no critic qw(ProhibitExplicitReturnUndef)
  return $_primes_small[$n] if $n <= 0+$#_primes_small;

  # Once past 10^12 or so, inverse Li gives better results.  The floating
  # version is sufficient here; inverse_li also pays to identify the exact k.
  return Mtoint(Math::Prime::Util::inverse_li_nv(0.0+"$n") + 0.5)
    if $n > 1e12;

  $n = _upgrade_to_float($n) if ref($n) || $n >= MPU_MAXPRIMEIDX;

  my $flogn  = log($n);
  my $flog2n = log($flogn);

  # Cipolla 1902:
  #    m=0   fn * ( flogn + flog2n - 1 );
  #    m=1   + ((flog2n - 2)/flogn) );
  #    m=2   - (((flog2n*flog2n) - 6*flog2n + 11) / (2*flogn*flogn))
  #    + O((flog2n/flogn)^3)
  #
  # Shown in Dusart 1999 page 12, as well as other sources such as:
  #   http://www.emis.de/journals/JIPAM/images/153_02_JIPAM/153_02.pdf
  # where the main issue you run into is that you're doing polynomial
  # interpolation, so it oscillates like crazy with many high-order terms.
  # Hence I'm leaving it at m=2.

  my $approx = $n * ( $flogn + $flog2n - 1
                      + (($flog2n - 2)/$flogn)
                      - ((($flog2n*$flog2n) - 6*$flog2n + 11) / (2*$flogn*$flogn))
                    );

  # Apply a correction to help keep values close.
  my $order = $flog2n/$flogn;
  $order = $order*$order*$order * $n;

  if    ($n <        259) { $approx += 10.4 * $order; }
  elsif ($n <        775) { $approx +=  6.3 * $order; }
  elsif ($n <       1271) { $approx +=  5.3 * $order; }
  elsif ($n <       2000) { $approx +=  4.7 * $order; }
  elsif ($n <       4000) { $approx +=  3.9 * $order; }
  elsif ($n <      12000) { $approx +=  2.8 * $order; }
  elsif ($n <     150000) { $approx +=  1.2 * $order; }
  elsif ($n <   20000000) { $approx +=  0.11 * $order; }
  elsif ($n <  100000000) { $approx +=  0.008 * $order; }
  elsif ($n <  500000000) { $approx += -0.038 * $order; }
  elsif ($n < 2000000000) { $approx += -0.054 * $order; }
  else                    { $approx += -0.058 * $order; }
  # If we want the asymptotic approximation to be >= actual, use -0.010.

  Mtoint($approx + 0.5);
}

#############################################################################

sub prime_count_approx {
  my($x) = @_;
  validate_integer_nonneg($x);
  #return (0,0,1,2,2,3,3,4,4,4,4,5,5,6,6,6)[$x] if $x < 16;
  return _tiny_prime_count($x) if $x < $_primes_small[-1];

  # Turn on high precision FP if needed (TODO assumes NV >= double prec)
  $x = _upgrade_to_float($x) if $x > 10000000000000000;
  my $floatx = ref($x) eq 'Math::BigFloat';
  $x = "$x" if ref($x) && !$floatx;

  #    Method             10^10 %error  10^19 %error
  #    -----------------  ------------  ------------
  #    n/(log(n)-1)        .22%          .058%
  #    n/(ln(n)-1-1/ln(n)) .032%         .0041%
  #    average bounds      .0005%        .0000002%
  #    asymp               .0006%        .00000004%
  #    li(n)               .0007%        .00000004%
  #    li(n)-li(n^.5)/2    .0004%        .00000001%
  #    R(n)                .0004%        .00000001%
  #
  # Also consider: http://trac.sagemath.org/sage_trac/ticket/8135

  # Asymp:
  #   my $l1 = log($x);  my $l2 = $l1*$l1;  my $l4 = $l2*$l2;
  #   my $result = int( $x/$l1 + $x/$l2 + 2*$x/($l2*$l1) + 6*$x/($l4) + 24*$x/($l4*$l1) + 120*$x/($l4*$l2) + 720*$x/($l4*$l2*$l1) + 5040*$x/($l4*$l4) + 40320*$x/($l4*$l4*$l1) + 0.5 );
  # my $result = int( (prime_count_upper($x) + prime_count_lower($x)) / 2);
  # my $result = int( LogarithmicIntegral($x) );
  # my $result = int(LogarithmicIntegral($x) - LogarithmicIntegral(sqrt($x))/2);
  # my $result = RiemannR($x) + 0.5;

  return Mtoint(Math::Prime::Util::RiemannR($x) + 0.5) if !$floatx;

  # Make sure we get enough accuracy, and also not too much more than needed
  my $intx = tobigint($x->copy->bfround(0));
  my $xacc = 2+length($intx);
  $x->accuracy($xacc);

  return Mtoint(RiemannR($x)+0.5) if $Math::Prime::Util::_GMPfunc{"riemannr"};

  my @terms;
  push @terms, MLi($x);

  my $root = Mrootint($intx,2);
  if ($root > 2**53) {
    $root = Math::BigFloat->new("$root");
    $root->accuracy(length("$root")+5);
  }
  push @terms, -MLi($root)/2;

  for my $k (3 .. 2000) {
    my $m = Mmoebius($k);
    next unless $m != 0;

    # This is very slow.  We'll use the integer root instead.
    #my $tli = MLi($x->copy->broot($k,$xacc));

    $root = Mrootint($intx,$k);
    last if $root <= 1;
    if ($root > 2**53) {
      $root = Math::BigFloat->new("$root");
      $root->accuracy(length("$root")+5);
    }
    my $tli = MLi($root);

    my $term = Math::BigFloat->new($tli)->bdiv($k,$xacc);
    last if $term < .001;
    push @terms, $m == 1 ? $term : -$term;
  }

  # Sum the terms from smallest to largest.
  my $result = Math::BigFloat->bzero;
  $result->badd($_,$xacc) for reverse @terms;
  Mtoint($result+0.5);
}

# Inclusive endpoints.  Use exact decimal strings for bigint comparisons.
use constant _DUSART_PC_LIMIT   => '1'    . ('0' x 20);
use constant _JOHNSTON_PC_LIMIT => '1101' . ('0' x 23);

sub _prime_count_rh {
  my($x, $upper) = @_;
  my $name = $upper ? 'prime_count_upper' : 'prime_count_lower';
  if (($Math::Prime::Util::_GMPfunc{$name} || 0) >= 55) {
    # Use a coderef so this compiles with the unary prototypes in GMP <= 0.54.
    my $bound = Math::Prime::Util::GMP->can($name);
    return maybetobigint($bound->($x, 1));
  }

  # Older GMP releases can still supply the real functions.
  no warnings 'once';
  local $Math::BigFloat::accuracy = undef;
  local $Math::BigFloat::precision = undef;

  my $digits = length("$x");
  my $acc = $digits + 20;
  my($li, $logx) = _li_bigfloat_value($x, $acc);
  # The correction is of order sqrt(x) log(x).  Compute it to absolute
  # precision too, then restore full precision for the final addition.
  my $prec = int($digits/2) + 25;
  my $sqrtx = Math::BigFloat->new("$x")->bsqrt($prec);
  $logx->bround($prec);
  # Dusart (2018), Proposition 2.6, bounds |pi(x) - li(x)| on RH.
  $logx->bsub(_log_bigfloat($logx, $prec));
  my $delta = $sqrtx * $logx / (8 * Pi($prec));
  Mtoint($upper ? $li->badd($delta, $acc) : $li->bsub($delta, $acc));
}

sub prime_count_lower {
  my($x) = @_;
  validate_integer_nonneg($x);

  return _tiny_prime_count($x) if $x < $_primes_small[-1];

  return _prime_count_rh($x,0) if $x > _DUSART_PC_LIMIT && getconfig()->{'assume_rh'};

  return maybetobigint(Math::Prime::Util::GMP::prime_count_lower($x))
    if $Math::Prime::Util::_GMPfunc{"prime_count_lower"};

  $x = _upgrade_to_float($x) if $x > 10000000000000000;
  my $floatx = ref($x) eq 'Math::BigFloat';
  $x = "$x" if ref($x) && !$floatx;

  my($result,$a);
  my $fl1 = log($x);
  my $fl2 = $fl1*$fl1;
  my $one = $floatx ? $x->copy->bone : 1.0;

  # Chebyshev            1*x/logx       x >= 17
  # Rosser & Schoenfeld  x/(logx-1/2)   x >= 67
  # Dusart 1999          x/logx*(1+1/logx+1.8/logxlogx)  x >= 32299
  # Dusart 2010          x/logx*(1+1/logx+2.0/logxlogx)  x >= 88783
  # Axler 2014 (1.2)     ""+...                          x >= 1332450001
  # Axler 2014 (1.2)     x/(logx-1-1/logx-...)           x >= 1332479531
  # Büthe 2015 (1.9)     li(x)-(sqrtx/logx)*(...)        x <= 10^19
  # Büthe 2014 Th 2      li(x)-logx*sqrtx/8Pi    x > 2657, x <= 1.4   * 10^25
  # Johnston 2021 Cor3.3 li(x)-logx*sqrtx/8Pi    x > 2657, x <= 1.101 * 10^26

  # Also see Dusart 2018: if RH and x >= 5639,
  #   |pi(x)-li(x)| <= sqrt(x)/(8*Pi) * log(x/log(x))    RH x >= 5639
  #   li(x) - 2 * sqrt(x) / log(x)] <= pi(x) for 1090877 <= x <= 10^20

  if ($x < 599) {                         # Decent for small numbers
    $result = $x / ($fl1 - 0.7);
  } elsif ($x < 52600000) {               # Dusart 2010 tweaked
    if    ($x <       2700) { $a = 0.30; }
    elsif ($x <       5500) { $a = 0.90; }
    elsif ($x <      19400) { $a = 1.30; }
    elsif ($x <      32299) { $a = 1.60; }
    elsif ($x <      88783) { $a = 1.83; }
    elsif ($x <     176000) { $a = 1.99; }
    elsif ($x <     315000) { $a = 2.11; }
    elsif ($x <    1100000) { $a = 2.19; }
    elsif ($x <    4500000) { $a = 2.31; }
    else                    { $a = 2.35; }
    $result = ($x/$fl1) * ($one + $one/$fl1 + $a/$fl2);
  } elsif ($x <= _DUSART_PC_LIMIT) {
    # Büthe 2015:  $lix - ($sqx/$fl1) * (1.94 + 3.88/$fl1 + 27.57/$fl2); # 1e19
    # Dusart 2018: $lix - ($sqx/$fl1) * 2;                               # 1e20
    my($lix,$sqx) = (MLi($x),sqrt($x));
    $result = $lix - 2 * $sqx / $fl1;
  } elsif ($x <= _JOHNSTON_PC_LIMIT) {
    # Johnston 2021 Corollary 3.3
    my($lix,$sqx) = (MLi($x),sqrt($x));
    my $pi8 = ref($x) ? Math::BigFloat->bpi(_find_big_acc($x))*8 : PI_TIMES_8;
    $result = $lix - $fl1 * $sqx / $pi8;
  } else {
    #my($fl3,$fl4) = ($fl2*$fl1,$fl2*$fl2);
    #my($fl5,$fl6) = ($fl4*$fl1,$fl4*$fl2);
    # Axler 2014 Theorem 1.4:
    # $result = $x / ($fl1 - $one - $one/$fl1 - 2.65/$fl2 - 13.35/$fl3 - 70.3/$fl4 - 455.6275/$fl5 - 3404.4225/$fl6);
    # Axler 2022 Theorem 1.4:
    #$result = $x / ($fl1 - $one - $one/$fl1 - 2.975666/$fl2 - 13.024334/$fl3 - 70.951332/$fl4 - 460.634397856444/$fl5 - 3444.031844143556/$fl6);
    # Axler 2022 Corollary 5.5:
    my $r = 1/$fl1;
    $result = $x*$r * (1 + $r*(1 + $r*(2 + $r*(5.975666 + $r*(23.975666 + $r*(119.87833 + $r*(719.26998 + 5034.88986*$r)))))));
  }
  # This will truncate bigfloat or floats to native int or bigint class.
  Mtoint($result);
}

sub prime_count_upper {
  my($x) = @_;
  validate_integer_nonneg($x);

  # Give an exact answer for what we have in our little table.
  return _tiny_prime_count($x) if $x < $_primes_small[-1];

  return _prime_count_rh($x,1) if $x > _DUSART_PC_LIMIT && getconfig()->{'assume_rh'};

  return maybetobigint(Math::Prime::Util::GMP::prime_count_upper($x))
    if $Math::Prime::Util::_GMPfunc{"prime_count_upper"};

  $x = _upgrade_to_float($x) if $x > 10000000000000000;
  my $floatx = ref($x) eq 'Math::BigFloat';
  $x = "$x" if ref($x) && !$floatx;

  # Chebyshev:            1.25506*x/logx       x >= 17
  # Rosser & Schoenfeld:  x/(logx-3/2)         x >= 67
  # Panaitopol 1999:      x/(logx-1.112)       x >= 4
  # Dusart 1999:          x/logx*(1+1/logx+2.51/logxlogx)   x >= 355991
  # Dusart 2010:          x/logx*(1+1/logx+2.334/logxlogx)  x >= 2_953_652_287
  # Dusart 2018:          x/lx*(1+1/lx+2/lxlx+7.59/lxlxlx)  x > 1
  # Axler 2014:           x/(logx-1-1/logx-3.35/logxlogx...) x >= e^3.804
  # Büthe 2014 7.4        Schoenfeld bounds hold to x <= 1.4e25
  # Axler 2017 Prop 2.2   Schoenfeld bounds hold to x <= 5.5e25
  # Johnston 2021 Cor 3.3 Schoenfeld bounds hold to x <= 1.0e26
  # Skewes                li(x)                x < 1e14

  # Pierre Dusart graciously provided me with his 2018 paper:
  # 1  If RH and x >= 5639, |pi(x)-li(x)| <= (logx-loglogx)*sqrtx/(8*Pi)
  # 2  pi(x) <= li(x) for all 2 <= x <= 10^20
  # 3  [li(x) - 2sqrt(x)/log(x)] <= pi(x) for 1090877 <= x <= 10^20
  #
  # See https://arxiv.org/pdf/2404.17165 page 9 for Mossinghoff and Trudgian.
  # Page 26 also points out the Dusart 2018 improvement to Schoenfeld.
  #   https://math.colgate.edu/~integers/y34/y34.pdf
  # Axler 2022:
  #   https://arxiv.org/pdf/2203.05917

  my($result,$a);
  my $fl1 = log($x);
  my $fl2 = $fl1 * $fl1;
  my $one = $floatx ? $x->copy->bone : 1.0;

  if ($x < 15900) {              # Tweaked Rosser-type
    $a = ($x < 1621) ? 1.048 : ($x < 5000) ? 1.071 : 1.098;
    $result = ($x / ($fl1 - $a)) + 1.0;
  } elsif ($x < 821800000) {     # Tweaked Dusart 2010
    if    ($x <      24000) { $a = 2.30; }
    elsif ($x <      59000) { $a = 2.48; }
    elsif ($x <     350000) { $a = 2.52; }
    elsif ($x <     355991) { $a = 2.54; }
    elsif ($x <     356000) { $a = 2.51; }
    elsif ($x <    3550000) { $a = 2.50; }
    elsif ($x <    3560000) { $a = 2.49; }
    elsif ($x <    5000000) { $a = 2.48; }
    elsif ($x <    8000000) { $a = 2.47; }
    elsif ($x <   13000000) { $a = 2.46; }
    elsif ($x <   18000000) { $a = 2.45; }
    elsif ($x <   31000000) { $a = 2.44; }
    elsif ($x <   41000000) { $a = 2.43; }
    elsif ($x <   48000000) { $a = 2.42; }
    elsif ($x <  119000000) { $a = 2.41; }
    elsif ($x <  182000000) { $a = 2.40; }
    elsif ($x <  192000000) { $a = 2.395; }
    elsif ($x <  213000000) { $a = 2.390; }
    elsif ($x <  271000000) { $a = 2.385; }
    elsif ($x <  322000000) { $a = 2.380; }
    elsif ($x <  400000000) { $a = 2.375; }
    elsif ($x <  510000000) { $a = 2.370; }
    elsif ($x <  682000000) { $a = 2.367; }
    elsif ($x < 2953652287) { $a = 2.362; }
    else                    { $a = 2.334; } # Dusart 2010, page 2
    $result = ($x/$fl1) * ($one + $one/$fl1 + $a/$fl2) + $one;
  } elsif ($x <= _DUSART_PC_LIMIT) {       # Dusart 2018, Lemma 2.2
    $result = MLi($x);
    if ($x < 10126e7) {
      $a = ($x < 110e7) ? 0.032 : ($x < 1001e7) ? 0.027 : 0.021;
      $result -= $a * $fl1*sqrt($x)/PI_TIMES_8;
    }
  } elsif ($x <= _JOHNSTON_PC_LIMIT) {
    my($lix,$sqx) = (MLi($x),sqrt($x));     # Schoenfeld / Johnston 2021
    my $pi8 = ref($x) ? Math::BigFloat->bpi(_find_big_acc($x))*8 : PI_TIMES_8;
    $result = $lix + $fl1 * $sqx / $pi8;
  } else {                                  # Axler 2022
    # Axler 2022 Theorem 1.3:
    #my($fl3,$fl4) = ($fl2*$fl1,$fl2*$fl2);
    #my($fl5,$fl6) = ($fl4*$fl1,$fl4*$fl2);
    #$result = $x / ($fl1 - $one - $one/$fl1 - 3.024334/$fl2 - 12.975666/$fl3 - 71.048668/$fl4 - 461.364417856444/$fl5 - 4331.1/$fl6);
    # Axler 2022 Proposition 4.6:
    my $r = 1/$fl1;
    $result = $x*$r * (1 + $r*(1 + $r*(2 + $r*(6.024334 + $r*(24.024334 + $r*(120.12167 + $r*(720.73002 + 6098*$r)))))));
  }

  # This will truncate bigfloat or floats to native int or bigint class.
  Mtoint($result);
}

sub twin_prime_count {
  my($low,$high) = @_;
  if (defined $high) { validate_integer_nonneg($low); }
  else               { ($low,$high) = (2, $low);      }
  validate_integer_nonneg($high);
  my $sum = 0;
  while ($low <= $high) {
    my $seghigh = Maddint($low, 9_999_999);
    $seghigh = $high if $seghigh > $high;
    $sum += scalar(@{Math::Prime::Util::twin_primes($low,$seghigh)});
    $low = Madd1int($seghigh);
  }
  $sum;
}
sub _semiprime_count {
  my($n) = @_;
  my($sum,$pc) = (0,0);
  Mforprimes( sub {
    $sum += Mprime_count(int($n/$_))-$pc++;
  }, Msqrtint($n));
  $sum;
}
sub semiprime_count {
  my($lo,$hi) = @_;
  if (defined $hi) { validate_integer_nonneg($lo); }
  else             { ($lo,$hi) = (2, $lo);         }
  validate_integer_nonneg($hi);
  return 0 if $lo > $hi || $hi < 4;
  # todo: threshold of fast count vs. walk
  if (($hi-$lo+1) < $hi / (sqrt($hi)/4)) {
    my $sum = 0;
    while ($lo <= $hi) {
      $sum++ if Mis_semiprime($lo);
      $lo = Madd1int($lo);
    }
    return $sum;
  }
  my $sum = _semiprime_count($hi) - (($lo < 4) ? 0 : semiprime_count($lo-1));
  $sum;
}

sub _kap_reduce_count {   # returns new k and n
  my($k, $n) = @_;

  my $pow3k = Mpowint(3, $k);
  while ($n < $pow3k) {
    $n = Mdivint($n, 2);
    $k--;
    $pow3k = Mdivint($pow3k, 3);
  }
  ($k, $n);
}
sub _kapc_final {              # k = 2
  my($n, $pdiv, $lo) = @_;
  my($sum, $hi, $pc) = (0,  Msqrtint(Mdivint($n,$pdiv)),  Mprime_count($lo)-1);
  my $nlim = int(INTMAX / $pdiv);
  Mforprimes( sub {
    my $npp = ($_<=$nlim) ? int($n/($pdiv*$_)) : Mdivint($n,Mmulint($pdiv,$_));
    $sum += Mprime_count($npp)-$pc++;
  }, $lo, $hi);
  $sum;
}
sub _kapc_count {
  my($n, $pdiv, $lo, $k) = @_;
  return _kapc_final($n, $pdiv, $lo)  if $k == 2;
  my($sum, $hi) = (0,  Mrootint(Mdivint($n,$pdiv),$k));
  Mforprimes(
    ($k == 3) ? sub { $sum += _kapc_final($n, Mmulint($pdiv,$_), $_); }
              : sub { $sum += _kapc_count($n, Mmulint($pdiv,$_), $_, $k-1); },
    $lo, $hi
  );
  $sum;
}
sub almost_prime_count {
  my($k,$n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);

  return $n >= 1 ? 1 : 0 if $k == 0;
  return 0 if ($n >> $k) == 0;

  my $ok = $k;
  ($k, $n) = _kap_reduce_count($k, $n);
  return $n >= 1 ? 1 : 0 if $k == 0;
  # If we reduced parameters, try again if XS might be able to do it.
  return Math::Prime::Util::almost_prime_count($k,$n) if $ok != $k && !ref($n) && getconfig()->{'xs'};
  return Mprime_count($n) if $k == 1;
  return Msemiprime_count($n) if $k == 2;

  _kapc_count($n, 1, 2, $k);
}

sub _omega_prime_count_rec {
  my($k, $n, $p, $s, $j) = @_;
  my $big = ref($n);
  my $count = 0;

  for (my $r; $p <= $s; $p = $r, ++$j) {
    $r = Mnext_prime($p);
    # Repeated division gives floor(n / p**a) without forming p**a.
    for (my $w = Mdivint($n,$p); $w >= $r; $w = Mdivint($w,$p)) {
      if ($k == 2) {
        # For each exponent, count the primes q > p with q**e <= w.
        for (my ($e,$root) = (1,$w); $root >= $r; $root = Mrootint($w,++$e)) {
          my $pc = Mprime_count($root);
          if ($big) { $count = Maddint($count, Msubint($pc,$j)); }
          else      { $count += $pc - $j; }
        }
      } else {
        my $lim = Mrootint($w,$k-1);
        last if $r > $lim;
        my $subcount = _omega_prime_count_rec($k-1, $w, $r, $lim, $j+1);
        if ($big) { $count = Maddint($count,$subcount); }
        else      { $count += $subcount; }
      }
    }
  }
  $count;
}
sub omega_prime_count {
  my($k,$n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);

  return ($n >= 1) ? 1 : 0 if $k == 0;
  return Mprime_power_count($n) if $k == 1;

  # Recursive method from trizen.
  return _omega_prime_count_rec($k, $n, 2, Mrootint($n,$k), 1);
}
sub ramanujan_prime_count {
  my($low,$high) = @_;
  if (defined $high) { validate_integer_nonneg($low); }
  else               { ($low,$high) = (2, $low);      }
  validate_integer_nonneg($high);
  my $sum = 0;
  while ($low <= $high) {
    my $seghigh = Maddint($low, 999_999_999);
    $seghigh = $high if $seghigh > $high;
    $sum += scalar(@{Math::Prime::Util::ramanujan_primes($low,$seghigh)});
    $low = Madd1int($seghigh);
  }
  $sum;
}

sub twin_prime_count_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return twin_prime_count(3,$n) if $n < 2000;
  # Remove bigint / bigfloat.  Everything here will be done with native NV.
  $n = 0.0+"$n" if ref($n);
  my $logn = log($n);
  my $li2 = Math::Prime::Util::ExponentialIntegral($logn) + 2.8853900817779268147198494 - ($n/$logn);

  # Empirical correction factor
  my $fm;
  if    ($n <     4000) { $fm = 0.2952; }
  elsif ($n <     8000) { $fm = 0.3151; }
  elsif ($n <    16000) { $fm = 0.3090; }
  elsif ($n <    32000) { $fm = 0.3096; }
  elsif ($n <    64000) { $fm = 0.3100; }
  elsif ($n <   128000) { $fm = 0.3089; }
  elsif ($n <   256000) { $fm = 0.3099; }
  elsif ($n <   600000) { my($x0, $x1, $y0, $y1) = (1e6, 6e5, .3091, .3059);
                          $fm = $y0 + ($n - $x0) * ($y1-$y0) / ($x1 - $x0); }
  elsif ($n <  1000000) { my($x0, $x1, $y0, $y1) = (6e5, 1e6, .3062, .3042);
                          $fm = $y0 + ($n - $x0) * ($y1-$y0) / ($x1 - $x0); }
  elsif ($n <  4000000) { my($x0, $x1, $y0, $y1) = (1e6, 4e6, .3067, .3041);
                          $fm = $y0 + ($n - $x0) * ($y1-$y0) / ($x1 - $x0); }
  elsif ($n < 16000000) { my($x0, $x1, $y0, $y1) = (4e6, 16e6, .3033, .2983);
                          $fm = $y0 + ($n - $x0) * ($y1-$y0) / ($x1 - $x0); }
  elsif ($n < 32000000) { my($x0, $x1, $y0, $y1) = (16e6, 32e6, .2980, .2965);
                          $fm = $y0 + ($n - $x0) * ($y1-$y0) / ($x1 - $x0); }
  $li2 *= $fm * log(12+$logn)  if defined $fm;

  return int(1.32032363169373914785562422 * $li2 + 0.5);
}

my $_small_semis;
_register_free_sub(sub { undef $_small_semis });
sub _small_semis { $_small_semis ||= almost_primes(2,623) }

# Crisan and Erban (2020).  Coefficients and crossovers as in semi_primes.c.
my @_sp_c = qw(
  0.26149721284764278375 -2.0710850628855780875 -7.6972777412176108802
  -35.345660320564161516 -206.71503925406509339 -1511.1997871316530251
  -13546.323682845914021 -146229.10675883565523 -1867579.6280076650637
  -27733045.258413542557 -470983423.57703294361 -9011500983.75
  -191744069149.4 -4487573459710.5 -114472069580579.8 -3158610502077135.6
  -93682567786528911.9 -2970838770257639695.3 -100274471240063911725.1
);
my @_sp_cross = qw(
  632 9385 136411 4610076 66358000 440590000 2557200000 53032001000
  1151076796431 20416501389724 165815501587300 953038830319448
  20019396133340433 192558867109258424 1757883874953032448
);
my @_sp_fact = (1);
push @_sp_fact, $_ * $_sp_fact[-1] for 1 .. $#_sp_c;

# The series has limited accuracy.  Use extra working digits to distinguish
# adjacent native integers, without scaling the precision with bigint size.
use constant _SP_DIGITS => 32;
sub _semiprime_logs {
  my($x) = @_;
  my $ln = ref($x) ? _log_bigfloat($x, _SP_DIGITS) : log($x);
  return ($ln, ref($x) ? _log_bigfloat($ln, _SP_DIGITS) : log($ln));
}

# Unrounded so the inverse can use the same smooth function.
sub _semiprime_estimate {
  my($x) = @_;
  my($ln,$ll) = _semiprime_logs($x);
  my($L, $w, $offset) = (3, 0, 0);
  # Blend in term L over [b/2, 2b], with zero slope at both ends.
  $L++ while $L < 18 && $x >= 2 * $_sp_cross[$L-3];
  if ($L < 18) {
    my $b = $_sp_cross[$L-3];
    $w = (2*$x - $b) / ($x + $b) if $x > $b/2;
  } elsif ($x > '17293822569102704640') {
    # Blend in the 19th term from 15*2^60 to 2^64.  Subtract the excess
    # of that series over the known count at 2^64 (1701748900850019777).
    $w = $x >= '18446744073709551616' ? 1 : $x / '1152921504606846976' - 15;
    $offset = 49094604.545503;
  }
  $w = $w*$w*(3 - 2*$w);
  my $s = $w ? $w * ($ll * $_sp_fact[$L] + $_sp_c[$L]) : 0;
  while ($L--) {
    $s = $s / $ln + ($ll * $_sp_fact[$L] + $_sp_c[$L]);
  }
  return ($x / $ln) * $s - $w * $offset;
}

sub semiprime_count_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  if ($n <= 623) {
    my $s = _small_semis();
    return 1 + _binary_search($n+1, 0, scalar @$s, sub { $s->[$_[0]] });
  }

  local $Math::BigFloat::accuracy = undef;
  local $Math::BigFloat::precision = undef;
  my $x = $n < 1e15 ? 0+"$n" : _upgrade_to_float("$n", _SP_DIGITS);
  my $est = _semiprime_estimate($x);
  return 190 if $est < 190;
  return Mtoint(int($est + 0.5));
}

# See almost_primes.c for the derivation.  Interpolate A_k(x)/y on
# s = log2(y), y = x/2^k, and use the expansion for large s.
my @A078843 = (
  1, 2, 3, 5, 8, 14, 23, 39, 64, 103, 169, 269, 427, 676, 1065, 1669, 2628,
  4104, 6414, 10023, 15608, 24281, 37733, 58503, 90616, 140187, 216625, 334527,
  516126, 795632, 1225641, 1886570, 2901796, 4460359, 6851532, 10518476,
  16138642, 24748319, 37932129, 58110457, 88981343, 136192537, 208364721,
  318653143, 487128905, 744398307, 1137129971, 1736461477, 2650785552,
  4045250962, 6171386419, 9412197641, 14350773978, 21874583987, 33334053149,
  50783701654, 77348521640, 117780873397, 179306456282, 272909472119,
  415284741506
);
my @_kap_table = (
  [34, 152, 669, 2866, 12139, 50444, 207945, 850518, 3460304],
  [36, 168, 770, 3410, 14859, 63528, 268776, 1126507, 4690308],
  [37, 177, 831, 3757, 16677, 72515, 311933, 1328443, 5616022],
  [37, 182, 867, 3973, 17820, 78369, 340656, 1465590, 6257345],
  [37, 185, 887, 4102, 18532, 82065, 359110, 1555251, 6682345],
  [37, 186, 900, 4179, 18968, 84366, 370798, 1612613, 6957484],
  [37, 187, 907, 4225, 19230, 85785, 378110, 1648966, 7133274],
  [37, 187, 911, 4250, 19388, 86656, 382658, 1671825, 7244860],
  [37, 187, 913, 4266, 19482, 87183, 385482, 1686157, 7315315],
  [37, 187, 914, 4274, 19537, 87510, 387222, 1695113, 7359696],
  [37, 187, 914, 4278, 19570, 87706, 388298, 1700690, 7387568],
  [37, 187, 914, 4281, 19588, 87826, 388954, 1704157, 7405012],
  [37, 187, 914, 4282, 19599, 87898, 389357, 1706292, 7415930],
  [37, 187, 914, 4283, 19605, 87939, 389602, 1707607, 7422722],
  [37, 187, 914, 4283, 19608, 87964, 389748, 1708412, 7426936],
  [37, 187, 914, 4283, 19610, 87978, 389835, 1708902, 7429546],
  [37, 187, 914, 4283, 19611, 87986, 389885, 1709202, 7431153],
  [37, 187, 914, 4283, 19611, 87993, 389954, 1709640, 7433670]
);
my @_kap3 = (
  30, 125, 513, 2082, 8401, 33427, 132405, 522296, 2055256, 8078110, 31720903,
  124501149, 488559079, 1917099175, 7523351326, 29529842241, 115936539885,
  455309498894, 1788677898150, 7029159258129
);
my @_kap_coef = (
  [2, 0.613705638880109, 2.18831730559662, 5.89890261281201],
  [1.04598885139057, -4.18921125353977, -11.7955435171026, -52.4742034484013],
  [-4.4972234179203, 18.9303120890291, 6.49644932209856, 210.260930853247],
  [4.89564738587174, -10.4743847675977, 16.7376567196489, -399.036449754478],
  [0.841512423509669, -29.5711647710824, 46.4472211173472, -4.15689561635296],
  [-4.12480702723553, 60.5013580489326, -147.091882602532, 1257.98834355287],
  [4.66001821142519, -42.4813464831997, 101.149004472087, -1993.21840252002],
  [-1.20541465554094, -1.83955376403245, 107.345427225131, 908.899155903812],
  [-0.222199975637322, 32.2696693179376, -261.212733345837, 1087.09374029712],
  [1.54469940665532, -30.8079574430977, 223.556410715803, -2007.5562582331],
  [-0.375906318815524, 14.6681938710389, -65.4832157059868, 1298.58086912613],
  [0.61179732121056, 0.0519539761147117, -57.7017635265342, -39.2248654752198],
  [0.408923674242659, -4.52590474057026, 88.1977692238107, -648.62033356151],
  [0.299265380497732, 4.25140134208072, -55.3310195737857, 600.37911908742],
  [0.426774098961264, -1.41848215668334, 17.8447635404324, -252.574025853728],
  [0.362269094022892, 0.588912774798396, 3.70742814238021, -4.15629653358202],
  [0.380363188707192, 0.465283443900224, -6.50833229254996, 84.5267894750602],
  [0.38030668151749, 0.121985818820902, 5.06855845716369, -61.8497304192774],
  [0.377414229771628, 0.375901792829781, -1.02704887554556, 25.0548173539718],
  [0.379171317138023, 0.272297228512853, 0.797267145116785, -2.20458906004584],
  [0.378570568865543, 0.295277056426227, 0.744644260287504, -2.53234884412913],
  [0.378688363527046, 0.296813300651701, 0.456879326276691, 3.26639912912094],
  [0.378702113764704, 0.292609854499292, 0.645780053234672, -0.470077610860869],
  [0.378685123145225, 0.294701580272188, 0.574833086922514, 0.899207278066461],
  [0.378694722704572, 0.294008193785686, 0.590280725592166, 0.652980400877177],
  [0.378693124015285, 0.294104616538388, 0.590759468932785, 0.598649444481496],
  [0.378694003230028, 0.2941028142433, 0.588718061936388, 0.663556858095586],
  [0.378694379955094, 0.294077261000993, 0.589803769184282, 0.634398876458381],
  [0.378694561509523, 0.294078465426209, 0.589493828283466, 0.642629713106656],
  [0.378694731886051, 0.294072374857016, 0.589569930334608, 0.64160381672579],
  [0.378694828624009, 0.294069853302872, 0.58958084384829, 0.641333063554302],
  [0.378694896899254, 0.294067920701568, 0.589582847390652, 0.641610297720452],
  [0.37869503203406, 0.294063682872673, 0.589603994651216, 0.64159184927705]
);
my @_kap_max20 = (0, 0, 0, 262865, 207945, 130713, 72515, 37423, 18532, 8917, 4225, 1989, 913, 421);
my @_kap_max32 = qw(
  1 203280221 658662065 967785236 916899721 665533848 410630859 229679168
  121092503 61600699 30653019 15043269 7315315 3535071 1700690 814699 389357
  185245 87964 41599 19611 9184 4283 2001 914 421 187 84 37 15 7 2
);
my @_kap_max64 = qw(
  1 425656284035217743 1701748900850019777 3167597434038354478
  3787884015050788482 3378907169603895030 2466706950238087748
  1571012171387856192 913164427599983727 499840874923678341 263157990621533964
  135128109904869290 68283616225825256 34151861008771016 16967424859951587
  8393048221327186 4139595949113890 2037655246635364 1001591348315641
  491808604962296 241293656953012 118304122014405 57968649799947
  28388662714236 13895161400556 6797526392535 3323560145881 1624109166018
  793189260998 387148515886 188844769357 92054377509 44841620426 21827124353
  10616326552 5159281045 2505087309 1215204383 588891145 285076316 137840686
  66567488 32103728 15460810 7433670 3567978 1709640 817053 389954 185387
  87993 41604 19611 9184 4283 2001 914 421 187 84 37 15 7 2
);

sub _kap_series {
  my($k,$s) = @_;
  my $z = log(2);
  my $t = $s*$z+2;
  my $l = 2*log($t);
  my($a,$b,$c,$a1,$a2,$b2,$sum) = (0) x 7;
  # Once the coefficients have reached their limits the remaining
  # terms form an exponential series with a rapidly decreasing tail.
  $k = 128 if $k > 128;
  for my $h (1 .. $k) {
    my $q = $_kap_coef[$h > 32 ? 32 : $h-1];
    my $v = ($k-$h)*$z-2;
    my $na1 = 2*$a - $q->[0];
    my $na2 = 2*($a1-$na1);
    my $na3 = 2*$a2 - 3*$na2;
    my $nb2 = 2*($b-$q->[1] + $z*$a1);
    my $nb3 = 2*($b2 + $z*$a2) - 3*$nb2;
    my $nc3 = 2*($c + $z*($b2 + 0.5*$z*$a2)) - 3*$q->[2];
    my $f = $q->[0] + ($q->[1]+$v*$na1 + ($q->[2]+$v*($nb2+$v*$na2/2)
                    + ($q->[3]+$v*($nc3+$v*($nb3+$v*$na3/3)/2))/$t)/$t)/$t;
    $sum = $sum * ($l/($k-$h+1)) + $f;
    ($a,$b,$c,$a1,$a2,$b2) = (@$q[0..2],$na1,$na2,$nb2);
  }
  return $sum/$t;
}

sub _kap_base {
  my($k,$s) = @_;
  my $end = $k == 3 ? 40 : 18;
  return _kap_series($k,$s) if $s >= $end;

  my $row = $k == 3 ? \@_kap3 : $_kap_table[($k > 20 ? 21 : $k)-4];
  my $i = $s < 6 ? 3 : int($s/2);
  my $u = $s/2 - $i;
  my($a,$b,$c,$d) = map { $row->[$_-2] / 4**$_ } $i-1 .. $i+2;
  my $v = $b + 0.5*$u*($c-$a + $u*(2*$a-5*$b+4*$c-$d
                      + $u*(3*($b-$c)+$d-$a)));
  return $v if $s <= $end-4;
  $u = ($s-($end-4))/4;
  return $v + $u*$u*(3-2*$u)*(_kap_series($k,$s)-$v);
}

sub _kap_density {
  my($k,$s) = @_;
  my $step = log(1.5)/log(2);
  my $d = _kap_base($k,$s);
  my $j = int($s/$step+0.5);
  if ($j >= 11 && $j <= $k && $j <= 40) {
    my $u = 2*($s/$step-$j);
    my $diff = $A078843[$j] / 1.5**$j - _kap_base($k,$j*$step);
    $d += (1-$u*$u)*(1-$u*$u)*$diff;
  }
  return $d;
}

# At y=2^s add the odd products missing from the 2^64 count for
# j=64-s.  Entries are cumulative for k=j+1,j+2,..., stopping when
# (3/2)^k exceeds y.  See xt/almost-primes-big.pl for verification.
my @_kap_extra = (
  [1],
  [4,6,7],
  [18,28,34,37,39,40],
  [78,126,152,168,176,180,183,184,185],
  [315,501,616,685,726,750,763,771,775,777,778],
  [1195,1930,2379,2646,2808,2905,2963,2998,3017,3029,3035,3039,3041,3042],
);
sub _kap_pow2_extra {
  my($k,$s) = @_;
  my $row = $_kap_extra[$s-24];
  my $i = $k+$s-65;
  $row->[$i < @$row ? $i : -1];
}

sub _kap_estimate {
  my($k,$s) = @_;
  my $d = _kap_density($k,$s);
  my $bits = $s+$k < 26 ? 20 : $s+$k < 48 ? 32 : 64;
  $bits = $k+int($s+0.5) if $s+$k >= 64.5 && $s >= 23.5 && $s < 29.5;
  my $u = 2*($s-($bits-$k));
  if (abs($u) < 1 && $k+6 < $bits) {
    my $count = $bits == 20 ? $_kap_max20[$k] :
                $bits == 32 ? $_kap_max32[$k] :
                $bits == 64 ? $_kap_max64[$k] :
                $_kap_max64[64-($bits-$k)] + _kap_pow2_extra($k,$bits-$k);
    my $diff = $count / 2**($bits-$k) - _kap_density($k,$bits-$k);
    $d += (1-$u*$u)*(1-$u*$u)*$diff;
  }
  return $d;
}

# For large x interpolate between adjacent 25-bit significands.  Keep
# 24 fractional bits in the counts so we can invert the same segment
# even for large k.  Only the significand ever goes through NV.
sub _kap_knot {
  my($k,$i,$shift) = @_;
  if ($i == 1<<25) { $i >>= 1; $shift++; }
  if ($i == 1<<24 && $shift == 40 && $k < 64) {
    return Mlshiftint($_kap_max64[$k],24);
  }
  my $s = $shift-$k + log($i)/log(2);
  my $a = int($i * (1<<24) * _kap_estimate($k,$s) + 0.5);
  $a = sprintf("%.0f",$a) if MPU_32BIT;   # avoid exponential notation
  return Mlshiftint($a,$shift-$k);
}

my @_small_kaps;
_register_free_sub(sub { @_small_kaps = () });
sub _small_kap {
  my($k) = @_;
  $_small_kaps[$k] ||= Math::Prime::Util::almost_primes($k, $k == 3 ? 8192 : 64 << $k);
}

sub almost_prime_count_approx {
  my($k,$n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);
  return 0+($n >= 1) if $k == 0;
  return Math::Prime::Util::prime_count_approx($n) if $k == 1;
  return Math::Prime::Util::semiprime_count_approx($n) if $k == 2;
  my $y = Mrshiftint($n,$k);
  return 0 if $y == 0;

  if ($y < 64 || ($k == 3 && $n <= 8192)) {
    # For y < 64 at most 10 factors can be odd, since (3/2)^11 > 64.
    ($k,$n) = (10,Mrshiftint($n,$k-10)) if $k > 10;
    my $s = _small_kap($k);
    return 1 + _binary_search($n+1, 0, scalar @$s, sub { $s->[$_[0]] });
  }
  if ($n < 2**40) {
    $y = (0+"$n") / 2**$k;
    return Mtoint(int($y * _kap_estimate($k,log($y)/log(2)) + 0.5));
  }
  my $shift = Mlogint($n,2)-24;
  my $i = Mrshiftint($n,$shift);
  my $a = _kap_knot($k,$i,$shift);
  my $r = Msubint($n,Mlshiftint($i,$shift));
  if ($r) {
    my $b = _kap_knot($k,$i+1,$shift);
    $a = Maddint($a,Mrshiftint(Mmulint(Msubint($b,$a),$r),$shift));
  }
  return Mrshiftint(Maddint($a,1<<23),24);
}

sub nth_twin_prime {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,3,5,11,17,29,41)[$n] if $n <= 6;

  my $p = Math::Prime::Util::nth_twin_prime_approx($n+200);
  my $tp = Math::Prime::Util::twin_primes($p);
  while ($n > scalar(@$tp)) {
    $n -= scalar(@$tp);
    $tp = Math::Prime::Util::twin_primes($p+1,$p+1e5);
    $p += 1e5;
  }
  return $tp->[$n-1];
}

sub nth_twin_prime_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,3,5,11,17,29,41)[$n] if $n <= 6;
  $n = _upgrade_to_float($n) if ref($n) || $n > 127e14;   # TODO lower for 32-bit
  my $logn = log($n);
  my $nlogn2 = $n * $logn * $logn;

  return int(5.158 * $nlogn2/log(9+log($n*$n))) if $n > 59 && $n <= 1092;

  my $lo = int(0.7 * $nlogn2);
  my $hi = int( ($n > 1e16) ? 1.1 * $nlogn2
              : ($n >  480) ? 1.7 * $nlogn2
                            : 2.3 * $nlogn2 + 3 );

  _binary_search($n, $lo, $hi,
                 sub{Math::Prime::Util::twin_prime_count_approx(shift)},
                 sub{ ($_[2]-$_[1])/$_[1] < 1e-15 } );
}

sub nth_semiprime {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (undef,4,6,9,10,14,15,21,22)[$n] if $n <= 8;

  if ($n >= 10_000) {
    my $asn = Math::Prime::Util::nth_semiprime_approx($n);
    my $guess = $asn;
    my $count = Msemiprime_count($guess);
    my $miss  = ($count >= $n) ? Msubint($count,$n) : Msubint($n,$count);
    for (1 .. 10) {
      last if $miss <= 1_000;
      my $adjust = Msubint($asn, Math::Prime::Util::nth_semiprime_approx($count));
      last if $adjust == 0;
      my $newguess = Maddint($guess,$adjust);
      last if $newguess == $guess || $newguess < 4;
      $guess = $newguess;
      $count = Msemiprime_count($guess);
      $miss  = ($count >= $n) ? Msubint($count,$n) : Msubint($n,$count);
    }
    if ($miss <= 10_000) {
      if ($count >= $n) {
        while ($count > $n) {
          $count-- if Math::Prime::Util::is_semiprime($guess);
          $guess = Msub1int($guess);
        }
        $guess = Msub1int($guess) until Math::Prime::Util::is_semiprime($guess);
      } else {
        while ($count < $n) {
          $guess = Madd1int($guess);
          $count++ if Math::Prime::Util::is_semiprime($guess);
        }
      }
      return $guess;
    }
  }

  my $x = "$n" + 0.000000001; # Get rid of bigint so we can safely call log
  my $logx = log($x);
  my $loglogx = log($logx);
  my $a = ($n < 1000) ? 1.027 : ($n < 10000) ? 0.995 : 0.966;
  my $est = $a * $x * $logx / $loglogx;
  my $lo = ($n < 20000) ? int(0.97*$est)-1 : int(0.98*$est)-1;
  my $hi = ($n < 20000) ? int(1.07*$est)+1 : int(1.02*$est)+1;
  1+_binary_search($n,$lo,$hi, sub{Msemiprime_count(shift)});
}

sub nth_semiprime_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return undef if $n == 0;
  return _small_semis()->[$n-1] if $n <= 190;

  # The count rounds to the nearest integer.  Use the secant method to
  # find where its unrounded value reaches n-1/2, then round x up.
  local $Math::BigFloat::accuracy = undef;
  local $Math::BigFloat::precision = undef;
  my $y = ($n < 1e14 ? 0+"$n" : _upgrade_to_float("$n", _SP_DIGITS)) - 0.5;
  my($ln,$ll) = _semiprime_logs($y);
  my $prev = $y * $ln / $ll;
  my $fprev = _semiprime_estimate($prev);
  my $x = $prev * ($y / $fprev);
  for (1 .. 8) {
    my $f = _semiprime_estimate($x);
    last if abs($f-$y) < 1e-8 || $f == $fprev;
    my $next = $x + ($y - $f) * (($x - $prev) / ($f - $fprev));
    last if $x == $next;
    ($prev,$fprev,$x) = ($x,$f,$next);
  }
  return Mtoint($x->bceil) if ref($x) && $x >= 1e15;

  # Near an integer the last bit of the NV count can decide which side
  # of the root we're on.  Check the nearest integer with the count's
  # arithmetic even if the interpolation used BigFloat.
  my $k = int((ref($x) ? $x->numify : $x) + 0.5);
  ++$k if _semiprime_estimate($k) + 0.5 < $n;
  return Mtoint($k);
}

sub _almost_prime_count_asymptotic {
  # uncoverable subroutine
  my($k, $n) = @_;
  return 0 if ($n >> $k) == 0;
  return ($n >= 1) if $k == 0;

  my $x;
  if (ref($n) || $n > ~0) {
    $x = _upgrade_to_float($n);
  } else {
    $x = 0.0 + "$n";
  }
  my $logx = log($x);
  my $loglogx = log($logx);
  my $est = $x / $logx;
  my $numk = $k - ( ($k<7) ? 1 : ($k<12) ? 2 : ($k-6)>>2 );
  $est *= ($loglogx/$_) for 1 .. $numk;
  $est;  # Returns FP
}

# Bigint bounds for k >= 5 after removing forced factors of 2.
# Put y = n/2^k, t = log y, and w(m) = m/2^Omega(m).  Each odd m with
# j = Omega(m) <= k and w(m) <= y gives exactly one product, m*2^(k-j).
# Write S_j(y) for the sum of 1/w(m) over these odd parts with Omega <= j.
# Prime estimates below use Rosser & Schoenfeld (1962), (3.6), (3.17),
# (3.20), (3.23), and Theorems 9 and 10, doi:10.1215/ijm/1255631807.
# Here t > 16 since n >= 3^k and n >= 2^64.  Use NV only for logs and
# factors, never for n itself.
sub _kap_scaled {
  my($n,$k,$f,$upper) = @_;
  # Round outwards, with extra room for floating-point error.
  my $m = int($f * 2**40 * ($upper ? 1.000000001 : 0.999999999)) + $upper;
  $m = sprintf("%.0f",$m) if $m > INTMAX;
  Mrshiftint(Mmulint($n,$m),$k+40);
}

sub _kap_big_lower {
  my($k,$n,$bits,$t) = @_;
  # Append factors of 2 to the known counts and to all 4-almost-primes.
  my $j = $k - ($bits-64);
  $j = 4 if $j < 4;
  if ($bits > 64 && $j >= 35 && $j <= 40) {
    return Maddint($_kap_max64[$j],_kap_pow2_extra($k,64-$j));
  }
  my $base = almost_prime_count_lower(4,Mrshiftint($n,$k-4));

  # Sum log w over the products.  Each contributes at most t.  Marking
  # each distinct odd prime once gives at least 1.5*y*S_{k-1}(y/200),
  # since for v >= 200,
  # sum_{p<=2v} log(p/2) = theta(2v) - log(2)*pi(2v) > 1.5*v.
  # For the contribution beyond the base use parts with j >= 4 only.
  # Take j ordered primes up to exp(u), divide by j!, and use
  # 1_{w <= exp(r)} >= 1-log(w)/r.  Over odd primes a bounds sum 2/p
  # from below and b bounds sum (2/p)*log(p/2)/r from above.
  my $r = $t - log(200);
  my $u = 0.5*$r;
  my $a = 2*log($u) - 0.48 - 1/($u*$u);
  my $b = (2*$u - 2.66 + 2/$u - 0.69*(1+$a)) / $r;
  my($extra,$term) = (0, $a**3/6);
  for (my $i = 4; $i < $k && $i*$b < $a; $i++) {
    $extra += $term * ($a/$i - $b);
    $term *= $a/$i;
  }
  $base = Maddint($base,_kap_scaled($n,$k,1.5*$extra/$t,0));

  # Alternatively, 2^Omega(m) >= tau(m) on odd m <= exp(r).  Their
  # reciprocal sum weighted by tau is >= r^2/8 (odd harmonic sum >= r/2).
  # Discard Omega >= k using 2^(Omega-k).  The resulting Euler product
  # is prod (1-2/p)^-2 < 1.7*r^4 by the same estimate as below.
  # Using 128 instead of larger k only increases the amount discarded.
  my $s = $r*$r/8 - 1.7*$r**4 / 2**($k < 128 ? $k : 128);
  $base = Mvecmax($base,_kap_scaled($n,$k,1.5*$s/$t,0)) if $s > 0;
  # The odd parts 3^(j+1) through 3^k are also present since n >= 3^k.
  $base = Mvecmax($base,$A078843[$k]) if $k <= $#A078843;
  return Mvecmax($base,Maddint($_kap_max64[$j],$k-$j));
}

sub _kap_big_upper {
  my($k,$n,$bits,$t) = @_;
  # Sum log w by marking every odd prime power.  For v=y/w the sum of
  # log(p/2) over (p/2)^a <= v is <= 2.1*v (see xt/almost-primes-big.pl).
  # Also log(v)-2 <= v/e^3.  Thus the count times (t-2) is bounded by
  # y * (2.1*S_{k-1}(y) + 0.05*S_k(y)).
  #
  # For each S_j, sum the first j+1 coefficients of prod(1-2z/p)^-1
  # over odd primes p <= 2y.  Factor off exp(z*sum 2/p).  The remaining
  # series starts at 1+O(z^2), has nonnegative coefficients and sums to
  # < 2 at z=1 (see xt/almost-primes-big.pl).  Thus S_j <= E_j + E_{j-2}
  # with E_j the exponential series through degree j at the upper bound a.
  my $u = $t + log(2);
  my $a = 2*log($u) - 0.477 + 2/($u*$u);
  my($term,$e,$prev,$h0,$h1) = (1,1,0,0,1);
  for my $j (1..$k) {
    $term *= $a/$j;
    ($h0,$h1) = ($h1,$e+$term+$prev);
    ($prev,$e) = ($e,$e+$term);
    if ($term < 1e-15*$e) { $h0 = $h1 = 2*exp($a); last }
  }

  # Alternatively sum 2^Omega(m)/m over all odd m <= n.  In the
  # convolution 2^Omega = tau * h, h(p)=0 and h(p^a)=2^(a-2) for a>=2.
  # Thus sum h(m)/m <= prod_{odd i>=3}
  # (i-1)^2/(i*(i-2)) = pi/2.  Sum tau(m)/m using the odd harmonic
  # bound 1 + log(n)/2 twice, with partial summation.
  my $l = $t + $k*log(2);
  my $cap = 1.58*(1+$l+$l*$l/8);
  $h0 = $cap if $h0 > $cap;
  $h1 = $cap if $h1 > $cap;
  my $f = (2.1*$h0 + 0.05*$h1) / ($t-2);
  my $hi = Mvecmin(_kap_scaled($n,$k,$f,1),Mrshiftint(Madd1int($n),1));

  # When y is small enough, cover the first j levels by the known count
  # through 2^64-1.  Including 2^64 makes no difference for j < 64.
  my $j = $k - ($bits-63);
  if ($j >= 0) {
    $j++ if $n == Mlshiftint(1,$bits);
    if ($j >= 35 && $j <= 40) {
      return Mtoint($_kap_max64[$j]) if $j == $k;
      return Maddint($_kap_max64[$j],_kap_pow2_extra($k,64-$j));
    }
    # At level i > j write m = 3^a*b with (b,6)=1.  Each b occurs at
    # most once and b/3^Omega(b) <= v_i = y/(3/2)^i.  The count is at
    # most v_i prod_{5<=p<=3v_i} (1-3/p)^-1.  As above, the product is
    # <= 2*exp(3*sum 1/p) <= L^3/2 for L=max(4,log(3v_i)), by (3.20)
    # with primes 2 and 3 omitted.  Also sum v_i <= 3*v_{j+1}.
    my $d = 1.5**($j+1);
    my $l = $t + log(3/$d);
    $l = 4 if $l < 4;
    my $tail = _kap_scaled($n,$k,1.5*$l**3/$d,1);
    $hi = Mvecmin($hi,Maddint($_kap_max64[$j],$tail));
  }
  return $hi;
}

sub _kap_big_bound {
  my($k,$n,$upper) = @_;
  my $bits = Mlogint($n,2);
  my $m = Mrshiftint($n,$bits-48);
  my $t = log(0+"$m") + ($bits-48-$k)*log(2);
  return $upper ? _kap_big_upper($k,$n,$bits,$t) : _kap_big_lower($k,$n,$bits,$t);
}

sub almost_prime_count_lower {
  my($k, $n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);

  return 0 if ($n >> $k) == 0;
  ($k, $n) = _kap_reduce_count($k, $n);
  return 0+($n >= 1) if $k == 0;
  return Math::Prime::Util::prime_count_lower($n) if $k == 1;
  return Msemiprime_count($n) if $k == 2 && $n < 256;

  my $isn64bit = Mrshiftint($n,64) == 0;
  return _kap_big_bound($k,$n,0) if !$isn64bit && $k >= 5;
  my $bound = 0;
  my $x = $n < 1e290 ? 0.0 + "$n" : _upgrade_to_float("$n",32);
  my $logx = log($x);
  my $loglogx = log($logx);
  my $logplus = $loglogx + 0.26153;

  my @lower20 = (0,0, 0.8197, 0.8418, 0.5242, 0.5154,0.3053,0.1901,0.1253,0.0892,0.06551,0.05082,0.04101);
  my @lower32 = (0,0, 1.004,  0.7383, 0.6828, 0.5939,0.3594,0.2222,0.1438,0.09754,0.06981,0.05245,0.04151, 0.03461,0.03006,0.02709,0.02553,0.02502,0.02552,0.02697,0.02945);
  my @lower64 = (0,0,1.011,0.8093,0.7484,0.6465,0.3982,0.2463,0.1571,0.1048,0.07363,0.0545,0.0422, 0.0331,0.0270,0.0232,0.0208,0.0194,0.0190,0.0193,0.0203, 0.0222,0.0252,0.0295,0.0356,0.0444,0.0570,0.0753,0.102,0.14,0.20,0.297,0.44,0.68,1.07,1.71,2.8,4.7,8.0,13.89,23.98);
  # TODO: These are likely still too high

  my $multl;
  if    ($n <=    1048575) { $multl = $lower20[$k]; }
  elsif ($n <= 4294967295) { $multl = $lower32[$k]; }
  else                     { $multl = $lower64[$k]; }

  if ($k == 2) {
    if ($x <= 1e12) {
      $bound = $x * ($loglogx + 0.261536) / $logx;
    } else {
      # Bayless Theorem 5.2
      $bound = ($x * ($loglogx+0.1769)/$logx) * (1 + 0.4232/$logx);
      $multl = 1;
    }
  } elsif ($k == 3) {
    # Kinlaw Theorem 1, using custom multipliers for 64-bit n
    $bound = $x * $loglogx * $loglogx / (2*$logx);
    if ($n < 638) {
      $multl = 0.8418;
    } elsif ($n < 1927) {
      my $dist = ($x - 638) / (1926 - 638);
      $multl = (1.0-$dist) * 0.8939  +  $dist * 0.9233;
    } elsif ($n < 500194) {
      my $dist = ($x - 1927) / (500194 - 1927);
      $multl = (1.0-$dist) * 0.9233  +  $dist * 1.000;
    } elsif ($n <= 3184393786) {
      my $dist = ($x - 500194) / (3184393786 - 500194);
      $multl = (1.0-$dist) * 1.0000  +  $dist * 1.039;
    } else {
      $multl = $isn64bit ? 1.0004 : 1.0;
    }
  } elsif ($k == 4) {
    $bound = $x * $logplus*$logplus*$logplus / (6*$logx);
    $multl = 0.4999 if !$isn64bit;
  } else {
    $bound = $x / $logx;
    $logplus = $loglogx + (log("$k") * log(log("$k")) - 0.504377);
    $bound *= $logplus/$_ for 1 .. $k-1;
  }
  $bound *= $multl;
  $bound = 1 if $bound < 1;  # We would have returned zero earlier
  Mtoint($bound)
}
sub almost_prime_count_upper {
  my($k, $n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);

  return 0 if ($n >> $k) == 0;
  ($k, $n) = _kap_reduce_count($k, $n);
  return 0+($n >= 1) if $k == 0;
  return Math::Prime::Util::prime_count_upper($n) if $k == 1;
  return Msemiprime_count($n) if $k == 2 && $n < 256;

  my $isn64bit = Mrshiftint($n,64) == 0;
  return _kap_big_bound($k,$n,1) if !$isn64bit && $k >= 5;
  my $bound = 0;
  my $x = $n < 1e290 ? 0.0 + "$n" : _upgrade_to_float("$n",32);
  my $logx = log($x);
  my $loglogx = log($logx);
  my $logplus = $loglogx + 0.26153;

  my @upper20 = (0,0, 1.006,0.7385,0.6830,0.5940,0.3596,0.2227,0.1439, 0.09785,0.07016,0.05303,0.04202);
  my @upper32 = (0,0, 1.013,0.8094,0.7485, 0.6467,0.3984,0.2464,0.1572,0.1049,0.07364,0.05452,0.04266, 0.03542,0.03082,0.02798,0.02642,0.02585,0.02615,0.02808,0.03054);
  my @upper64 = (0,0, 1.028, 1.028, 1.3043,
  0.72208, 0.46609, 0.29340,0.18571,0.12063,0.0815,0.0575,0.0427,
  0.03490, 0.03007, 0.02710, 0.02554, 0.02504, 0.02554, 0.02699, 0.02954,
  0.03294, 0.03779, 0.04453, 0.05393, 0.06703, 0.08543, 0.1117, 0.1494,
  0.205,0.287,0.410,
  0.60,0.90,1.36,2.12,3.35,5.38,8.83,14.75,25.07);

  my $multu;
  if    ($n <=    1048575) { $multu = $upper20[$k]; }
  elsif ($n <= 4294967295) { $multu = $upper32[$k]; }
  else                     { $multu = $upper64[$k]; }

  if ($k == 2) {
    # Bayless Corollary 5.1
    $bound = 1.028 * $x * ($loglogx + 0.261536) / $logx;
  } elsif ($k == 3) {
    # Bayless Theorem 5.3
    $bound = $x * ($logplus * $logplus + 1.055852) / (2*$logx);
    $multu = 0.8711 if $n > 4294967295 && $isn64bit;
  } elsif ($k == 4) {
    # Bayless Theorem 5.4 part 1, multu = 1.3043
    $bound = $x * $logplus*$logplus*$logplus / (6*$logx);
    if ($x >= 1e12) {  # part 2
      $bound += + 0.511977 * $x * (log(log($x/4)) + 0.261536) / $logx;
      $multu = 1.028;
    }
    if ($isn64bit) {
      $multu = 0.780  if $n > 4294967295;
      $multu = 0.6921 if $x > 1e12;
    }
  } else {
    # We could use Bayless (2018) Theorem 3.5:
    #  # First we have Pi_k(x) -- the upper bound for the square free kaps.
    #   $bound = 1.028 * $x / $logx;
    #   $bound *= ($logplus/$_) for 1..$k-1;
    #  # Second, turn into Tau_k(x) using the paragraph before Theorem 5.4.
    #   my $sigmalim = Msqrtint(Mdivint($n, Mpowint(2,$k-2)));
    #   my $ix = Math::BigInt->new("$x");
    #   Mforprimes( sub {
    #     $bound += almost_prime_count_upper($k-2, Mdivint($ix,Mmulint($_,$_)));
    #   }, 2, $sigmalim);
    #  # This is incredibly slow. )
    #
    # Or use theorem 1 from:
    #   Erdős & Sárközy, "On the number of prime factors of integers", 1980.
    #
    # Or Hildebrand & Tenenbaum 1988:
    #   https://www.researchgate.net/publication/38333551_On_the_number_of_prime_factors_of_an_integer
    # Section 1 has lots of info.  Corollary 2 (page 476) is what we want.

    $bound = $x / $logx;
    $logplus = $loglogx + (log("$k") * log(log("$k")) - 0.504377);
    $bound *= $logplus/$_ for 1 .. $k-1;
  }

  $bound *= $multu;
  $bound = 1 if $bound < 1;  # We would have returned zero earlier
  Mtoint($bound + 1)
}

sub _kap_reduce_nth {   # returns reduction amount r
  my($k, $n) = @_;
  return 0 if $k <= 1;

  my $r = 0;
  if ($k > $#A078843) {
    return 0 if $n >= $A078843[-1];
    $r = $k - $#A078843;
  }
  $r++ while $n < $A078843[$k-$r];
  $r;
}
sub _fast_small_nth_almost_prime {
  my($k,$n) = @_;
  croak "Internal kap out of range error" if $n >= 8 || $k < 2;
  return (0, 4,  6,  9, 10, 14, 15, 21)[$n] if $k == 2;
  return Mmulint((0, 8, 12, 18, 20, 27, 28, 30)[$n], Mlshiftint(1,$k-3));
}

# Try a short interval on the side indicated by the exact count.  Count
# through x, so the backward interval includes x and the forward one doesn't.
sub _kap_nth_near {
  my($k,$n,$x,$c) = @_;
  my $d = Msubint($n,$c);
  my $width = Mcdivint(Mmulint(2*(abs($d)+2),$x),$n);
  my($a,$b) = $d > 0 ? (Madd1int($x), Maddint($x,$width))
                     : (Msubint($x,$width-1), $x);
  # Generate products even for a sparse interval above 10^9.  Factoring
  # every integer in the interval can be very expensive for large k.
  my @ap;
  _generate_almost_primes($a,$b,$k,sub { push @ap,$_[0] });
  return undef if ($d > 0 ? $d : 1-$d) > @ap;
  Mvecsorti(\@ap);
  return $ap[$d-1];     # negative index when counting back from x
}

# side = -1 for a lower bound, 0 for the exact value, 1 for an upper bound.
sub _kap_nth {
  my($k,$n,$side) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);
  return undef if $n == 0;
  return Mlshiftint(1,$k) if $n == 1;
  return ($side ? 0 : undef) if $k == 0;
  if ($k == 1) {
    return Math::Prime::Util::nth_prime_lower($n) if $side < 0;
    return Mnth_prime_upper($n) if $side > 0;
    return Math::Prime::Util::nth_prime($n);
  }
  return Math::Prime::Util::nth_semiprime($n) if !$side && $k == 2;
  return _fast_small_nth_almost_prime($k,$n) if $n < 8;

  my $r = _kap_reduce_nth($k,$n);
  if ($r > 0) {
    my $nth = $side < 0 ? Math::Prime::Util::nth_almost_prime_lower($k-$r,$n)
            : $side > 0 ? Math::Prime::Util::nth_almost_prime_upper($k-$r,$n)
            :             Math::Prime::Util::nth_almost_prime($k-$r,$n);
    return Mlshiftint($nth,$r);
  }
  return _small_semis()->[$n-1] if $k == 2 && $n <= 190;
  return _small_kap($k)->[$n-1] if $k >= 3 && _kap_small_index($k,$n);

  # An upper count below n certifies lo+1 as a lower bound.  A lower
  # count reaching n certifies hi as an upper bound.  Only exact counts
  # can tell us how many products to take from a neighboring interval.
  my $count = $side < 0 ? \&Math::Prime::Util::almost_prime_count_upper
            : $side > 0 ? \&Math::Prime::Util::almost_prime_count_lower
            :             \&Math::Prime::Util::almost_prime_count;
  my $x = Math::Prime::Util::nth_almost_prime_approx($k,$n);
  my($lo,$clo,$hi,$chi) = (0,0);
  # After reduction the requested product is at least 3^k wherever
  # its index is tabulated.  This is also a useful bound on a plateau.
  if ($k <= $#A078843) {
    my $p = Mpowint(3,$k);
    return $p if $n == $A078843[$k];
    ($lo,$clo) = (Msub1int($p),Msub1int($A078843[$k]));
    $x = $p if $x < $p;
  }
  for (my $i = 0; ; $i++) {
    my $c = $count->($k,$x);
    if (!$side && $i < 3 && Mabsint(Msubint($n,$c)) <= 512) {
      my $v = _kap_nth_near($k,$n,$x,$c);
      return $v if defined $v;
    }
    if ($c < $n) { ($lo,$clo) = ($x,$c); }
    else         { ($hi,$chi) = ($x,$c); }
    if (!defined $hi) {
      # Jump in proportion to the observed density, then double if needed.
      $x = ($i < 2 && $c) ? Mcdivint(Mmulint($x,$n),$c) : Maddint($x,$x);
      next;
    }
    my $gap = Msubint($hi,$lo);
    # Bounds can stop at 40 bits of relative precision.  The exact
    # search must always find the first integer attaining the count.
    my $tol = $side && $hi >= 2**40 ? Madd1int(Mrshiftint($hi,40)) : 1;
    last if $gap <= $tol;
    # The bigint bounds use counts at powers of two.  Straddling one
    # of those jumps, test its endpoints before interpolating.
    if ($side && $hi >= 2**64 && $k >= 20) {
      my $p = Mlshiftint(1,Mlogint($hi,2));
      if ($lo <= $p) {
        $x = $p == $hi ? Msub1int($p) : $p == $lo ? Madd1int($p) : $p;
        next;
      }
    }
    # Interpolate at n-1/2.  Switch to bisection if a plateau or a
    # change of bound makes interpolation converge slowly.
    my $step = $i < 8
      ? Mdivint(Mmulint($gap,Msub1int(Mlshiftint(Msubint($n,$clo),1))),
                Mlshiftint(Msubint($chi,$clo),1))
      : Mrshiftint($gap,1);
    $step = $tol if $step < $tol;
    if ($tol > 1) {
      my $max = Msubint($gap,$tol);
      $step = $max if $step > $max;
    }
    $x = Maddint($lo,$step);
  }
  return $side < 0 ? Madd1int($lo) : $hi;
}

sub nth_almost_prime_lower { _kap_nth($_[0],$_[1],-1) }
sub nth_almost_prime_upper { _kap_nth($_[0],$_[1], 1) }
sub nth_almost_prime       { _kap_nth($_[0],$_[1], 0) }

sub _kap_small_index {
  my($k,$n) = @_;
  $n <= ($k == 3 ? $_kap3[3] : $_kap_table[($k > 10 ? 10 : $k)-4][1]);
}

sub nth_almost_prime_approx {
  my($k, $n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);
  return undef if $n == 0;
  return Mlshiftint(1,$k) if $n == 1;
  return undef if $k == 0;
  return Math::Prime::Util::nth_prime_approx($n) if $k == 1;
  return Math::Prime::Util::nth_semiprime_approx($n) if $k == 2;
  return _fast_small_nth_almost_prime($k,$n) if $n < 8;

  if (_kap_small_index($k,$n)) {
    my $r = $k > 10 ? $k-10 : 0;
    return Mlshiftint(_small_kap($k-$r)->[$n-1],$r);
  }

  # Invert y*density(k,log2(y)) at n-1/2 in log space.  This keeps
  # very large arguments in range and avoids searching from loose bounds.
  my $e = $n < 2**50 ? 0 : Mlogint($n,2)-49;
  my $m = $e ? Mrshiftint($n,$e) : $n;
  my $l = $e + log((0+"$m") - ($e ? 0 : 0.5))/log(2);
  my $s = $l;
  my($last,$flast,$d);
  for (1 .. 10) {
    $s = 6 if $s < 6;
    $d = _kap_estimate($k,$s);
    my $f = $s-$l + log($d)/log(2);
    last if abs($f) < 1e-14 || (defined $last && $f == $flast);
    my $step = defined $last ? $f * ($s-$last)/($f-$flast) : $f;
    ($last,$flast,$s) = ($s,$f,$s-$step);
  }
  if ($s+$k < 40) {
    my $x = ((0+"$n")-0.5) * 2**$k / $d;
    return Mtoint(int($x)+($x > int($x)));
  }
  # Locate the segment containing n-1/2, then invert it in integers.
  my $shift = int($s)+$k-24;
  my $i = int((1<<24) * 2**($s-int($s)));
  my $t = Msubint(Mlshiftint($n,24),1<<23);
  my $a = _kap_knot($k,$i,$shift);
  my $b = _kap_knot($k,$i+1,$shift);
  if ($t <= $a) {
    if ($i == 1<<24) { $i <<= 1; $shift--; }
    ($a,$b) = (_kap_knot($k,--$i,$shift),$a);
  } elsif ($t > $b) {
    $i++;
    if ($i == 1<<25) { $i >>= 1; $shift++; }
    ($a,$b) = ($b,_kap_knot($k,$i+1,$shift));
  }
  my $r = Mcdivint(Mlshiftint(Msubint($t,$a),$shift),Msubint($b,$a));
  return Maddint(Mlshiftint($i,$shift),$r);
}

sub _interp_linear {
  my($n, $rlo, $rhi, $lo, $hi) = @_;
  #return int( ($n-$rlo) * ($hi-$lo) / ($rhi-$rlo) );
  my $num = Mmulint( Msubint($n,$rlo), Msubint($hi,$lo) );
  my $den = Msubint($rhi, $rlo);
  return Mdivint(Maddint($num,$den>>1), $den);
  #return divint($num, $den);
}
sub _inverse_interpolate {
  my($lo, $hi, $n, $k, $callback) = @_;
  my($mid, $rmid, $rlo, $rhi);

  $rlo = $callback->($k, $lo);
  croak "interp: bad lower bound" if $rlo > $n;
  return $lo if $rlo == $n;   # If lo wasn't small enough, this could be wrong.

  # We have the exact value (rlo) at lo.
  #print "1   $lo  $hi   ",$hi-$lo,"\n";

  $rhi = $callback->($k, $hi) if $hi != 0;

  while ($hi == 0) {
    # Use lo/rlo to make an estimate

    # Make an estimate of where we will end up
    my $estf = ($rlo == 0) ? 1 : Mdivint(Mlshiftint($n,8),$rlo) - 1; # slightly lower
    $estf = 1+(1<<8) if $estf <= (1<<8);
    $estf = (8<<8) if $estf > (8<<8);
    $mid = Mrshiftint(Mmulint($estf,$lo),8);
    # rmid is the exact count at this estimate
    $rmid = $callback->($k, $mid);

    # Either we have a hi value, or we pull in lo and do it again.
    if ($rmid >= $n) { $hi = $mid;  $rhi = $rmid; }
    else             { $lo = $mid;  $rlo = $rmid; }
    #print "2   $lo  $hi   ",$hi-$lo,"\n";
  }
  croak "interp bad initial" unless $rlo <= $n && $rhi >= $n;
  return $lo if $rlo == $n;
  return (($rlo==$n || ($rlo<$n && $rhi>$n)) ? $lo : $hi) if $hi-$lo <= 1;

  # Step 1.  Linear interpolation while it centers.

  $mid = ($n == $rhi)  ?  $hi-1
                       :  Maddint($lo, _interp_linear($n,$rlo,$rhi,$lo,$hi));
  if ($mid == $lo) { $mid++; } elsif ($mid == $hi) { $mid--; }

  while ($rhi > $n && ($hi-$lo) > 1) {
    croak "interp: need 3 unique points" unless $lo < $mid && $mid < $hi;
    #print "I   $lo  $hi   ",$hi-$lo,"\n";
    $rmid = $callback->($k, $mid);
    if ($rmid >= $n) { ($hi,$rhi) = ($mid,$rmid); }
    else             { ($lo,$rlo) = ($mid,$rmid); }
    last if $rhi == $n;

    my $num = Mmulint(Msubint($n,$rmid),Msubint($hi,$lo));
    my $den = Msubint($rhi,$rlo);
    $mid = Maddint($mid, Mdivint($num, $den));
    # Fairly crude way of pulling in opposite side so we bracket.
    if    ($mid <= $lo) { $mid = Maddint($lo, Mdivint(Msubint($hi,$lo),100)); }
    elsif ($mid >= $hi) { $mid = Msubint($hi, Mdivint(Msubint($hi,$lo),100)); }
    if ($mid == $lo) { $mid++; } elsif ($mid == $hi) { $mid--; }
    croak "interp: range error" unless $lo <= $mid && $mid <= $hi;
  }

  return $lo if $rlo == $n;
  return (($rlo==$n || ($rlo<$n && $rhi>$n)) ? $lo : $hi) if $hi-$lo <= 1;

  croak "interp: bad step 1 interpolation" unless $rlo < $n && $rhi == $n;

  # Step 2.   Ridder's method until we're very close.

  croak "interp: Ridder initial assumption error" unless $rlo<$n && $rhi>=$n;
  #print "F   $lo  $hi   ",$hi-$lo,"\n";

  while (($hi-$lo > 8) && ($hi-$lo) > 1) {
    my($x0, $x2, $x1) = ($lo, $hi, Maddint($lo, Msubint($hi,$lo)>>1));
    my($rx1) = $callback->($k, $x1);
    my($fx0, $fx1, $fx2) = (Msubint($rlo,$n), Msubint($rx1,$n), Msubint($rhi,$n)+1);

    # Calculate new point using false position method
    #my $pos = (($x1-$x0) * "$fx1") / sqrt( "$fx1"*"$fx1" - "$fx0"*"$fx2" );
    #my $x3 = $x1 - int($pos+0.5);
    # Rather convoluted so it's all in integer.
    my $num = Mmulint($fx1, Msubint($x1,$x0));
    my $d1  = Mmulsubint($fx1,$fx1,Mmulint($fx0,$fx2));
    my $den = Msqrtint(Mlshiftint($d1,64));
       $num = Mlshiftint($num, 32);
    my $pos = Mdivint(Maddint($num,$den>>1), $den);
    my $x3 = Msubint($x1, $pos);

    # print "    Ridder mid = $x1 - $pos = $x3\n";
    # print " $lo $x1 $x3 $hi\n";

    if ($x3 >= $hi || $x3 <= $lo || $x3 == $x1) {

      # The new point hasn't given us anything.  Just bisect.
      if ($rx1 >= $n) { $hi = $x1; $rhi = $rx1; }
      else            { $lo = $x1; $rlo = $rx1; }

    } else {

      my $rx3 = $callback->($k,$x3);
      if ($rx1 > $rx3) { ($x1,$x3,$rx1,$rx3) = ($x3,$x1,$rx3,$rx1); }
      if    ($rx1 >= $n) {                           $hi = $x1;  $rhi = $rx1; }
      elsif ($rx3 >= $n) { $lo = $x1;  $rlo = $rx1;  $hi = $x3;  $rhi = $rx3; }
      else               { $lo = $x3;  $rlo = $rx3;                           }

    }
    #print "R   $lo  $hi   ",$hi-$lo,"\n";
    croak "interp: Ridder step error" unless $rlo < $n && $rhi >= $n;
  }

  # Step 3.  Binary search.  Invariant:  f(lo) < n, f(hi) >= n

  while ($hi-$lo > 1) {
    $mid = $lo + (($hi-$lo) >> 1);
    $rmid = $callback->($k, $mid);
    if ($rmid < $n) { $lo = $mid; }
    else            { $hi = $mid; }
    #print "B  $lo  $hi   ",$hi-$lo,"\n";
  }
  $hi;
}

sub nth_omega_prime {
  my($k, $n) = @_;
  validate_integer_nonneg($k);
  validate_integer_nonneg($n);
  return undef if $n == 0;
  return Mpn_primorial($k) if $n == 1;
  return undef if $k == 0;  # n==1 already returned

  return Math::Prime::Util::nth_prime_power($n) if $k == 1;

  my $lo = Mpn_primorial($k);
  return $lo if $n == 1;

  return _inverse_interpolate(
    $lo, 0, $n, $k,
    sub { Math::Prime::Util::omega_prime_count($_[0], $_[1]) }
  );
}

sub nth_ramanujan_prime_upper {
  my($n) = @_;
  validate_integer_nonneg($n);
  return undef if $n == 0;
  return (2,11)[$n-1] if $n <= 2;

  if ($n < 50) {
    return Mnth_prime_upper(int(2.6*$n)) if $n <= 20;
    return 33+((310*Mnth_prime_upper(2*$n))>>8);
  }

  my $nth = Mnth_prime_upper(Mmulint($n,3));

  return  115+((727*$nth) >> 10) if $n < 647;

  # TODO: Ideally these would all be adjusted to make smooth transitions.

  my($add,$mul) = $n <      16000 ? ( 271,358)
                : $n <    1200000 ? (9450,350)
                : $n <    7000000 ? (5000,349)
                : $n <   90000000 ? (   0,348)
                : $n < 3100000000 ? (   0,347)
                :                   (   0,346);

  my $ret = Mrshiftint(Mmulint($mul,$nth),9);
  $ret = Maddint($ret,$add) if $add != 0;
  $ret;
}
sub nth_ramanujan_prime_lower {
  my($n) = @_;
  validate_integer_nonneg($n);
  return undef if $n == 0;
  return (2,11)[$n-1] if $n <= 2;
  my $nth = Math::Prime::Util::nth_prime_lower(Mmulint($n,2));
  return Mdivint(Mmulint(275,$nth),256) if $n < 10000;
  return Mdivint(Mmulint(262,$nth),256) if $n < 1e10;
  $nth;
}
# A104272.  At small x, pi(x)-pi(x/2) can overestimate the count
# appreciably, so use the first 64 Ramanujan primes directly.
my @_small_ram = (
  2,11,17,29,41,47,59,67,71,97,101,107,127,149,151,167,
  179,181,227,229,233,239,241,263,269,281,307,311,347,349,367,373,
  401,409,419,431,433,439,461,487,491,503,569,571,587,593,599,601,
  607,641,643,647,653,659,677,719,727,739,751,769,809,821,823,827
);
sub nth_ramanujan_prime_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return undef if $n == 0;
  return $_small_ram[$n-1] if $n <= @_small_ram;
  # In the prime cache range pi(x)-pi(x/2) can hit the same target
  # many times.  Bisect from zero to a power of two so growing the
  # cache preserves the earlier subdivisions of the search interval.
  if ($n <= $#_primes_small) {
    my $hi = Mlshiftint(1,3+Mlogint($_primes_small[-1],2));
    return 1 + _binary_search($n,0,$hi,\&ramanujan_prime_count_approx);
  }
  _invert_prime_estimate($n,'ramanujan');
}
sub ramanujan_prime_count_upper {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (($n < 2) ? 0 : 1) if $n < 11;
  my $lo = Mdivint(prime_count_lower($n),3);
  my $hi = Mrshiftint(prime_count_upper($n));
  1+_binary_search($n, $lo, $hi,
                   sub{Math::Prime::Util::nth_ramanujan_prime_lower(shift)});
}
sub ramanujan_prime_count_lower {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (($n < 2) ? 0 : 1) if $n < 11;
  my $lo = Mdivint(prime_count_lower($n),3);
  my $hi = Mrshiftint(prime_count_upper($n));
  _binary_search($n, $lo, $hi,
                 sub{Math::Prime::Util::nth_ramanujan_prime_upper(shift)});
}
sub ramanujan_prime_count_approx {
  my($n) = @_;
  validate_integer_nonneg($n);
  return 1 + _binary_search($n+1,0,scalar @_small_ram,sub { $_small_ram[$_[0]] })
    if $n <= $_small_ram[-1];
  return Msubint(Math::Prime::Util::prime_count_approx($n),
                 Math::Prime::Util::prime_count_approx(Mrshiftint($n,1)));
}

sub _sum_primes_n {
  my($n) = @_;
  return (0,0,2,5,5)[$n] if $n < 5;
  my $r = Msqrtint($n);
  my $r2 = $r + Mdivint($n, $r+1);
  my(@V,@S);
  for my $k (0 .. $r2) {
    my $v = ($k <= $r) ? $k : Mdivint($n,($r2-$k+1));
    $V[$k] = $v;
    $S[$k] = Maddint(
              Mrshiftint(Mmulint($v, $v-1)),
              $v-1);
  }
  for my $p (2 .. $r) {
    next unless $S[$p] > $S[$p-1];
    my $sp = $S[$p-1];
    my $p2 = Mmulint($p,$p);
    for my $v (reverse @V) {
      last if $v < $p2;
      my($a,$b) = ($v,Mdivint($v,$p));
      $a = $r2 - Mdivint($n,$a) + 1 if $a > $r;
      $b = $r2 - Mdivint($n,$b) + 1 if $b > $r;
      $S[$a] -= Mmulint($p, $S[$b]-$sp);
      #$S[$a] = Msubint($S[$a], Mmulint($p, Msubint($S[$b],$sp)));
    }
  }
  $S[$r2];
}
sub sum_primes {
  my($low,$high) = _parse_range_args("sum_primes",2,@_);
  my $sum = 0;

  return $sum if $high < $low;

  # It's very possible we're here because they've counted too high.  Skip fwd.
  if ($low <= 2 && $high >= 29505444491) {
    ($low, $sum) = (29505444503, tobigint("18446744087046669523"));
  }

  return $sum if $low > $high;

  # Match primes()'s next-prime path for narrow ranges at a large base,
  # avoiding construction of a prime cache to sqrt(high).
  if (Mcmpint($low,1_000_000_000_000) > 0 &&
      Mcmpint(Msubint($high,$low),1000) < 0) {
    my $p = Mnext_prime(Msub1int($low));
    while (Mcmpint($p,$high) <= 0) {
      $sum = Maddint($sum,$p);
      $p = Mnext_prime($p);
    }
    return $sum;
  }

  # Easy, not unreasonable, but seems slower than the windowed sum.
  # return _sum_primes_n($high) if $low <= 2;

  # Performance decision, which to use.
  if ( $high <= ~0 &&
       $high > (MPU_64BIT ? 2000000 : 320000) &&
       ($high-$low) > $high/50 &&
       !getconfig()->{'xs'}) {
    my $hsum = _sum_primes_n($high);
    my $lsum = ($low <= 2) ? 0 : _sum_primes_n($low - 1);
    return $hsum - $lsum;
  }

  # Sum in windows.
  # TODO: consider some skipping forward with small tables.
  my $xssum = (MPU_64BIT && $high < 6e14 && getconfig()->{'xs'});
  my $step = ($xssum && $high > 5e13) ? 1_000_000 : 11_000_000;
  Math::Prime::Util::prime_precalc(Msqrtint($high));
  while ($low <= $high) {
    my $next = Maddint($low, $step) - 1;
    $next = $high if $next > $high;
    $sum = Maddint($sum,
            ($xssum) ? Math::Prime::Util::sum_primes($low,$next)
                     : Mvecsum( @{Mprimes($low,$next)} ));
    last if $next == $high;
    $low = Madd1int($next);
  }
  $sum;
}

sub print_primes {
  my($lo, $hi, $fd) = (2,undef,fileno(STDOUT));
  if    (@_ == 1) { ($hi)         = @_; }
  elsif (@_ == 2) { ($lo,$hi)     = @_; }
  elsif (@_ == 3) { ($lo,$hi,$fd) = @_; }
  else { croak "print_primes: expected (hi), (lo,hi), or (lo,hi,fd)"; }
  validate_integer_nonneg($lo);
  validate_integer_nonneg($hi);
  validate_integer_nonneg($fd);

  open(my $fh, ">>&=", $fd) or croak "print_primes: open fd $fd failed: $!";

  if ($hi >= $lo) {
    my $p1 = $lo;
    while ($p1 <= $hi) {
      my $p2 = $p1 + 15_000_000 - 1;
      $p2 = $hi if $p2 > $hi;
      if ($Math::Prime::Util::_GMPfunc{"sieve_primes"}) {
        print $fh "$_\n" for Math::Prime::Util::GMP::sieve_primes($p1,$p2,0);
      } else {
        print $fh "$_\n" for @{Mprimes($p1,$p2)};
      }
      $p1 = $p2+1;
    }
  }
  close($fh) or croak "print_primes: close fd $fd failed: $!";
}


#############################################################################

sub _mulmod {
  my($x, $y, $n) = @_;
  return (($x * $y) % $n) if ($x|$y) < MPU_HALFWORD;
  #return (($x * $y) % $n) if ($x|$y) < MPU_HALFWORD || $y == 0 || $x < int(~0/$y);
  my $r = 0;
  $x %= $n if $x >= $n;
  $y %= $n if $y >= $n;
  ($x,$y) = ($y,$x) if $x < $y;
  if ($n <= (~0 >> 1)) {
    while ($y > 1) {
      if ($y & 1) { $r += $x;  $r -= $n if $r >= $n; }
      $y >>= 1;
      $x += $x;  $x -= $n if $x >= $n;
    }
    if ($y & 1) { $r += $x;  $r -= $n if $r >= $n; }
  } else {
    while ($y > 1) {
      if ($y & 1) { $r = $n-$r;  $r = ($x >= $r) ? $x-$r : $n-$r+$x; }
      $y >>= 1;
      $x = ($x > ($n - $x))  ?  ($x - $n) + $x  :  $x + $x;
    }
    if ($y & 1) { $r = $n-$r;  $r = ($x >= $r) ? $x-$r : $n-$r+$x; }
  }
  $r;
}
sub _addmod {
  my($x, $y, $n) = @_;
  $x %= $n if $x >= $n;
  $y %= $n if $y >= $n;
  if (($n-$x) <= $y) {
    ($x,$y) = ($y,$x) if $y > $x;
    $x -= $n;
  }
  $x + $y;
}

sub _native_powmod {
  my($n, $power, $m) = @_;
  my $t = 1;
  $n = $n % $m;
  while ($power) {
    $t = ($t * $n) % $m if ($power & 1);
    $power >>= 1;
    $n = ($n * $n) % $m if $power;
  }
  $t;
}

sub _powmod {
  my($n, $power, $m) = @_;
  my $t = 1;

  $n %= $m if $n >= $m;
  if ($m < MPU_HALFWORD) {
    while ($power) {
      $t = ($t * $n) % $m if ($power & 1);
      $power >>= 1;
      $n = ($n * $n) % $m if $power;
    }
  } else {
    while ($power) {
      $t = _mulmod($t, $n, $m) if ($power & 1);
      $power >>= 1;
      $n = _mulmod($n, $n, $m) if $power;
    }
  }
  $t;
}

sub powint {
  my($a, $b) = @_;
  validate_integer($a);
  validate_integer($b);
  croak "powint: exponent must be >= 0" if $b < 0;

  # Special cases for small a and b
  if ($a >= -1 && $a <= 4) {
    return ($b == 0) ? 1 : 0 if $a == 0;
    return 1 if $a == 1;
    return ($b % 2) ? -1 : 1 if $a == -1;
    if ($a == 2) {
      return ($b < MPU_MAXBITS)  ?  1<<$b  :  Mlshiftint(1,$b);
    }
    if ($a == 4) {
      return 1 << (2*$b) if $b < MPU_MAXBITS/2;
      return Mlshiftint(1,2*$b) if $b < 4000000000;
    }
  }

  return 1 if $b == 0;
  return canonicalized_integer($a) if $b == 1;
  if ($b == 2) {
    return int("$a")*int("$a") if abs($a) < MPU_HALFWORD;
    return Mmulint($a,$a);
  }

  return maybetobigint(Math::Prime::Util::GMP::powint($a,$b))
    if $Math::Prime::Util::_GMPfunc{"powint"} && !ref($b);

  if (!ref($a) && !ref($b) && $b < MPU_MAXBITS) {
    if ($b == 3) {
      return int($a*$a*$a) if $a <= 99999 && $a >= -99999;
      return Mmulint(int($a*$a), $a) if $a <= 31622776 && $a >= -31622776;
    } else {
      # Check if inside limit of int on 32-bit
      my $r = $a ** $b;
      return int($r) if $r < 1000000000000000 && $r > -1000000000000000;
      # Try to complete using a single mulint if we can
      $r = $a ** (($b+1)>>1);
      if ($r < 1000000000000000 && $r > -1000000000000000) {
        return Mmulint(int($r), $b&1 ? int($a**($b>>1)) : int($r));
      }
    }
    # Fall through
  }

  return Mmulint(Mmulint($a,$a),$a) if $b == 3;

  my $r = tobigint($a) ** tobigint($b);
  canonicalized_integer($r);
}

sub mulint {
  my($a, $b) = @_;
  validate_integer($a);
  validate_integer($b);
  return 0 if $a == 0 || $b == 0;

  my $r = $a * $b;

  if (!ref($r)) {
    return $r if $r < INTMAX && $r > INTMIN;
    $r = tobigint($a) * $b;
  }
  canonicalized_integer($r);
}
sub addint {
  my($a, $b) = @_;
  validate_integer($a);
  validate_integer($b);

  my $r = $a + $b;

  if (!ref($r)) {
    return $r if $r < INTMAX && $r > INTMIN;
    $r = tobigint($a) + $b;
  }
  canonicalized_integer($r);
}
sub subint {
  my($a, $b) = @_;
  validate_integer($a);
  validate_integer($b);

  my $r = $a - $b;

  if (!ref($r)) {
    return $r if $r < INTMAX && $r > INTMIN;
    $r = tobigint($a) - $b;
  }
  canonicalized_integer($r);
}
sub add1int {
  my($a) = @_;
  validate_integer($a);
  return $a + 1 if !ref($a) && $a < INTMAX;
  my $r = tobigint($a) + 1;
  canonicalize_integers(\$r);
  $r;
}
sub sub1int {
  my($a) = @_;
  validate_integer($a);
  return $a - 1 if !ref($a) && $a > INTMIN;
  my $r = tobigint($a) - 1;
  canonicalized_integer($r);
}

# We could streamline these, but there is little benefit, and in theory
# if we end up here then GMP's muladdint/mulsubint aren't available.

sub muladdint { Maddint(Mmulint($_[0],$_[1]),$_[2]); }
sub mulsubint { Msubint(Mmulint($_[0],$_[1]),$_[2]); }

# For division / modulo, see:
#
# https://www.researchgate.net/publication/234829884_The_Euclidean_definition_of_the_functions_div_and_mod
#
# https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/divmodnote-letter.pdf

sub _tquotient {
  my($a,$b) = @_;
  return canonicalized_integer($a) if $b == 1;

  $a = tobigint($a) if ($a >= SINTMAX || $a <= INTMIN) && !ref($a);
  $b = tobigint($b) if ($b >= SINTMAX || $b <= INTMIN) && !ref($b);
  my($refa,$refb) = (ref($a),ref($b));

  if (!$refa && !$refb) {
    # Both numbers are in signed range, so we can negate them.
    use integer;  # This is >>> SIGNED <<< integer.
    # Signed division is implementation defined in C89.
    return -(-$a /  $b)  if $a < 0 && $b > 0;
    return -( $a / -$b)  if $b < 0 && $a > 0;
    return  (-$a / -$b)  if $a < 0 && $b < 0;
    return  ( $a /  $b);
  }

  my $q;  # set this, turn into int and return at end
  if ($refa eq 'Math::GMPz' || $refb eq 'Math::GMPz') {
    $q = Math::GMPz->new();
    $a = Math::GMPz->new($a) unless $refa eq 'Math::GMPz';
    $b = Math::GMPz->new($b) unless $refb eq 'Math::GMPz';
    Math::GMPz::Rmpz_tdiv_q($q,$a,$b);
  } elsif ($refa eq 'Math::GMP' || $refb eq 'Math::GMP') {
    $a = Math::GMP->new($a) unless $refa eq 'Math::GMP';
    $b = Math::GMP->new($b) unless $refb eq 'Math::GMP';
    # op_div => mpz_div function (obsolete!).  bdiv => tdiv_qr
    ($q) = $a->bdiv($b);
  } elsif ($refa eq 'Math::Pari' || $refb eq 'Math::Pari') {
    $a = Math::Pari->new("$a") unless $refa eq 'Math::Pari';
    $b = Math::Pari->new("$b") unless $refb eq 'Math::Pari';
    $q = Math::Pari::gdivent(abs($a),abs($b));
    $q = Math::Pari::gneg($q) if ($a < 0) != ($b < 0);
  } elsif ($refa || $refb) {
    my($A,$B) = (Math::BigInt->new("$a"), Math::BigInt->new("$b"));
    $A->upgrade(undef);  $B->upgrade(undef);
    $q = abs($A) / abs($B);
    $q = -$q if ($A < 0) != ($B < 0);
    $q = tobigint($q) if defined $_BIGINT && ref($q) ne $_BIGINT;
  } else {
    $q = abs($a) / abs($b);
    $q = -$q if ($a < 0) != ($b < 0);
  }
  $q;
  #return $q <= INTMAX && $q >= INTMIN  ?  _bigint_to_int($q)  :  $q;
}

# Truncated Division
sub tdivrem {
  my($a,$b) = @_;
  validate_integer($a);
  validate_integer($b);
  croak "tdivrem: divide by zero" if $b == 0;
  my($q,$r);
  if (!ref($a) && !ref($b) && $a>=0 && $b>=0 && $a<SINTMAX && $b<SINTMAX) {
    { use integer;  $q = $a / $b; }
    $r = $a - $b * $q;
  } else {
    $q = _tquotient($a, $b);
    $r = $a - $b * $q;
    canonicalize_integers(\$q) if ref($q);
    canonicalize_integers(\$r) if ref($r);
  }
  ($q,$r);
}
# Floored Division
sub _fdivrem {
  my($a,$b) = @_;
  my($q,$r);
  if (!ref($a) && !ref($b) && $a>=0 && $b>=0 && $a<SINTMAX && $b<SINTMAX) {
    use integer; $q = $a / $b;
  } else {
    $q = _tquotient($a, $b);
  }
  $r = $a - $b * $q;
  # qe = qt-I     re = rt+I*d    I = (rt >= 0) ? 0 : (b>0) ? 1 : -1;
  # qf = qt-I     rf = rt+I*d    I = (signum(rt) = -signum(b)) 1 : 0
  if ( ($r < 0 && $b > 0) || ($r > 0 && $b < 0) )
    { $q--; $r += $b; }
  canonicalize_integers(\$q) if ref($q);
  canonicalize_integers(\$r) if ref($r);
  ($q,$r);
}
sub fdivrem {
  my($a,$b) = @_;
  validate_integer($a);
  validate_integer($b);
  croak "fdivrem: divide by zero" if $b == 0;
  _fdivrem($a,$b);
}
# Ceiling Division
sub _cdivrem {
  my($a,$b) = @_;
  my($q,$r);
  if (!ref($a) && !ref($b) && $a>=0 && $b>=0 && $a<SINTMAX && $b<SINTMAX) {
    use integer; $q = $a / $b;
  } else {
    $q = _tquotient($a, $b);
  }
  $r = $a - $b * $q;
  if ($r != 0 && (($a >= 0) == ($b >= 0)))
    { $q++; $r -= $b; }
  canonicalize_integers(\$q) if ref($q);
  canonicalize_integers(\$r) if ref($r);
  ($q,$r);
}
sub cdivrem {
  my($a,$b) = @_;
  validate_integer($a);
  validate_integer($b);
  croak "cdivrem: divide by zero" if $b == 0;
  _cdivrem($a,$b);
}
# Euclidean Division
sub divrem {
  my($a,$b) = @_;
  validate_integer($a);
  validate_integer($b);
  croak "divrem: divide by zero" if $b == 0;
  my($q,$r);
  if (!ref($a) && !ref($b) && $a>=0 && $b>=0 && $a<SINTMAX && $b<SINTMAX) {
    use integer; $q = $a / $b;
  } else {
    $q = _tquotient($a, $b);
  }
  $r = $a - $b * $q;
  if ($r <0) {
    if ($b > 0) { $q--; $r += $b; }
    else        { $q++; $r -= $b; }
  }
  canonicalize_integers(\$q) if ref($q);
  canonicalize_integers(\$r) if ref($r);
  ($q,$r);
}

sub divint {
  my($a,$b) = @_;
  validate_integer($a);
  validate_integer($b);
  croak "divint: divide by zero" if $b == 0;

  if ($b > 0 && $a >= 0) {
    my $q;
    if (!ref($a) && !ref($b) && $a < SINTMAX && $b < SINTMAX) {
      use integer;
      $q = $a / $b;
    } else {
      $q = _tquotient($a, $b);
      $q = _bigint_to_int($q) if ref($q) && $q <= INTMAX;
    }
    return $q;
  }
  (_fdivrem($a,$b))[0];
}
sub modint {
  my($a,$b) = @_;
  validate_integer($a);
  validate_integer($b);
  croak "modint: divide by zero" if $b == 0;

  if (!ref($a) && !ref($b) &&
      $a >= 0 && $b > 0 && $a < SINTMAX && $b < SINTMAX) {
    use integer;
    return $a % $b;
  }
  (_fdivrem($a,$b))[1];
}

sub cdivint {
  my($a,$b) = @_;
  validate_integer($a);
  validate_integer($b);
  croak "cdivint: divide by zero" if $b == 0;

  if ($b > 0 && $a >= 0) {
    my $q;
    if (!ref($a) && !ref($b) && $a < SINTMAX && $b < SINTMAX) {
      use integer;
      $q = $a / $b;
      $q++ if $a != $b*$q;
    } else {
      $q = _tquotient($a, $b);
      $q++ if $a != $b*$q;
      $q = _bigint_to_int($q) if ref($q) && $q <= INTMAX;
    }
    return $q;
  }
  (_cdivrem($a,$b))[0];
}

sub absint {
  my($n) = @_;
  validate_integer_abs($n);
  canonicalized_integer($n);
}
sub negint {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n == 0;  # Prevents possibility of '-0' being returned.
  return canonicalized_integer(-$n) if ref($n);
  return -$n if $n < SINTMAX;
  if ($n > 0) { $n = "-$n"; }
  else        { $n =~ s/^-//; }
  canonicalized_integer($n);
}
sub signint {
  my($n) = @_;
  validate_integer($n);
  # -1,0,1        Native ints, Math::BigInt, Math::GMP, Math::GMPz 0.68+
  # neg,0,pos     Math::GMPz 0.67 and earlier
  # -1 or 4294967295, 0, 1   Math::Pari
  my $r = $n <=> 0;
  $r = -1 if $r == 4294967295 && ref($n) eq 'Math::Pari';
  return $r < 0 ? -1 : $r > 0 ? 1 : 0;
}
sub cmpint {
  my($a, $b) = @_;
  validate_integer($a);
  validate_integer($b);
  my $r = $a <=> $b;
  $r = -1 if $r == 4294967295 && (ref($a) eq 'Math::Pari' || ref($b) eq 'Math::Pari');
  return $r < 0 ? -1 : $r > 0 ? 1 : 0;
}

sub _bit_binary_op {
  my($method, $x, $y) = @_;
  validate_integer_abs($x);
  validate_integer_abs($y);

  if (!ref($x) && !ref($y) && $x <= SINTMAX && $y <= SINTMAX) {
    use integer;
    return $x & $y   if $method eq 'band';
    return $x | $y   if $method eq 'bior';
    return $x ^ $y   if $method eq 'bxor';
    return $x & ~$y;
  }

  my $r = Math::BigInt->new("$x");
  if ($method eq 'bandnot') {
    my $common = $r->copy->band("$y");
    $r->bsub($common);
  } else {
    $r->$method("$y");
  }
  canonicalized_integer($r);
}

sub bitand {
  croak "bitand: expected (x,y)" unless @_ == 2;
  _bit_binary_op('band', @_);
}
sub bitor {
  croak "bitor: expected (x,y)" unless @_ == 2;
  _bit_binary_op('bior', @_);
}
sub bitxor {
  croak "bitxor: expected (x,y)" unless @_ == 2;
  _bit_binary_op('bxor', @_);
}
sub bitandnot {
  croak "bitandnot: expected (x,y)" unless @_ == 2;
  _bit_binary_op('bandnot', @_);
}

sub _bit_position {
  my($name, $type, $k) = @_;
  validate_integer_nonneg($k);
  croak "$name: $type must be between 0 and 4294967295"
    if $k > MAX_BIT_INDEX;
  0+$k;
}

sub bittest {
  croak "bittest: expected (x,k)" unless @_ == 2;
  my($x,$k) = @_;
  validate_integer_abs($x);
  $k = _bit_position('bittest', 'bit index', $k);
  return 0 if $k >= 4 * length("$x");
  return Mis_odd(Mrshiftint($x,$k));
}

sub bitset {
  croak "bitset: expected (x,k)" unless @_ == 2;
  my($x,$k) = @_;
  validate_integer_abs($x);
  $k = _bit_position('bitset', 'bit index', $k);
  if (!ref($x) && $x <= SINTMAX && $k < MPU_MAXBITS-1) {
    use integer;
    return $x | (1 << $k);
  }
  return canonicalized_integer($x)
    if $k < 4 * length("$x") && Mis_odd(Mrshiftint($x,$k));
  Maddint($x, Mlshiftint(1,$k));
}

sub bitclear {
  croak "bitclear: expected (x,k)" unless @_ == 2;
  my($x,$k) = @_;
  validate_integer_abs($x);
  $k = _bit_position('bitclear', 'bit index', $k);
  if (!ref($x) && $x <= SINTMAX) {
    return $x if $k >= MPU_MAXBITS-1;
    use integer;
    return $x & ~(1 << $k);
  }
  return canonicalized_integer($x)
    if $k >= 4 * length("$x") || Mis_even(Mrshiftint($x,$k));
  Msubint($x, Mlshiftint(1,$k));
}

sub bitflip {
  croak "bitflip: expected (x,k)" unless @_ == 2;
  my($x,$k) = @_;
  validate_integer_abs($x);
  $k = _bit_position('bitflip', 'bit index', $k);
  if (!ref($x) && $x <= SINTMAX && $k < MPU_MAXBITS-1) {
    use integer;
    return $x ^ (1 << $k);
  }
  my $mask = Mlshiftint(1,$k);
  ($k < 4 * length("$x") && Mis_odd(Mrshiftint($x,$k)))
    ? Msubint($x,$mask) : Maddint($x,$mask);
}

sub bitnot {
  croak "bitnot: expected (x) or (x,width)" if @_ < 1 || @_ > 2;
  my($x,$width) = @_;
  validate_integer_abs($x);

  if (@_ == 1) {
    return 1 if $x == 0;
    if (!ref($x) && $x <= SINTMAX) {
      use integer;
      my($bits,$v) = (0,$x);
      do { $bits++; $v >>= 1; } while $v;
      my $mask = $bits == MPU_MAXBITS-1
               ? SINTMAX
               : (1 << $bits) - 1;
      return $x ^ $mask;
    }
    $width = Madd1int(Mlogint($x,2));
  } else {
    $width = _bit_position('bitnot', 'width', $width);
    return 0 if $width == 0;
    if (!ref($x) && $x <= SINTMAX && $width <= MPU_MAXBITS-1) {
      use integer;
      my $mask = $width == MPU_MAXBITS-1
               ? SINTMAX
               : (1 << $width) - 1;
      return ($x & $mask) ^ $mask;
    }
  }

  my $mod = Mlshiftint(1,$width);
  Msubint(Msub1int($mod), Mmodint($x,$mod));
}

sub _bitscan {
  my($name, $want, @args) = @_;
  croak "$name: expected (x) or (x,start)"
    if @args < 1 || @args > 2;
  my($x,$start) = @args;
  validate_integer_abs($x);
  $start = @args == 1 ? 0 : _bit_position($name, 'start', $start);

  my $m = $start == 0 ? $x : Mrshiftint($x,$start);
  return undef if $want && $m == 0;  ## no critic qw(ProhibitExplicitReturnUndef)
  my $skip = Mvaluation($want ? $m : Madd1int($m), 2);
  return undef if $skip > MAX_BIT_INDEX-$start;  ## no critic qw(ProhibitExplicitReturnUndef)
  $start + $skip;
}

sub bitscan0 { _bitscan('bitscan0', 0, @_); }
sub bitscan1 { _bitscan('bitscan1', 1, @_); }

sub lshiftint {
  croak "lshiftint: expected (n) or (n,k)" if @_ != 1 && @_ != 2;
  my($n,$k) = @_;
  validate_integer($n);
  if (@_ == 1) { $k = 1; } else { validate_integer($k); }

  return rshiftint($n, Mnegint($k)) if $k < 0;
  return Mnegint(lshiftint(Mnegint($n),$k)) if $n < 0;

  if (!ref($n)) {
    return $n << $k if $n < INTMAX && $k < MPU_MAXBITS && $n == ($n<<$k)>>$k;
    $n = tobigint($n);
  }
  $n = $n << $k;
  canonicalized_integer($n);

  #my $k2 = (!defined $k) ? 2 : ($k < MPU_MAXBITS) ? (1<<$k) : Mpowint(2,$k);
  #Mmulint($n, $k2);
}
sub rshiftint {
  croak "rshiftint: expected (n) or (n,k)" if @_ != 1 && @_ != 2;
  my($n,$k) = @_;
  validate_integer($n);
  if (@_ == 1) { $k = 1; } else { validate_integer($k); }

  return lshiftint($n, Mnegint($k)) if $k < 0;
  return Mnegint(rshiftint(Mnegint($n),$k)) if $n < 0;

  if (!ref($n)) {
    # Pre 5.24.0, large right shifts were undefined.
    return $k < MPU_MAXBITS ? $n >> $k : 0  if $n < INTMAX;
    $n = tobigint($n);
  }
  $n = $n >> $k;
  canonicalized_integer($n);

  #my $k2 = (!defined $k) ? 2 : ($k < MPU_MAXBITS) ? (1<<$k) : Mpowint(2,$k);
  #(Mtdivrem($n, $k2))[0];
}

sub rashiftint {
  croak "rashiftint: expected (n) or (n,k)" if @_ != 1 && @_ != 2;
  my($n,$k) = @_;
  validate_integer($n);
  if (@_ == 1) { $k = 1; } else { validate_integer($k); }
  return lshiftint($n, Mnegint($k)) if $k < 0;
  my $k2 = $k < MPU_MAXBITS ? (1<<$k) : Mpowint(2,$k);
  Mdivint($n, $k2);
}

sub powersum {
  my($n, $k) = @_;
  validate_integer_nonneg($n);
  validate_integer_nonneg($k);
  croak "powersum: k must fit in a UV" if $k > INTMAX;

  return canonicalized_integer($n) if $n <= 1 || $k == 0;

  return Mdivint(Mvecprod($n, Madd1int($n), Madd1int(Mmulint($n,2))),6) if $k==2;
  return Mdivint(Mvecprod(
                          $n, Madd1int($n), Madd1int(Mmulint($n,2)),
                          Mvecsum( Mmulint(3,Mpowint($n,2)), Mmulint(3,$n), -1 )
                         ),30) if $k==4;

  my $a = Mrshiftint(Mmulint($n,Madd1int($n)));
  return $a if $k == 1;
  return Mmulint($a,$a) if $k == 3;
  return Mdivint(Mmulsubint(4,Mpowint($a,3),Mmulint($a,$a)), 3) if $k == 5;

  my @v;
  if ($k < $n) {
    my $np1 = Madd1int($n);
    for my $j (1..$k) {
      my $F = Mfactorial($j);
      my $B = Mbinomial($np1,$j+1);
      my $S = Mstirling($k,$j,2);
      push @v, Mvecprod($F,$B,$S);
    }
  } else {
    croak "powersum: n too large for direct summation" if $n > 10000;
    @v = map { Mpowint($_,$k) } 1..$n;
  }
  Mvecsum(@v);
}

# Make sure to work around RT71548, Math::BigInt::Lite,
# and use correct lcm semantics.
sub gcd {
  my $REF = undef;
  for my $n (@_) {
    my $refn = ref($n);
    if ($refn) { $REF = $refn; last; }
  }

  # Try all-native if all inputs are native ints.
  if (!$REF) {
    my($x,$y) = (shift || 0, 0);
    $x = -$x if $x < 0;
    while (@_) {
      $y = shift;
      while ($y) {  ($x,$y) = ($y, $x % $y);  }
      $x = -$x if $x < 0;
    }
    return $x;
  }

  my @N = map { ref($_) eq $REF ? $_ : $REF->new("$_") } @_;
  my $gcd;

  if ($REF eq 'Math::BigInt') {
    $gcd = Math::BigInt::bgcd(@N);
  } elsif ($REF eq 'Math::GMPz') {
    $gcd = Math::GMPz->new(shift(@N));
    Math::GMPz::Rmpz_gcd($gcd,$gcd,$_) for @N;
  } elsif ($REF eq 'Math::GMP') {
    $gcd = Math::GMP->new(shift(@N));
    $gcd = Math::GMP::gcd($gcd,$_) for @N;
  } else {
    $gcd = Math::BigInt::bgcd(map { Math::BigInt->new("$_") } @N);
  }
  canonicalized_integer($gcd);
}
sub lcm {
  my(@v) = @_;
  return 1 unless @v > 0;
  my $lcm;
  for my $y (@v) {
    validate_integer($y);
    if ($y <= 0) { return 0 if $y == 0;  $y = Mabsint($y); }
    $lcm = defined $lcm ? Mmulint($lcm, Mdivint($y, Mgcd($lcm,$y))) : $y;
  }
  canonicalized_integer($lcm);
}
sub gcdext {
  my($x,$y) = @_;
  validate_integer($x);
  validate_integer($y);
  if ($x == 0) { return (0, (-1,0,1)[($y>=0)+($y>0)], Mabsint($y)); }
  if ($y == 0) { return ((-1,0,1)[($x>=0)+($x>0)], 0, Mabsint($x)); }

  my($a,$b,$g,$u,$v,$w);
  if (abs($x) < (~0>>1) && abs($y) < (~0>>1)) {
    $x = _bigint_to_int($x) if ref($x);
    $y = _bigint_to_int($y) if ref($y);
    ($a,$b,$g,$u,$v,$w) = (1,0,$x,0,1,$y);
    while ($w != 0) {
      my $r = $g % $w;
      my $q = int(($g-$r)/$w);
      ($a,$b,$g,$u,$v,$w) = ($u,$v,$w,$a-$q*$u,$b-$q*$v,$r);
    }
  } else {
    ($a,$b,$g,$u,$v,$w) = (1,0,$x,0,1,$y);
    while ($w != 0) {
      my($q,$r) = Mdivrem($g,$w);
      ($a,$b,$g,$u,$v,$w) = ($u, $v, $w,
                             Msubint($a,Mmulint($q,$u)),
                             Msubint($b,Mmulint($q,$v)), $r);
    }
  }
  if ($g < 0) { ($a,$b,$g) = (-$a,-$b,-$g); }
  return ($a,$b,$g);
}

sub chinese2 {
  return (0,0) unless scalar @_;
  my($lcm, $sum);

  # Validate, copy, and do abs on the inputs.
  my @items;
  foreach my $aref (@_) {
    croak "chinese arguments are two-element array references"
      unless _is_aref($aref) && scalar @$aref == 2;
    my($a,$n) = @$aref;
    validate_integer($a);
    validate_integer($n);
    return (undef,undef) if $n == 0;
    $n = Mabsint($n);
    $a = Mmodint($a,$n);
    push @items, [$a,$n];
  }
  return @{$items[0]} if scalar @items == 1;
  @items = sort { $b->[1] <=> $a->[1] } @items;

  ($sum, $lcm) = @{shift @items};

  foreach my $aref (@items) {
    my($ai, $ni) = @$aref;
    # gcdext
    my($u,$v,$g,$s,$t,$w) = (1,0,$lcm,0,1,$ni);
    while ($w != 0) {
      my($q,$r) = Mdivrem($g,$w);
      ($u,$v,$g,$s,$t,$w) = ($s, $t, $w,
                             Msubint($u,Mmulint($q,$s)),
                             Msubint($v,Mmulint($q,$t)), $r);
    }
    #($u,$v,$g) = (-$u,-$v,-$g)  if $g < 0;
    ($u,$v,$g) = map { Mnegint($_) } ($u,$v,$g)  if $g < 0;
    return (undef,undef) if $g != 1 && ($sum % $g) != ($ai % $g); # Not co-prime
    $s = Mnegint($s) if "$s" < 0;
    $t = Mnegint($t) if "$t" < 0;
    $lcm = Mmulint($lcm, $s);
    $u = Maddint($u, $lcm) if "$u" < 0;
    $v = Maddint($v, $lcm) if "$v" < 0;
    my $vs = Mmulmod($v,$s,$lcm);
    my $ut = Mmulmod($u,$t,$lcm);
    my $m1 = Mmulmod($sum,$vs,$lcm);
    my $m2 = Mmulmod($ut,$ai,$lcm);
    $sum = Maddmod($m1, $m2, $lcm);
  }
  ($sum,$lcm);
}

sub chinese {
  (chinese2(@_))[0];
}

sub _from_128 {
  my($hi, $lo) = @_;
  return 0 unless defined $hi && defined $lo;
  Maddint(Mlshiftint($hi,MPU_MAXBITS), $lo);
}

sub vecsum {
  return 0 if @_ == 0;
  return canonicalized_integer($_[0]) if @_ == 1;

  my $sum = 0;
  foreach my $v (@_) {
    $sum += $v;
    if ($sum > (INTMAX-513) || $sum < (INTMIN+513)) {
      # Sum again from the start using bigint sum
      $sum = tobigint(0);
      if (ref($sum) eq 'Math::Pari') { $sum += "$_" for @_; }
      else                           { $sum += $_   for @_; }
      return canonicalized_integer($sum);
    }
  }
  $sum;
}

sub vecprefixsum {
  my @v = (@_ == 1 && _is_aref($_[0])) ? @{$_[0]} : @_;
  return wantarray ? () : 0 unless @v;
  if (@v == 1) {
    validate_integer($v[0]);
    return wantarray ? canonicalized_integer($v[0]) : 1;
  }

  my @psum;
  my $sum = 0;
  my $need_post = 0;

  foreach my $v (@v) {
    validate_integer($v);
    if (!ref $sum && ($sum+$v > (INTMAX-513) || $sum+$v < (INTMIN+513))) {
      $sum = tobigint($sum);
      $need_post = 1;
    }
    push @psum, $sum += $v;
  }
  canonicalize_integers(\@psum) if $need_post;
  wantarray ? @psum : scalar(@psum);
}

sub _product_mulint {
  my($a, $b, $r) = @_;
  return $r->[$a] if $b <= $a;
  return Mmulint($r->[$a], $r->[$b]) if $b == $a+1;
  return Mmulint(Mmulint($r->[$a], $r->[$a+1]), $r->[$a+2]) if $b == $a+2;
  my $c = $a + (($b-$a+1)>>1);
  Mmulint( _product_mulint($a, $c-1, $r),  _product_mulint($c, $b, $r) );
}
sub _product_mult {
  my($a, $b, $r) = @_;
  return $r->[$a] if $b <= $a;
  return $r->[$a] * $r->[$a+1] if $b == $a+1;
  return $r->[$a] * $r->[$a+1] * $r->[$a+2] if $b == $a+2;
  my $c = $a + (($b-$a+1)>>1);
  _product_mult($a, $c-1, $r) * _product_mult($c, $b, $r);
}

sub vecprod {
  return 1 unless @_;
  return canonicalized_integer($_[0]) if @_ == 1;

  # Try native for non-negative/non-zero inputs
  if ($_[0] > 0 && $_[0] <= INTMAX && $_[1] > 0 && $_[1] <= INTMAX) {
    my $prod = shift @_;
    $prod *= shift @_
      while @_ && $_[0] > 0 && $_[0] <= INTMAX && int(INTMAX/$prod) > $_[0];
    return $prod if @_ == 0;
    unshift @_, $prod if $prod > 1;
  }

  return mulint($_[0], $_[1]) if @_ == 2;

  # Product tree
  # my $prod = _product_mulint(0, $#_, \@_);
  my $prod = _product_mult(0, $#_, [map { tobigint($_) } @_]);
  canonicalized_integer($prod);
}

sub vecmin {
  return unless @_;
  my $min = shift;
  for (@_) { $min = $_ if $_ < $min; }
  canonicalized_integer($min);
}
sub vecmax {
  return unless @_;
  my $max = shift;
  for (@_) { $max = $_ if $_ > $max; }
  canonicalized_integer($max);
}

sub vecextract {
  my($aref, $mask) = @_;
  croak "vecextract first argument must be an array reference"
    unless _is_aref($aref);

  if (_is_aref($mask)) {
    validate_integer($_) for @$mask;
    return @$aref[@$mask];
  }
  validate_integer_nonneg($mask);

  # This is concise but very slow.
  # map { $aref->[$_] }  grep { $mask & (1 << $_) }  0 .. $#$aref;

  my($i, @v) = (0);
  while ($mask) {
    push @v, $i if $mask & 1;
    $mask >>= 1;
    $i++;
  }
  @$aref[@v];
}

sub vecequal {
  _vecequal($_[0], $_[1], undef);
}

sub _vecequal {
  my($aref, $bref, $path) = @_;
  croak "vecequal element not scalar or array reference"
    unless _is_aref($aref) && _is_aref($bref);
  my($aaddr, $baddr) = (refaddr($aref), refaddr($bref));
  for (my $p = $path; defined $p; $p = $p->[2]) {
    return 1 if $p->[0] == $aaddr && $p->[1] == $baddr;
  }
  my $current = [$aaddr, $baddr, $path];
  return 0 unless $#$aref == $#$bref;
  my $i = 0;
  for my $av (@$aref) {
    my $bv = $bref->[$i++];
    next if !defined $av && !defined $bv;
    return 0 if !defined $av || !defined $bv;
    if (ref($av) || ref($bv)) {
      my $av_is_array = _is_aref($av);
      my $bv_is_array = _is_aref($bv);
      if ($av_is_array || $bv_is_array) {
        # arrayref + arrayref: recurse
        if ($av_is_array && $bv_is_array) {
          next if _vecequal($av, $bv, $current);
          return 0;
        }
        # arrayref + scalar: return 0
        return 0 if !ref($av) || !ref($bv);
        # arrayref + other: croak
        croak "vecequal element not scalar or array reference";
      }
      # Known Perl reference types that we can't compare.
      croak "vecequal element not scalar or array reference"
        if ref($av) =~ /^(HASH|CODE|FORMAT|IO|REGEXP|SCALAR|REF|GLOB|LVALUE)$/i
        || ref($bv) =~ /^(HASH|CODE|FORMAT|IO|REGEXP|SCALAR|REF|GLOB|LVALUE)$/i;
    }
    # About 7x faster if we skip the validates.
    # validate_integer($av);
    # validate_integer($bv);
    return 0 unless "$av" eq "$bv";
  }
  1;
}

sub vecmex {
  my(@v) = @_;
  my $items = scalar(@v);
  my @seen;
  for my $v (@v) {
    validate_integer_nonneg($v);
    $seen[$v] = 0 if $v < $items;
  }
  for (0 .. $items-1) {
    return $_ unless defined $seen[$_];
  }
  return $items;
}

sub vecpmex {
  my(@v) = @_;
  my $items = scalar(@v);
  my @seen;
  for my $v (@v) {
    validate_integer_positive($v);
    $seen[$v] = 0 if $v <= $items;
  }
  for (1 .. $items) {
    return $_ unless defined $seen[$_];
  }
  return $items+1;
}

sub sumdigits {
  my($n, $base) = _parse_base_args("sumdigits", 36, @_);
  croak "Parameter must be defined" if !defined $n;
  # If base wasn't given, check prefix on n
  if (@_ == 1) {
    if    ($n =~ s/^0b//) { $base = 2; }
    elsif ($n =~ s/^0x//) { $base = 16; }
  }

  my $sum = 0;
  if ($base == 10) {
    $n =~ tr/0123456789//cd;
    $sum += $_ for (split(//,$n));
  } else {
    my $cmap = substr("0123456789abcdefghijklmnopqrstuvwxyz",0,$base);
    for my $c (split(//,lc($n))) {
      my $p = index($cmap,$c);
      $sum += $p if $p > 0;
    }
  }
  $sum;
}

sub reverse_digits {
  my($n, $base) = _parse_base_args("reverse_digits", 0, @_);
  validate_integer_abs($n);
  return Mtoint(scalar reverse "$n") if $base == 10;
  Mfromdigits([reverse Mtodigits($n, $base)], $base);
}

sub digital_root {
  my($n, $base) = _parse_base_args("digital_root", 0, @_);
  validate_integer_nonneg($n);
  return 0 if $n == 0;
  1 + Mmodint($n-1,$base-1);
}
sub mult_digital_root {
  my($n, $base) = _parse_base_args("mult_digital_root", 0, @_);
  validate_integer_nonneg($n);
  my $dr = $n;
  $dr = Mvecprod(Mtodigits($dr,$base))  while $dr >= $base;
  canonicalized_integer($dr);
}

sub is_happy {
  croak "is_happy: expected (n), (n,base), or (n,base,k)" if @_ < 1 || @_ > 3;
  my $k = 2;
  if (@_ == 3) {
    $k = pop;
    validate_integer_nonneg($k);
    croak "is_happy: invalid exponent $k" if $k > 10;
  }
  my($n, $base) = _parse_base_args("is_happy", 36, @_);
  validate_integer_nonneg($n);

  my $h = 1;

  if ($base == 10 && $k == 2) {  # defaults
    while ($n > 1 && $n != 4) {
      $n = Mvecsum( map { $_*$_ } split(//,$n) );
      $h++;
    }
    return ($n == 1) ? $h : 0;
  }

  my %seen;
  while ($n > 1 && !exists $seen{$n}) {
    $seen{$n} = undef;
    my @d;
    if ($base == 10) {
      @d = map { Mpowint($_,$k) } split(//,$n);
    } else {
      while ($n >= 1) {
        my $rem = $n % $base;
        push @d, ($k <= 6) ? int($rem ** $k) : Mpowint($rem,$k);
        $n = Mdivint($n-$rem,$base);    # Always an exact division
      }
    }
    $n = Mvecsum(@d);
    $h++;
  }
  return ($n == 1) ? $h : 0;
}



# Tonelli-Shanks
sub _sqrtmod_prime {
  my($a, $p) = @_;
  my($x, $q, $e, $t, $z, $r, $m, $b);
  my $Q = Msub1int($p);

  if (($p % 4) == 3) {
    $r = Mpowmod($a, Mrshiftint(Madd1int($p),2), $p);
    return undef unless Mmulmod($r,$r,$p) == $a;
    return $r;
  }
  if (($p % 8) == 5) {
    $m = Maddmod($a,$a,$p);
    $t = Mpowmod($m, Mrshiftint(Msubint($p,5),3), $p);
    $z = Mmulmod($m, Mmulmod($t,$t,$p), $p);
    $r = Mmulmod($t, Mmulmod($a, Msubmod($z,1,$p), $p), $p);
    return undef unless Mmulmod($r,$r,$p) == $a;
    return $r;
  }

  # Verify Euler's criterion for odd p
  return undef if $p != 2 && Mpowmod($a, Mrshiftint($Q), $p) != 1;

  # Cohen Algorithm 1.5.1.  Tonelli-Shanks.
  $e = Mvaluation($Q, 2);
  $q = Mdivint($Q, Mpowint(2,$e));
  $t = 3;
  while (Mkronecker($t,$p) != -1) {
    $t += 2;
    return undef if $t == 201 && !Mis_prime($p);
  }
  $z = Mpowmod($t, $q, $p);
  $b = Mpowmod($a, $q, $p);
  $r = $e;
  $q = ($q+1) >> 1;
  $x = Mpowmod($a, $q, $p);
  while ($b != 1) {
    $t = $b;
    for ($m = 0;  $m < $r && $t != 1;  $m++) {
      $t = Mmulmod($t, $t, $p);
    }
    $t = Mpowmod($z, Mlshiftint(1, $r-$m-1), $p);
    $x = Mmulmod($x, $t, $p);
    $z = Mmulmod($t, $t, $p);
    $b = Mmulmod($b, $z, $p);
    $r = $m;
  }
  # Expected to always be true.
  return undef unless Mmulmod($x,$x,$p) == $a;
  return $x;
}

sub _sqrtmod_prime_power {
  my($a,$p,$e) = @_;
  my($r,$s);

  if ($e == 1) {
    $a %= $p if $a >= $p;
    return $a if $p == 2 || $a == 0;
    $r = _sqrtmod_prime($a,$p);
    return (defined $r && (Mmulmod($r,$r,$p) == $a) ? $r : undef);
  }

  my $n = Mpowint($p,$e);
  my $pk = Mmulint($p,$p);

  return 0 if ($a % $n) == 0;

  if (($a % $pk) == 0) {
    my $apk = Mdivint($a, $pk);
    $s = _sqrtmod_prime_power($apk, $p, $e-2);
    return undef unless defined $s;
    return Mmulint($s,$p);
  }

  return undef if ($a % $p) == 0;

  my $ered = ($p > 2 || $e < 5)  ?  ($e+1) >> 1  :  ($e+3) >> 1;
  $s = _sqrtmod_prime_power($a,$p,$ered);
  return undef unless defined $s;

  my $np  = ($p == 2)  ?  Mmulint($n,$p)  :  $n;
  my $t1  = Msubmod($a, Mmulmod($s,$s,$np), $np);
  my $t2  = Maddmod($s, $s, $np);
  my $gcd = Mgcd($t1, $t2);
  $r = Maddmod($s, Mdivmod(Mdivint($t1,$gcd),Mdivint($t2,$gcd),$n), $n);
  return ((Mmulmod($r,$r,$n) == ($a % $n)) ? $r : undef);
}

sub _sqrtmod_composite {
  my($a,$n) = @_;

  return undef if $n <= 0;
  $a %= $n if $a >= $n;
  return $a if $n <= 2 || $a <= 1;
  return Msqrtint($a) if _is_perfect_square($a);

  my $N = 1;
  my $r = 0;
  foreach my $F (Mfactor_exp($n)) {
    my($f,$e) = @$F;
    my $fe = Mpowint($f, $e);
    my $s = _sqrtmod_prime_power($a, $f, $e);
    return undef unless defined $s;
    my $inv = Minvmod($N, $fe);
    my $t = Mmulmod($inv, Msubmod($s % $fe, $r % $fe, $fe), $fe);
    $r = Mmuladdmod($N, $t, $r, $n);
    $N = Mmulint($N, $fe);
  }
  #croak "Bad _sqrtmod_composite root $a,$n" unless Mmulmod($r,$r,$n) == $a;
  $r;
}

sub sqrtmod {
  my($a,$n) = @_;
  validate_integer($a);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;
  #return Mmodint(Msqrtint($a),$n) if _is_perfect_square($a);
  $a = Mmodint($a,$n);
  return $a if $a <= 1;

  my $r = Mis_prime($n) ? _sqrtmod_prime($a,$n) : _sqrtmod_composite($a,$n);
  if (defined $r) {
    $r = $n-$r if $n-$r < $r;
    $r = _bigint_to_int($r) if ref($r) && $r <= INTMAX;
  }
  #croak "Bad _sqrtmod_composite root $a,$n" unless Mmulmod($r,$r,$n) == $a;
  $r;
}




# helper function for allsqrtmod() - return list of all square roots of
# a (mod p^k), assuming a integer, p prime, k positive integer.
sub _allsqrtmodpk {
  my($a,$p,$k) = @_;
  my $pk = Mpowint($p,$k);
  unless ($a % $p) {
    unless ($a % ($pk)) {
      # if p^k divides a, we need the square roots of zero, satisfied by
      # ip^j with 0 <= i < p^{floor(k/2)}, j = p^{ceil(k/2)}
      my $low = Mpowint($p,$k >> 1);
      my $high = ($k % 2)  ?  Mmulint($low, $p)  :  $low;
      return map Mmulint($high, $_), 0 .. $low - 1;
    }
    # p divides a, p^2 does not
    my $a2 = Mdivint($a,$p);
    return () if $a2 % $p;
    my $pj = Mdivint($pk, $p);
    return map {
      my $qp = Mmulint($_,$p);
      map Mmuladdint($_, $pj, $qp), 0 .. $p - 1;
    } _allsqrtmodpk(Mdivint($a2,$p), $p, $k - 2);
  }
  my $q = _sqrtmod_prime_power($a,$p,$k);
  return () unless defined $q;
  return ($q, $pk - $q) if $p != 2;
  return ($q) if $k == 1;
  return ($q, $pk - $q) if $k == 2;
  my $pj = Mdivint($pk,$p);
  my $q2 = Mmulmod($q, Msub1int($pj), $pk);
  return ($q, $pk - $q, $q2, $pk - $q2);
}

# helper function for allsqrtmod() - return list of all square roots of
# a (mod p^k), assuming a integer, n positive integer > 1, f arrayref
# of [ p, k ] pairs representing factorization of n. Destroys f.
sub _allsqrtmodfact {
  my($a,$n,$f) = @_;
  my($p,$k) = @{ shift @$f };
  my @q = _allsqrtmodpk($a, $p, $k);
  return @q unless @$f;
  my $pk = Mpowint($p, $k);
  my $n2 = Mdivint($n, $pk);
  return map {
    my $q2 = $_;
    map Mchinese([ $q2, $n2 ], [ $_, $pk ]), @q;
  } _allsqrtmodfact($a, $n2, $f);
}

sub allsqrtmod {
  my($A,$n) = @_;
  validate_integer($A);
  validate_integer_abs($n);
  return wantarray ? ()  : 0 if $n == 0;
  return wantarray ? (0) : 1 if $n == 1;
  $A = Mmodint($A,$n);
  my @R = Mis_prime($n) ? _allsqrtmodpk($A,$n,1)
                        : _allsqrtmodfact($A, $n, [Mfactor_exp($n)]);
  Mvecsort(@R);
}


###############################################################################
#       Tonelli-Shanks kth roots
###############################################################################

# Algorithm 3.3, step 2 "Find generator"
sub _find_ts_generator {
  my ($a, $k, $p) = @_;
  # Assume:  k > 2,  1 < a < p,  p > 2,  k prime,  p prime

  my($e,$r) = (0, $p-1);
  while (!($r % $k)) {
    $r = Mdivint($r,$k);
    $e++;
  }
  my $ke1 = Mpowint($k, $e-1);
  my($x,$m,$y) = (2,1);
  while ($m == 1) {
    $y = Mpowmod($x, $r, $p);
    $m = Mpowmod($y, $ke1, $p) if $y != 1;
    croak "bad T-S input" if $x >= $p;
    $x++;
  }
  ($y, $m);
}

sub _ts_rootmod {
  my($a, $k, $p, $y, $m) = @_;

  my($e,$r) = (0, $p-1);
  while (!($r % $k)) {
    $r = Mdivint($r,$k);
    $e++;
  }
  # p-1 = r * k^e
  my $x = Mpowmod($a, Minvmod($k % $r, $r), $p);
  my $A = ($a == 0) ? 0 : Mmulmod(Mpowmod($x,$k,$p), Minvmod($a,$p), $p);

  ($y,$m) = _find_ts_generator($a,$k,$p) if $y == 0 && $A != 1;

  while ($A != 1) {
    my ($l,$T,$z) = (1,$A);
    while ($T != 1) {
      return 0 if $l >= $e;
      $z = $T;
      $T = Mpowmod($T, $k, $p);
      $l++;
    }
    # We want a znlog that takes gorder as well (k=znorder(m,p))
    my $kz = _negmod(znlog($z, $m, $p), $k);
    $m = Mpowmod($m, $kz, $p);
    $T = Mpowmod($y, Mmulint($kz,Mpowint($k,$e-$l)), $p);
    # In the loop we always end with l < e, so e always gets smaller
    $e = $l-1;
    $x = Mmulmod($x, $T, $p);
    $y = Mpowmod($T, $k, $p);
    return 0 if $y <= 1;  # In theory this will never be hit.
    $A = Mmulmod($A, $y, $p);
  }
  $x;
}

sub _compute_generator {
  # uncoverable subroutine
  my($l, $e, $r, $p) = @_;
  my($m, $lem1, $y) = (1, Mpowint($l, $e-1));
  for (my $x = 2; $m == 1; $x++) {
    $y = Mpowmod($x, $r, $p);
    next if $y == 1;
    $m = Mpowmod($y, $lem1, $p);
  }
  $y;
}

sub _rootmod_prime_splitk {
  my($a, $k, $p, $refzeta) = @_;

  $$refzeta = 1 if defined $refzeta;
  $a = Mmodint($a, $p) if $a >= $p;
  return $a if $a == 0 || ($a == 1 && !defined $refzeta);
  my $p1 = Msub1int($p);

  if ($k == 2) {
    my $r = _sqrtmod_prime($a,$p);
    $$refzeta = (defined $r) ? $p1 : 0     if defined $refzeta;
    return $r;
  }

  # See Algorithm 2.1 of van de Woestijne (2006), or Lindhurst (1997).
  # The latter's proposition 7 generalizes to composite p.

  my $g = Mgcd($k, $p1);
  my $r = $a;

  if ($g != 1) {
    foreach my $fac (Mfactor_exp($g)) {
      my($F,$E) = @$fac;
      last if $r == 0;
      # uncoverable branch true
      if (defined $refzeta) {
        my $V   = Mvaluation($p1, $F);
        my $REM = Mdivint($p1, Mpowint($F,$V));
        my $Y   = _compute_generator($F, $V, $REM, $p);
        $$refzeta = Mmulmod($$refzeta, Mpowmod($Y, Mpowint($F, $V-$E), $p), $p);
      }
      my ($y,$m) = _find_ts_generator($r, $F, $p);
      while ($E-- > 0) {
        $r = _ts_rootmod($r, $F, $p,  $y, $m);
      }
    }
  }
  if ($g != $k) {
    my($kg, $pg) = (Mdivint($k,$g), Mdivint($p1,$g));
    $r = Mpowmod($r, Minvmod($kg % $pg, $pg), $p);
  }
  return $r if Mpowmod($r, $k, $p) == $a;
  $$refzeta = 0 if defined $refzeta;
  undef;
}

sub _rootmod_composite1 {
  my($a,$k,$n) = @_;
  my $r;

  croak "_rootmod_composite1 bad parameters" if $a < 1 || $k < 2 || $n < 2;

  if (Mis_power($a, $k, \$r)) {
    return $r;
  }

  if (Mis_prime($n)) {
    return _rootmod_prime_splitk($a,$k,$n,undef);
  }

  # We should do this iteratively using cprod
  my @rootmap;
  foreach my $fac (Mfactor_exp($n)) {
    my($F,$E) = @$fac;
    my $FE = Mpowint($F,$E);
    my $A = $a % $FE;
    if ($E == 1) {
      $r = _rootmod_prime_splitk($A,$k,$F,undef)
    } else {
      # TODO: Fix this.  We should do this directly.
      $r = (allrootmod($A, $k, $FE))[0];
    }
    return undef unless defined $r && Mpowmod($r, $k, $FE) == $A;
    push @rootmap, [ $r, $FE ];
  }
  $r = Mchinese(@rootmap) if @rootmap > 1;

  #return (defined $r && Mpowmod($r, $k, $n) == ($a % $n))  ?  $r  :  undef;
  croak "Bad _rootmod_composite1 root $a,$k,$n" unless defined $r && Mpowmod($r,$k,$n) == ($a % $n);
  $r;
}

###############################################################################
#       Tonelli-Shanks kth roots  alternate version
###############################################################################

sub _ts_prime {
  my($a, $k, $p, $refzeta) = @_;

  my($e,$r) = (0, $p-1);
  while (!($r % $k)) {
    $r = Mdivint($r,$k);
    $e++;
  }
  my $ke = Mdivint($p-1, $r);

  my $x = Mpowmod($a, Minvmod($k % $r, $r), $p);
  my $B = Mmulmod(Mpowmod($x, $k, $p), Minvmod($a, $p), $p);

  my($T,$y,$t,$A) = (2,1);
  while ($y == 1) {
    $t = Mpowmod($T, $r, $p);
    $y = Mpowmod($t, Mdivint($ke,$k), $p);
    $T++;
  }
  while ($ke != $k) {
    $ke = Mdivint($ke, $k);
    $T = $t;
    $t = Mpowmod($t, $k, $p);
    $A = Mpowmod($B, Mdivint($ke,$k), $p);
    while ($A != 1) {
      $x = Mmulmod($x, $T, $p);
      $B = Mmulmod($B, $t, $p);
      $A = Mmulmod($A, $y, $p);
    }
  }
  $$refzeta = $t if defined $refzeta;
  $x;
}

sub _rootmod_prime {
  # uncoverable subroutine
  my($a, $k, $p) = @_;

  # p must be a prime, k must be a prime.  Otherwise UNDEFINED.
  $a %= $p if $a >= $p;

  return $a if $p == 2 || $a == 0;
  return _sqrtmod_prime($a, $p) if $k == 2;

  # If co-prime, there is exactly one root.
  my $g = Mgcd($k, $p-1);
  return Mpowmod($a, Minvmod($k % ($p-1), $p-1), $p)  if $g == 1;
  # Check generalized Euler's criterion
  return undef if Mpowmod($a, Mdivint($p-1, $g), $p) != 1;

  _ts_prime($a, $k, $p);
}

sub _rootmod_prime_power {
  # uncoverable subroutine
  my($a,$k,$p,$e) = @_;        # prime k, prime p

  return _sqrtmod_prime_power($a, $p, $e) if $k == 2;
  return _rootmod_prime($a, $k, $p)       if $e == 1;

  my $n = Mpowint($p,$e);
  my $pk = Mpowint($p,$k);

  return 0 if ($a % $n) == 0;

  if (($a % $pk) == 0) {
    my $apk = Mdivint($a, $pk);
    my $s = _rootmod_prime_power($apk, $k, $p, $e-$k);
    return (defined $s)  ?  Mmulint($s,$p)  :  undef;
  }

  return undef if ($a % $p) == 0;

  my $ered = ($p > 2 || $e < 5)  ?  ($e+1) >> 1  :  ($e+3) >> 1;
  my $s = _rootmod_prime_power($a, $k, $p, $ered);
  return undef if !defined $s;

  my $np  = ($p == $k)  ?  Mmulint($n,$p)  :  $n;
  my $t = Mpowmod($s, $k-1, $np);
  my $t1  = Msubmod($a, Mmulmod($t,$s,$np), $np);
  my $t2  = Mmulmod($k, $t, $np);
  my $gcd = Mgcd($t1, $t2);
  my $r   = Maddmod($s,Mdivmod(Mdivint($t1,$gcd),Mdivint($t2,$gcd),$n),$n);
  return ((Mpowmod($r,$k,$n) == ($a % $n)) ? $r : undef);
}

sub _rootmod_kprime {
  # uncoverable subroutine
  my($a,$k,$n,@nf) = @_;       # k prime, n factored into f^e,f^e,...

  my($N,$r) = (1,0);
  foreach my $F (@nf) {
    my($f,$e) = @$F;
    my $fe = Mpowint($f, $e);
    my $s = _rootmod_prime_power($a, $k, $f, $e);
    return undef unless defined $s;
    my $inv = Minvmod($N, $fe);
    my $t = Mmulmod($inv, Msubmod($s % $fe, $r % $fe, $fe), $fe);
    $r = Mmuladdmod($N, $t, $r, $n);
    $N = Mmulint($N, $fe);
  }
  $r;
}

sub _rootmod_composite2 {
  # uncoverable subroutine
  my($a,$k,$n) = @_;

  croak "_rootmod_composite2 bad parameters" if $a < 1 || $k < 2 || $n < 2;

  my @nf = Mfactor_exp($n);

  return _rootmod_kprime($a, $k, $n, @nf) if Mis_prime($k);

  my $r = $a;
  foreach my $kf (Mfactor($k)) {
    $r = _rootmod_kprime($r, $kf, $n, @nf);
    if (!defined $r) {
      # Choose one.  The former is faster but makes more intertwined code.
      return _rootmod_composite1($a,$k,$n);
      #return (allrootmod($a,$k,$n))[0];
    }
  }
  croak "Bad _rootmod_composite2 root $a,$k,$n" unless defined $r && Mpowmod($r,$k,$n) == ($a % $n);
  $r;
}


###############################################################################
#       Modular k-th root
###############################################################################

sub rootmod {
  my($a,$k,$n) = @_;
  validate_integer($a);
  validate_integer($k);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;
  $a = Mmodint($a,$n);

  # Be careful with zeros, as we can't divide or invert them.
  if ($a == 0) {
    return ($k <= 0) ? undef : 0;
  }
  if ($k < 0) {
    $a = Minvmod($a, $n);
    return undef unless defined $a && $a > 0;
    $k = -$k;
  }
  return undef if $k == 0 && $a != 1;
  return 1 if $k == 0 || $a == 1;
  return $a if $k == 1;

  # Choose either one based on performance.
  my $r = _rootmod_composite1($a, $k, $n);
  #my $r = _rootmod_composite2($a, $k, $n);
  $r = $n-$r if defined $r && $k == 2 && ($n-$r) < $r; # Select smallest root
  $r;
}

###############################################################################
#       All modular k-th roots
###############################################################################

sub _allrootmod_cprod {
  my($aroots1, $p1, $aroots2, $p2) = @_;
  my($t, $n, $inv);

  $n = Mmulint($p1, $p2);
  $inv = Minvmod($p1, $p2);
  croak("CRT has undefined inverse") unless defined $inv;

  my @roots;
  for my $q1 (@$aroots1) {
    for my $q2 (@$aroots2) {
      $t = Mmulmod($inv, Msubmod($q2, $q1, $p2), $p2);
      $t = Mmuladdmod($p1, $t, $q1, $n);
      push @roots, $t;
    }
  }
  return @roots;
}

sub _allrootmod_prime {
  my($a,$k,$p) = @_;        # prime k, prime p
  $a %= $p if $a >= $p;     #$a = Mmodint($a,$p) if $a >= $p;

  return ($a) if $p == 2 || $a == 0;

  # If co-prime, there is exactly one root.
  my $g = Mgcd($k, $p-1);
  if ($g == 1) {
    my $r = Mpowmod($a, Minvmod($k % ($p-1), $p-1), $p);
    return ($r);
  }

  # Check generalized Euler's criterion
  return () if Mpowmod($a, Mdivint($p-1, $g), $p) != 1;

  # Special case for p=3 for performance
  return (1,2) if $p == 3;

  # A trivial brute force search:
  # return grep { Mpowmod($_,$k,$p) == $a } 0 .. $p-1;

  # Call one of the general TS solvers that also allow us to get all the roots.
  my $z;
  #my $r = _rootmod_prime_splitk($a, $k, $p, \$z);
  my $r = _ts_prime($a, $k, $p, \$z);
  croak "allrootmod: failed to find root" if $z==0 || Mpowmod($r,$k,$p) != $a;
  my @roots = ($r);
  my $r2 = Mmulmod($r,$z,$p);
  while ($r2 != $r && @roots < $k) {
    push @roots, $r2;
    $r2 = Mmulmod($r2, $z, $p);
  }
  croak "allrootmod: excess roots found" if $r2 != $r;
  return @roots;
}

sub _allrootmod_prime_power {
  my($a,$k,$p,$e) = @_;        # prime k, prime p

  return _allrootmod_prime($a, $k, $p) if $e == 1;

  my $n  = ($e<=13 && $p<=13)||($e<=5 && $p<=1000) ?int($p**$e):Mpowint($p,$e);
  my $pk = ($k<=13 && $p<=13)||($k<=5 && $p<=1000) ?int($p**$k):Mpowint($p,$k);
  my @roots;

  if (($a % $n) == 0) {
    my $t = Mdivint($e-1, $k) + 1;
    my $nt = Mpowint($p, $t);
    my $nr = Mpowint($p, $e-$t);
    @roots = map { Mmulmod($_, $nt, $n) } 0 .. $nr-1;
    return @roots;
  }

  if (($a % $pk) == 0) {
    my $apk = Mdivint($a, $pk);
    my $pe1 = Mpowint($p, $k-1);
    my $pek = Mpowint($p, $e-$k+1);
    my @roots2 = _allrootmod_prime_power($apk, $k, $p, $e-$k);
    for my $r (@roots2) {
      my $rp = Mmulmod($r, $p, $n);
      push @roots, Mmuladdmod($_, $pek, $rp, $n) for 0 .. $pe1-1;
    }
    return @roots;
  }

  return () if ($a % $p) == 0;

  my $np  = Mmulint($n,$p);
  my $ered = ($p > 2 || $e < 5)  ?  ($e+1) >> 1  :  ($e+3) >> 1;
  my @roots2 = _allrootmod_prime_power($a, $k, $p, $ered);

  if ($k != $p) {
    for my $s (@roots2) {
      my $t = Mpowmod($s, $k-1, $n);
      my $t1  = Msubmod($a, Mmulmod($t,$s,$n), $n);
      my $t2  = Mmulmod($k, $t, $n);
      my $gcd = Mgcd($t1, $t2);
      my $r   = Maddmod($s,Mdivmod(Mdivint($t1,$gcd),Mdivint($t2,$gcd),$n),$n);
      push @roots, $r;
    }
  } else {
    my @rootst;
    for my $s (@roots2) {
      my $t  = Mpowmod($s, $k-1, $np);
      my $t1  = Msubmod($a, Mmulmod($t,$s,$np), $np);
      my $t2  = Mmulmod($k, $t, $np);
      my $gcd = Mgcd($t1, $t2);
      my $r   = Maddmod($s,Mdivmod(Mdivint($t1,$gcd), Mdivint($t2,$gcd),$n),$n);
      push @rootst, $r if Mpowmod($r, $k, $n) == ($a % $n);
    }
    my $ndivp = Mdivint($n,$p);
    my $rset = [];
    for my $r (@rootst) {
      Msetinsert($rset, Mmulmod($r, Mmuladdmod($_, $ndivp, 1, $n), $n))
        for 0 .. $k-1;
    }
    @roots = @$rset;
  }
  return @roots;
}

sub _allrootmod_kprime {
  my($a,$k,$n,@nf) = @_;       # k prime, n factored into f^e,f^e,...

  return _allsqrtmodfact($a, $n, \@nf) if $k == 2;

  my $N = 1;
  my @roots;
  foreach my $F (@nf) {
    my($f,$e) = @$F;
    my @roots2 = ($e==1) ? _allrootmod_prime($a, $k, $f)
                         : _allrootmod_prime_power($a, $k, $f, $e);
    return () unless @roots2;
    my $fe = ($e <= 13 && $f <= 13) ? int($f**$e) : Mpowint($f, $e);
    if (scalar(@roots) == 0) {
      @roots = @roots2;
    } else {
      @roots = _allrootmod_cprod(\@roots, $N, \@roots2, $fe);
    }
    $N = Mmulint($N, $fe);
  }

  return @roots;
}

sub allrootmod {
  my($A,$k,$n) = @_;
  validate_integer($A);
  validate_integer($k);
  validate_integer_abs($n);

  if (wantarray) {    # LIST RETURN
    return () if $n == 0;
    $A = Mmodint($A,$n);
    return ($A) if $n == 1;
    if ($k == 0) {
      return $A == 1 ? (0..$n-1) : ();
    } elsif ($k < 0) {
      return () if $A == 0;
      $A = Minvmod($A, $n);
      return () unless defined $A && $A > 0;
      $k = -$k;
    }
    return ($A) if $n == 2 || $k == 1;
  } else {            # COUNT RETURN
    return 0 if $n == 0;
    $A = Mmodint($A,$n);
    return 1 if $n == 1;
    if ($k == 0) {
      return $A == 1 ? $n : 0;
    } elsif ($k < 0) {
      return 0 if $A == 0;
      $A = Minvmod($A, $n);
      return 0 unless defined $A && $A > 0;
      $k = -$k;
    }
    return 1 if $n == 2 || $k == 1;
  }

  my @roots;
  my @nf = Mis_prime($n) ? ([$n,1]) : Mfactor_exp($n);

  if (Mis_prime($k)) {
    @roots = _allrootmod_kprime($A, $k, $n, @nf);
  } else {
    @roots = ($A);
    for my $primek (Mfactor($k)) {
      my @rootsnew = ();
      for my $r (@roots) {
        push @rootsnew, _allrootmod_kprime($r, $primek, $n, @nf);
      }
      @roots = @rootsnew;
    }
  }

  Mvecsort(@roots);
}

################################################################################
################################################################################

# n must be a native integer > 1.  a is a valid integer of some sort.
sub _modabsint {
  my($a, $n) = @_;
  return _bigint_to_int(tobigint($a) % $n) if ref($a) || $a == INTMIN;
  $a = $n - ((-$a) % $n) if $a < 0;
  $a %= $n if $a >= $n;
  $a;
}

sub addmod {
  my($a, $b, $n) = @_;
  validate_integer($a);
  validate_integer($b);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;
  if (!ref($n) && !ref($a) && !ref($b)) {
    $a = $n - ((-$a) % $n) if $a < 0;
    $b = $n - ((-$b) % $n) if $b < 0;
    $a %= $n if $a >= $n;
    $b %= $n if $b >= $n;
    return  $n-$a > $b  ?  $a+$b
          : $a > $b     ?  ($a-$n)+$b
          :                ($b-$n)+$a;
  }
  # Impl 1.  Make $a a bigint and let things promote.  Fastest.
  $a = tobigint($a);
  if (ref($a) eq 'Math::Pari') { $b = tobigint($b); $n = tobigint($n); }
  my $r = ($a + $b) % $n;
  return $r <= INTMAX ? _bigint_to_int($r) : $r;

  # Impl 2.  Use Maddint but mod with a $n as a bigint.
  #my $r = Maddint($a,$b) % tobigint($n);
  #return $r <= INTMAX ? _bigint_to_int($r) : $r;

  # Impl 3.  Prefered, but slowest.  Probably fine when we use amagic in XS.
  #Mmodint(Maddint($a,$b),$n);
}
sub submod {
  my($a, $b, $n) = @_;
  validate_integer($a);
  validate_integer($b);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;
  if (!ref($n) && !ref($a) && !ref($b)) {
    $a = $n - ((-$a) % $n) if $a < 0;
    $b = $n - ((-$b) % $n) if $b < 0;
    $a %= $n if $a >= $n;
    $b %= $n if $b >= $n;
    $b = $n-$b;  # negate b then we add as above
    return  $n-$a > $b  ?  $a+$b
          : $a > $b     ?  ($a-$n)+$b
          :                ($b-$n)+$a;
  }
  $a = tobigint($a);
  if (ref($a) eq 'Math::Pari') { $b = tobigint($b); $n = tobigint($n); }
  my $r = ($a - $b) % $n;
  return $r <= INTMAX ? _bigint_to_int($r) : $r;
}

sub mulmod {
  my($a, $b, $n) = @_;
  validate_integer($a);
  validate_integer($b);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;

  # If n is a native int, we can reduce a and b then do everything native
  if (!ref($n)) {
    if (ref($a) || $a < 0 || ref($b) || $b < 0) {
      $a = _bigint_to_int(tobigint($a) % $n) if ref($a) || $a < 0;
      $b = _bigint_to_int(tobigint($b) % $n) if ref($b) || $b < 0;
    }
    return _mulmod($a,$b,$n);
  }

  $n = tobigint($n) if !ref($n) || (defined $_BIGINT && ref($n) ne $_BIGINT);
  my $refn = ref($n);
  $a = $refn->new("$a") unless ref($a) eq $refn;
  $b = $refn->new("$b") unless ref($b) eq $refn;
  my $r = ($a * $b) % $n;
  return $r <= INTMAX ? _bigint_to_int($r) : $r;
}

sub _bi_powmod {
  my($a, $b, $n) = @_;
  croak "_bi_powmod must have positive exponent" if $b < 0;
  croak "_bi_powmod must have n > 1" if $n <= 1;

  $n = tobigint($n) if !ref($n) || (defined $_BIGINT && ref($n) ne $_BIGINT);
  my $refn = ref($n);
  $b = $refn->new($b) unless ref($b) eq $refn;

  my $r = $refn->new($a);

  if ($refn eq 'Math::GMPz') {
    Math::GMPz::Rmpz_powm($r, $r, $b, $n);
  } elsif ($refn eq 'Math::GMP') {
    $r = $r->powm_gmp($b,$n);
  } elsif ($refn eq 'Math::BigInt') {
    $r->bmod($n) if $BIGINTVERSION < 1.999;
    $r->bmodpow($b,$n);
  } elsif ($refn eq 'Math::Pari') {
    $a = $refn->new("$a") unless ref($a) eq $refn;
    $b = $refn->new("$b") unless ref($b) eq $refn;
    if ($n <= 4294967295 && $b > 4294967295) {
      $b = $b % Math::Prime::Util::carmichael_lambda($n);
    }
    $r = Math::Pari::lift(Math::Pari::gpow(Math::Pari::Mod($a,$n),$b));
  } else {
    $r->bmodpow("$b","$n");
  }
  $r;
}

sub powmod {
  my($a, $b, $n) = @_;
  validate_integer($a);
  validate_integer($b);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;
  return $b < 0 ? undef : $b > 0 ? 0 : 1 if $a == 0;

  # If the exponent is negative: a=1/a ; b=-b
  if ($b < 0) {
    $a = Minvmod($a,$n);
    return undef unless defined $a;
    $b = tobigint($b) if $b <= INTMIN && !ref($b);
    $b = -$b;
  }

  if ($b <= 8) {
    return 1 if $b == 0;
    return !ref($n) ? _modabsint($a,$n) : Mmodint($a,$n) if $b == 1;
    return Mmulmod($a,$a,$n) if $b == 2;
    # For exponents 3-8, this can be 20x faster for native n
    if (!ref($n) && $a <= 31622776 && $a >= -31622776) {
      my $a2 = int($a*$a);
      return Mmulmod($a2,$a,$n) if $b == 3;
      my $a4 = Mmulmod($a2,$a2,$n);
      return $a4 if $b == 4;
      return Mmulmod($a4,$a,$n) if $b == 5;
      return Mmulmod($a4,$a2,$n) if $b == 6;
      return Mmulmod($a4,Mmulmod($a2,$a,$n),$n) if $b == 7;
      return Mmulmod($a4,$a4,$n) if $b == 8;
    }
  }

  my $r = _bi_powmod($a,$b,$n);
  return $r <= INTMAX ? _bigint_to_int($r) : $r;
}

sub muladdmod {
  my($a, $b, $c, $n) = @_;
  validate_integer($a);
  validate_integer($b);
  validate_integer($c);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;

  if (!ref($n) && !ref($a) && !ref($b) && !ref($c)) {
    $a = $n - ((-$a) % $n) if $a < 0;
    $b = $n - ((-$b) % $n) if $b < 0;
    $c = $n - ((-$c) % $n) if $c < 0;
    #$c %= $n if $c >= $n;   # For mulsubmod
    return _addmod(_mulmod($a,$b,$n),$c,$n);
  }

  $n = tobigint($n) unless ref($n);
  if (ref($n) eq 'Math::Pari') {
    $a = tobigint("$a") unless ref($a) eq 'Math::Pari';
    $b = tobigint("$b") unless ref($b) eq 'Math::Pari';
  } else {
    $a = tobigint($a) unless ref($a) || ref($b);
  }
  $c = tobigint($c) unless ref($c);
  my $r = (($a * $b) + $c) % $n;
  canonicalized_integer($r);
}
sub mulsubmod {
  my($a, $b, $c, $n) = @_;
  validate_integer($a);
  validate_integer($b);
  validate_integer($c);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;

  if (!ref($n) && !ref($a) && !ref($b) && !ref($c)) {
    $a = $n - ((-$a) % $n) if $a < 0;
    $b = $n - ((-$b) % $n) if $b < 0;
    $c = $n - ((-$c) % $n) if $c < 0;
    $c = ($c < $n)  ?  $n-$c  :  $n-($c % $n);  # $c = -$c (mod n)
    return _addmod(_mulmod($a,$b,$n),$c,$n);
  }

  # return Msubmod(Mmulmod($a,$b,$n),$c,$n);

  $n = tobigint($n) unless ref($n);
  if (ref($n) eq 'Math::Pari') {
    $a = tobigint("$a") unless ref($a) eq 'Math::Pari';
    $b = tobigint("$b") unless ref($b) eq 'Math::Pari';
  } else {
    $a = tobigint($a) unless ref($a) || ref($b);
  }
  $c = tobigint($c) unless ref($c);
  my $r = (($a * $b) - $c) % $n;
  canonicalized_integer($r);
}

sub invmod {
  my($a,$n) = @_;
  validate_integer($a);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;
  return if $a == 0;

  if (!ref($n)) {  # Fast all native math
    my($t,$nt,$r,$nr) = (0, 1, $n, _modabsint($a,$n));
    while ($nr != 0) {
      # Use mod before divide to force correct behavior with high bit set
      my $quot = int( ($r-($r % $nr))/$nr );
      ($nt,$t) = ($t-$quot*$nt,$nt);
      ($nr,$r) = ($r-$quot*$nr,$nr);
    }
    return $r > 1  ?  undef
        :  $t < 0  ?  $t+$n
                   :  $t;
  }

  $n = tobigint($n);
  $a = tobigint($a) % $n;
  my $refn = ref($n);
  my $I;

  if ($refn eq 'Math::BigInt') {
    $I = $a->copy->bmodinv($n);
    $I = undef if defined $I && !$I->is_int();
  } elsif ($refn eq 'Math::GMPz') {
    $I = Math::GMPz->new();
    Math::GMPz::Rmpz_invert($I, $a, $n);
    $I = undef if defined $I && $I == 0;
  } elsif ($refn eq 'Math::GMP') {
    $I = $a->gmp_copy->bmodinv($n);
    $I = undef if defined $I && $I == 0;
  } elsif ($refn eq 'Math::Pari') {
    $I = eval{1/Math::Pari::Mod($a,$n)};
    $I = defined $I && $I != 0  ?  Math::Pari::lift($I)  :  undef;
  } else {
    $I = Math::BigInt->new("$a")->bmodinv("$n");
    $I = undef if defined $I && !$I->is_int();
  }
  canonicalized_integer($I);
}

sub divmod {
  my($a, $b, $n) = @_;
  validate_integer($a);
  validate_integer($b);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;

  my $invb = Minvmod($b,$n);
  return undef unless defined $invb;
  return Mmulmod($a,$invb,$n);
}

sub negmod {
  my($a,$n) = @_;
  validate_integer($a);
  validate_integer($n);

  if ($n <= 0) {
    return undef if $n == 0;   # standard mod behavior with n = 0
    $n = Mnegint($n);          # we use |n|, unlike modint
  }
  # Easy:
  # Msubmod(0, $a, $n);

  $a = Mmodint($a,$n) if $a >= $n || $a < 0;
  return 0 if $a == 0;
  return ref($n) ? Msubint($n,$a) : $n - $a;
}

# No validation.
sub _negmod {
  my($a,$n) = @_;
  if ($n <= 0) {
    return undef if $n == 0;
    $n = tobigint($n) if $n <= INTMIN && !ref($n);
    $n = -$n;
  }
  $a = Mmodint($a,$n) if $a >= $n || $a < 0;
  return $a ? $n-$a : 0;
}

################################################################################
################################################################################

# no validation, x is allowed to be negative, y must be >= 0
sub _gcd_ui {
  my($x, $y) = @_;
  if ($y < $x) { ($x, $y) = ($y, $x); }
  elsif ($x < 0) { $x = -$x; }
  while ($y > 0) {
    ($x, $y) = ($y, $x % $y);
  }
  $x;
}

sub _powerof_ret {
  my($n, $refp) = @_;

  my $k = 2;
  while (1) {
    my $rk;
    my $r = Mrootint($n, $k, \$rk);
    return 0 if $r == 1;
    if ($rk == $n) {
      my $next = _powerof_ret($r, $refp);
      $$refp = $r if !$next && defined $refp;
      $k *= $next if $next != 0;
      return $k;
    }
    $k = Mnext_prime($k);
  }
  0;
}

sub is_power {
  croak "is_power: expected (n), (n,k), (n,\\root), or (n,k,\\root)" if @_ < 1 || @_ > 3;
  my($n, $a, $refp) = @_;
  validate_integer($n);
  if (@_ == 2 && _is_sref($a)) {
    ($a, $refp) = (0, $a);
  } elsif (@_ == 3) {
    croak "is_power third argument not a scalar reference" if !_is_sref($refp);
  }
  if (@_ < 2 || !defined $a)  { $a = 0; }
  else                        { validate_integer_nonneg($a); }

  return 0 if !$a && !ref($n) && abs($n) <= 3;

  if ($Math::Prime::Util::_GMPfunc{"is_power"} &&
      $Math::Prime::Util::GMP::VERSION >= 0.42 && !ref($a)) {
    my $k = Math::Prime::Util::GMP::is_power($n,$a);
    return 0 unless $k > 0;
    if (defined $refp) {
      $a = $k unless $a;
      $$refp = ($n >= 0) ? Mrootint($n, $a)
                         : Mnegint(Mrootint(Mabsint($n), $a));
    }
    return $k;
  }

  if ($a != 0) {
    if ($a == 1) {
      $$refp = canonicalized_integer($n) if defined $refp;
      return 1;                           # Everything is a 1st power
    }
    return 0 if $n < 0 && $a % 2 == 0;    # Negative n never an even power
    if ($a == 2) {
      if (_is_perfect_square($n)) {
        $$refp = Msqrtint($n) if defined $refp;
        return 1;
      }
    } else {

      # Bit r is set when r is not an a-th power modulo 32.
      my @rootmask = (
  0x00000000,0x00000000,0xfdfcfdec,0x54555454,0xfffcfffc,           # 0-4
  0x55555554,0xfdfdfdfc,0x55555554,0xfffffffc,0x55555554,0xfdfdfdfc,# 5-10
  0x55555554,0xfffdfffc,0x55555554,0xfdfdfdfc,0x55555554,0xfffffffc,# 11-16
  0x55555554,0xfdfdfdfc,0x55555554,0xfffdfffc,0x55555554,0xfdfdfdfc,# 17-22
  0x55555554,0xfffffffc,0x55555554,0xfdfdfdfc,0x55555554,0xfffdfffc,# 23-28
  0x55555554,0xfdfdfdfc,0x55555554,0xfffffffc,0x55555554,0xfdfdfdfc,# 29-34
  0x55555554,0xfffdfffc,0x55555554,0xfdfdfdfc,0x55555554,0xfffffffc # 35-40
      );
      if ($a <= 40) {
        my $n32 = 1 << (ref($n) ? Mmodint($n,32) : $n & 31);
        return 0 if $n32 & $rootmask[$a];
      }
      my $RK;
      if ($n >= 0) {
        my $root = Mrootint($n, $a, \$RK);
        if ($RK == $n) { $$refp = $root if defined $refp;  return 1; }
      } else {
        my $N = Mnegint($n);
        my $root = Mrootint($N, $a, \$RK);
        if ($RK == $N) { $$refp = Mnegint($root) if defined $refp;  return 1; }
      }
    }
    return 0;
  }

  my $negn = $n < 0;
  $n = Mnegint($n) if $negn;
  my $r;
  my $k = _powerof_ret($n, defined $refp ? \$r : undef);
  return 0 if $k < 2;
  if ($negn && $k % 2 == 0) {
    my $v = Mvaluation($k, 2);
    $k >>= $v;
    return 0 if $k < 2;
    $r = Mpowint($r, Mpowint(2,$v)) if defined $r;
  }
  $$refp = $negn ? Mnegint($r) : $r  if defined $refp && $k > 0;
  $k;
}

sub is_square {
  my($n) = @_;
  #Mis_power($n,2);
  validate_integer($n);
  return 0 if $n < 0;
  _is_perfect_square($n);
}

sub is_prime_power {
  croak "is_prime_power: expected (n) or (n,\\root)" if @_ < 1 || @_ > 2;
  my ($n, $refp) = @_;
  validate_integer($n);
  croak "is_prime_power second argument not a scalar reference"
    if @_ == 2 && !_is_sref($refp);
  return 0 if $n <= 1;

  if (Mis_prime($n)) {
    $$refp = canonicalized_integer($n) if defined $refp; return 1;
  }
  my $r;
  my $k = Mis_power($n,0,\$r);
  if ($k) {
    $r = _bigint_to_int($r) if ref($r) && $r <= INTMAX;
    return 0 unless Mis_prime($r);
    $$refp = $r if defined $refp;
  }
  $k;
}

sub is_gaussian_prime {
  my($a,$b) = @_;
  validate_integer_abs($a);
  validate_integer_abs($b);
  return ((($b % 4) == 3) ? Mis_prime($b) : 0) if $a == 0;
  return ((($a % 4) == 3) ? Mis_prime($a) : 0) if $b == 0;
  Mis_prime( Mmuladdint($a, $a, Mmulint($b,$b)) );
}

sub is_polygonal {
  croak "is_polygonal: expected (n,k), or (n,k,\\root)" if @_ < 2 || @_ > 3;
  my ($n, $k, $refp) = @_;
  validate_integer($n);
  validate_integer_nonneg($k);
  croak "is_polygonal third argument not a scalar reference"
    if @_ == 3 && !_is_sref($refp);
  croak("is_polygonal: k must be >= 3") if $k < 3;

  return 0 if $n < 0;
  if ($n <= 1) { $$refp = $n if defined $refp; return 1; }

  if ($Math::Prime::Util::_GMPfunc{"polygonal_nth"} && !ref($k)) {
    my $nth = Math::Prime::Util::GMP::polygonal_nth($n, $k);
    return 0 unless $nth;
    $$refp = maybetobigint($nth) if defined $refp;
    return 1;
  }

  my($D,$R);
  if ($k == 4) {
    return 0 unless _is_perfect_square($n);
    $$refp = Msqrtint($n) if defined $refp;
    return 1;
  }
  if ($n <= MPU_HALFWORD && $k <= MPU_HALFWORD) {
    $D = ($k==3) ? 1+($n<<3) : (8*$k-16)*$n + ($k-4)*($k-4);
    return 0 unless _is_perfect_square($D);
    $D = $k-4 + Msqrtint($D);
    $R = 2*$k-4;
  } else {
    if ($k == 3) {
      $D = Mmuladdint($n, 8, 1);
    } else {
      $D = Mmuladdint($n, Mmulint(8, $k) - 16, Mmulint($k-4,$k-4));
    }
    return 0 unless _is_perfect_square($D);
    $D = Maddint( Msqrtint($D), $k-4 );
    $R = Mmulint(2, $k) - 4;
  }
  return 0 if ($D % $R) != 0;
  $$refp = Mdivint($D,$R) if defined $refp;
  1;
}

sub is_sum_of_squares {
  my($n, $k) = _parse_k_args("is_sum_of_squares", 2, @_);
  validate_integer_abs($n);
  return ($n == 0) ? 1 : 0 if $k == 0;
  return 1 if $k > 3;
  return _is_perfect_square($n) if $k == 1;

  return 1 if $n < 3;

  if ($k == 3) {
    my $tz = Mvaluation($n,2);
    return 1 if ($tz & 1) == 1;
    return 1 unless Mis_congruent(Mrshiftint($n,$tz), 7, 8);
    return 0;
  }

  # k = 2
  while (($n % 2) == 0) { $n >>= 1; }
  return 0 if ($n % 4) == 3;

  foreach my $F (Mfactor_exp($n)) {
    my($f,$e) = @$F;
    return 0 if ($e & 1) == 1 && ($f % 4) == 3;
  }
  1;
}

sub cornacchia {
  my($d, $n) = @_;
  validate_integer_nonneg($d);
  validate_integer_nonneg($n);

  return (0,0) if $n == 0;
  if ($d == 0) {
    return undef unless _is_perfect_square($n);
    return (Msqrtint($n), 0);
  }

  if (Mis_prime($n)) {
    my ($u,$rk);
    my $negd = _negmod($d,$n);
    return ($d == $n) ? (0,1) : undef if $negd == 0;
    return undef if Mkronecker($negd, $n) == -1;
    $u = _sqrtmod_prime($negd, $n);
    return undef unless defined $u;
    $u = $n-$u if $u > ($n>>1);
    {
      my $l = Msqrtint($n);
      my($a, $b) = ($n, $u);
      while ($a > $l) {
        ($a,$b) = ($b, $a % $b);
      }
      $rk = $a;
    }
    $u = _negmod(Mmulmod($rk,$rk,$n),$n);
    $u = (($u % $d) == 0) ? Mdivint($u,$d) : 0;
    return ($rk, Msqrtint($u)) if $u && _is_perfect_square($u);
    return undef;
  }

  my $limu = Msqrtint(Mdivint($n,$d));
  for my $u (0 .. $limu) {
    my $t = $n - Mvecprod($d,$u,$u);
    return (Msqrtint($t), $u) if _is_perfect_square($t);
  }
  undef;
}

sub is_congruent_number {
  my($n) = @_;
  validate_integer_nonneg($n);

  return ($n >= 5 && $n <= 7) if $n < 13;

  my $n8 = $n % 8;
  return 1 if $n8 == 5 || $n8 == 6 || $n8 == 7;

  if (!Mis_square_free($n)) {
    my $N = 1;
    foreach my $f (Mfactor_exp($n)) {
      my($p,$e) = @$f;
      $N = Mmulint($N,$p) if ($e % 2) == 1;
    }
    return is_congruent_number($N);
  }

  my $ndiv2 = Mrshiftint($n);

  if (Mis_even($n) && Mis_prime($ndiv2)) {
    my $p = $ndiv2;
    my $p8 = $p % 8;
    return 1 if $p8 == 3 || $p8 == 7;
    return 0 if $p8 == 5 || ($p % 16) == 9;
  } elsif (Mis_prime($n)) {
    return 0 if $n8 == 3;
    return 1 if $n8 == 5 || $n8 == 7;

    my $r = _sqrtmod_prime(2, $n);
    return 0 if defined $r && Mkronecker(1+$r, $n) == -1;
  } elsif (1) {
    my @factors = Mfactor($n);
    if (scalar(@factors) == 2) {
      my($p, $q) = ($factors[0], $factors[1]);
      my($p8, $q8) = ($p % 8, $q %8);
      return 0 if $p8 == 3 && $q8 == 3;
      return 0 if $p8 == 1 && $q8 == 3 && Mkronecker($p,$q) == -1;
      return 0 if $p8 == 3 && $q8 == 1 && Mkronecker($q,$p) == -1;
    } elsif (scalar(@factors) == 3 && $factors[0] == 2) {
      my($p, $q) = ($factors[1], $factors[2]);
      my($p8, $q8) = ($p % 8, $q %8);
      return 0 if $p8 == 5 && $q8 == 5;
      return 0 if $p8 == 1 && $q8 == 5 && Mkronecker($p,$q) == -1;
      return 0 if $p8 == 5 && $q8 == 1 && Mkronecker($q,$p) == -1;
    }
  }

  # General test
  my @sols = (0,0);
  if (Mis_odd($n)) {
    my $limz = Msqrtint($n >> 3);
    foreach my $z (0 .. $limz) {
      my $zsols = 0;
      my $n8z = $n - 8*$z*$z;
      my $limy = Msqrtint($n8z >> 1);
      foreach my $y (0 .. $limy) {
        my $x = $n8z - 2*$y*$y;
        $zsols += 1 << (1 + ($y>0) + ($z>0))
          if _is_perfect_square($x);
      }
      $sols[$z % 2] += $zsols;
    }
  } else {
    my $limz = Msqrtint($ndiv2 >> 3);
    foreach my $z (0 .. $limz) {
      my $zsols = 0;
      my $n8z = $ndiv2 - 8*$z*$z;   # ndiv2 odd => n8z is odd
      my $limx = Msqrtint($n8z);
      for (my $x = 1; $x <= $limx; $x += 2) {
        my $y = $n8z - $x*$x;
        $zsols += 1 << (1 + ($y>0) + ($z>0))
          if $y == 0 || _is_perfect_square($y);
      }
      $sols[$z % 2] += $zsols;
    }
  }
  return ($sols[0] == $sols[1]) ? 1 : 0;
}

sub is_perfect_number {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n <= 0;

  if (Mis_even($n)) {
    my $v = Mvaluation($n,2);
    my $m = Mrshiftint($n, $v);
    return 0 if Mrshiftint($m,$v) != 1;
    return 0 if Math::Prime::Util::hammingweight($m) != $v+1;
    return Math::Prime::Util::is_mersenne_prime($v+1);
  }

  # N is odd.  See https://www.lirmm.fr/~ochem/opn/
  return 0 if length($n) <= 2200;
  return 0 unless Mis_divisible($n, 105);
  return 0 unless Mis_congruent($n,  1, 12)
               || Mis_congruent($n,117,468)
               || Mis_congruent($n, 81, 324);
  Mcmpint($n,Msubint(Mdivisor_sum($n),$n)) == 0;
}

sub _remove_factors {   # No validation.  REQUIRES k > 1.
  my($n,$k) = @_;
  my($neg, $e) = ($n <= 0, 0);
  if ($neg) {
    return (undef,undef) if $n == 0;
    $n = Mnegint($n);
  }
  if ($n <= 562949953421312) {  # 2^49 safe arithmetic
    while (!($n % $k)) { $n /= $k; $e++; }
  } else {
    while (Mis_divisible($n,$k)) { $n = Mdivint($n,$k); $e++; }
  }
  $n = Mnegint($n) if $neg;
  ($n,$e);
}

sub valuation {
  my($n, $k) = @_;
  # The validation in PP is 2x more time than our actual work.
  validate_integer_abs($n);
  validate_integer_nonneg($k);
  croak "valuation: k must be > 1" if $k <= 1;
  return (undef,0)[$n] if $n <= 1;

  if ($k == 2) { # Accelerate power of 2
    my $s;
    if (!ref($n)) {
      return 0 if $n & 1;
      return 1 if $n & 2;
      return 2 if $n & 4;
      $s = sprintf("%b","$n");
    } elsif (ref($n) eq 'Math::BigInt') {
      $s = $n->as_bin;
    } elsif (ref($n) eq 'Math::GMPz') {
      return Math::GMPz::Rmpz_scan1($n,0);
    } else {
      $s = Math::BigInt->new("$n")->as_bin;
    }
    return length($s) - rindex($s,'1') - 1;
  }

  (_remove_factors($n,$k))[1];
}

sub remove_factors_exp {
  my($n,$k) = @_;
  validate_integer($n);
  validate_integer_nonneg($k);
  croak "remove_factors_exp: k must be > 1" if $k <= 1;
  _remove_factors($n,$k);
}
sub remove_factors {
  my($n,$k) = @_;
  validate_integer($n);
  validate_integer_nonneg($k);
  croak "remove_factors: k must be > 1" if $k <= 1;
  (_remove_factors($n,$k))[0];
}

sub hammingweight {
  return 0 + (Mtodigitstring($_[0],2) =~ tr/1//);
}

my @_digitmap = (0..9, 'a'..'z');
my %_mapdigit = map { $_digitmap[$_] => $_ } 0 .. $#_digitmap;
sub _splitdigits {
  my($n, $base, $len) = @_;    # n is num or bigint, base is in range
  my @d;
  if ($base == 10) {
    @d = split(//,"$n");
  } elsif ($base == 2) {
    @d = split(//,substr(Math::BigInt->new("$n")->as_bin,2));
  } elsif ($base == 16) {
    @d = map { $_mapdigit{$_} } split(//,substr(Math::BigInt->new("$n")->as_hex,2));
  } else {
    # The validation turned n into a bigint if necessary
    while ($n >= 1) {
      my $rem = $n % $base;
      unshift @d, $rem;
      $n = Mdivint($n-$rem,$base);    # Always an exact division
    }
  }
  if (defined $len && $len >= 0 && $len != scalar(@d)) {
    while (@d < $len) { unshift @d, 0; }
    while (@d > $len) { shift @d; }
  }
  @d;
}

sub _parse_todig_args {
  my $name = shift;
  my $maxb = shift;
  croak "$name: expected (n) or (n,base) or (n,base,len)" if @_ < 1 || @_ > 3;
  my($n, $b, $len) = @_;
  validate_integer_abs($n);
  if (@_ == 1) {
    $b = 10;
  } else {
    validate_integer_nonneg($b);
    croak "$name: invalid base: $b" if $b < 2 || ($maxb && $b > $maxb);
  }
  validate_integer_nonneg($len) if @_ == 3;
  ($n, $b, $len);
}


sub todigits {
  my($n,$base,$len) = _parse_todig_args("todigits", 0, @_);
  return wantarray ? () : 0 if defined $len && $len == 0;
  return wantarray ? () : 0 if $n == 0 && !defined $len;
  my @d = _splitdigits($n, $base, $len);
  wantarray ? @d : scalar(@d);
}

sub _tobinarystring {
  my($n) = @_;
  return "" if $n == 0;
  return sprintf("%b",$n) if !ref($n);
  $n = tobigint($n) unless ref($n);
  my $refn = ref($n);
  return Math::GMPz::Rmpz_get_str($n,2) if $refn eq 'Math::GMPz';
  return Math::GMP::get_str_gmp($n,2) if $refn eq 'Math::GMP';
  if ($BIGINTVERSION >= 1.999814) {
    $n = Math::BigInt->new("$n") if $refn ne 'Math::BigInt';
    return $n->to_base(2);
  }
  return join("", _splitdigits($n, 2));
}

sub todigitstring {
  my($n,$base,$len) = _parse_todig_args("todigitstring", 36, @_);
  return _tobinarystring($n) if $base == 2 && !defined $len;
  return "" if defined $len && $len == 0;
  return "" if $n == 0 && !defined $len;

  if (!ref($n)) {
    if ($base != 2 && $base != 8 && $base != 16) {
      return join "", _splitdigits($n, $base, $len)  if $base <= 10;
      return join "", map { $_digitmap[$_] } _splitdigits($n, $base, $len);
    }
    my $s;
    $s = sprintf("%b",$n)  if $base ==  2;
    $s = sprintf("%o",$n)  if $base ==  8;
    $s = sprintf("%x",$n)  if $base == 16;
    if (defined $len) {
      $s = substr($s,-$len,$len);
      $s = '0' x ($len-length($s)) . $s if length($s) < $len;
    }
    return $s;
  }

  my $refn = ref($n);
  my $s;

  if ($refn eq 'Math::GMPz') {
    $s = Math::GMPz::Rmpz_get_str($n,$base);
  } elsif ($refn eq 'Math::GMP') {
    $s = Math::GMP::get_str_gmp($n,$base);
  } elsif ($BIGINTVERSION >= 1.999814) {
    $n = Math::BigInt->new("$n") if $refn ne 'Math::BigInt';
    $s = $n->to_base($base);
  } else {
    my @d = ($n == 0) ? () : _splitdigits($n, $base, -1);
    if ($base <= 10) {
      $s = join("", @d);
    } else {
      $s = join("", map { $_digitmap[$_] } @d);
    }
  }
  if (defined $len) {
    $s = substr($s,-$len,$len);
    $s = '0' x ($len-length($s)) . $s if length($s) < $len;
  }
  return lc($s);
}

sub _FastIntegerInput {
  my($digits, $B) = @_;
  return 0 if scalar(@$digits) == 0;
  return $digits->[0] if scalar(@$digits) == 1;
  my $L = [reverse @$digits];
  my $k = scalar(@$L);
  while ($k > 1) {
    my @T;
    for my $i (1 .. $k>>1) {
      my $x = $L->[2*$i-2];
      my $y = $L->[2*$i-1];
      push @T, Mmuladdint($B, $y, $x);
    }
    push(@T, $L->[$k-1]) if ($k&1);
    $L = \@T;
    $B = Mmulint($B, $B);
    $k = ($k+1) >> 1;
  }
  $L->[0];
}

sub fromdigits {
  my($r, $base) = _parse_base_args("fromdigits", 0, @_);
  croak "Parameter must be defined" if !defined $r;
  my $refr = ref($r);

  return _FastIntegerInput($r,$base) if _is_aref($r);

  croak "fromdigits: first argument must be a string or array reference"
    if $refr && $refr !~ /^Math::/;

  my $n;
  $r =~ s/^0*//;
  return 0 if $r eq "";
  { # Validate string
    my $cchars = "0123456789abcdefghijklmnopqrstuvwxyz";
    my $clen = $base > length($cchars) ? length($cchars) : int($base);
    my $cmap = substr($cchars,0,$clen);
    croak "fromdigits: invalid digit for base $base" if $r =~ /[^$cmap]/i;
  }
  if (defined $_BIGINT && $_BIGINT =~ /^Math::(GMPz|GMP)$/ && $base <= 36) {
    $n = $_BIGINT->new($r, $base);
  } elsif ($BIGINTVERSION < 1.999814) {
    $n=_FastIntegerInput([map{index("0123456789abcdefghijklmnopqrstuvwxyz",$_)}split(//,lc($r))],$base);
  } else {
    # from_base is 2x slower than calling the method directly (TODO file an RT)
    if    ($base ==  2) { $n = Math::BigInt->from_bin($r); }
    elsif ($base ==  8) { $n = Math::BigInt->from_oct($r); }
    elsif ($base == 10) { $n = Math::BigInt->new($r); }
    elsif ($base == 16) { $n = Math::BigInt->from_hex($r); }
    else {                $n = Math::BigInt->from_base($r,$base); }
  }
  canonicalized_integer($n);
}

sub is_harshad {
  my($n, $base) = _parse_base_args("is_harshad", 0, @_);
  validate_integer($n);
  return 0 if $n <= 0;
  my $sum = Mvecsum(Mtodigits($n,$base));
  Mis_divisible($n,$sum);
}

sub is_palindrome {
  my($n, $base) = _parse_base_args("is_palindrome", 0, @_);
  validate_integer_nonneg($n);
  my @dig = Mtodigits($n,$base);
  my @rdig = reverse @dig;
  vecequal(\@dig,\@rdig);
}

sub _validate_zeckendorf {
  my($s) = @_;
  croak "Parameter must be defined" if !defined $s;
  if ($s ne '0') {
    croak "fromzeckendorf: expected binary string"
      unless $s =~ /^1[01]*\z/;
    croak "fromzeckendorf: expected binary string in canonical Zeckendorf form"
      if $s =~ /11/;
  }
  1;
}

sub fromzeckendorf {
  my($s) = @_;
  _validate_zeckendorf($s);

  my($n, $fb, $fc) = (0, 1, 1);
  for my $c (split(//,reverse $s)) {
    $n = Maddint($n,$fc) if $c eq '1';
    ($fb, $fc) = ($fc, Maddint($fb,$fc));
  }
  $n;
}

sub tozeckendorf {
  my($n) = @_;
  validate_integer_nonneg($n);
  return '0' if $n == 0;

  my($rn, $s, $fa, $fb, $fc) = ($n, '', 0, 1, 1);
  my($i, $k);
  for ($k = 2; $fc <= $rn; $k++) {
    ($fa, $fb, $fc) = ($fb, $fc, Maddint($fb,$fc));
  }
  for ($i = $k-1; $i >= 2; $i--) {
    ($fc, $fb, $fa) = ($fb, $fa, Msubint($fb,$fa));
    if ($fc <= $rn) {
      $rn = Msubint($rn, $fc);
      $s .= '1';
    } else {
      $s .= '0';
    }
  }
  # croak "wrong tozeckendorf $n" unless $n == fromzeckendorf($s);
  $s;
}


sub sqrtint {
  my($n) = @_;
  validate_integer_nonneg($n);
  return int(sqrt("$n")) if $n <= 562949953421312;  # 2^49 safe everywhere

  my $refn = ref($n);
  my $R;

  if ($refn eq 'Math::BigInt') {
    $R = $n->copy->bsqrt;
  } elsif ($refn eq 'Math::GMPz') {
    $R = Math::GMPz->new();
    Math::GMPz::Rmpz_sqrt($R, $n);
  } elsif ($refn eq 'Math::GMP') {
    $R = $n->bsqrt();
  } else {
    $R = Math::BigInt->new("$n")->bsqrt;
  }
  canonicalized_integer($R);
}

sub rootint {
  croak "rootint: expected (n,k), or (n,k,\\rk)" if @_ < 2 || @_ > 3;
  my ($n, $k, $refp) = @_;
  validate_integer_nonneg($n);
  validate_integer_positive($k);
  croak "rootint: third argument not a scalar reference"
    if @_ == 3 && !_is_sref($refp);

  if ($k == 1) {
    canonicalize_integers(\$n);
    $$refp = $n if defined $refp;
    return $n;
  }
  if (!ref($n)) {  # native integer
    if ($n == 0) {
      $$refp = 0 if defined $refp;
      return 0;
    }
    if ($k == 2 && $n <= 562949953421312) {
      my $R = int(sqrt($n));
      $$refp = $R*$R if defined $refp;
      return $R;
    }
    if ($k >= MPU_MAXBITS || $n >> $k == 0) {
      $$refp = 1 if defined $refp;
      return 1;
    }
    my $R = int($n ** (1/$k));  # Could be off by +/-1.
    my $F = $n <= 562949953421312 ? $R**$k : powint($R,$k);
    if ($F > $n) {
      $R--;
      $F = $n <= 562949953421312 ? $R**$k : powint($R,$k);
    } else {
      my $F1 = $n <= 562949953421312 ? ($R+1)**$k : powint($R+1,$k);
      if ($F1 <= $n) {
        $R++;
        $F = $F1;
      }
    }
    $$refp = $F if defined $refp;
    return $R;
  }

  # A positive d-digit integer is less than 10^d, hence less than 2^(4d).
  if ($k >= 4 * length("$n")) {
    $$refp = 1 if defined $refp;
    return 1;
  }

  if ($Math::Prime::Util::_GMPfunc{"rootint"} && !ref($k)) {
    my $R = Math::Prime::Util::GMP::rootint($n, $k);
    if (defined $refp) {
      # logint in 0.47, powmod in 0.36, powint in 0.52
      my $e = Math::Prime::Util::GMP::powmod($R, $k, $n);
      $e = $n if $e == 0;
      $$refp = maybetobigint($e);
    }
    return maybetobigint($R);
  }

  my $refn = ref($n);
  my $R;
  if ($refn eq 'Math::BigInt') {
    $R = $n->copy->broot($k);
  } elsif ($refn eq 'Math::GMPz') {
    $R = Math::GMPz->new();
    Math::GMPz::Rmpz_root($R, $n, $k);
  } elsif ($refn eq 'Math::GMP') {
    $R = $n->broot($k);
  } else {
    $R = Math::BigInt->new("$n")->broot($k);
  }
  canonicalize_integers(\$R);
  $$refp = Mpowint($R,$k) if defined $refp;
  $R;
}

sub crootint {
  my ($n, $k) = @_;
  validate_integer_nonneg($n);
  validate_integer_positive($k);

  return canonicalized_integer($n) if $k == 1;
  return 0 if $n == 0;

  my $rk;
  my $r = rootint($n, $k, \$rk);
  return $r if $rk == $n;
  Madd1int($r);
}

sub _logint {
  my($n,$b) = @_;
  return 0 if $n < $b;
  return length("$n")-1 if $b == 10;
  if ($n < INTMAX) {
    return length(sprintf("%b",$n))-1 if $b ==  2;
    return length(sprintf("%o",$n))-1 if $b ==  8;
    return length(sprintf("%x",$n))-1 if $b == 16;
  }
  my $l;
  if (length("$n") > 150) {
    # Reduce size so native log works
    my $N = substr($n,0,80);
    my $reddigits = length("$n") - length($N);
    $l = log($N) + 2.302585092994045684*$reddigits;
  } else {
    $l = log("$n");
  }
  $l /= log("$b");

  # Just in case something failed, escape via using Math::BigInt's blog
  if ($l == MPU_INFINITY || !defined($l<=>MPU_INFINITY)) {
    my $R = Math::BigInt->new("$n")->copy->blog($b);
    return canonicalized_integer($R);
  }

  my $R = int($l);
  if ($R != int($l+1e-7) || $R != int($l-1e-7)) {
    my $BR = Mpowint($b,$R);
    if ($BR > $n) {
      $R--;
    } elsif ($BR < $n) {
      my $BRB = Mmulint($BR, $b);
      $R++ if $BRB <= $n;
    }
  }
  $R;
}

sub logint {
  croak "logint: expected (n,b), or (n,b,\\be)" if @_ < 2 || @_ > 3;
  my ($n, $b, $refp) = @_;
  validate_integer_positive($n);
  validate_integer_nonneg($b);
  croak "logint: third argument not a scalar reference"
    if @_ == 3 && !_is_sref($refp);
  croak "logint: base must be > 1" if $b <= 1;

  if ($Math::Prime::Util::_GMPfunc{"logint"} && !ref($b)) {
    my $e = Math::Prime::Util::GMP::logint($n, $b);
    if (defined $refp) {
      # logint in 0.47, powmod in 0.36, powint in 0.52
      my $r = Math::Prime::Util::GMP::powmod($b, $e, $n);
      $r = $n if $r == 0;
      $$refp = maybetobigint($r);
    }
    return maybetobigint($e);
  }

  my $log = _logint($n,$b);
  $$refp = Mpowint($b,$log) if defined $refp;
  return $log;
}

# Seidel (Luschny), core using Trizen's simplications from Math::AnyNum.
# http://oeis.org/wiki/User:Peter_Luschny/ComputationAndAsymptoticsOfBernoulliNumbers#Bernoulli_numbers__after_Seidel
sub _bernoulli_seidel {
  my($n) = @_;
  return (1,1) if $n == 0;
  return (0,1) if $n > 1 && $n % 2;

  my @D = (0, 1, map { 0} 1 .. ($n>>1)-1);
  my ($h, $w) = (1, 1);

  foreach (0 .. $n-1) {
    if ($w ^= 1) {
      $D[$_] = Maddint($D[$_],$D[$_-1]) for 1.. $h-1;
    } else {
      $w = $h++;
      $D[$w] = Maddint($D[$w],$D[$w+1]) while --$w;
    }
  }
  my $num = $D[$h-1];
  my $den = Msubint(Mpowint(2,$n+1),2);
  my $gcd = Mgcd($num,$den);
  ($num,$den) = map { Mdivint($_,$gcd) } ($num,$den) if $gcd > 1;
  $num = Mnegint($num) if ($n % 4) == 0;
  ($num,$den);
}

sub bernfrac {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (1,1) if $n == 0;
  return (1,2) if $n == 1;    # We're choosing 1/2 instead of -1/2
  return (0,1) if $n < 0 || $n & 1;

  # We should have used one of the GMP functions before coming here.

  _bernoulli_seidel($n);
}

sub stirling {
  my($n, $m, $type) = @_;
  validate_integer_nonneg($n);
  validate_integer_nonneg($m);
  if (@_ < 3) {
    $type = 1;
  } else {
    validate_integer_nonneg($type);
    croak "stirling type must be 1, 2, or 3" unless $type == 1 || $type == 2 || $type == 3;
  }

  return 1 if $m == $n;
  return 0 if $n == 0 || $m == 0 || $m > $n;

  if ($m == 1) {
    return 1 if $type == 2;
    return Mfactorial($n) if $type == 3;
    return Mfactorial($n-1) if $n & 1;
    return Mvecprod(-1, Mfactorial($n-1));
  }

  return maybetobigint(Math::Prime::Util::GMP::stirling($n,$m,$type))
    if $Math::Prime::Util::_GMPfunc{"stirling"} && !ref($n) && !ref($m);

  # Go through vecsum with quoted negatives to make sure we don't overflow.
  my $s;
  if ($type == 3) {
    $s = Mvecprod( Mbinomial($n,$m), Mbinomial($n-1,$m-1), Mfactorial($n-$m) );
  } elsif ($type == 2) {
    return Mbinomial($n,2) if $m==$n-1;
    my @terms;
    for my $j (1 .. $m) {
      my $t = Mmulint(
                Mpowint($j,$n),
                Mbinomial($m,$j)
              );
      $t = Mnegint($t) if ($m-$j) & 1;
      push @terms, $t;
    }
    $s = Mdivint(vecsum(@terms),Mfactorial($m));
  } else {
    my $M = $n-$m;
    # Both work on all inputs, but perform differently.  Select one.
    if ($n <= 21 || $m < $M) {    # Simple direct (see Arndt)
      my @S = (0)x($n+1);
      $S[1]=1;
      for my $k (2 .. $n) {
        $S[$_] = Mmuladdint($k-1, $S[$_], $S[$_-1]) for reverse(1..$k);
      }
      $s = $S[$m];
    } else {                      # Concrete Mathematics, eq 6.27
      my @terms = map { Mvecprod( Mbinomial($M-$n, $M+$_),
                                  Mbinomial($M+$n, $M-$_),
                                  Mstirling($M+$_, $_, 2) ) } 1 .. $M;
      $s = vecsum(@terms);
    }
    $s = Mnegint($s) if is_odd($n-$m);
  }
  $s;
}

sub _harmonic_split { # From Fredrik Johansson
  my($a,$b) = @_;
  return (1, $a) if $b-$a == 1;
  return (Mvecsum($a,$a,1), Mmuladdint($a,$a,$a)) if $b-$a == 2;
  my $m = Mrshiftint(Maddint($a,$b));
  my ($p,$q) = _harmonic_split($a, $m);
  my ($r,$s) = _harmonic_split($m, $b);
  (Mmuladdint($p, $s, Mmulint($q,$r)), Mmulint($q,$s));
}

sub harmfrac {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (0,1) if $n <= 0;
  my($p,$q) = _harmonic_split(1, Madd1int($n));
  my $gcd = Mgcd($p,$q);
  ($p,$q) = map { Mdivint($_,$gcd) } ($p,$q) if $gcd > 1;
  ($p,$q);
}

sub harmreal {
  my($n, $precision) = @_;

  do { require Math::BigFloat; Math::BigFloat->import(); } unless defined $Math::BigFloat::VERSION;
  return Math::BigFloat->bzero if $n <= 0;

  # Use asymptotic formula for larger $n if possible.  Saves lots of time if
  # the default Calc backend is being used.
  {
    my $sprec = $precision;
    $sprec = Math::BigFloat->precision unless defined $sprec;
    $sprec = 40 unless defined $sprec;
    if ( ($sprec <= 23 && $n >    54) ||
         ($sprec <= 30 && $n >   348) ||
         ($sprec <= 40 && $n >  2002) ||
         ($sprec <= 50 && $n > 12644) ) {
      $n = Math::BigFloat->new($n, $sprec+5);
      my($n2, $one, $h) = ($n*$n, Math::BigFloat->bone, Math::BigFloat->bzero);
      my $nt = $n2;
      my $eps = Math::BigFloat->new(10)->bpow(-$sprec-4);
      foreach my $d (-12, 120, -252, 240, -132, 32760, -12, 8160, -14364, 6600, -276, 65520, -12) { # OEIS A006593
        my $term = $one/($d * $nt);
        last if $term->bacmp($eps) < 0;
        $h += $term;
        $nt *= $n2;
      }
      $h->badd(scalar $one->copy->bdiv(2*$n));
      $h->badd(_Euler($sprec));
      $h->badd($n->copy->blog);
      $h->round($sprec);
      return $h;
    }
  }

  my($num,$den) = Math::Prime::Util::harmfrac($n);
  # Note, with Calc backend this can be very, very slow
  scalar Math::BigFloat->new($num)->bdiv($den, $precision);
}

sub is_pseudoprime {
  my($n, @bases) = @_;
  validate_integer($n);
  return 0 if $n < 0;
  @bases = (2) if scalar(@bases) == 0;
  return 0+($n >= 2) if $n < 3;

  foreach my $a (@bases) {
    validate_integer_nonneg($a);
    croak "is_pseudoprime: invalid base: $a" if $a < 2;
    $a = $a % $n if $a >= $n;
    return 0 unless $a == 1 || Mpowmod($a, $n-1, $n) == 1;
  }
  1;
}

sub is_euler_pseudoprime {
  my($n, @bases) = @_;
  validate_integer($n);
  return 0 if $n < 0;
  @bases = (2) if scalar(@bases) == 0;
  return 0+($n >= 2) if $n < 3;
  return 0 if ($n % 2) == 0;

  foreach my $a (@bases) {
    validate_integer_nonneg($a);
    croak "is_euler_pseudoprime: invalid base: $a" if $a < 2;
    $a = $a % $n if $a >= $n;
    my $j = Mkronecker($a, $n);
    return 0 if $j == 0;   # gcd(a,n) != 1
    $j = ($j > 0) ? 1 : $n-1;
    return 0 unless Mpowmod($a, ($n-1)>>1, $n) == $j;
  }
  1;
}

sub is_euler_plumb_pseudoprime {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n < 0;
  return 0+($n >= 2) if $n < 4;
  return 0 if ($n % 2) == 0;

  my $nmod8 = $n % 8;
  my $exp = 1 + ($nmod8 == 1);
  my $ap = Mpowmod(2, ($n-1) >> $exp, $n);
  if ($ap ==    1) { return ($nmod8 == 1 || $nmod8 == 7); }
  if ($ap == $n-1) { return ($nmod8 == 1 || $nmod8 == 3 || $nmod8 == 5); }
  0;
}

sub _miller_rabin_2 {
  my($n, $nm1, $s, $d) = @_;
  return 0 if $n < 0;
  return 0+($n >= 2) if $n < 4;
  return 0 if ($n % 2) == 0;

  if (ref($n)) {

    if (!defined $nm1) {
      $nm1 = Msub1int($n);
      $s = valuation($nm1,2);
      $d = rshiftint($nm1,$s);
    }
    my $x = _bi_powmod(2,$d,$n);
    return 1 if $x == 1 || $x == $nm1;
    foreach (1 .. $s-1) {
      $x = Mmulmod($x,$x,$n);
      last if $x == 1;
      return 1 if $x == $nm1;
    }

  } else {

    if (!defined $nm1) {
      $nm1 = $n-1;
      $s = 0;
      $d = $nm1;
      while ( ($d & 1) == 0 ) {
        $s++;
        $d >>= 1;
      }
    }

    if ($n < MPU_HALFWORD) {
      my $x = _native_powmod(2, $d, $n);
      return 1 if $x == 1 || $x == $nm1;
      foreach (1 .. $s-1) {
        $x = ($x*$x) % $n;
        last if $x == 1;
        return 1 if $x == $n-1;
      }
    } else {
      my $x = _powmod(2, $d, $n);
      return 1 if $x == 1 || $x == $nm1;
      foreach (1 .. $s-1) {
        $x = ($x < MPU_HALFWORD) ? ($x*$x) % $n : _mulmod($x, $x, $n);
        last if $x == 1;
        return 1 if $x == $n-1;
      }
    }
  }
  0;
}

sub is_strong_pseudoprime {
  my($n, @bases) = @_;
  validate_integer($n);
  return 0 if $n < 0;
  return _miller_rabin_2($n) if scalar(@bases) == 0;

  return 0+($n >= 2) if $n < 3;
  return 0 if ($n % 2) == 0;

  my @newbases;
  for my $a (@bases) {
    validate_integer_nonneg($a);
    croak "is_strong_pseudoprime: invalid base: $a" if $a < 2;
    $a %= $n if $a >= $n;
    next if $a <= 1 || $a == $n-1;
    if ($a == 2) {
      return 0 unless _miller_rabin_2($n);
      next;
    }
    push @newbases, $a;
  }
  return 1 if scalar(@newbases) == 0;
  @bases = @newbases;

  if (ref($n)) {

    my $nm1 = Msub1int($n);
    my $s = Mvaluation($nm1,2);
    my $d = Mrshiftint($nm1,$s);

    foreach my $ma (@bases) {
      my $x = Mpowmod($ma,$d,$n);
      next if $x == 1 || $x == $nm1;
      foreach (1 .. $s-1) {
        $x = Mmulmod($x,$x,$n);
        return 0 if $x == 1;
        last if $x == $nm1;
      }
      return 0 if $x != $nm1;
    }

  } else {

   my $s = 0;
   my $d = $n - 1;
   while ( ($d & 1) == 0 ) {
     $s++;
     $d >>= 1;
   }

   if ($n < MPU_HALFWORD) {
    foreach my $ma (@bases) {
      my $x = _native_powmod($ma, $d, $n);
      next if ($x == 1) || ($x == ($n-1));
      foreach (1 .. $s-1) {
        $x = ($x*$x) % $n;
        return 0 if $x == 1;
        last if $x == $n-1;
      }
      return 0 if $x != $n-1;
    }
   } else {
    foreach my $ma (@bases) {
      my $x = _powmod($ma, $d, $n);
      next if ($x == 1) || ($x == ($n-1));
      foreach (1 .. $s-1) {
        $x = ($x < MPU_HALFWORD) ? ($x*$x) % $n : _mulmod($x, $x, $n);
        return 0 if $x == 1;
        last if $x == $n-1;
      }
      return 0 if $x != $n-1;
    }
   }

  }
  1;
}


# Calculate Kronecker symbol (a|b).  Cohen Algorithm 1.4.10.
# Extension of the Jacobi symbol, itself an extension of the Legendre symbol.
sub kronecker {
  my($a, $b) = @_;
  validate_integer($a);
  validate_integer($b);
  return (abs($a) == 1) ? 1 : 0  if $b == 0;
  my $k = 1;
  if ($b % 2 == 0) {
    return 0 if $a % 2 == 0;
    my $v = 0;
    do { $b = Mrshiftint($b); $v++; } while $b % 2 == 0;
    $k = -$k if $v % 2 == 1 && ($a % 8 == 3 || $a % 8 == 5);
  }
  if ($b < 0) {
    $b = -$b;
    $k = -$k if $a < 0;
  }
  if ($a < 0) { $a = -$a; $k = -$k if $b % 4 == 3; }
  $b = _bigint_to_int($b) if ref($b) && $b <= INTMAX;
  $a = _bigint_to_int($a) if ref($a) && $a <= INTMAX;
  # Now:  b > 0, b odd, a >= 0
  while ($a != 0) {
    if ($a % 2 == 0) {
      my $v = 0;
      do { $a = Mrshiftint($a); $v++; } while $a % 2 == 0;
      $k = -$k if $v % 2 == 1 && ($b % 8 == 3 || $b % 8 == 5);
    }
    $k = -$k if $a % 4 == 3 && $b % 4 == 3;
    ($a, $b) = ($b % $a, $a);
    # If a,b are bigints and now small enough, finish as native.
    return $k * Mkronecker(_bigint_to_int($a),_bigint_to_int($b))
      if $a <= INTMAX && $b <= INTMAX && ref($a) && ref($b);
  }
  return ($b == 1) ? $k : 0;
}

sub is_qr {
  my($a, $n) = @_;
  validate_integer($a);
  validate_integer_abs($n);

  # return (defined Math::Prime::Util::sqrtmod($a,$n)) ? 1 : 0;

  return (undef,1,1)[$n] if $n <= 2;
  $a = Mmodint($a,$n) if $a >= $n || $a < 0;
  return 1 if $a <= 1;

  foreach my $f (Mfactor_exp($n)) {
    my($p,$e) = @$f;
    if ($e == 1) {
      return 0 if $p != 2 && Mkronecker($a,$p) < 0;
      next;
    }
    return 0 unless defined _sqrtmod_prime_power($a,$p,$e);
  }
  1;
}

sub _binomialu {
  my($r, $n, $k) = (1, @_);
  return ($k == $n) ? 1 : 0 if $k >= $n;
  $k = $n - $k if $k > ($n >> 1);
  foreach my $d (1 .. $k) {
    if ($r >= int(INTMAX/$n)) {
      my($g, $nr, $dr);
      $g = _gcd_ui($n, $d);   $nr = int($n/$g);   $dr = int($d/$g);
      $g = _gcd_ui($r, $dr);  $r  = int($r/$g);   $dr = int($dr/$g);
      return 0 if $r >= int(INTMAX/$nr);
      $r *= $nr;
      $r = int($r/$dr);
    } else {
      $r *= $n;
      $r = int($r/$d);
    }
    $n--;
  }
  $r;
}

sub binomial {
  my($n, $k) = @_;
  validate_integer($n);
  validate_integer($k);

  # 1. Exit early for known 0 cases, and adjust k to be positive.
  if ($n >= 0) {  return 0 if $k < 0 || $k > $n;  }
  else         {  return 0 if $k < 0 && $k > $n;  }
  $k = $n - $k if $k < 0;

  # 2. Try GMP (0.54 supports everything, 0.53 UI k, 0.22 uint32_t n and k).
  return maybetobigint(Math::Prime::Util::GMP::binomial($n,$k))
    if $Math::Prime::Util::_GMPfunc{"binomial"} &&
       (   $Math::Prime::Util::GMP::VERSION >= 0.54 ||
          ($Math::Prime::Util::GMP::VERSION >= 0.53 && !ref($k)) ||
          ($n >= 0 && $k >= 0 && $n < 4294967296 && $k < 4294967296)  );

  # TODO: consider reflection for large k (e.g. k=n-2 => k=2)
  # Also, be careful with large n and k with bigints.

  my $r;

  # 3. Try to do in integer Perl
  if (!ref($n)) {
    if ($n >= 0) {
      $r = _binomialu($n, $k);
      return $r  if $r > 0 && $r eq int($r);
    } else {
      $r = _binomialu(-$n+$k-1, $k);
      if ($r > 0 && $r eq int($r)) {
        return $r   if !($k & 1);
        return Mnegint($r);
      }
    }
  }

  # 4. Overflow.  Solve using Math::BigInt

  # Special cases, partly to work around bug in old Math::BigInt (pre 1.90)
  return 1 if $k == 0 || $k == $n;
  return canonicalized_integer($n) if $k == 1 || $k == $n-1;

  my $R;
  $n = tobigint($n) unless ref($n);

  # Older Math::BigInt isn't right for negative n.  Adjust now.
  my $negate = 0;
  if ($n < 0) {
    $n = -$n + ($k-1);
    $negate = 1 if $k & 1;
  }

  if (defined $Math::GMPz::VERSION && !ref($k)) {
    $R = Math::GMPz->new();
    if ($n < 4294967296) {
      Math::GMPz::Rmpz_bin_uiui($R, "$n", $k);
    } else {
      Math::GMPz::Rmpz_bin_ui($R, Math::GMPz->new($n), $k);
    }
  } elsif (defined $Math::GMP::VERSION && $Math::GMP::VERSION >= 2.23 && $n < 4294967296) {
    # This will silently coerce inputs to C 'long' type.
    $R = Math::GMP::bnok("$n","$k");
  } elsif ($n > INTMAX && $k < 100) {
    # This is higher performance than bnok for most cases.
    # More importantly, some versions of Math::BigInt pre-2.003003 will crash
    # on these cases, so this works around them.  See RT #153736.
    $R = Mdivint(Mfalling_factorial($n,$k),Mfactorial($k));
  } else {
    $R = Math::BigInt::bnok("$n","$k");
  }
  $R = -$R if $negate;
  canonicalized_integer($R);
}

sub binomialmod {
  my($n,$k,$m) = @_;
  validate_integer($n);
  validate_integer($k);
  validate_integer_abs($m);
  return (undef,0)[$m] if $m <= 1;

  return 1 if $k == 0 || $k == $n;
  return 0 if $n >= 0 && ($k < 0 || $k > $n);
  return 0 if $n  < 0 && ($k < 0 && $k > $n);
  return 0+!(($n-$k) & $k) if $m == 2;

  # XS should have dispatched directly to GMP binomialmod if it was available.
  # Considering it didn't, we have the unenviable task of doing this ourselves.
  #
  # Use the GMP binomialmod path directly if it has the improved implementation.
  # For older GMP, try binomial+mod so we avoid slow bigint creation here.
  #
  if (!ref($k)) {
    return maybetobigint(Math::Prime::Util::GMP::binomialmod($n,$k,$m))
      if $Math::Prime::Util::_GMPfunc{"binomialmod"} && $Math::Prime::Util::GMP::VERSION >= 0.54;
    if ($Math::Prime::Util::_GMPfunc{"binomial"} && $Math::Prime::Util::_GMPfunc{"modint"}) {
      if ($Math::Prime::Util::GMP::VERSION >= 0.53 || ($n >= 0 && $k >= 0 && $n < 4294967296 && $k < 4294967296)) {
        return maybetobigint(Math::Prime::Util::GMP::modint(Math::Prime::Util::GMP::binomial($n,$k),$m));
      }
    }
  }

  # TODO: Lucas split, etc.
  # 1. factorexp
  # 2.   bin[i] = _binomial_lucas_mod_prime_power(n, k, $f, $e)
  # 2a.            _factorialmod_without_prime
  # 3.   chinese(bin, p^e)
  # we can just run the more general code path.

  # Give up.
  return Mmodint(Mbinomial($n,$k),$m);
}

sub multifactorial {
  my($n, $k) = @_;
  validate_integer_nonneg($n);
  validate_integer_positive($k);
  return 1 if $n == 0;
  return Mfactorial($n) if $k == 1;
  return maybetobigint(Math::Prime::Util::GMP::multifactorial($n,$k))
    if $Math::Prime::Util::_GMPfunc{"multifactorial"} &&
       $Math::Prime::Util::GMP::VERSION >= 0.51 &&
       !ref($n) && !ref($k);
  # TODO: If we have Math::GMPz, we could call Rmpz_mfac_uiui(R,n,k)
  my($i, @t) = ($n);
  while (1) {
    push @t, $i;
    last if $i <= $k;
    $i = Msubint($i, $k);
  }
  Mvecprod(@t);
}
sub _falling_factorial {
  my($n,$m) = @_;
  return 1 if $m == 0;
  return canonicalized_integer($n) if $m == 1;
  return 0 if $n >= 0 && $m > $n;
  return Mvecprod($n,map { Msubint($n,$_) } 1 .. Msubint($m,1))  if $m < 250;
  Mmulint(Mbinomial($n,$m),Mfactorial($m));
}
sub falling_factorial {
  my($n,$m) = @_;
  validate_integer($n);
  validate_integer_nonneg($m);
  _falling_factorial($n,$m);
}
sub rising_factorial {
  my($n,$m) = @_;
  validate_integer($n);
  validate_integer_nonneg($m);
  _falling_factorial(Mvecsum($n,$m,-1),$m);
}

sub factorial {
  my($n) = @_;
  validate_integer_nonneg($n);
  return (1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800,479001600)[$n]
    if $n <= 12;
  croak "factorial: n must fit in native unsigned integer" if ref($n);

  my $r = tobigint(1);   # make sure $_BIGINT is loaded.

  if ($_BIGINT eq 'Math::GMPz') {
    $r = Math::GMPz->new();
    Math::GMPz::Rmpz_fac_ui($r, $n);
  } elsif ($_BIGINT eq 'Math::GMP') {
    $r = Math::GMP::bfac($n);
  } elsif ($Math::Prime::Util::_GMPfunc{"factorial"}) {
    $r = Math::Prime::Util::GMP::factorial($n);
  } else {
    $r = Math::BigInt->new("$n")->bfac();
  }
  canonicalized_integer($r);
}

sub factorialmod {
  my($n,$m) = @_;
  validate_integer_nonneg($n);
  validate_integer_abs($m);
  return (undef,0)[$m] if $m <= 1;
  return 0 if $n >= $m || $m == 1;

  return maybetobigint(Math::Prime::Util::GMP::factorialmod($n,$m))
    if $Math::Prime::Util::_GMPfunc{"factorialmod"} && !ref($n) && $n <= SINTMAX;

  return Mmodint(factorial($n),$m) if $n <= 10;

  my($F, $N, $m_prime) = (1, $n, Mis_prime($m));

  # Check for Wilson's theorem letting us go backwards
  $n = $m-$n-1 if $m_prime && $n > Mrshiftint($m);
  return ($n == 0) ? Msubint($m,1) : 1  if $n < 2;

  if ($n > 100 && !$m_prime) {   # Check for a composite that leads to zero
    my $maxpk = 0;
    foreach my $f (Mfactor_exp($m)) {
      my $pk = Mmulint($f->[0],$f->[1]);
      $maxpk = $pk if $pk > $maxpk;
    }
    return 0 if $n >= $maxpk;
  }

  my($t,$e);
  Mforprimes( sub {
    ($t,$e) = ($n,0);
    while ($t > 0) {
      $t = int($t/$_);
      $e += $t;
    }
    $F = Mmulmod($F,Mpowmod($_,$e,$m),$m);
  }, 2, $n >> 1);
  Mforprimes( sub {
    $F = Mmulmod($F, $_, $m);
  }, ($n >> 1)+1, $n);

  # Adjust for Wilson's theorem if we used it
  if ($n != $N && $F != 0) {
    $F = Msubmod($m, $F, $m) if !($n & 1);
    $F = Minvmod($F, $m);
  }

  $F;
}

sub subfactorial {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "subfactorial: n must fit in native signed integer" if $n > SINTMAX;
  if ($n <= 3) { return ($n == 0) ? 1 : $n-1; }
  my $r = 0;
  for my $k (2..$n) {
    $r = Mmulint($r,$k);
    if ($k&1) { $r--; } else { $r++; }
  }
  $r;
}

sub catalan_number {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "catalan_number: n must fit in native signed integer" if $n > SINTMAX;
  return 1 if $n <= 1;
  # C(n) = binomial(2n,n) / (n+1)
  Mdivint(Mbinomial(Mmulint(2,$n), $n), Madd1int($n));
}

sub bell_number {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "bell_number: n must fit in native signed integer" if $n > SINTMAX;
  # Bell triangle: B(k) is the first element of row k.
  my @row = (1);
  @row = vecprefixsum($row[-1],@row)  for 1 .. $n;
  return $row[0];
}

my $_fubinis = [1,1,3,13,75];
_register_free_sub(sub { $_fubinis = [1,1,3,13,75]; });
sub _add_fubini {  # Add the next Fubini sequence term to an array reference.
  my($A)= @_;
  my $N = @$A;

  # Faster method from Daniel Șuteu.
  # 1..400   no-GMP   GMP     Math::GMPz
  # old      51.82    13.95    0.804
  # new      35.73     3.79    0.380

  my($t,$x) = (1);
  push @$A, Mvecsum(map { $x = Smulint($t, $A->[$_]);
                          $t = Smulint($t, $N - $_);
                          $t = Sdivint($t, $_+1);
                          $x } 0..$N-1);
}
sub fubini {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "fubini: n must fit in native signed integer" if $n > SINTMAX;

  my $cmax = $n < 500 ? $n : 500;
  _add_fubini($_fubinis) until defined $_fubinis->[$cmax];
  return canonicalized_integer($_fubinis->[$n]) if defined $_fubinis->[$n];

  my @F = @$_fubinis;  # copy the cached values to our own.
  _add_fubini(\@F) until defined $F[$n];
  canonicalized_integer($F[$n]);
}


my $_A000792;
my $_A005245 = [0,1,2,3];
sub _free_integer_complexity {
  ($_A000792, $_A005245) = (undef, [0,1,2,3]);
}
_register_free_sub(\&_free_integer_complexity);
sub _expand_A005245 {  # Based on Martin N. Fuller's code from OEIS.
  my($A, $n) = @_;

  my $G = $_A000792;
  if (!defined $G) {
    my $calcg = sub { my($n,$res)=(shift,1); while ($n >= 5 || $n == 3) { $res=Mmulint($res,3); $n -= 3; } Mlshiftint($res,$n >> 1); };
    $G = [map { $calcg->($_) } 0 .. 127];
    $_A000792 = $G;
  }

  my $first = @$A;
  return if $first > $n;

  $A->[$_] = 127 for $first .. $n;

  # Calcs for first .. n based on existing data
  for my $i (2 .. $first-1) {
    my $ij = $i;
    for my $j (2 .. $i) {
      $ij += $i;
      last if $ij > $n;
      next if $ij < $first;
      $A->[$ij] = $A->[$i] + $A->[$j] if $A->[$i]+$A->[$j] < $A->[$ij];
    }
  }
  # Now complete the rest
  for my $i ($first .. $n) {
    my($t,$k) = ($A->[$i-1],1);
    $A->[$i] = $t+1 if $t+1 < $A->[$i];
    $k++ while $k < ($t>>1) && $G->[$k+1]+$G->[$t-$k-1] >= $i;
    for my $j (6 .. $G->[$k]) {  # 2-5 cannot be better than 1
      $A->[$i] = $A->[$j] + $A->[$i-$j] if $A->[$j]+$A->[$i-$j] < $A->[$i];
    }
    my $ij = $i;
    for my $j (2 .. $i) {
      $ij += $i;
      last if $ij > $n;
      $A->[$ij] = $A->[$i] + $A->[$j] if $A->[$i]+$A->[$j] < $A->[$ij];
    }
  }
  1;
}
sub integer_complexity {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "integer_complexity: n must fit in native signed integer"
    if $n > SINTMAX;
  if ($n == 0) {  # clear the cache in addition to returning undef
    _free_integer_complexity();
    return undef;
  }
  my $A = $_A005245;
  _expand_A005245($A, $n+1024) unless defined $A->[$n];
  $A->[$n];
}


# Rational maps

sub _rational_cfrac {
  my($num,$den,$non_reduce_ok) = @_;
  my @CF;
  while ($den > 0) {
    my($quo,$rem) = Mtdivrem($num,$den);
    ($num,$den) = ($den,$rem);
    push @CF, $quo;
  }
  croak "Rational must be reduced" unless $num == 1 || $non_reduce_ok;
  @CF;
}

  # https://kconrad.math.uconn.edu/blurbs/ugradnumthy/contfrac-neg-invert.pdf
sub _negcfrac {
  my(@CF) = @_;
  my $neg0 = Mnegint($CF[0]);
  if (@CF == 1) {
    $CF[0] = $neg0;
  } elsif ($CF[1] == 1) {
    splice(@CF, 0, 3, Msub1int($neg0), Madd1int($CF[2]));
  } else {
    splice(@CF, 0, 2, Msub1int($neg0), 1, Msub1int($CF[1]));
  }
  @CF;
}

sub contfrac {
  my($num,$den) = @_;
  validate_integer($num);
  validate_integer_positive($den);

  my @CF = _rational_cfrac(Mabsint($num),$den,1);
  return ($num >= 0)  ?  @CF  :  _negcfrac(@CF);
}

sub from_contfrac {
  return (0,1) unless @_;

  my $b0 = shift @_;
  validate_integer($b0);
  canonicalize_integers(\$b0);

  my($A0,$A1,$B0,$B1) = (1,$b0,0,1);

  while (@_) {
    my $bi = shift @_;
    validate_integer_positive($bi);
    ($A0,$A1) = ($A1, Mmuladdint($bi, $A1, $A0));
    ($B0,$B1) = ($B1, Mmuladdint($bi, $B1, $B0));
  }
  return ($A1,$B1);
}

sub convergents {
  return wantarray ? () : 0 unless @_;
  my @cf = @_;    # copy so validate can normalize in-place (args may be read-only)
  validate_integer($cf[0]);
  validate_integer_positive($cf[$_]) for 1..$#cf;

  my @result;
  my($p0,$q0) = (1, 0);        # convergent_{-1}
  my($p1,$q1) = ($cf[0], 1);   # convergent_0
  canonicalize_integers(\$p1);

  push @result, [$p1, $q1];
  for my $i (1..$#cf) {
    my $a = $cf[$i];
    my($p2,$q2) = (Mmuladdint($a, $p1, $p0), Mmuladdint($a, $q1,$q0));
    push @result, [$p2, $q2];
    ($p0,$q0) = ($p1,$q1);
    ($p1,$q1) = ($p2,$q2);
  }
  @result;
}

sub bestrational {
  my($x, $dbound) = @_;
  validate_integer_positive($dbound);
  croak "bestrational: first argument must be numeric"
    if !defined $x || (!ref($x) && !looks_like_number($x));
  croak "bestrational: first argument must be a finite real number"
    if !ref($x) && $x =~ /(?:inf|nan)/i;

  # In case they gave us a bigint
  if (ref($x) eq 'Math::BigFloat') {
    $x = $x->copy;
  } elsif (ref($x)) {
    $x = $x <= INTMAX && $x >= INTMIN ? _bigint_to_int($x)
                                      : _upgrade_to_float("$x");
  }
  # x is now a BigFloat or native or string.  Check dbound.

  # This can overshoot a lot but better than not getting it right.
  my $maxl = length("$dbound")>length("$x") ? length("$dbound") : length("$x");
  my $prec = $maxl + 2;

  $x = _upgrade_to_float("$x") if !ref($x) && $prec > 15;
  if (ref($x)) {
    my $acc = _find_big_acc($x);
    $x->accuracy($prec) if $acc < $prec;
  } else {
    $x = 0.0 + $x;
  }
  croak "bestrational: first argument must be a finite real number"
    unless $x*0 == 0;

  my $neg = ($x < 0);
  my $ax = $neg ? -$x : $x;

  my($p0,$q0) = (1, 0);
  my($p1,$q1) = (Mtoint($ax), 1);   # convergent_0 = floor(|x|)

  my $rem = $ax - $p1;
  # Threshold: loop until rem is negligible at working precision.
  # The q2>dbound check (inside the loop) is the real termination condition.
  # A dbound-based threshold is wrong: even when a>dbound we still need to
  # run the semiconvergent check before breaking.
  my $thresh = ref($x) ? Math::BigFloat->new("1e-" . ($prec - 2))
                       : 1e-15;
  while ($rem > $thresh) {
    $rem  = ref($x) ? Math::BigFloat->bone->bdiv($rem) : 1.0/$rem;
    my $a = Mtoint($rem);
    $rem -= $a;

    my($p2,$q2) = (Mmuladdint($a,$p1,$p0), Mmuladdint($a,$q1,$q0));

    if ($q2 > $dbound) {
      # Next convergent overshoots; check best semiconvergent
      my $m = Mdivint(Msubint($dbound,$q0),$q1);
      if ($m >= 1) {
        my($ps,$qs)=(Mmuladdint($m,$p1,$p0),Mmuladdint($m,$q1,$q0));
        # Is ps/qs closer than p1/q1?  Compare cross-multiplied absolute errors.
        my($pserr,$p1err);
        if (ref($ax)) {
          $pserr = abs($ax*$qs - $ps) * $q1;
          $p1err = abs($ax*$q1 - $p1) * $qs;
        } else {
          my($nps,$nqs,$np1,$nq1) =
            map { 0.0 + "$_" } ($ps,$qs,$p1,$q1);
          $pserr = abs($nps - $ax*$nqs) * $nq1;
          $p1err = abs($np1 - $ax*$nq1) * $nqs;
        }
        if ($pserr < $p1err) {
          ($p1,$q1) = ($ps,$qs);
        }
      }
      last;
    }

    ($p0,$q0) = ($p1,$q1);
    ($p1,$q1) = ($p2,$q2);
  }

  $p1 = Mnegint($p1) if $neg;
  ($p1,$q1);
}

sub next_calkin_wilf {
  my($num,$den) = @_;
  validate_integer_positive($num);
  validate_integer_positive($den);
  croak "next_calkin_wilf: rational must be reduced" if Mgcd($num,$den) != 1;
  my $prod = Mvecprod(2, $den, Mdivint($num,$den));
  my $sum = Msubint(Maddint($prod, $den), $num);
  (canonicalized_integer($den), $sum);
}
sub next_stern_brocot {
  my($num,$den) = @_;
  validate_integer_positive($num);
  validate_integer_positive($den);
  croak "next_stern_brocot: rational must be reduced" if Mgcd($num,$den) != 1;
  # There should be a better solution
  nth_stern_brocot(Madd1int(stern_brocot_n($num,$den)));
}

sub calkin_wilf_n {
  my($num,$den) = @_;
  validate_integer_positive($num);
  validate_integer_positive($den);

  my @CF = _rational_cfrac($num,$den);
  # Note:  vecsum(@CF) gives the number of bits in the output
  croak "calkin_wilf_n: too many bits in output" if Mvecsum(@CF) > SINTMAX;

  $CF[-1]--;
  my $bitstr = '1';
  $bitstr .= (1-($_%2)) x $CF[$_]  for reverse 0 .. $#CF;
  return Mfromdigits($bitstr,2);
}
sub stern_brocot_n {
  my($num,$den) = @_;
  validate_integer_positive($num);
  validate_integer_positive($den);
  my @CF = _rational_cfrac($num,$den);
  croak "stern_brocot_n: too many bits in output" if Mvecsum(@CF) > SINTMAX;
  $CF[-1]--;
  my $bitstr = '1';
  $bitstr .= (1-($_%2)) x $CF[$_]  for 0 .. $#CF;
  return Mfromdigits($bitstr,2);
}

sub nth_calkin_wilf {
  my($n) = @_;
  validate_integer_positive($n);

  my @M = (1,0);
  $M[$_] = Mvecsum(@M) for split(//, Mtodigitstring($n,2));
  ($M[1],$M[0]);
}
sub nth_stern_brocot {
  my($n) = @_;
  validate_integer_positive($n);

  my @M = (1,0);
  my @bits = split(//,Mtodigitstring($n,2));
  $M[$_] = Mvecsum(@M) for 1,reverse(@bits[1..$#bits]);
  ($M[1],$M[0]);
}

sub nth_stern_diatomic {
  my ($n) = @_;
  validate_integer_nonneg($n);
  my @M = (1,0);
  $M[$_] = Mvecsum(@M) for split(//, Mtodigitstring($n,2));
  $M[1];
}

sub farey {
  my($n,$k) = @_;
  validate_integer_positive($n);
  my $len = Madd1int(Math::Prime::Util::sumtotient($n));

  my($p0, $q0, $p1, $q1, $p2, $q2, $j) = (0,1,1,$n);

  if (defined $k) {
    validate_integer_nonneg($k);
    return undef if $k >= $len;
    if ($k > Mdivint($len, 2)) {
      ($p0, $q0, $p1, $q1) = (1, 1, Msub1int($n), $n);
      $k = Msubint(Msub1int($len), $k);
    }
    for (1 .. $k) {
      $j = Mdivint(Maddint($q0, $n), $q1);
      $p2 = Mmulsubint($j, $p1, $p0);
      $q2 = Mmulsubint($j, $q1, $q0);
      ($p0, $q0, $p1, $q1) = ($p1, $q1, $p2, $q2);
    }
    return [$p0,$q0];
  }

  return $len unless wantarray;

  my @V;
  for (1 .. $len) {
    push @V, [$p0, $q0];
    $j = Mdivint(Maddint($q0, $n), $q1);
    $p2 = Mmulsubint($j, $p1, $p0);
    $q2 = Mmulsubint($j, $q1, $q0);
    ($p0, $q0, $p1, $q1) = ($p1, $q1, $p2, $q2);
  }
  @V;
}

# Uses gcdext to find next entry with only one point.
sub next_farey {
  my($n,$frac) = @_;
  validate_integer_positive($n);
  croak "next_farey second argument not an array reference"
    unless _is_aref($frac);
  croak "next_farey: expected 2-element array reference"
    unless @$frac == 2;
  my($p,$q) = @$frac;
  validate_integer_nonneg($p);
  validate_integer_positive($q);
  return undef if $p >= $q;

  my $g = Mgcd($p,$q);
  ($p,$q) = (Mdivint($p,$g),Mdivint($q,$g)) if $g != 1;

  # The single-step formula requires p/q to be an entry in F_n.  Otherwise
  # use rank/select to find the first sequence entry greater than p/q.
  return farey($n, farey_rank($n,[$p,$q])) if $q > $n;

  my($u,$v) = Mgcdext($p,$q);
  my $d = Mmulsubint(Mdivint(Maddint($n,$u),$q),$q,$u);
  my $c = Mdivint(Mmuladdint($d,$p,1),$q);
  [$c,$d];
}

# Return sum_{i=0..n-1} floor((a*i + b) / m).
# This is the standard Euclidean floor-sum reduction: peel off whole
# multiples when a >= m or b >= m, then transpose the remaining lattice
# count so the arguments shrink like the Euclidean algorithm.  It runs in
# logarithmic time and uses constant memory.
#
# farey_rank calls this as _floor_sum(v, q, p, p-1), which equals:
#   sum_{r=1..v} floor((p*r - 1) / q)
sub _floor_sum {
  my($n, $m, $a, $b) = @_;
  my $sum = 0;

  while ($n > 0) {
    if ($a >= $m) {
      my($q, $r) = Mdivrem($a, $m);
      my $tri = Mdivint(Mmulint($n, Msub1int($n)), 2);
      $sum = Maddint($sum, Mmulint($tri, $q));
      $a = $r;
    }
    if ($b >= $m) {
      my($q, $r) = Mdivrem($b, $m);
      $sum = Maddint($sum, Mmulint($n, $q));
      $b = $r;
    }
    my $y = Maddint(Mmulint($a, $n), $b);
    last if $y < $m;
    ($n, $b) = Mdivrem($y, $m);
    ($m, $a) = ($a, $m);
  }
  $sum;
}

sub floor_sum {
  my($n, $m, $a, $b) = @_;
  validate_integer_nonneg($n);
  validate_integer_positive($m);
  validate_integer_nonneg($a);
  validate_integer_nonneg($b);
  canonicalized_integer(_floor_sum($n, $m, $a, $b));
}

sub farey_rank {
  my($n,$frac) = @_;
  validate_integer_positive($n);
  croak "farey_rank second argument not an array reference"
    unless _is_aref($frac);
  croak "farey_rank: expected 2-element array reference"
    unless @$frac == 2;
  my($p,$q) = @$frac;
  validate_integer_nonneg($p);
  validate_integer_positive($q);

  return 0 if $p == 0;
  if ($p >= $q) {
    my $len = Madd1int(Math::Prime::Util::sumtotient($n));
    return ($p == $q) ? Msub1int($len) : $len;
  }

  my $g = Mgcd($p,$q);
  ($p,$q) = (Mdivint($p,$g),Mdivint($q,$g)) if $g != 1;

  my $pm1 = Msub1int($p);
  my $sum = 1;

  # Count reduced fractions below p/q using Mobius inversion:
  #   1 + sum_{d=1..n} mu(d) * sum_{m=1..floor(n/d)} floor((p*m-1)/q)
  # Group by floor(n/d), so we need only O(sqrt(n)) floor sums.
  if ($n <= 1_000_000) {
    my @mertens = (0);
    push @mertens, $mertens[-1] + $_ for Mmoebius(1, $n);

    for (my $lo = 1; $lo <= $n; ) {
      my $v = Mdivint($n, $lo);
      my $hi = Mdivint($n, $v);
      my $mdelta = $mertens[0+$hi] - $mertens[0+Msub1int($lo)];
      $sum = Maddint($sum, Mmulint($mdelta, Mfloor_sum($v, $q, $p, $pm1)))
        if $mdelta != 0;
      $lo = Madd1int($hi);
    }
  } else {
    my %mcache = (0 => 0);
    my $mertens = sub {
      my $x = shift;
      return $mcache{$x} if exists $mcache{$x};
      $mcache{$x} = Mmertens($x);
    };

    for (my $lo = 1; $lo <= $n; ) {
      my $v = Mdivint($n, $lo);
      my $hi = Mdivint($n, $v);
      my $mdelta = Msubint($mertens->($hi), $mertens->(Msub1int($lo)));
      $sum = Maddint($sum, Mmulint($mdelta, Mfloor_sum($v, $q, $p, $pm1)))
        if $mdelta != 0;
      $lo = Madd1int($hi);
    }
  }
  canonicalized_integer($sum);
}

# End of Rational maps


sub _is_perfect_square {
  my($n) = @_;
  return (1,1,0,0,1)[$n] if $n <= 4;

  if (ref($n)) {
    return 0 if ((1 << Mmodint($n,32)) & 0xfdfcfdec);
    my $sq = Msqrtint($n);
    return 1 if Mmulint($sq,$sq) == $n;
  } else {
    return 0 if (1 << ($n & 31)) & 0xfdfcfdec;
    my $sq = $n < 562949953421312 ? int(sqrt($n)) : Msqrtint($n);
    return 1 if ($sq*$sq) == $n;
  }
  0;
}

sub is_primitive_root {
  my($a, $n) = @_;
  validate_integer($a);
  validate_integer_abs($n);

  return (undef,1)[$n] if $n <= 1;
  $a = Mmodint($a, $n) if $a < 0 || $a >= $n;
  return 0+($a == $n-1) if $n <= 4;
  return 0 if $a <= 1;

  # my $order = Mznorder($a,$n);  return 0 unless defined $order;  return 0+($order == Mtotient($n));

  if (Mis_even($n)) {
    return 0 if ($n % 4) == 0; # n can't still be even after we shift it
    return 0 if Mis_even($a);  # n and a cannot both be even
    $n = Mrshiftint($n);       # a is odd, so it is a primroot of p^k also
  }
  return 0 if Mgcd($a, $n) != 1;
  return 0 if _is_perfect_square($a);

  my ($p,$k,$phi);
  $k = Mis_prime_power($n,\$p);
  return 0 if !$k;
  $n = $p;
  $phi = Msub1int($n);
  return 0 if $k > 1 && Mpowmod($a, $phi, Mmulint($p,$p)) == 1;

  return 0 if Mkronecker($a,$n) != -1;
  return 0 if ($phi % 3) == 0 && Mpowmod($a,Mdivint($phi,3),$n) == 1;
  return 0 if ($phi % 5) == 0 && Mpowmod($a,Mdivint($phi,5),$n) == 1;
  foreach my $f (Mfactor_exp($phi)) {
    my $fp = $f->[0];
    return 0 if $fp > 5 && Mpowmod($a, Mdivint($phi,$fp), $n) == 1;
  }
  1;
}

sub _znorder_prime_power {
  my($a, $p, $e, $pe) = @_;
  my $amod = Mmodint($a, $pe);
  return 1 if $amod <= 1;

  if ($p == 2) {
    return 1 if $e <= 1;
    return Mmodint($amod, 4) == 1 ? 1 : 2 if $e == 2;
    if (Mmodint($amod, 4) == 1) {
      my $s = Mvaluation(Msubint($amod, 1), 2);
      return Mpowint(2, $e > $s ? $e - $s : 0);
    } else {
      my $s = Mvaluation(Maddint($amod, 1), 2);
      return Mpowint(2, $e > $s ? $e - $s : 1);
    }
  }

  # p is odd.  Compute ord_p(a) by starting with p-1 and removing unneeded factors.
  my $phi = Msubint($p, 1);
  my $ord = $phi;
  for my $f (Mfactor_exp($phi)) {
    my $q = $f->[0];
    while (Mmodint($ord, $q) == 0) {
      my $cand = Mdivint($ord, $q);
      last if Mpowmod($amod, $cand, $p) != 1;
      $ord = $cand;
    }
  }
  if ($e > 1) {
    # Lift ord_p(a) to ord_{p^e}(a) using LTE:
    #   ord_{p^e}(a) = ord_p(a) * p^max(0, e - v_p(a^ord_p(a)-1)).
    my $s = 1;
    my $p_pow = Mmulint($p, $p);
    while ($s < $e && Mpowmod($a, $ord, $p_pow) == 1) {
      $s++;
      $p_pow = Mmulint($p_pow, $p);
    }
    $ord = Mmulint($ord, Mpowint($p, $e - $s)) if $e > $s;
  }
  $ord;
}

sub znorder {
  my($a, $n) = @_;
  validate_integer($a);
  validate_integer_abs($n);
  return (undef,1)[$n] if $n <= 1;
  $a = Mmodint($a, $n);
  return undef if $a <= 0;
  return 1 if $a == 1;

  return undef if Mgcd($a, $n) > 1;

  # Factor n, compute znorder mod each prime power, LCM the results.
  # This is much faster than working mod n because each p^e is smaller.
  my $order = 1;
  foreach my $fn (Mfactor_exp($n)) {
    my($p, $e) = @$fn;
    my $pe = ($e == 1) ? $p : Mpowint($p, $e);
    my $k = _znorder_prime_power($a, $p, $e, $pe);
    $order = Mlcm($order, $k);
  }
  $order;
}

sub _dlp_trial {
  my ($a,$g,$p,$limit) = @_;
  $limit = $p if !defined $limit || $limit > $p;

  if ($limit < 1_000_000_000) {
    my $t = $g;
    for my $k (1 .. $limit) {
      return $k if $t == $a;
      $t = Mmulmod($t, $g, $p);
    }
    return undef;
  }

  ($a, $g, $p, $limit) = map { tobigint($_) } ($a, $g, $p, $limit);
  my $t = tobigint($g);
  for (my $k = tobigint(1); $k <= $limit; $k++) {
    return Maddint($k,0) if $t == $a;
    $t *= $g;
    $t %= $p;
  }
  return undef;
}
sub _dlp_bsgs {
  my ($a,$g,$p,$gorder,$_verbose) = @_;
  my $invg = Minvmod($g, $p);
  return 0 unless defined $invg;
  my $size = defined($gorder) ? $gorder : Msubint($p, 1);
  my $N = Madd1int(Msqrtint($size));
  # Limit for time and space.
  my $b = $N > 4_000_000 ? 4_000_000 : $N;

  my %hash;
  my $am = 1;
  my $gm = Mpowmod($invg, $N, $p);
  my $key = $a;
  my $r;

  print "  BSGS starting $b loops\n" if $_verbose > 1;
  foreach my $m (0 .. $b) {
    # Baby Step
    if ($m <= $N) {
      $r = $hash{"$am"};
      if (defined $r) {
        print "  bsgs found in stage 1 after $m tries\n" if $_verbose;
        $r = Mmuladdmod($r, $N, $m, $p);
        return $r;
      }
      $hash{"$am"} = $m;
      $am = Mmulmod($am,$g,$p);
      if ($am == $a) {
        print "  bsgs found during bs\n" if $_verbose;
        return $m+1;
      }
    }

    # Giant Step
    $r = $hash{"$key"};
    if (defined $r) {
      print "  bsgs found in stage 2 after $m tries\n" if $_verbose;
      $r = Mmuladdmod($m, $N, $r, $p);
      return $r;
    }
    $hash{"$key"} = $m;
    $key = Mmulmod($key,$gm,$p);
  }
  0;
}

sub _znlog_prime_power {
  my ($delta, $gamma, $n, $p, $e, $_verbose) = @_;
  # Find k in [0, p^e) with gamma^k == delta (mod n), where gamma has order p^e.
  # Uses Pohlig-Hellman digit extraction: e inner DLPs each of order p.
  my $pe     = Mpowint($p, $e);
  my $gamma0 = Mpowmod($gamma, Mpowint($p, $e-1), $n);  # has order p
  my $k = 0;
  for my $j (0 .. $e-1) {
    # h = (delta * gamma^{-k})^{p^{e-1-j}} mod n
    my $t = ($k == 0)
      ? $delta
      : Mmulmod($delta, Mpowmod($gamma, Msubint($pe, $k), $n), $n);
    my $h = ($j == $e-1)
      ? $t
      : Mpowmod($t, Mpowint($p, $e-1-$j), $n);
    # Solve gamma0^{xj} == h (mod n), xj in {0..p-1}
    my $xj;
    if ($h == 1) {
      $xj = 0;
    } else {
      $xj = _znlog_solve($h, $gamma0, $n, $p, $_verbose);
      return undef unless defined $xj;
    }
    $k = Mmuladdint($xj, Mpowint($p, $j), $k);
  }
  $k;
}

sub _znlog_solve {
  my($a,$g,$n,$gorder,$_verbose) = @_;
  ($a,$g,$n,$gorder) = map { tobigint($_) } ($a,$g,$n,$gorder);
  my $x = _dlp_bsgs($a, $g, $n, $gorder, $_verbose);
  return canonicalized_integer($x) if Mpowmod($g,$x,$n) == $a;
  print "  BSGS giving up\n" if $x == 0 && $_verbose;
  print "  BSGS incorrect answer $x\n" if $x > 0 && $_verbose > 1;
  $x = _dlp_trial($a, $g, $n, Msub1int($gorder));
  canonicalized_integer($x);
}

sub znlog {
  my($a, $g, $n) = @_;
  validate_integer($a);
  validate_integer($g);
  validate_integer_abs($n);
  return (undef,0)[$n] if $n <= 1;
  $a = Mmodint($a, $n);
  $g = Mmodint($g, $n);
  if ($g == 0) { return $a == 0 ? 1 : $a == 1 ? 0 : undef }
  if ($g == 1) { return $a == 1 ? 0 : undef; }
  return 0 if $a == 1;

  my $_verbose = getconfig()->{'verbose'};

  if ($a == 0) {
    return undef if Mis_prime($n);
    my $radn = squarefree_kernel($n);
    return undef if $g % $radn != 0;
    my $k = 1;
    for my $pe (Mfactor_exp($n)) {
      my ($q, $e) = @$pe;
      my $vg = Mvaluation($g, $q);
      my $ki = Mcdivint($e,$vg);
      $k = $ki if $ki > $k;
    }
    return $k;
  }

  { # Before factoring n in znorder, optimistically look for a small k.
    my $k = _dlp_trial($a, $g, $n, 200);
    return $k if defined $k || $n <= 200;;
  }

  my $gorder = Mznorder($g,$n);
  if (!defined $gorder) {
    # n is composite AND g is not coprime to n
    print "  znlog gorder undefined, trial to $n\n" if $_verbose;
    return _dlp_trial($a,$g,$n);
  } else {
    return undef if Mpowmod($a,$gorder,$n) != 1;
  }

  if (!Mis_prime($gorder)) {  # PH Silver-Pohlig-Hellman
    my($k,@kmod);
    foreach my $f (Mfactor_exp($gorder)) {
      my ($p, $e) = @$f;
      my $P = Mpowint($p, $e);
      my $G = Mdivint($gorder, $P);
      my $delta = Mpowmod($a, $G, $n);
      if ($delta == 1) {
        $k = 0;
      } else {
        return undef if Mpowmod($delta, $P, $n) != 1;
        my $gamma = Mpowmod($g, $G, $n);
        $k = _znlog_prime_power($delta, $gamma, $n, $p, $e, $_verbose);
        return undef unless defined $k;
      }
      push @kmod, [$k, $P];
    }
    $k = Mchinese(@kmod);
    return defined $k && Mpowmod($g, $k, $n) == $a  ?  $k  : undef;
  }

  _znlog_solve($a, $g, $n, $gorder, $_verbose);
}

sub znprimroot {
  my($n) = @_;
  validate_integer_abs($n);
  return (undef,0,1,2,3)[$n] if $n <= 4;
  return if $n % 4 == 0;

  my $iseven = Mis_even($n);
  $n = Mrshiftint($n) if $iseven;

  my($k,$p);
  $k = Mis_prime_power($n, \$p);
  return if $k < 1;
  return 5 if $p == 3 && $iseven;
  my $ispow = ($k > 1);

  my $phi = Msub1int($p);
  my $psquared = $ispow ? Mmulint($p,$p) : 0;

  my @phidivfac = map  { Mdivint($phi, $_) }
                  grep { $_ > 2 }
                  map  { $_->[0] }  Mfactor_exp($phi);
  my $a = 1;
  while (1) {
    $a += $iseven ? 2 : 1;
    return if $a >= $p;
    next if $a == 4 || $a == 8 || $a == 9;
    next if Mkronecker($a,$p) != -1;
    next if Mvecany(sub { Mpowmod($a,$_,$p) == 1 }, @phidivfac);
    return $a unless $ispow && Mpowmod($a,$phi,$psquared) == 1;
  }
}

sub qnr {
  my($n) = @_;
  validate_integer_abs($n);
  return (undef,1,2)[$n] if $n <= 2;

  return 2 if Mkronecker(2,$n) == -1;

  if (Mis_prime($n)) {
    for (my $a = 3; $a < $n; $a = Mnext_prime($a)) {
      return $a if Mkronecker($a,$n) == -1;
    }
  } else {
    if ($n % 2 == 0) {
      my $e = Mvaluation($n, 2);
      $n >>= $e;
      return 2 if $n == 1 || $e >= 2;
    }
    return 2 if !($n%3) || !($n%5) || !($n%11) || !($n%13) || !($n%19);
    my @F = Mfactor_exp($n);
    for (my $a = 2; $a < $n; $a = Mnext_prime($a)) {
      for my $pe (@F) {
        my $p = $pe->[0];
        return $a if $a < $p && Mkronecker($a,$p) == -1;
      }
    }
  }
  0;
}


# Find first D in sequence (5,-7,9,-11,13,-15,...) where (D|N) == -1
sub _lucas_selfridge_params {
  my($n) = @_;

  # D is typically quite small: 67 max for N < 10^19.  However, it is
  # theoretically possible D could grow unreasonably.  I'm giving up at 4000M.
  my $d = 5;
  my $sign = 1;
  while (1) {
    my $gcd = Mgcd($d, $n);
    return (0,0,0) if $gcd > 1 && $gcd != $n;  # Found divisor $d
    my $j = Mkronecker($d * $sign, $n);
    last if $j == -1;
    $d += 2;
    croak "Could not find Jacobi sequence for $n" if $d > 4_000_000_000;
    $sign = -$sign;
  }
  my $D = $sign * $d;
  my $P = 1;
  my $Q = int( (1 - $D) / 4 );
  ($P, $Q, $D)
}

sub _lucas_extrastrong_params {
  my($n, $increment) = @_;
  $increment = 1 unless defined $increment;
  croak "internal lucas, increment $increment" if $increment < 1;

  my ($P, $Q, $D) = (3, 1, 5);
  while (1) {
    my $gcd = Mgcd($D, $n);
    return (0,0,0) if $gcd > 1 && $gcd != $n;  # Found divisor $d
    last if Mkronecker($D, $n) == -1;
    $P += $increment;
    croak "Could not find Jacobi sequence for $n" if $P > 65535;
    $D = $P*$P - 4;
  }
  ($P, $Q, $D);
}

# returns U_k, V_k, Q_k all mod n
sub lucas_sequence {
  my($n, $P, $Q, $k) = @_;
  validate_integer_positive($n);
  validate_integer($P);
  validate_integer($Q);
  validate_integer_nonneg($k);

  return (0,0,0) if $n == 1;

  return maybetobigintall(Math::Prime::Util::GMP::lucas_sequence($n,$P,$Q,$k))
    if $Math::Prime::Util::_GMPfunc{"lucas_sequence"} &&
       $Math::Prime::Util::GMP::VERSION >= 0.53 &&
       !ref($P) && $P > INTMIN && $P <= SINTMAX &&
       !ref($Q) && $Q > INTMIN && $Q <= SINTMAX;

  return maybetobigintall(Math::Prime::Util::GMP::lucas_sequence($n,$P,$Q,$k))
    if $Math::Prime::Util::_GMPfunc{"lucas_sequence"} &&
       $Math::Prime::Util::GMP::VERSION >= 0.13 &&
       !ref($P) && $P > INTMIN && $P <= SINTMAX &&
       !ref($Q) && $Q > INTMIN && $Q <= SINTMAX &&
       Mcmpint($n,Mabsint($P)) > 0 &&
       Mcmpint($n,Mabsint($Q)) > 0 &&
       Mcmpint(Mmulsubint($P,$P,Mmulint(4,$Q)),0) != 0;

  return (lucasuvmod($P,$Q,$k,$n), Mpowmod($Q,$k,$n));
}

sub lucasuv {
  my($P, $Q, $k) = @_;
  validate_integer($P);
  validate_integer($Q);
  validate_integer_nonneg($k);

  return (0,2) if $k == 0;

  # Do this very generic.  Optimize later if needed (D=0,Q=1,Q=-1,n odd).

  ($P,$Q) = map { tobigint($_) } ($P,$Q);
  my($Uh, $Vl, $Vh, $Ql, $Qh) = map { tobigint($_) } (1, 2, $P, 1, 1);

  my $s = 0;
  my @kbits = Mtodigits($k, 2);
  while ($kbits[-1] == 0) { $s++; pop @kbits; }  # Remove trailing zeros.
  pop @kbits;                                    # Remove trailing 1.

  foreach my $bit (@kbits) {
    $Ql *= $Qh;
    if ($bit) {
      $Qh = $Ql * $Q;
      $Uh = $Uh * $Vh;
      $Vl = $Vh * $Vl - $P * $Ql;
      $Vh = $Vh * $Vh - ($Qh+$Qh);
    } else {
      $Qh = $Ql;
      $Uh = $Uh * $Vl - $Ql;
      $Vh = $Vh * $Vl - $P * $Ql;
      $Vl = $Vl * $Vl - ($Ql+$Ql);
    }
  }
  $Ql *= $Qh;
  $Qh = $Ql * $Q;
  $Uh = $Uh * $Vl - $Ql;
  $Vl = $Vh * $Vl - $P * $Ql;
  $Ql *= $Qh;
  for (1 .. $s) {
    $Uh *= $Vl;
    $Vl = $Vl * $Vl - ($Ql+$Ql);
    $Ql *= $Ql;
  }
  canonicalize_integers(\$Uh);
  canonicalize_integers(\$Vl);
  ($Uh, $Vl);
}

sub lucasuvmod {
  my($P, $Q, $k, $n) = @_;
  validate_integer($P);
  validate_integer($Q);
  validate_integer_nonneg($k);
  validate_integer_abs($n);
  return if $n == 0;
  return (0,0) if $n == 1;
  return (0, Mmodint(2,$n)) if $k == 0;

  $P = Mmodint($P,$n) if $P < 0 || $P >= $n;
  $Q = Mmodint($Q,$n) if $Q < 0 || $Q >= $n;
  my $D = Mmulsubmod($P, $P, Mmulmod(4,$Q,$n), $n);

  if ($D == 0) {
    my $S = Mdivmod($P, 2, $n);
    if ($S) {
      my $U = Mmulmod($k, Mpowmod($S, $k-1, $n), $n);
      my $V = Mmulmod(2,  Mpowmod($S, $k,   $n), $n);
      return ($U, $V);
    }
  }

  my @kbits = Mtodigits($k, 2);
  shift @kbits;  # Remove leading 1
  my $U = 1;
  my $V = $P;
  my $invD = Minvmod($D, $n);
  my $nisodd = Mis_odd($n);

  if ($Q == 1 && $invD) {
    $U = Mmulsubmod($P, $P, 2, $n);
    foreach my $bit (@kbits) {
      my $T = Mmulsubmod($U, $V, $P, $n);
      if ($bit) {
        $V = $T;
        $U = Mmulsubmod($U, $U, 2, $n);
      } else {
        $U = $T;
        $V = Mmulsubmod($V, $V, 2, $n);
      }
    }
    $V = Mmodint($V,$n);
    $U = Maddmod($U, $U, $n);
    $U = Msubmod($U, Mmulmod($V, $P, $n), $n);
    $U = Mmulmod($U, $invD, $n);
  } elsif ($nisodd && ($Q == 1 || $Q == ($n-1))) {
    my $ps = ($P == 1);
    my $qs = ($Q == 1);
    my $halfn = Madd1int(Mrshiftint($n));
    foreach my $bit (@kbits) {
      $U = Mmulmod($U, $V, $n);
      $V = ($qs) ? Mmulsubmod($V,$V,2,$n) : Mmuladdmod($V,$V,2,$n);
      $qs = 1;
      if ($bit) {
        my $t = Mmulmod($U, $D, $n);
        $U = (!$ps) ? Mmuladdmod($U,$P,$V,$n) : Maddmod($U,$V,$n);
        if (Mis_odd($U)) {
          $U = Maddint(Mrshiftint($U), $halfn);
        } else {
          $U = Mrshiftint($U);
        }
        $V = (!$ps) ? Mmuladdmod($V,$P,$t,$n) : Maddmod($V,$t,$n);
        if (Mis_odd($V)) {
          $V = Maddint(Mrshiftint($V), $halfn);
        } else {
          $V = Mrshiftint($V);
        }
        $qs = ($Q==1);
      }
    }
  } elsif ($nisodd) {
    my $Qk = $Q;
    my $halfn = Madd1int(Mrshiftint($n));
    foreach my $bit (@kbits) {
      $U = Mmulmod($U, $V, $n);
      $V = Mmulsubmod($V, $V, Maddmod($Qk, $Qk, $n), $n);
      $Qk = Mmulmod($Qk, $Qk, $n);
      if ($bit) {
        my $t = Mmulmod($U, $D, $n);
        $U = Mmuladdmod($U, $P, $V, $n);
        if (Mis_odd($U)) {
          $U = Maddint(Mrshiftint($U), $halfn);
        } else {
          $U = Mrshiftint($U);
        }
        $V = Mmuladdmod($V, $P, $t, $n);
        if (Mis_odd($V)) {
          $V = Maddint(Mrshiftint($V), $halfn);
        } else {
          $V = Mrshiftint($V);
        }
        $Qk = Mmulmod($Qk, $Q, $n);
      }
    }
  } else {
    my ($s, $Uh, $Vl, $Vh, $Ql, $Qh) = (0, 1, 2, $P, 1, 1);
    unshift @kbits, 1;                             # Add back leading 1.
    while ($kbits[-1] == 0) { $s++; pop @kbits; }  # Remove trailing zeros.
    pop @kbits;                                    # Remove trailing 1.
    foreach my $bit (@kbits) {
      $Ql = Mmulmod($Ql, $Qh, $n);
      if ($bit) {
        $Qh = Mmulmod($Ql, $Q, $n);
        $Uh = Mmulmod($Uh, $Vh, $n);
        $Vl = Mmulsubmod($Vh, $Vl, Mmulmod($P,  $Ql, $n), $n);
        $Vh = Mmulsubmod($Vh, $Vh, Maddmod($Qh, $Qh, $n), $n);
      } else {
        $Qh = $Ql;
        $Uh = Mmulsubmod($Uh, $Vl, $Ql, $n);
        $Vh = Mmulsubmod($Vh, $Vl, Mmulmod($P,  $Ql, $n), $n);
        $Vl = Mmulsubmod($Vl, $Vl, Maddmod($Ql, $Ql, $n), $n);
      }
    }
    $Ql = Mmulmod($Ql, $Qh, $n);
    $Qh = Mmulmod($Ql, $Q, $n);
    $Uh = Mmulsubmod($Uh, $Vl, $Ql, $n);
    $Vl = Mmulsubmod($Vh, $Vl, Mmulmod($P, $Ql, $n), $n);
    $Ql = Mmulmod($Ql, $Qh, $n);
    for (1 .. $s) {
      $Uh = Mmulmod($Uh, $Vl, $n);
      $Vl = Mmulsubmod($Vl, $Vl, Maddmod($Ql, $Ql, $n), $n);
      $Ql = Mmulmod($Ql, $Ql, $n);
    }
    ($U, $V) = ($Uh, $Vl);
  }
  ($U,$V);
}

# For lucasu and lucasv, we call other functions.
# We rely on them to do the validation.

sub lucasu {
  (lucasuv(@_))[0];
}
sub lucasv {
  (lucasuv(@_))[1];
}

sub _fibnm {    # Returns (F(k), F(k+1))
  my($k) = @_;
  return ($k,1) if $k <= 1;

  my($a,$b) = (1,1);
  my @kbits = Mtodigits($k, 2);
  shift @kbits;  # Remove leading 1
  foreach my $bit (@kbits) {
    ($a,$b) = map { tobigint($_) } ($a,$b) if !ref($b) && $b >= 11863283;
    my($c,$d) = ($a * (2*$b-$a), $a*$a + $b*$b);
    ($a,$b) = $bit ? ($d,$c+$d) : ($c,$d);
  }
  ($a,$b);
}

sub fibonacci {
  my($k) = @_;
  validate_integer($k);
  if ($k < 0) {
    $k = -$k;
    return Mnegint(fibonacci($k)) if Mis_even($k);
  }
  return $k if $k <= 1;
  my($a,$b) = _fibnm($k-1);
  canonicalized_integer($b);
}
sub lucas_number {
  my($k) = @_;
  validate_integer($k);
  if ($k < 0) {
    $k = -$k;
    return Mnegint(lucas_number($k)) if Mis_odd($k);
  }
  return 2-$k if $k <= 1;
  my($a,$b) = _fibnm($k-1);
  Mvecsum($a,$a,$b);
}

sub lucasumod {
  (lucasuvmod(@_))[0];
}
sub lucasvmod {
  my($P, $Q, $k, $n) = @_;
  validate_integer($P);
  validate_integer($Q);
  validate_integer_nonneg($k);
  validate_integer_abs($n);
  return if $n == 0;
  return Mmodint(2,$n) if $k == 0;

  return (lucasuvmod($P, $Q, $k, $n))[1] if $Q != 1;

  # Fast algorithm for Q=1
  $P = Mmodint($P, $n);
  my $V = 2;
  my $U = $P;
  foreach my $bit (Mtodigits($k, 2)) {
    my $T = Mmulsubmod($U, $V, $P, $n);
    if ($bit) {
      $V = $T;
      $U = Mmulsubmod($U, $U, 2, $n);
    } else {
      $U = $T;
      $V = Mmulsubmod($V, $V, 2, $n);
    }
  }
  return $V;
}

my %_ppc = (3 => 8, 5 => 20, 7 => 16, 11 => 10, 13 => 28, 17 => 36, 19 => 18);
_register_free_sub(sub {
  undef %_ppc;
  %_ppc = (3 => 8, 5 => 20, 7 => 16, 11 => 10, 13 => 28, 17 => 36, 19 => 18);
});
sub _pisano_pp {
  my($p,$e) = @_;
  return 1 if $e == 0;
  return 3 << ($e-1) if $p == 2 && $e < 32;
  return Mlshiftint(3,$e-1) if $p == 2;
  my $k = $_ppc{$p};

  if (!defined $k) {
    $k = Msubint($p, Mkronecker(5,$p));
    for my $f (Mfactor_exp($k)) {
      my($fac,$exp) = @$f;
      for (1 .. $exp) {
        my $rk = Mdivint($k,$fac);
        last if Mlucasumod(1, $p-1, $rk, $p) != 0;
        $k = $rk;
      }
    }
    $_ppc{$p} = $k;
  }
  $k = Mmulint($k, Mpowint($p, $e-1)) if $e > 1;
  $k;
}
sub pisano_period {
  my($n) = @_;
  validate_integer_nonneg($n);
  return 0 if $n < 0;
  return (0,1,3,8,6,20,24,16,12,24,60)[$n] if $n <= 10;

  my $k = Mlcm(map { _pisano_pp($_->[0],$_->[1]) } Mfactor_exp($n));

  my $lim = Mmulint(6,$n);
  for (my $ret = $k;  $ret <= $lim;  $ret = Maddint($ret,$k)) {
    return $ret if Mlucasumod(1, -1, Msub1int($ret), $n) == 1;
  }
  undef;
}

sub is_lucas_pseudoprime {
  my($n) = @_;
  validate_integer($n);

  return 0+($n >= 2) if $n < 4;
  return 0 if ($n % 2) == 0 || _is_perfect_square($n);

  my ($P, $Q, $D) = _lucas_selfridge_params($n);
  return 0 if $D == 0;  # We found a divisor in the sequence
  croak "is_lucas_pseudoprime: invalid P,Q,D: ($P,$Q,$D)" if $D != $P*$P - 4*$Q;

  my($U, $V) = lucasuvmod($P, $Q, $n+1, $n);
  return ($U == 0) ? 1 : 0;
}

sub is_strong_lucas_pseudoprime {
  my($n) = @_;
  validate_integer($n);

  return 0+($n >= 2) if $n < 4;
  return 0 if ($n % 2) == 0 || _is_perfect_square($n);

  my ($P, $Q, $D) = _lucas_selfridge_params($n);
  return 0 if $D == 0;  # We found a divisor in the sequence
  croak "is_strong_lucas_pseudoprime: invalid P,Q,D: ($P,$Q,$D)" if $D != $P*$P - 4*$Q;

  my $m = $n+1;
  my($s, $k) = (0, $m);
  while ( $k > 0 && !($k % 2) ) {
    $s++;
    $k >>= 1;
  }
  my($U, $V) = lucasuvmod($P, $Q, $k, $n);
  return 1 if $U == 0;

  my $Qk = Mpowmod($Q,$k,$n);
  foreach my $r (0 .. $s-1) {
    return 1 if $V == 0;
    if ($r < ($s-1)) {
      $V = Mmulsubmod($V, $V, Maddmod($Qk,$Qk,$n), $n);
      $Qk = Mmulmod($Qk, $Qk, $n);
    }
  }
  return 0;
}

sub is_extra_strong_lucas_pseudoprime {
  my($n) = @_;
  validate_integer($n);

  return 0+($n >= 2) if $n < 4;
  return 0 if ($n % 2) == 0 || _is_perfect_square($n);

  my ($P, $Q, $D) = _lucas_extrastrong_params($n);
  return 0 if $D == 0;  # We found a divisor in the sequence
  croak "is_extra_strong_lucas_pseudoprime: invalid P,Q,D: ($P,$Q,$D)" if $D != $P*$P - 4*$Q;

  # This would be a great place to use a factor remove function
  my($s, $k) = (0, Madd1int($n));
  while (Mis_even($k) && $k != 0) {
    $s++;
    $k = Mrshiftint($k);
  }

  my($U, $V) = lucasuvmod($P, $Q, $k, $n);
  return 1 if $U == 0 && ($V == 2 || $V == Msubint($n,2));
  foreach (0 .. $s-2) {
    return 1 if $V == 0;
    $V = Mmulsubmod($V, $V, 2, $n);
  }
  return 0;
}

sub is_almost_extra_strong_lucas_pseudoprime {
  croak "is_almost_extra_strong_lucas_pseudoprime: expected (n) or (n,incr)"
    if @_ < 1 || @_ > 2;
  my($n, $incr) = @_;
  validate_integer($n);
  if (@_ == 1) {
    $incr = 1;
  } else {
    validate_integer_nonneg($incr);
    croak "is_almost_extra_strong_lucas_pseudoprime: invalid increment: $incr"
      if $incr<1 || $incr>256;
  }
  return 0+($n == 2 || $n == 3 || $n == 5 || $n == 7 || $n == 11)
    if $n < 13;
  return 0 if ($n % 2) == 0 || _is_perfect_square($n);

  return 1
    if (($incr >= 16 && $n <= 331) || ($incr > 148 && $n <= 631))
       && is_prob_prime($n);

  my ($P, $Q, $D) = _lucas_extrastrong_params($n, $incr);
  return 0 if $D == 0;  # We found a divisor in the sequence
  croak "is_almost_extra_strong_lucas_pseudoprime: invalid P,Q,D: ($P,$Q,$D)" if $D != $P*$P - 4*$Q;

  my($s, $k) = (0, Madd1int($n));
  while (Mis_even($k) && $k != 0) {
    $s++;
    $k = Mrshiftint($k);
  }
  my @kbits = Mtodigits($k, 2);
  shift @kbits;  # Remove leading 1
  my($V,$W) = ($P,$P*$P-2);
  foreach my $bit (@kbits) {
    if ($bit) {
      $V = Mmulsubmod($V, $W, $P, $n);
      $W = Mmulsubmod($W, $W, 2,  $n);
    } else {
      $W = Mmulsubmod($W, $V, $P, $n);
      $V = Mmulsubmod($V, $V, 2,  $n);
    }
  }
  return 1 if $V == 2 || Msubint($n,$V) == 2;
  foreach (0 .. $s-2) {
    return 1 if $V == 0;
    $V = Mmulsubmod($V, $V, 2, $n);
  }
  return 0;
}

sub is_frobenius_khashin_pseudoprime {
  my($n) = @_;
  validate_integer($n);
  return 0+($n >= 2) if $n < 4;
  return 0 unless $n % 2;
  return 0 if _is_perfect_square($n);

  $n = tobigint($n);

  my($k,$c) = (2,1);
  if    ($n % 4 == 3) { $c = $n-1; }
  elsif ($n % 8 == 5) { $c = 2; }
  else {
    $k = 1;
    while ($k == 1) {
      $c += 2;
      next if $c == 9 || ($c >= 15 && (!($c%3) || !($c%5) || !($c%7) || !($c%11) || !($c%13)));
      $k = Mkronecker($c, $n);
    }
  }
  return 0 if $k == 0 || ($k == 2 && !($n % 3));

  my $ea = ($k == 2) ? 2 : 1;
  my($ra,$rb,$a,$b,$d) = ($ea,1,$ea,1,$n-1);
  while ($d != 0) {
    if ($d % 2 == 1) {
      ($ra, $rb) = ( (($ra*$a)%$n + ((($rb*$b)%$n)*$c)%$n) % $n,
                     (($rb*$a)%$n + ($ra*$b)%$n) % $n );
    }
    $d >>= 1;
    if ($d != 0) {
      ($a, $b) = ( (($a*$a)%$n + ((($b*$b)%$n)*$c)%$n) % $n,
                   (($b*$a)%$n + ($a*$b)%$n) % $n );
    }
  }
  return ($ra == $ea && $rb == $n-1) ? 1 : 0;
}

sub is_frobenius_underwood_pseudoprime {
  my($n) = @_;
  validate_integer($n);
  return 0+($n >= 2) if $n < 4;
  return 0 unless $n % 2;

  my($a, $temp1, $temp2);
  if ($n % 4 == 3) {
    $a = 0;
  } else {
    for ($a = 1; $a < 1000000; $a++) {
      next if $a==2 || $a==4 || $a==7 || $a==8 || $a==10 || $a==14 || $a==16 || $a==18;
      my $j = Mkronecker($a*$a - 4, $n);
      last if $j == -1;
      return 0 if $j == 0 || ($a == 20 && _is_perfect_square($n));
    }
  }
  $temp1 = Mgcd(($a+4)*(2*$a+5), $n);
  return 0 if $temp1 != 1 && $temp1 != $n;

  $n = tobigint($n);
  my($s, $t, $ap2) = map { tobigint($_) } (1, 2, $a+2);
  my $np1string = todigitstring($n+1,2);
  my $np1len = length($np1string);

  foreach my $bit (1 .. $np1len-1) {
    $temp2 = $t+$t;
    $temp2 += ($s * $a)  if $a != 0;
    $temp1 = $temp2 * $s;
    $temp2 = $t - $s;
    $s += $t;
    $t = ($s * $temp2) % $n;
    $s = $temp1 % $n;
    if ( substr( $np1string, $bit, 1 ) ) {
      if ($a == 0)  { $temp1 = $s + $s; }
      else          { $temp1 = $s * $ap2; }
      $temp1 += $t;
      $t = $t + $t - $s;
      $s = $temp1;
    }
  }
  $temp1 = (2*$a+5) % $n;
  return ($s == 0 && $t == $temp1) ? 1 : 0;
}

sub _perrin_signature {
  my($n) = @_;
  my @S = (1,$n-1,3, 3,0,2);
  return @S if $n <= 1;

  my @nbin = Mtodigits($n,2);
  shift @nbin;

  while (@nbin) {
    my @SUB = map { Maddmod($n-$S[5-$_], $n-$S[5-$_],$n) } 0..5;
    my @T = map { Mmuladdmod($S[$_], $S[$_], $SUB[$_], $n); } 0..5;

    my $T01 = Msubmod($T[2], $T[1], $n);
    my $T34 = Msubmod($T[5], $T[4], $n);
    my $T45 = Maddmod($T34, $T[3], $n);
    if (shift @nbin) {
      @S = ($T[0], $T01, $T[1], $T[4], $T45, $T[5]);
    } else {
      @S = ($T01, $T[1], Maddmod($T01,$T[0],$n), $T34, $T[4], $T45);
    }
  }
  @S;
}

sub is_perrin_pseudoprime {
  my($n, $restrict) = _parse_k_args("is_perrin_pseudoprime", 0, @_);
  validate_integer($n);
  croak "is_perrin_pseudoprime: restriction must be between 0 and 3"
    if $restrict > 3;
  return 0+($n >= 2) if $n < 4;
  return 0 if $restrict > 2 && ($n % 2) == 0;

  my @S = _perrin_signature($n);
  return 0 unless $S[4] == 0;
  return 1 if $restrict == 0;
  return 0 unless $S[1] == Msub1int($n);
  return 1 if $restrict == 1;
  my $j = Mkronecker(-23,$n);
  if ($j == -1) {
    my $B = $S[2];
    my $B2 = Mmulmod($B,$B,$n);
    my $A = Msubmod(Mmuladdmod(3, $B, 1, $n), $B2, $n);
    my $C = Mmulsubmod(3,$B2,2,$n);
    return 1 if $S[0] == $A && $S[2] == $B && $S[3] == $B && $S[5] == $C && $B != 3 && Mmulsubmod($B2,$B,$B,$n) == 1;
  } else {
    return 0 if $j == 0 && $n != 23 && $restrict > 2;
    return 1 if $S[0] == 1 && $S[2] == 3 && $S[3] == 3 && $S[5] == 2;
    return 1 if $S[0] == 0 && $S[5] == $n-1 && $S[2] != $S[3] && Maddmod($S[2],$S[3],$n) == $n-3 && Mmulmod(Msubmod($S[2],$S[3],$n),Msubmod($S[2],$S[3],$n),$n) == $n-(23%$n);
  }
  0;
}

# Aebi and Cairns (2008)
sub _catgamma {
  my($n,$mod) = @_;

  # Theorem 6, allowing us to possibly reduce n
  if ($mod < $n) {
    my $NP = Mdivint($n,$mod);
    if ($NP & 1) {  # odd
      return $mod*$NP == $n  ?  _catgamma($NP,$mod)  :  0;
    } else {
      return Mmulmod(_catgamma($NP+1,$mod),_catgamma($n-$mod*$NP,$mod),$mod);
    }
  }
  # Section 5 rephrases Theorem 2 into the middle binomial.
  my $N = Msub1int($n);
  my $m = Mrshiftint($N);
  my $r = Math::Prime::Util::binomialmod($N, $m, $mod);
  return ($m & 1) ? $mod-$r : $r;
}
sub _catvtest {
  my($n,$p) = @_;
  while ($n = Mdivint($n,$p)) { return 1 if $n % 2; }
  0;
}
sub is_catalan_pseudoprime {
  my($n) = @_;
  validate_integer($n);
  return 0+($n >= 2) if $n < 4;
  return 0 unless $n & 1;

  {
    my @f = Mtrial_factor($n, 10000);
    if (@f == 2 && is_prime($f[1]) && $f[0] != $f[1]) {
      my($p,$q) = ($f[0],$f[1]);  # two primes, q > p
      return 0 if 2*$p+1 >= $q; # by Theorem 6(a)
      # Proposition 3 (semiprimes)
      return 0 unless _catgamma($q,$p) == 1 && _catgamma($p,$q) == 1;
    }
    if (is_prime($f[-1])) {  # fully factored
      for my $F (Mvecuniq(@f)) {
        return 0 if _catvtest($n-1,$F);
      }
    }
  }
  return _catgamma($n,$n) == 1 ? 1 : 0;
}

sub is_frobenius_pseudoprime {
  my($n, $P, $Q) = @_;
  croak "is_frobenius_pseudoprime: expected 1 or 3 arguments"
    unless @_ == 1 || @_ == 3;
  validate_integer($n);
  if (@_ >= 3) {
    validate_integer($P);
    validate_integer($Q);
  }

  return 0+($n == 2 || $n == 3 || $n == 5 || $n == 7)
    if @_ == 1 && $n < 11;
  return 0+($n >= 2) if $n < 4;
  return 0 if Mis_even($n);

  my($k, $Vcomp, $D, $Du) = (0, 4);

  if (@_ == 1) {
    ($P,$Q) = (-1,2);
    while ($k != -1) {
      $P += 2;
      $P = 5 if $P == 3;  # Skip 3
      $D = Mmulsubint($P,$P,Mmulint(4,$Q));
      $Du = Mabsint($D);
      $k = Mkronecker($D, $n);
      return 0 if $k == 0;
      return 0 if $P == 10001 && _is_perfect_square($n);
    }
  } else {
    $D = Mmulsubint($P,$P,Mmulint(4,$Q));
    $Du = Mabsint($D);
    croak "is_frobenius_pseudoprime: invalid P,Q: ($P,$Q)"
      if $D >= 0 && _is_perfect_square($Du);
  }

  for my $CMP (Mabsint($Q), $Du) {
    my $t = Mgcd($n, $CMP);
    return (is_prob_prime($n) ? 1 : 0) if $t == $n;
    return 0 if $t > 1;
  }

  if ($k == 0) {
    $k = Mkronecker($D, $n);
    return 0 if $k == 0;
    $Vcomp = $k == 1 ? 2 : Mmulmod(2,$Q,$n);
  }

  my($U, $V) = lucasuvmod($P, $Q, Msubint($n,$k), $n);
  return 1 if $U == 0 && $V == $Vcomp;
  0;
}

# Since people have graciously donated millions of CPU years to doing these
# tests, it would be rude of us not to use the results.  This means we don't
# actually use the pretest and Lucas-Lehmer test coded below for any reasonable
# size number.
# See: http://www.mersenne.org/report_milestones/
my %_mersenne_primes;
undef @_mersenne_primes{2,3,5,7,13,17,19,31,61,89,107,127,521,607,1279,2203,2281,3217,4253,4423,9689,9941,11213,19937,21701,23209,44497,86243,110503,132049,216091,756839,859433,1257787,1398269,2976221,3021377,6972593,13466917,20996011,24036583,25964951,30402457,32582657,37156667,42643801,43112609,57885161,74207281,77232917,82589933,136279841};

sub is_mersenne_prime {
  my($p) = @_;
  validate_integer($p);
  return 0 if $p < 0;

  # Use the known Mersenne primes
  return 1 if exists $_mersenne_primes{$p};
  return 0 if $p < 81307409; # GIMPS has tested and verified all below
  # Past this we do a generic Mersenne prime test

  return 1 if $p == 2;
  return 0 unless is_prob_prime($p);
  return 0 if $p > 3 && $p % 4 == 3 && $p < ((~0)>>1) && is_prob_prime($p*2+1);
  my $mp = Msub1int(Mlshiftint(1,$p));

  # Definitely faster than using Math::BigInt that doesn't have GMP.
  return (0 == (Math::Prime::Util::GMP::lucasuvmod(4,1,Madd1int($mp),$mp))[0])
    if $Math::Prime::Util::_GMPfunc{"lucasuvmod"};

  my $V = 4;
  foreach (3 .. $p) {
    $V = Mmulsubmod($V, $V, 2, $mp);
  }
  return $V == 0;
}


sub _poly_new {
  my($refn, @poly) = @_;
  push @poly, 0 unless scalar @poly;
  @poly = map { tobigint("$_") } @poly if $refn;
  return \@poly;
}

#sub _poly_print {
#  my($poly) = @_;
#  carp "poly has null top degree" if $#$poly > 0 && !$poly->[-1];
#  foreach my $d (reverse 1 .. $#$poly) {
#    my $coef = $poly->[$d];
#    print "", ($coef != 1) ? $coef : "", ($d > 1) ? "x^$d" : "x", " + "
#      if $coef;
#  }
#  my $p0 = $poly->[0] || 0;
#  print "$p0\n";
#}

sub _poly_mod_mul {
  my($px, $py, $r, $n) = @_;

  my $px_degree = $#$px;
  my $py_degree = $#$py;
  my @res = ref($n)  ?  map { tobigint(0) } 0..$r-1  :  map { 0 } 0..$r-1;

  # convolve(px, py) mod (X^r-1,n)
  my @indices_y = grep { $py->[$_] } (0 .. $py_degree);
  foreach my $ix (0 .. $px_degree) {
    my $px_at_ix = $px->[$ix];
    next unless $px_at_ix;
    foreach my $iy (@indices_y) {
      my $rindex = ($ix + $iy) % $r;  # reduce mod X^r-1
      $res[$rindex] = ($res[$rindex] + $px_at_ix * $py->[$iy]) % $n;
    }
  }
  # In case we had upper terms go to zero after modulo, reduce the degree.
  pop @res while !$res[-1];
  return \@res;
}

sub _poly_mod_pow {
  my($pn, $power, $r, $mod) = @_;
  my $res = _poly_new(ref($mod), 1);
  my $p = $power;

  while ($p) {
    $res = _poly_mod_mul($res, $pn, $r, $mod) if ($p % 2) != 0;
    $p >>= 1;
    $pn  = _poly_mod_mul($pn,  $pn, $r, $mod) if $p;
  }
  return $res;
}

sub _test_anr {
  my($a, $n, $r) = @_;
  my $pp = _poly_mod_pow(_poly_new(ref($n), $a, 1), $n, $r, $n);
  my $nr = $n % $r;
  $pp->[$nr] = (($pp->[$nr] || 0) -  1) % $n;  # subtract X^(n%r)
  $pp->[  0] = (($pp->[  0] || 0) - $a) % $n;  # subtract a
  return 0 if scalar grep { $_ } @$pp;
  1;
}

sub _log_gamma {
  my($x) = @_;
  my @lanczos = (0.99999999999980993, 676.5203681218851, -1259.1392167224028,
      771.32342877765313, -176.61502916214059, 12.507343278686905,
      -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7);
  my($base,$sum) = ($x+7.5, 0);
  $sum += $lanczos[$_] / ($x + $_)  for (8,7,6,5,4,3,2,1);
  $sum += $lanczos[0];
  return 0.91893853320467274178 + log($sum/$x) + (($x+0.5)*log($base)-$base);
}
sub _log_binomial {
  my($n,$k) = @_;
  return -1e300 if $n < $k;
  return _log_gamma($n+1) - _log_gamma($k+1) - _log_gamma($n-$k+1);
}
sub _log_bern41_binomial {
  my($r,$d,$i,$j,$s) = @_;
  return _log_binomial( 2*$s,    $i)
       + _log_binomial( $d,      $i)
       + _log_binomial( 2*$s-$i, $j)
       + _log_binomial( $r-2-$d, $j);
}
sub _bern41_acceptable {
  my($n,$r,$s) = @_;
  my $scmp = int(sqrt(($r-1)/3.0) + 0.99999) * log($n);
  my $d = int(0.5 * ($r-1));
  my $i = int(0.475 * ($r-1));
  my $j = $i;
  $d = $r-2 if $d > $r-2;
  $i = $d if $i > $d;
  $j = $r-2-$d if $j > ($r-2-$d);
  # Bias approximation error toward selecting a larger, always-safe s.
  return _log_bern41_binomial($r,$d,$i,$j,$s) >= $scmp + 1e-7;
}

sub is_aks_prime {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n < 2 || Mis_power($n);
  return 1 if $n == 2;

  if ($n > 11) {
    return 0 if Mis_divisible($n,2,3,5,7,11);
  }

  my($starta, $s);
  my $_verbose = getconfig()->{'verbose'};

  # Use a native leading prefix; the final bias exceeds truncation error.
  my $log2i = Mlogint($n,2);
  my $shift = ($log2i > 30) ? $log2i-30 : 0;
  my $ntop = $shift ? Mrshiftint($n,$shift) : $n;
  $ntop = 0+"$ntop" if ref($ntop);  # At most 31 bits, native on all Perls.
  my $log2n = $shift + log($ntop)/log(2) + 0.0001; # Error on large side.
  my $r0    = ($log2n > 32 ? 0.010 : 0.003) * $log2n * $log2n;
  my $rmult =  $log2n > 32 ? 6     : 30;

  my $r = Mnext_prime($r0 < 2 ? 2 : Mtoint($r0));
  while (   !Math::Prime::Util::is_primitive_root($n,$r)
         || !_bern41_acceptable($n,$r,$rmult * ($r-1))) {
    $r = next_prime($r);
  }

  {
    my $bi = int(0.475 * ($r-1));
    my $bj = $rmult * ($r-1);
    $bi = 1 if $bi < 1;
    while ($bi < $bj) {
      $s = $bi + (($bj-$bi) >> 1);
      if (!_bern41_acceptable($n, $r, $s)) { $bi = $s+1; }
      else                                 { $bj = $s; }
    }
    $s = $bj;
    croak "AKS: internal error bad s" unless _bern41_acceptable($n, $r, $s);
    # S will range from 2 to s+1
    $starta = 2;
    $s = $s+1;
  }
  my $slim = $s * ($s-1);
  print "# aks trial to $slim\n" if $_verbose >= 2;
  {
    my @f = Mtrial_factor($n, $slim);
    return 0 if @f >= 2;
  }
  return 1 if Mmulint($slim,$slim) >= $n;
  # Check b^(n-1) = 1 mod n for b in [2..s]
  for my $a (2 .. $s) {
    return 0 if Mpowmod($a, Msub1int($n), $n) != 1;
  }

  $n = tobigint($n) if $n >= (MPU_HALFWORD-1);

  print "# aks r = $r  s = $s\n" if $_verbose;
  local $| = 1 if $_verbose > 1;
  for (my $a = $starta; $a <= $s; $a++) {
    return 0 unless _test_anr($a, $n, $r);
    print "." if $_verbose > 1;
  }
  print "\n" if $_verbose > 1;

  return 1;
}


################################################################################

sub factor_exp {
  my($n) = @_;
  validate_integer_nonneg($n);

  my %exponents;
  my @factors = grep { !$exponents{$_}++ } Mfactor($n);
  return scalar @factors unless wantarray;
  return (map { [$_, $exponents{$_}] } @factors);
}

sub _basic_factor {
  # MODIFIES INPUT SCALAR
  return ($_[0] == 1) ? () : ($_[0])   if $_[0] < 4;

  my @factors;
  if (!ref($_[0])) {
    while ( !($_[0] % 2) ) { push @factors, 2;  $_[0] = int($_[0] / 2); }
    while ( !($_[0] % 3) ) { push @factors, 3;  $_[0] = int($_[0] / 3); }
    while ( !($_[0] % 5) ) { push @factors, 5;  $_[0] = int($_[0] / 5); }
  } else {
    if (Mgcd($_[0], 30) != 1) {
      while ($_[0] % 2 == 0) { push @factors, 2;  $_[0] >>= 1; }
      while ($_[0] % 3 == 0) { push @factors, 3;  $_[0] = Mdivint($_[0],3); }
      while ($_[0] % 5 == 0) { push @factors, 5;  $_[0] = Mdivint($_[0],5); }
    }
  }

  @factors;
}

# Assume $f divides $n.  Remove all occurances, add them to @$flist.  Return $n.
sub _remove_factor {
  my($n, $f, $flist) = @_;

  while (1) {
    push @$flist, $f;
    $n = Mdivint($n,$f);
    last unless Mis_divisible($n,$f);
  }

  # Better for many repeated factors
  #if ($n % ($f*$f)) {
  #  push @$flist, $f;
  #  $n = Mdivint($n,$f);
  #} else {
  #  my($k,$fk,$fk1) = (2,$f*$f,Mmulint($f*$f,$f));
  #  while (!($n % $fk1)) { $k++; ($fk,$fk1)=($fk1,Mmulint($fk1,$f)); }
  #  $n = Mdivint($n,$fk);
  #  push @$flist, map { $f } 1..$k;
  #}

  $n;
}
sub trial_factor {
  my($n, $limit) = _parse_factor_args("trial_factor", 1, @_);

  return ($n==1) ? () : ($n)  if $n < 4;

  if (defined $limit && $limit < 5) {
    # 0 => factor all.  2,3,5 always pulled out.
    $limit = $limit == 0 ? undef : 5;
  }

  if ($Math::Prime::Util::_GMPfunc{"trial_factor"} && $Math::Prime::Util::GMP::VERSION >= 0.22 && (!defined $limit || !ref($limit))) {
    # Not the same API -- other than 2/3/5, returns a single factor
    my @F = ();
    while (1) {
      my @f = defined $limit ? Math::Prime::Util::GMP::trial_factor($n,$limit)
                             : Math::Prime::Util::GMP::trial_factor($n);
      # Pull off the factors of 2,3,5 that are done fully.
      push @F,shift(@f) while @f && $f[0] <= 5;
      push @F,$f[0] if @f == 1;
      last if @f <= 1;
      # Store the small factor we found, then keep factoring the remainder.
      $n = pop(@f);
      push @F,@f;
    }
    return maybetobigintall(@F);
  }

  my @factors;
  # Don't use _basic_factor here -- they want a trial forced.

  # For 32-bit n, we can simplify things a lot.
  if ($n <= 4294967295) {
    my $sqrtn = int(sqrt($n));
    $limit = $sqrtn if !defined $limit || $limit > $sqrtn;

    if ($limit >= 2 && ($n % 2 == 0)) {
      do { push @factors, 2;  $n >>= 1; } while ($n % 2) == 0;
      $sqrtn = int(sqrt($n));
      $limit = $sqrtn if $sqrtn < $limit;
    }
    for my $p (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53) {
      last if $n == 1 || $p > $limit;
      if ($n % $p == 0) {
        do { push @factors, $p;  $n = int($n/$p); } while ($n % $p) == 0;
        $sqrtn = int(sqrt($n));
        $limit = $sqrtn if $sqrtn < $limit;
      }
    }
    return @factors if $n == 1;
    return (@factors,$n) if $limit < 59;

    _expand_prime_cache($limit+72) if $limit > $_primes_small[-1];;

    for my $i (17 .. $#_primes_small) {
      my $p = $_primes_small[$i];
      last if $p > $limit;
      if (($n % $p) == 0) {
        do { push @factors, $p;  $n = int($n/$p); } while ($n % $p) == 0;
        last if $n == 1;
        $sqrtn = int(sqrt($n));
        $limit = $sqrtn if $sqrtn < $limit;
      }
    }
    push @factors, $n if $n > 1;
    return @factors;
  }

  # STEP 1  Pull out factors of 2
  if (!ref($n)) {
    while ($n % 2 == 0) {
      push @factors, 2;
      $n >>= 1;
    }
  } elsif (ref($n) eq 'Math::BigInt') {
    my $k = 0;
    if ($n->is_even) {
      my $s = substr($n->as_bin(),2);
      $k = length($s) - rindex($s,'1') - 1;
    }
    if ($k > 0) { push @factors, (2) x $k;  $n = Mrshiftint($n,$k); }
  } elsif ($n % 2 == 0) {
    my $k = Mvaluation($n,2);
    if ($k > 0) { push @factors, (2) x $k;  $n = Mrshiftint($n,$k); }
  }

  # STEP 2  Defined and accurate $limit, add more small primes
  $limit = Msqrtint($n) if !defined $limit || $limit*$limit > $n;

  # Add more primes if we might use them.  Maybe wait until needed?
  _expand_prime_cache(100_003)
    if $_primes_small[-1] < 100_000 && $limit > $_primes_small[-1];

  my $I = 2;  # small prime index, start at p=3

  # STEP 3: Math::BigInt using small primes list until native or no more
  if (ref($n) eq 'Math::BigInt') {
    # n is a odd positive Math::BigInt with at least 32 bits.
    # Batch primes and use gcd to check.  If using Math::BigInt, 2-5x faster.
    while ($I+3 <= $#_primes_small && $_primes_small[$I+3] <= $limit && $I <= 1951956) {
      my($f1,$f2,$f3,$f4) = @_primes_small[$I .. $I+3];
      $n = Math::BigInt->new("$n") if ref($n) ne 'Math::BigInt'; # possible
      my $g = $n->bgcd($f1<=5581 ? $f1*$f2*$f3*$f4 : Mmulint($f1*$f4,$f2*$f3));
      $I += 4;
      next if $g->is_one;
      my $G = _bigint_to_int($g);   # Native int (or larger)
      $G = $g if $G > (INTMAX-513); # Must use original if multiples found.
      $n = _remove_factor($n, $f1, \@factors) unless $G % $f1;
      $n = _remove_factor($n, $f2, \@factors) unless $G % $f2;
      $n = _remove_factor($n, $f3, \@factors) unless $G % $f3;
      $n = _remove_factor($n, $f4, \@factors) unless $G % $f4;
      if ($limit*$limit >= $n) {
        my $sqrtn = Msqrtint($n);
        $limit = $sqrtn if $limit > $sqrtn;
      }
      last if !ref($n);
    }
    # n is either a bigint and > INTMAX, or a native type <= INTMAX;
    return @factors if $n == 1;
    my $f = $I > $#_primes_small ? $_primes_small[-1]+2 : $_primes_small[$I];
    return (@factors,$n) if $f > $limit;
  }

  # STEP 4: any bigint, small primes list until native or no more
  if (ref($n)) {
    while ($I <= $#_primes_small) {
      my $f = $_primes_small[$I];
      last if $f > $limit;
      $I++;
      next if $n % $f;
      $n = _remove_factor($n, $f, \@factors);
      if ($limit*$limit >= $n) {
        my $sqrtn = Msqrtint($n);
        $limit = $sqrtn if $limit > $sqrtn;
      }
      last if !ref($n);
    }
    return @factors if $n == 1;
    my $f = $I > $#_primes_small ? $_primes_small[-1]+2 : $_primes_small[$I];
    return (@factors,$n) if $f > $limit;
  }

  # STEP 5: Still a bigint.  Wheel (mod 2310) starting from last small prime.
  if (ref($n)) {
    my $f = $_primes_small[-1];
    my($s,$w) = ($_primes_small[-1], 2*3*5*7*11);
    my @wheel = Mvecslide(sub{$b-$a}, grep { Mgcd($_,$w)==1 } $s+0..$s+$w);
    SEARCH: while ($f <= $limit) {
      for my $inc (@wheel) {
        $f += $inc;
        if ($f <= $limit && !($n % $f)) {
          $n = _remove_factor($n, $f, \@factors);
          last SEARCH if $n == 1;
          if ($limit*$limit >= $n) {
            my $sqrtn = Msqrtint($n);
            $limit = $sqrtn if $limit > $sqrtn;
          }
        }
      }
    }
    push @factors, $n if $n > 1;
    return @factors;
  }

  # STEP 6:  native small primes list
  for my $i ($I .. $#_primes_small) {
    my $p = $_primes_small[$i];
    last if $p > $limit;
    if (($n % $p) == 0) {
      do { push @factors, $p;  $n = int($n/$p); } while ($n % $p) == 0;
      last if $n == 1;
      my $newlim = int( sqrt($n) + 0.001);
      $limit = $newlim if $newlim < $limit;
    }
  }
  return @factors if $n == 1;

  # STEP 7:  native wheel (mod 30)
  if ($_primes_small[-1] < $limit) {
    my $inc = (($_primes_small[-1] % 6) == 1) ? 4 : 2;
    my $p = $_primes_small[-1] + $inc;
    while ($p <= $limit) {
      if (($n % $p) == 0) {
        do { push @factors, $p;  $n = int($n/$p); } while ($n % $p) == 0;
        last if $n == 1;
        my $newlim = int( sqrt($n) + 0.001);
        $limit = $newlim if $newlim < $limit;
      }
      $p += ($inc ^= 6);
    }
  }
  push @factors, $n if $n > 1;
  @factors;
}

sub _factor_ecm {
  require Math::Prime::Util::ECM;
  Math::Prime::Util::ECM::ecm_factor_pp(@_);
}

my $_holf_pos;
my @_fsublist = (
  [ "power",       sub { _factor_power  (shift) } ],
  [ "p-1 64k",     sub { _factor_pminus1(shift,     65536, 65536) } ],
  [ "ECM 500",     sub { _factor_ecm    (shift,       500, 50* 500, 20,  0) } ],
  [ "ECM 2k",      sub { _factor_ecm    (shift,      2000, 50*2000, 20, 20) } ],
  [ "ECM 8k",      sub { _factor_ecm    (shift,      8000, 0,       20, 40) } ],
  [ "HOLF 256k",   sub { my $r=256; my @f = _factor_holf(shift, $r*1024, $_holf_pos); $_holf_pos += $r*1024; @f; } ],
  [ "ECM 40k",     sub { _factor_ecm    (shift,    40_000, 0,       10, 60) } ],
  [ "ECM 80k",     sub { _factor_ecm    (shift,    80_000, 0,       10, 70) } ],
  [ "ECM 160k",    sub { _factor_ecm    (shift,   160_000, 0,       10, 80) } ],
  [ "pbrent 512k", sub { _factor_pbrent (shift,  512*1024, 7) } ],
  [ "HOLF 1M",     sub { my $r=1024; my @f = _factor_holf(shift, $r*1024, $_holf_pos); $_holf_pos += $r*1024; @f; } ],
  [ "ECM 320k",    sub { _factor_ecm    (shift,   320_000, 0, 20, 90) } ],
  [ "ECM 1M",      sub { _factor_ecm    (shift, 1_000_000, 0, 20, 110) } ],
  [ "HOLF 2M",     sub { my $r=2048; my @f = _factor_holf(shift, $r*1024, $_holf_pos); $_holf_pos += $r*1024; @f; } ],
);

sub factor {
  my($N) = @_;
  validate_integer_nonneg($N);
  canonicalize_integers(\$N);

  my @factors;
  if ($N < 4) {
    @factors = ($N == 1) ? () : ($N);
    return @factors;
  }

  return maybetobigintall(Math::Prime::Util::GMP::factor($N))
    if $Math::Prime::Util::_GMPfunc{"factor"};

  my $lim = 4999;  # How much trial factoring to do
  # For native integers, we could save a little time by doing hardcoded trials
  # by 2-29 here.  Skipping it.
  push @factors, Mtrial_factor($N, $lim);
  my $lim_sq = $lim * $lim;
  return @factors if $factors[-1] < $lim_sq;

  my $verbose = getconfig()->{'verbose'};
  my $xsbits = getconfig()->{'xs'} ? getconfig()->{'xs_factor_bits'} : 0;
  my $xsmax = $xsbits == 0 ? 0 : Msub1int(Mlshiftint(1,$xsbits));

  my @nstack = (pop(@factors));
  # @factors is all primes, @nstack has the numbers we need to factor
  while (@nstack) {
    my $n = pop @nstack;
    $n = _bigint_to_int($n) if ref($n) && $n <= INTMAX;

    # Obviously small factor left
    if ($n < $lim_sq) { push @factors, $n if $n > 1; next; }

    # If subfactor small enough for XS to handle, let it do everything
    if ($n <= $xsmax && $n < $N) {
      print "  PP factor calling XS for subfactor\n" if $verbose > 1;
      push @factors, Math::Prime::Util::factor($n);
      next;
    }

    # Check primality and found a prime factor if so.
    if (_is_prime7($n)) {
      push @factors, $n;
      next;
    }

    # The main factoring loop.  Go through our algorithm recipe.
    my @ftry;
    $_holf_pos = 1;
    for my $sub (@_fsublist) {
      print "  starting $sub->[0]\n" if $verbose > 1;
      @ftry = $sub->[1]->($n);
      last if @ftry >= 2;
    }
    if (@ftry >= 2) {
      push @nstack, @ftry;
    } else {
      push @factors, Mtrial_factor($n);
    }
  }
  Mvecsort(@factors);
}

sub _found_factor {
  my($f, $n, $what, @factors) = @_;
  if ($f == 1 || $f == $n) {
    push @factors, $n;
  } else {
    my $f2 = Mdivint($n,$f);
    croak "internal error in $what" unless Mmulint($f,$f2) == $n;
    ($f,$f2) = ($f2,$f) if $f > $f2;
    push @factors, $f, $f2;
    # MPU::GMP prints this type of message if verbose, so do the same.
    print "$what found factor $f\n" if getconfig()->{'verbose'} > 0;
  }
  @factors;
}

################################################################################

sub _stub_factor {
  my $name = shift;
  my($n, $rounds) = _parse_factor_args($name, 1, @_);
  my @f = _basic_factor($n);
  return @f if $n < 4;
  return (@f, $n) if _is_prime7($n);

  my @nf = _factor_pbrent($n, $rounds);
  return (@f, @nf);
}

# No implementations of these here, but make the calls still exist.
sub squfof_factor { _stub_factor("squfof_factor", @_); }
sub lehman_factor { _stub_factor("lehman_factor", @_); }
sub pplus1_factor { _stub_factor("pplus1_factor", @_); }

sub _factor_power {
  my $r;
  my $k = Mis_power($_[0],0,\$r);
  return ($_[0]) unless $k > 1;
  print "power found factor $r\n" if getconfig()->{'verbose'} > 0;
  map { $r } 1..$k;
}

sub _factor_prho {
  my($n, $rounds, $pa) = @_;
  $rounds = 4*1024*1024 unless defined $rounds;
  $pa = 3 unless defined $pa;

  my($U,$V,$orounds) = (7,7,int($rounds/1024)."k");

  if (ref($n) || $n >= MPU_HALFWORD) {

    my $inner = 32;
    $rounds = int( ($rounds + $inner-1) / $inner );
    while ($rounds-- > 0) {
      my($m, $oldU, $oldV, $f) = (1, $U, $V);
      foreach (1 .. $inner) {
        $U = Mmuladdmod($U, $U, $pa, $n);
        $V = Mmuladdmod($V, $V, $pa, $n);
        $V = Mmuladdmod($V, $V, $pa, $n);
        $f = ($U > $V) ? Msubint($U,$V) : Msubint($V,$U);
        $m = Mmulmod($m,$f,$n);
      }
      $f = Mgcd($m,$n);
      next if $f == 1;
      if ($f == $n) {
        ($U, $V) = ($oldU, $oldV);
        foreach (1 .. $inner) {
          $U = Mmuladdmod($U, $U, $pa, $n);
          $V = Mmuladdmod($V, $V, $pa, $n);
          $V = Mmuladdmod($V, $V, $pa, $n);
          $f = ($U > $V) ? Msubint($U,$V) : Msubint($V,$U);
          $f = Mgcd($f, $n);
          last if $f != 1;
        }
        last if $f == 1 || $f == $n;
      }
      return _found_factor($f, $n, "prho-bigint $orounds");
    }

  } else {

    my $inner = 32;
    $rounds = int( ($rounds + $inner-1) / $inner );
    while ($rounds-- > 0) {
      my($m, $oldU, $oldV, $f) = (1, $U, $V);
      foreach (1 .. $inner) {
        $U = ($U * $U + $pa) % $n;
        $V = ($V * $V + $pa) % $n;
        $V = ($V * $V + $pa) % $n;
        $f = ($U > $V) ? $U-$V : $V-$U;
        $m = ($m * $f) % $n;
      }
      $f = _gcd_ui( $m, $n );
      next if $f == 1;
      if ($f == $n) {
        ($U, $V) = ($oldU, $oldV);
        foreach (1 .. $inner) {
          $U = ($U * $U + $pa) % $n;
          $V = ($V * $V + $pa) % $n;
          $V = ($V * $V + $pa) % $n;
          $f = ($U > $V) ? $U-$V : $V-$U;
          $f = _gcd_ui( $f, $n );
          last if $f != 1;
        }
        last if $f == 1 || $f == $n;
      }
      return _found_factor($f, $n, "prho-32 $orounds") if $f != 1 && $f != $n;
    }

  }
  ($n);
}

sub prho_factor {
  my($n, $rounds, $pa) = _parse_factor_args("prho_factor", 2, @_);
  my @f = _basic_factor($n);
  return @f if $n < 4;
  return (@f, $n) if _is_prime7($n);
  (@f, _factor_prho($n, $rounds, $pa));
}

sub _factor_pbrent {
  my($n, $rounds, $pa) = @_;
  $rounds = 4*1024*1024 unless defined $rounds;
  croak "pbrent_factor: rounds must fit in native signed integer" if $rounds > SINTMAX;
  $pa = defined $pa ? Mmodint($pa,$n) : 1;

  my($Xi,$Xm,$failsrem,$orounds) = (2,2,6,int($rounds/1024)."k");
  my $refn = ref($n);

  if ($refn || $n >= MPU_HALFWORD) {

    # Brent's version of Pollard's Rho, with batched gcds.
    # Performance depends heavily on bigint class and available accelerators.
    # Direct use of the GMP backend is fastest.
    # This PP code using Math::GMPz or Math::GMP is roughly an order of
    # magnitude slower, while Math::BigInt (Calc) is slower yet.

    my($inner,$r,$saveXi,$f) = (64,1);

    my $direct_arith = $refn && ($refn ne 'Math::BigInt' ||
                                 (!getconfig()->{'xs'}
                                  && !$Math::Prime::Util::_GMPfunc{"muladdmod"}
                                  && !$Math::Prime::Util::_GMPfunc{"mulmod"})   );

    while ($rounds > 0) {
      my $rleft = ($r > $rounds) ? $rounds : $r;
      while ($rleft > 0) {
        my $dorounds = ($rleft > $inner) ? $inner : $rleft;
        $saveXi = Maddint($Xi,0);  # Guarantee copy
        $rleft  -= $dorounds;
        $rounds -= $dorounds;
        my $m;
        if ($direct_arith) {
          $Xi = (($Xi*$Xi)+$pa) % $n;
          $m = $Xm-$Xi;
          while (--$dorounds > 0) {
            $Xi = (($Xi*$Xi)+$pa) % $n;
            $m = ($m * ($Xm-$Xi)) % $n;
          }
        } else {
          $Xi = Mmuladdmod($Xi,$Xi,$pa,$n);
          $m = Msubint($Xm,$Xi);
          while (--$dorounds > 0) {
            $Xi = Mmuladdmod($Xi,$Xi,$pa,$n);
            $m = Mmulmod($m, Msubint($Xm, $Xi), $n);
          }
        }
        $f = Mgcd($m,$n);
        last unless $f == 1;
      }
      if ($f == 1) {
        $r *= 2;
        $Xm = Maddint($Xi,0);
        next;
      }
      if ($f == $n) {  # back up to determine the factor
        $Xi = Maddint($saveXi,0);
        do {
          $Xi = Mmuladdmod($Xi, $Xi, $pa, $n);
          $f = Mgcd(Msubmod($Xi,$Xm,$n), $n);
        } while ($f == 1 && $r-- != 0);
        if ($f == 0 || $f == $n) {
          last if $failsrem-- <= 0;
          $Xm = Maddmod($Xm, 11, $n);
          $Xi = Maddint($Xm,0);
          $pa = Madd1int($pa);
          next;
        }
      }
      return _found_factor($f, $n, "pbrent $orounds");
    }

  } else {

    # Doing the gcd batching as above works pretty well here, but it's a lot
    # of code for not much gain for general users.
    for my $i (1 .. $rounds) {
      $Xi = ($Xi * $Xi) % $n;
      $Xi += $pa; $Xi -= $n if $Xi >= $n;
      my $f = _gcd_ui( ($Xi>$Xm) ? $Xi-$Xm : $Xm-$Xi, $n);
      return _found_factor($f, $n, "pbrent-32 $orounds") if $f != 1 && $f != $n;
      $Xm = $Xi if ($i & ($i-1)) == 0;  # i is a power of 2
    }

  }
  ($n);
}

sub pbrent_factor {
  my($n, $rounds, $pa) = _parse_factor_args("pbrent_factor", 2, @_);
  my @f = _basic_factor($n);
  return @f if $n < 4;
  return (@f, $n) if _is_prime7($n);
  (@f, _factor_pbrent($n, $rounds, $pa));
}

sub _factor_pminus1 {
  my($n, $B1, $B2) = @_;

  return ($n) if defined $B1 && $B1 < 7;

  if (!ref($n)) {
    # Stage 1 only
    my $sqrtn = Msqrtint($n);
    $B1 = $sqrtn if !defined $B1 || $B1 > $sqrtn;
    my $sqrtb1 = int(sqrt($B1));
    my($pc_beg, $pc_end) = (2, 6_000-1);
    my $pa = 2;

    while (1) {
      $pc_end = $B1 if $pc_end > $B1;
      foreach my $q (@{Mprimes($pc_beg, $pc_end)}) {
        my $k = $q;
        if ($q <= $sqrtb1) {
          my $kmin = int($B1 / $q);
          while ($k <= $kmin) { $k *= $q; }
        }
        $pa = Mpowmod($pa, $k, $n);
        if ($pa == 0) { return ($n); }
        my $f = Mgcd($pa-1, $n);
        return _found_factor($f, $n, "pminus1-64") if $f != 1;
      }
      last if $pc_end >= $B1;
      ($pc_beg, $pc_end) = ($pc_end+1, $pc_end+18000);
    }
    return ($n);
  }

  if (!defined $B1) {
    for my $mul (1, 100, 1000, 10_000, 100_000, 1_000_000) {
      $B1 = 1000 * $mul;
      $B2 = 1*$B1;   # Choose to not do stage 2 when doing this ramp up.
      my @nf = _factor_pminus1($n, $B1, $B2);
      return @nf if @nf > 1;
    }
    return ($n);
  }
  $B2 = 10*$B1 unless defined $B2;

  $n = tobigint($n) if !ref($n) || (defined $_BIGINT && $_BIGINT ne ref($n));
  # bigints:  n, pa, savea, [stage2] bm

  # savea is the state after saveq; recovery resumes at the next prime.
  my ($j, $q, $saveq) = (32, 2, 1);
  my $pa = tobigint(2);
  my @kpowers;
  my $savea = tobigint("$pa");
  my $f = 1;
  my($pc_beg, $pc_end) = (2, 2+100_000);

  while (1) {
    $pc_end = $B1 if $pc_end > $B1;
    my @bprimes = @{ Mprimes($pc_beg, $pc_end) };
    foreach my $q (@bprimes) {
      my($k, $kmin) = ($q, int($B1 / $q));
      while ($k <= $kmin) { $k *= $q; }
      push @kpowers, $k;  # accumulate powers for a
      if ( ($j++ % 64) == 0) {
        next if $pc_beg > 2 && ($j-1) % 256;
        $pa = Mpowmod($pa, Mvecprod(@kpowers), $n);
        @kpowers = ();
        if ($pa == 0) { return ($n); }
        $f = Mgcd($pa-1, $n);
        last if $f == $n;
        return _found_factor($f, $n, "pminus1-bigint $B1") unless $f == 1;
        $saveq = $q;
        $savea = tobigint("$pa");
      }
    }
    $q = $bprimes[-1];
    last if $f != 1 || $pc_end >= $B1;
    ($pc_beg, $pc_end) = (Madd1int($pc_end), Maddint($pc_end,500_000));
  }
  if (@kpowers) {
    $pa = Mpowmod($pa, Mvecprod(@kpowers), $n);
    @kpowers = ();
    if ($pa == 0) { return ($n); }
    $f = Mgcd($pa-1, $n);
  }
  if ($f == $n) {
    $q = Mnext_prime($saveq);
    $pa = tobigint("$savea");
    while ($q <= $B1) {
      my ($k, $kmin) = ($q, int($B1 / $q));
      while ($k <= $kmin) { $k *= $q; }
      $pa = Mpowmod($pa, $k, $n);
      $f = Mgcd($pa-1, $n);
      if ($f == $n) { return ($n); }
      last if $f != 1;
      $q = Mnext_prime($q);
    }
  }
  # STAGE 2
  if ($f == 1 && $B2 > $B1) {
    my $bm = tobigint("$pa");
    my @bfactors;
    my @precomp_bm;
    my $bm2 = ($bm * $bm) % $n;
    $precomp_bm[0] = $bm2;
    $precomp_bm[$_] = ($precomp_bm[$_-1] * $bm2) % $n for 1..19;
    $pa = tobigint(Mpowmod($pa, $q, $n));

    my $j = 1;
    $pc_beg = $q+1;
    $pc_end = Maddint($pc_beg, 100_000);
    while (1) {
      $pc_end = $B2 if $pc_end > $B2;
      my @bprimes = @{ Mprimes($pc_beg, $pc_end) };
      foreach my $i (0 .. $#bprimes) {
        my $diff = $bprimes[$i] - $q;
        $q = $bprimes[$i];
        my $qdiff = ($diff >> 1) - 1;
        $precomp_bm[$qdiff] = Mpowmod($bm, $diff, $n)
          unless defined $precomp_bm[$qdiff];
        $pa = Mmulmod($pa, $precomp_bm[$qdiff], $n);
        if ($pa == 0) { return ($n); }
        push @bfactors, $pa-1;
        if (($j++ % 128) == 0) {
          $f = Mgcd(Mvecprod(@bfactors), $n);
          @bfactors = ();
          last if $f != 1;
        }
      }
      last if $f != 1 || $pc_end >= $B2;
      ($pc_beg, $pc_end) = (Madd1int($pc_end), Maddint($pc_end,500_000));
    }
    $f = Mgcd(Mvecprod(@bfactors), $n) if @bfactors;
  }
  return _found_factor($f, $n, "pminus1-bigint $B1/$B2");
}

sub pminus1_factor {
  my($n, $B1, $B2) = _parse_factor_args("pminus1_factor", 2, @_);
  my @f = _basic_factor($n);
  return @f if $n < 4;
  return (@f, $n) if _is_prime7($n);
  (@f, _factor_pminus1($n, $B1, $B2));
}

sub _factor_cheb {
  my($n, $B1, $initx) = @_;

  my $x = (defined $initx && $initx > 0)  ?  $initx  :  72;  # Arbitrary
  my $B = (defined $B1 && $B1 > 0) ? $B1 : Mmulint(Mpowint(Mlogint($n,2),2),8);
  $B = Msqrtint($n) if $B > Msqrtint($n);
  my $sqrtB = Msqrtint($B);
  my $inv = Minvmod(2,$n);
  my $f = 1;

  my @bprimes = @{ Mprimes(2, $B) };
  foreach my $p (@bprimes) {
    my $xx = Maddmod($x,$x,$n);
    if ($p <= $sqrtB) {
      my $plgp = Mpowint($p, Mlogint($B, $p));
      $x = Mmulmod(Math::Prime::Util::lucasvmod($xx, 1, $plgp, $n), $inv, $n);
    } else {
      $x = Mmulmod(Math::Prime::Util::lucasvmod($xx, 1, $p, $n), $inv, $n);
    }
    $f = Mgcd($x-1, $n);
    last if $f != 1;
  }
  return _found_factor($f, $n, "cheb");
}

sub cheb_factor {
  my($n, $B1, $initx) = _parse_factor_args("cheb_factor", 2, @_);
  my @f = _basic_factor($n);
  return @f if $n < 4;
  return (@f, $n) if _is_prime7($n);
  (@f, _factor_cheb($n, $B1, $initx));
}

sub _factor_holf {
  my($n, $rounds, $startpos) = @_;
  $startpos = 1 if !defined $startpos || $startpos < 1;
  $rounds = 64*1024*1024 unless defined $rounds;
  return ($n) if $rounds <= 0;
  my $endpos = $startpos + $rounds - 1;
  croak "holf_factor: startpos and endpos must fit in native signed integers"
    if $startpos > SINTMAX || $endpos > SINTMAX;

  if (ref($n)) {
    for my $i ($startpos .. $endpos) {
      my $ni = Mmulint($n,$i);
      my $s = Msqrtint($ni);
      if (Mmulint($s,$s) == $ni) {
        # s^2 = n*i, so m = s^2 mod n = 0.  Hence f = GCD(n, s) = GCD(n, n*i)
        my $f = Mgcd($ni, $n);
        return _found_factor($f, $n, "HOLF i $i");
      }
      $s = Madd1int($s);
      my $m = Mmulsubint($s,$s,$ni);
      if (Mis_power($m, 2, \my $f)) {
        $f = Mgcd($n, $s > $f ? $s-$f : $f-$s);
        return _found_factor($f, $n, "HOLF i $i");
      }
    }
  } else {
    for my $i ($startpos .. $endpos) {
      my $s = int(sqrt($n * $i));
      $s++ if ($s * $s) != ($n * $i);
      my $m = ($s < MPU_HALFWORD) ? ($s*$s) % $n : _mulmod($s, $s, $n);
      # Check for perfect square
      my $mc = $m & 31;
      next unless $mc==0||$mc==1||$mc==4||$mc==9||$mc==16||$mc==17||$mc==25;
      my $f = int(sqrt($m));
      next unless $f*$f == $m;
      $f = _gcd_ui($s - $f,  $n);
      return _found_factor($f, $n, "HOLF i $i");
    }
  }
  ($n);
}

sub holf_factor {
  my($n, $rounds, $startpos) = _parse_factor_args("holf_factor", 2, @_);
  my @f = _basic_factor($n);
  return @f if $n < 4;
  return (@f, $n) if _is_prime7($n);
  (@f, _factor_holf($n, $rounds, $startpos));
}

sub _factor_fermat {
  my($n, $rounds) = @_;
  $rounds = 64*1024*1024 unless defined $rounds;

  if (ref($n)) {
    my $pa = Msqrtint($n);
    return _found_factor($pa, $n, "Fermat") if Mmulint($pa,$pa) == $n;
    $pa = Madd1int($pa);
    my $b2 = Mmulsubint($pa,$pa,$n);
    my $lasta = Maddint($pa,$rounds);
    while ($pa <= $lasta) {
      if (Mis_power($b2, 2, \my $s)) {
        my $i = Msubint($pa,($lasta-$rounds))+1;
        return _found_factor(Msubint($pa,$s), $n, "Fermat ($i rounds)");
      }
      $pa = Madd1int($pa);
      $b2 = Mmulsubint($pa,$pa,$n);
    }
  } else {
    my $pa = int(sqrt($n));
    return _found_factor($pa, $n, "Fermat") if $pa*$pa == $n;
    $pa++;
    my $b2 = $pa*$pa - $n;
    my $lasta = $pa + $rounds;
    while ($pa <= $lasta) {
      my $mc = $b2 & 31;
      if ($mc==0||$mc==1||$mc==4||$mc==9||$mc==16||$mc==17||$mc==25) {
        my $s = int(sqrt($b2));
        if ($s*$s == $b2) {
          my $i = $pa-($lasta-$rounds)+1;
          return _found_factor($pa - $s, $n, "Fermat ($i rounds)");
        }
      }
      $pa++;
      $b2 = $pa*$pa-$n;
    }
  }
  ($n);
}

sub fermat_factor {
  my($n, $rounds) = _parse_factor_args("fermat_factor", 1, @_);
  my @f = _basic_factor($n);
  return @f if $n < 4;
  return (@f, $n) if _is_prime7($n);
  (@f, _factor_fermat($n, $rounds));
}


sub ecm_factor {
  my($n, $B1, $B2, $ncurves) = _parse_factor_args("ecm_factor", 3, @_);
  my @f = _basic_factor($n);
  return @f if $n < 4;
  return (@f, $n) if _is_prime7($n);

  if ($Math::Prime::Util::_GMPfunc{"ecm_factor"} && !ref($B1) && !ref($ncurves)) {
    $B1 = 0 if !defined $B1;
    $ncurves = 0 if !defined $ncurves;
    my @ef = Math::Prime::Util::GMP::ecm_factor($n, $B1, $ncurves);
    # GMP could return:
    #   1 item     (n).  No factor found, return it.
    #   2 items    (p,q) where p*q=n.  Canonicalize the largest of the two.
    #   >2 items.  (p,q,r,...) where vecprod(@ef)=n.  Use only the last one.
    #              We could do a _found_factor on each one but this is unusual.
    if (@ef > 1) {
      my $ecmfac = maybetobigint($ef[-1]);
      return (@f, _found_factor($ecmfac, $n, "ECM (GMP) B1=$B1 curves $ncurves"));
    }
    return (@f, $n);
  }

  require Math::Prime::Util::ECM;
  (@f, Math::Prime::Util::ECM::ecm_factor_pp($n, $B1, $B2, $ncurves));
}



sub divisors {
  my($n, $k) = _parse_k_args("divisors", undef, @_);
  validate_integer_nonneg($n);
  $k = $n if !defined($k) || $k > $n;

  if (!wantarray) {
    # In scalar context, returns sigma_0(n).  Very fast.
    return Mdivisor_sum($n,0) if $k >= $n;
    my @div = divisors($n,$k);
    return scalar(@div);
  }

  return ()  if $n == 0 || $k == 0;
  return (1) if $n == 1 || $k == 1;

  my @d;
  if ($Math::Prime::Util::_GMPfunc{"divisors"}) {
    # This trips an erroneous compile time error without the string eval.
    my $ok;
    if ($k < $n && $Math::Prime::Util::GMP::VERSION >= 0.53) {
      $ok = eval "\@d = Math::Prime::Util::GMP::divisors(\"$n\",\"$k\"); ";  ## no critic qw(ProhibitStringyEval)
    } else {
      $ok = eval "\@d = Math::Prime::Util::GMP::divisors(\"$n\"); ";  ## no critic qw(ProhibitStringyEval)
      @d = grep { $_ <= $k } @d if $ok && $k < $n;
    }
    return maybetobigintall(@d) if $ok;
  }

  my @pe = Mfactor_exp($n);
  return (1,$pe[0]->[0]) if @pe == 1 && $pe[0]->[1] == 1 && $n <= $k;

  @d = (1);
  for my $pe (@pe) {
    my($p,$e) = @$pe;
    last if $p > $k;
    my @t;
    push @d,  @t = map { Mmulint($_,$p) } @d;              # multiply through
    push @d,  @t = map { Mmulint($_,$p) } @t  for 2 .. $e; # repeat
  }

  @d = grep { $_ <= $k } @d  if $k < $n;
  Mvecsort(@d);
}


################################################################################


sub _chebyshev_theta {
  my($n,$low) = @_;
  my($sum,$high) = (0.0, 0);
  while ($low <= $n) {
    $high = $low + 1e6;
    $high = $n if $high > $n;
    $sum += log($_) for @{Mprimes($low,$high)};
    $low = $high+1;
  }
  $sum;
}
sub chebyshev_theta {
  my($n) = @_;
  validate_integer_nonneg($n);
  _chebyshev_theta($n,2);
}

sub chebyshev_psi {
  my($n) = @_;
  validate_integer_nonneg($n);
  return 0 if $n <= 1;
  my ($sum, $logn, $sqrtn) = (0.0, log($n), Msqrtint($n));

  # Sum the log of prime powers first
  for my $p (@{Mprimes($sqrtn)}) {
    my $logp = log($p);
    $sum += $logp * int($logn/$logp+1e-15);
  }
  # The rest all have exponent 1: add them in using the segmenting theta code
  $sum += _chebyshev_theta($n, $sqrtn+1);

  $sum;
}

sub hclassno {
  my($n) = @_;
  validate_integer($n);
  croak "hclassno: n must fit in native signed integer" if $n > SINTMAX;

  return -1 if $n == 0;
  return 0 if $n < 0 || ($n % 4) == 1 || ($n % 4) == 2;
  return 2 * (2,3,6,6,6,8,12,9,6,12,18,12,8,12,18,18,12,15,24,12,6,24,30,20,12,12,24,24,18,24)[($n>>1)-1] if $n <= 60;

  my ($h, $square, $b, $b2) = (0, 0, $n & 1, ($n+1) >> 2);

  if ($b == 0) {
    my $lim = Msqrtint($b2);
    if (_is_perfect_square($b2)) {
      $square = 1;
      $lim--;
    }
    #$h += scalar(grep { $_ <= $lim } divisors($b2));
    for my $i (1 .. $lim) { $h++ unless $b2 % $i; }
    ($b,$b2) = (2, ($n+4) >> 2);
  }
  while ($b2 * 3 < $n) {
    $h++ unless $b2 % $b;
    my $lim = Msqrtint($b2);
    if (_is_perfect_square($b2)) {
      $h++;
      $lim--;
    }
    #$h += 2 * scalar(grep { $_ > $b && $_ <= $lim } divisors($b2));
    for my $i ($b+1 .. $lim) { $h += 2 unless $b2 % $i; }
    $b += 2;
    $b2 = ($n+$b*$b) >> 2;
  }
  my $corr = ($b2*3 == $n) ? 4 : $square ? 6 : 0;
  Mmuladdint(12, $h, $corr);
}

# Ramanujan Tau using Cohen's method with Hurwitz class numbers.
# Also see Lygeros (2010).
# The two hclassno calls could be collapsed with some work
sub _tauprime {
  my($p) = @_;
  return -24 if $p == 2;

  my $sum = 0;
  my($p9,$pp7) = (Mmulint(9,$p), Mvecprod(7,$p,$p));
  for my $t (1 .. Msqrtint($p)) {
    my $t2 = Mpowint($t,2);
    my $v = Msubint($p,$t2);
    my $T1 = Mpowint($t2,3);
    my $T2 = Maddint( Msubint(Mvecprod(4,$t2,$t2), Mmulint($p9,$t2)), $pp7);
    my $T3;
    my $v4 = $v % 4;
    if ($v4 == 0) {
      $T3 = Mmuladdint(2, Mhclassno($v), Mhclassno(Mmulint(4,$v)));
    } elsif ($v4 == 3) {
      $T3 = Mmulint( $v%8 == 3 ? 6 : 4, Mhclassno($v) );
    } else {
      $T3 = Mhclassno(Mmulint(4,$v));
    }

    $sum = Maddint($sum, Mvecprod($T1, $T2, $T3));
  }
  Mvecsum( Mmulint( 28, Mpowint($p,6)),
           Mmulint(-28, Mpowint($p,5)),
           Mmulint(-90, Mpowint($p,4)),
           Mmulint(-35, Mpowint($p,3)),
           -1,
           Mmulint(-32,Mdivint($sum,3)) );
}

# Recursive method for handling prime powers
sub _taupower {
  my($p, $e, $tp) = @_;
  return 1 if $e <= 0;
  $tp = _tauprime($p) unless defined $tp;

  return $tp if $e == 1;

  my $p11 = Mpowint($p,11);
  return Msubint(Mpowint($tp,2), $p11) if $e == 2;
  return Msubint(Mpowint($tp,3), Mvecprod(2,$tp,$p11)) if $e == 3;
  return Mvecsum(Mpowint($tp,4), Mvecprod(-3,Mpowint($tp,2),$p11), Mpowint($p11,2)) if $e == 4;

  # Recurse -3
  my $F3 = Msubint(Mpowint($tp,3),Mvecprod(2,$tp,$p11));
  my $F4 = Mmulsubint($p11,$p11,Mvecprod($tp,$tp,$p11));
  Mmuladdint($F3, _taupower($p,$e-3,$tp), Mmulint($F4,_taupower($p,$e-4,$tp)));
}

sub ramanujan_tau {
  my($n) = @_;
  validate_integer($n);
  return 0 if $n <= 0;

  Mvecprod(map { _taupower($_->[0],$_->[1]) } Mfactor_exp($n));
}

my $_euler_cache;
_register_free_sub(sub { undef $_euler_cache });
sub _Euler {
  my($dig) = @_;
  return '0.57721566490153286060651209008240243104215933593992359880576723488486772677766467'
    if $dig <= 80;
  return Math::Prime::Util::GMP::Euler($dig) if $Math::Prime::Util::_GMPfunc{"Euler"};
  return $_euler_cache if defined $_euler_cache && length($_euler_cache) >= $dig+2;

  # Brent and McMillan B1, as in MPU::GMP.  The error is O(exp(-4n)).
  my $acc = $dig + 8;
  my $n = int(2 + $acc * log(10)/4);
  my $a = Math::BigFloat->new($n)->blog(undef,$acc)->bneg;
  my $b = Math::BigFloat->new(1,$acc);
  my($u,$v) = ($a->copy, $b->copy);
  for my $k (1 .. 4*$n) {
    $b->bmul($n*$n)->bdiv($k*$k, $acc);
    $a->bmul($n*$n)->bdiv($k, $acc)->badd($b)->bdiv($k, $acc);
    $u->badd($a);
    $v->badd($b);
  }
  $_euler_cache = $u->bdiv($v, $acc)->bround($dig+2)->bstr;
}

# Evaluate Ei(t).  For li(x) we already know exp(t) = x, even when x is
# outside the native floating-point range.  The caller supplies guard digits.
sub _ei_bigfloat {
  my($t, $acc, $x) = @_;
  my $sum = Math::BigFloat->new(0, $acc);

  # The least term of sum k!/t^k is near k = |t|.  Only use this series
  # when the terms reach the requested precision well before then.
  if (abs($t) > 3*$acc) {
    my $inv = Math::BigFloat->bone->bdiv($t, $acc);
    my $term = Math::BigFloat->new(1, $acc);
    my $tol = Math::BigFloat->new("1e-$acc");
    $sum->bone;
    for (my $k = 1; ; $k++) {
      $term->bmul($k)->bmul($inv);
      $sum->badd($term);
      last if $term->bacmp($tol) <= 0;
    }
    unless (defined $x) {
      # Some versions of bexp form an enormous power before rounding.
      # Halve to a small argument, allowing for error in the squarings.
      my $work = $acc + length($t->mantissa) + $t->exponent->numify;
      my $k = 0;
      $x = $t->copy;
      while (abs($x) > 1) {
        $x->bmul('0.5', $work);
        ++$k;
      }
      $x->bexp($work);
      $x->bmul($x, $work) for 1 .. $k;
    }
    return $sum->bmul($inv)->bmul($x, $acc);
  }

  # Ei(t) = Euler + log|t| + sum t^k/(k k!).  For t < 0 the absolute
  # terms grow as exp(-t) but the result is of order exp(t)/|t|.
  # Only the low digits of a large positive result need Euler and log.
  my $shift = int($t->numify / log(10));
  my $places = $acc - $shift;
  $places = 10 if $places < 10;
  my $work = $shift < 0 ? $acc - 2*$shift : $acc;
  my $tol = Math::BigFloat->new("1e-$places");
  my $fact = Math::BigFloat->new(1, $work);
  for (my $k = 1; ; $k++) {
    $fact->bmul($t, $work)->bdiv($k, $work);
    my $term = $fact->copy->bdiv($k, $work);
    $sum->badd($term, $work);
    last if $term->bacmp($tol) <= 0;
  }
  $sum->badd(_Euler($places), $work);
  $sum->badd($t->copy->babs->blog(undef,$places), $work);
  return $sum;
}

# By default li keeps enough digits for the integer part of x.  Determine
# this on the original input, before rounding a rational to a BigFloat.
sub _integral_digits {
  my($x,$li) = @_;
  my $digits = _find_big_acc($x);
  return $digits unless $li && !$x->accuracy && $x > 1;

  my $len = ref($x) eq 'Math::BigFloat'
          ? length($x->mantissa) + $x->exponent->numify
          : length($x->as_int);
  return $len > $digits ? $len : $digits;
}

sub _integral {
  my($x,$li) = @_;
  my $digits;
  if (ref($x) eq 'Math::BigRat') {
    $digits = _integral_digits($x,$li);
    # Don't round the numerator or denominator before division.  Allow
    # extra digits for rationals close to 1, where li diverges.
    local $Math::BigFloat::accuracy = undef;
    local $Math::BigFloat::precision = undef;
    $x = $x->as_float($digits + 8 + length($x->denominator));
  } elsif (ref($x) eq 'Math::BigInt' && ($x->accuracy || ($li && $x > INTMAX))) {
    $digits = _integral_digits($x,$li);
    $x = _upgrade_to_float("$x", $digits);
  }

  # Pre-0.53 GMP can underflow its precision counter for large results.
  # Older versions also lose significant digits for small results.
  my $name = $li ? 'li' : 'ei';
  my $minver = ($li || $x >= 100) ? 53 : 49;
  my $gmpver = $Math::Prime::Util::_GMPfunc{$name} || 0;
  if ($gmpver >= $minver && ($gmpver >= 55 || $x >= ($li ? 2 : 1))) {
    my $func = Math::Prime::Util::GMP->can($name);
    if (ref($x) eq 'Math::BigFloat') {
      $digits ||= _integral_digits($x,$li);
      # Leave the final rounding to BigFloat with older GMP versions.
      my $work = $gmpver >= 55 ? $digits : $digits + 8;
      return _upgrade_to_float($func->($x->bsstr, $work), $digits);
    }
    my $r = _try_real_gmp_func($func, $minver/100, $x);
    return $r if defined $r;
  }

  if (ref($x) && ref($x) ne 'Math::BigFloat') {
    $x = $x <= INTMAX && $x >= INTMIN ? _bigint_to_int($x)
                                      : _upgrade_to_float("$x");
  }
  if (!ref($x)) {
    return 1.045163780117492784844588889194613136522615578151 if $li && $x == 2;
    return $li ? _ei_native(log($x), $x) : _ei_native($x);
  }

  $digits ||= _integral_digits($x,$li);
  local $Math::BigFloat::accuracy = undef;
  local $Math::BigFloat::precision = undef;

  # Work on an unrounded copy.
  $x = Math::BigFloat->new($x->bsstr);
  my $work = $digits + 8 + length($digits);
  # Preserve small differences from 1 and from the positive zeros.
  if ($li ? (($x > 0.99 && $x < 1.01) || ($x > 1.45 && $x < 1.46))
          : ($x > 0.37 && $x < 0.38)) {
    $work += length($x->mantissa);
  }
  my $t = $li ? $x->copy->blog(undef,$work) : $x;
  return _ei_bigfloat($t, $work, $li ? $x : undef)->bround($digits);
}

sub _ei_native {
  my($x,$expx) = @_;
  my $tol = 1e-16;
  my $sum = 0.0;
  my($y, $t);
  my $c = 0.0;
  my $val; # The result from one of the four methods

  if ($x < -1) {
    # Continued fraction
    my $lc = 0;
    my $ld = 1 / (1 - $x);
    $val = -$ld * (defined $expx ? $expx : exp($x));
    for my $n (1 .. 100000) {
      $lc = 1 / (2*$n + 1 - $x - $n*$n*$lc);
      $ld = 1 / (2*$n + 1 - $x - $n*$n*$ld);
      my $old = $val;
      $val *= $ld/$lc;
      last if abs($val - $old) <= ($tol * abs($val));
    }
  } elsif ($x < 0) {
    # Rational Chebyshev approximation
    my @C6p = ( -148151.02102575750838086,
                 150260.59476436982420737,
                  89904.972007457256553251,
                  15924.175980637303639884,
                   2150.0672908092918123209,
                    116.69552669734461083368,
                      5.0196785185439843791020);
    my @C6q = (  256664.93484897117319268,
                 184340.70063353677359298,
                  52440.529172056355429883,
                   8125.8035174768735759866,
                    750.43163907103936624165,
                     40.205465640027706061433,
                      1.0000000000000000000000);
    my $sumn = $C6p[0]-$x*($C6p[1]-$x*($C6p[2]-$x*($C6p[3]-$x*($C6p[4]-$x*($C6p[5]-$x*$C6p[6])))));
    my $sumd = $C6q[0]-$x*($C6q[1]-$x*($C6q[2]-$x*($C6q[3]-$x*($C6q[4]-$x*($C6q[5]-$x*$C6q[6])))));
    $val = log(-$x) - ($sumn / $sumd);
  } elsif ($x < -log($tol)) {
    # Convergent series
    my $fact_n = 1;
    $y = _Euler(18)-$c; $t = $sum+$y; $c = ($t-$sum)-$y; $sum = $t;
    $y = log($x)-$c; $t = $sum+$y; $c = ($t-$sum)-$y; $sum = $t;
    for my $n (1 .. 200) {
      $fact_n *= $x/$n;
      my $term = $fact_n / $n;
      $y = $term-$c; $t = $sum+$y; $c = ($t-$sum)-$y; $sum = $t;
      last if $term < $tol;
    }
    $val = $sum;
  } else {
    # Asymptotic divergent series
    my $invx = 1.0 / $x;
    my $term = $invx;
    $sum = 1.0 + $term;
    for my $n (2 .. 200) {
      my $last_term = $term;
      $term *= $n * $invx;
      last if $term < $tol;
      if ($term < $last_term) {
        $y = $term-$c; $t = $sum+$y; $c = ($t-$sum)-$y; $sum = $t;
      } else {
        $y = (-$last_term/3)-$c; $t = $sum+$y; $c = ($t-$sum)-$y; $sum = $t;
        last;
      }
    }
    $val = defined $expx ? $expx * ($invx * $sum)
         : ($x < 700)    ? exp($x) * $invx * $sum
                         : exp($x-log($x)) * $sum;
  }
  $val;
}

sub ExponentialIntegral {
  my($x) = @_;
  return $x             if $x != $x;
  return - MPU_INFINITY if $x == 0;
  return 0              if $x == - MPU_INFINITY;
  return MPU_INFINITY   if $x == MPU_INFINITY;

  return _integral($x,0);
}

sub LogarithmicIntegral {
  my($x) = @_;
  return $x             if $x != $x;
  return 0              if $x == 0;
  return - MPU_INFINITY if $x == 1;
  return MPU_INFINITY   if $x == MPU_INFINITY;
  croak "LogarithmicIntegral: x must be > 0" if $x <= 0;

  return _integral($x,1);
}

# Riemann Zeta function for native integers.
my @_Riemann_Zeta_Table = (
  0.6449340668482264364724151666460251892,  # zeta(2) - 1
  0.2020569031595942853997381615114499908,
  0.0823232337111381915160036965411679028,
  0.0369277551433699263313654864570341681,
  0.0173430619844491397145179297909205279,
  0.0083492773819228268397975498497967596,
  0.0040773561979443393786852385086524653,
  0.0020083928260822144178527692324120605,
  0.0009945751278180853371459589003190170,
  0.0004941886041194645587022825264699365,
  0.0002460865533080482986379980477396710,
  0.0001227133475784891467518365263573957,
  0.0000612481350587048292585451051353337,
  0.0000305882363070204935517285106450626,
  0.0000152822594086518717325714876367220,
  0.0000076371976378997622736002935630292,
  0.0000038172932649998398564616446219397,
  0.0000019082127165539389256569577951013,
  0.0000009539620338727961131520386834493,
  0.0000004769329867878064631167196043730,
  0.0000002384505027277329900036481867530,
  0.0000001192199259653110730677887188823,
  0.0000000596081890512594796124402079358,
  0.0000000298035035146522801860637050694,
  0.0000000149015548283650412346585066307,
  0.0000000074507117898354294919810041706,
  0.0000000037253340247884570548192040184,
  0.0000000018626597235130490064039099454,
  0.0000000009313274324196681828717647350,
  0.0000000004656629065033784072989233251,
  0.0000000002328311833676505492001455976,
  0.0000000001164155017270051977592973835,
  0.0000000000582077208790270088924368599,
  0.0000000000291038504449709968692942523,
  0.0000000000145519218910419842359296322,
  0.0000000000072759598350574810145208690,
  0.0000000000036379795473786511902372363,
  0.0000000000018189896503070659475848321,
  0.0000000000009094947840263889282533118,
);


sub RiemannZeta {
  my($x) = @_;

  return $x if $x != $x;
  return 0 if $x == MPU_INFINITY;
  return -1.5 if $x == 0;
  return MPU_INFINITY if $x == 1;

  # Try our GMP code if possible.
  if ($Math::Prime::Util::_GMPfunc{"zeta"}) {
    my($wantbf,$xdigits) = _bfdigits($x);
    # If we knew the *exact* number of zero digits, we could let GMP zeta
    # handle the correct rounding.  But we don't, so we have to go over.
    my $zero_dig = "".int($x / 3) - 1;
    my $strval = Math::Prime::Util::GMP::zeta($x, $xdigits + 8 + $zero_dig);
    if ($strval =~ s/^(1\.0*)/./) {
      $strval .= "e-".(length($1)-2) if length($1) > 2;
    } else {
      $strval =~ s/^(-?\d+)/$1-1/e;
    }

    return ($wantbf)  ?  Math::BigFloat->new($strval,$wantbf)  : 0.0 + $strval;
  }

  # If we need a bigfloat result, then call our PP routine.
  if (ref($x) =~ /^Math::Big/) {
    require Math::Prime::Util::ZetaBigFloat;
    return Math::Prime::Util::ZetaBigFloat::RiemannZeta($x);
  }

  # Native float results
  return 0.0 + $_Riemann_Zeta_Table[int($x)-2]
    if $x == int($x) && defined $_Riemann_Zeta_Table[int($x)-2];
  my $tol = 1.11e-16;

  # Series based on (2n)! / B_2n.
  # This is a simplification of the Cephes zeta function.
  my @A = (
      12.0,
     -720.0,
      30240.0,
     -1209600.0,
      47900160.0,
     -1892437580.3183791606367583212735166426,
      74724249600.0,
     -2950130727918.1642244954382084600497650,
      116467828143500.67248729113000661089202,
     -4597978722407472.6105457273596737891657,
      181521054019435467.73425331153534235290,
     -7166165256175667011.3346447367083352776,
      282908877253042996618.18640556532523927,
  );
  my $s = 0.0;
  my $rb = 0.0;
  foreach my $i (2 .. 10) {
    $rb = $i ** -$x;
    $s += $rb;
    return $s if abs($rb/$s) < $tol;
  }
  my $w = 10.0;
  $s = $s  +  $rb*$w/($x-1.0)  -  0.5*$rb;
  my $ra = 1.0;
  foreach my $i (0 .. 12) {
    my $k = 2*$i;
    $ra *= $x + $k;
    $rb /= $w;
    my $t = $ra*$rb/$A[$i];
    $s += $t;
    $t = abs($t/$s);
    last if $t < $tol;
    $ra *= $x + $k + 1.0;
    $rb /= $w;
  }
  return $s;
}

# Riemann R function
sub RiemannR {
  my($x) = @_;

  return $x           if $x != $x;
  return MPU_INFINITY if $x == MPU_INFINITY;
  croak "RiemannR: x must be > 0" if $x <= 0;

  # Convert BigRat before stringification would produce a fraction like 1/16.
  $x = $x->as_float(_find_big_acc($x)) if ref($x) eq 'Math::BigRat';
  my $gmpver = $Math::Prime::Util::_GMPfunc{"riemannr"} || 0;

  # For x < 1 the absolute terms of the Gram series sum to R(1/x)-1.
  # Allow for cancellation and for the small final value.  Keep the
  # caller's input and requested output accuracy separate from the work.
  if ($x < 0.125) {
    my $digits = ref($x) ? _find_big_acc($x)
                         : Math::Prime::Util::_nvmantdigits() + 2;
    local $Math::BigFloat::accuracy = undef;
    local $Math::BigFloat::precision = undef;
    my $b = _upgrade_to_float("$x");
    my $work = $digits;
    if ($gmpver < 55) {
      my $places = 1 - length($b->mantissa()) - $b->exponent()->numify();
      $work += $places + 6;
    }
    my $r;
    if ($gmpver >= 41) {
      $r = _upgrade_to_float(Math::Prime::Util::GMP::riemannr($b, $work));
    } else {
      require Math::Prime::Util::ZetaBigFloat;
      $b->accuracy($work);
      $r = Math::Prime::Util::ZetaBigFloat::RiemannR($b);
    }
    return ref($x) ? $r->bround($digits) : 0.0 + "$r";
  }

  if ($gmpver >= 41) {
    my $r = _try_real_gmp_func(\&Math::Prime::Util::GMP::riemannr, 0.41, $x);
    return $r if defined $r;
  }

  if (ref($x) && ref($x) ne 'Math::BigFloat') {
    $x = $x <= INTMAX && $x >= INTMIN ? _bigint_to_int($x)
                                      : _upgrade_to_float("$x");
  }

  if (ref($x) =~ /^Math::Big/) {
    require Math::Prime::Util::ZetaBigFloat;
    return Math::Prime::Util::ZetaBigFloat::RiemannR($x->copy);
  }

  my $sum = 0.0;
  my $tol = 1e-18;
  my($c, $y, $t) = (0.0);
  if ($x > 10**17) {
    my @mob = Mmoebius(0,300);
    for my $k (1 .. 300) {
      next if $mob[$k] == 0;
      my $term = $mob[$k] / $k * MLi($x**(1.0/$k));
      $y = $term-$c; $t = $sum+$y; $c = ($t-$sum)-$y; $sum = $t;
      last if abs($term) < ($tol * abs($sum));
    }
  } else {
    $y = 1.0-$c; $t = $sum+$y; $c = ($t-$sum)-$y; $sum = $t;
    my $flogx = log($x);
    my $part_term = 1.0;
    for my $k (1 .. 10000) {
      my $zeta = ($k <= $#_Riemann_Zeta_Table)
                 ? $_Riemann_Zeta_Table[$k+1-2]    # Small k from table
                 : RiemannZeta($k+1);              # Large k from function
      $part_term *= $flogx / $k;
      my $term = $part_term / ($k + $k * $zeta);
      $y = $term-$c; $t = $sum+$y; $c = ($t-$sum)-$y; $sum = $t;
      last if abs($term) < ($tol * abs($sum));
    }
  }
  return $sum;
}

sub LambertW {
  my($x) = @_;
  return $x           if $x != $x;
  return MPU_INFINITY if $x == MPU_INFINITY;
  croak "LambertW: x must be >= -1/e"
    if $x < '-0.36787944117145';
  return -1.0
    if $x <= '-0.3678794411714423215955237701614608674458111310317678';

  if ($Math::Prime::Util::_GMPfunc{"lambertw"}) {
    my $r = _try_real_gmp_func(\&Math::Prime::Util::GMP::lambertw, 0.42, $x);
    return $r if defined $r;
  }

  if (ref($x) && ref($x) ne 'Math::BigFloat') {
    $x = $x <= INTMAX && $x >= INTMIN ? _bigint_to_int($x)
                                      : _upgrade_to_float("$x");
  }

  my $xacc = ref($x) ? _find_big_acc($x) : 0;
  my $w;

  # Approximation
  if ($x < -0.06) {
    my $ti = $x * 2 * exp($x-$x+1) + 2;
    return -1 if $ti <= 0;
    my $t  = sqrt($ti);
    $w = (-1 + 1/6*$t + (257/720)*$t*$t + (13/720)*$t*$t*$t) / (1 + (5/6)*$t + (103/720)*$t*$t);
  } elsif ($x < 1.363) {
    my $l1 = log($x + 1);
    $w = $l1 * (1 - log(1+$l1) / (2+$l1));
  } elsif ($x < 3.7) {
    my $l1 = log($x);
    my $l2 = log($l1);
    $w = $l1 - $l2 - log(1 - $l2/$l1)/2.0;
  } else {
    my $l1 = log($x);
    my $l2 = log($l1);
    my $d1 = 2 * $l1 * $l1;
    my $d2 = 3 * $l1 * $d1;
    my $d3 = 2 * $l1 * $d2;
    my $d4 = 5 * $l1 * $d3;
    $w = $l1 - $l2 + $l2/$l1 + $l2*($l2-2)/$d1
       + $l2*(6+$l2*(-9+2*$l2))/$d2
       + $l2*(-12+$l2*(36+$l2*(-22+3*$l2)))/$d3
       + $l2*(60+$l2*(-300+$l2*(350+$l2*(-125+12*$l2))))/$d4;
  }

  # Now iterate to get the answer
  #
  # Newton:
  #   $w = $w*(log($x) - log($w) + 1) / ($w+1);
  # Halley:
  #   my $e = exp($w);
  #   my $f = $w * $e - $x;
  #   $w -= $f / ($w*$e+$e - ($w+2)*$f/(2*$w+2));
  #
  # Also see https://arxiv.org/pdf/2008.06122
  #          https://people.eecs.berkeley.edu/~wkahan/Math273/LmbrtsW.pdf

  # Fritsch converges quadratically, so tolerance could be 4x smaller.  Use 2x.
  my $tol = 1.054e-8;  # sqrt(double eps)
  if ($xacc) {
    $tol = 10**(-int(1+$xacc/2));
    $w->accuracy($xacc+15);
  }
  for (1 .. 200) {
    last if $w == 0;
    my $w1 = $w + 1;
    my $zn = log($x/$w) - $w;
    my $qn = $w1 * 2 * ($w1+(2*$zn/3));
    my $en = ($zn/$w1) * ($qn-$zn)/($qn-$zn*2);
    my $wen = $w * $en;
    $w += $wen;
    last if abs($wen) < $tol;
  }
  $w->accuracy($xacc) if $xacc;
  return $w;
}

my $_Pi = "3.141592653589793238462643383279503";
sub Pi {
  my($digits) = @_;
  validate_integer_nonneg($digits) if @_ > 0;
  return 0.0+$_Pi unless $digits;
  return 0.0+sprintf("%.*lf", $digits-1, $_Pi) if $digits < 15;
  return _upgrade_to_float($_Pi, $digits) if $digits < 30;
  croak "Pi: digits must fit in native signed integer" if $digits > SINTMAX;

  # Performance ranking:
  #   MPU::GMP         Uses AGM or Ramanujan/Chudnosky with binary splitting
  #   MPFR             Uses AGM, from 1x to 1/4x the above
  #   Perl AGM w/GMP   also AGM, nice growth rate, but slower than above
  #   C pidigits       much worse than above, but faster than the others
  #   Perl AGM         without Math::BigInt::GMP, it's sluggish
  #   Math::BigFloat   new versions use AGM, old ones are *very* slow
  #
  # With a few thousand digits, any of the top 4 are fine.
  # At 10k digits, the first two are pulling away.
  # At 50k digits, the first three are 5-20x faster than C pidigits, and
  #   pray you're not having to the Perl BigFloat methods without GMP.
  # At 100k digits, the first two are 15x faster than the third, C pidigits
  #   is 200x slower, and the rest thousands of times slower.
  # At 1M digits, the first is under 1 second, MPFR under 2 seconds,
  #   Perl AGM (Math::BigInt::GMP) over a minute, C pidigits 1.5 hours.
  #
  # Interestingly, Math::BigInt::Pari, while greatly faster than Calc, is
  # *much* slower than GMP for these operations (both AGM and Machin).  While
  # Perl AGM with the Math::BigInt::GMP backend will pull away from C pidigits,
  # using it with the other backends doesn't do so.
  #
  # The GMP program at https://gmplib.org/download/misc/gmp-chudnovsky.c
  # will run ~4x faster than MPFR and ~1.5x faster than MPU::GMP.

  my $have_bigint_gmp = Math::BigInt->config()->{lib} =~ /GMP/;
  my $have_xdigits    = getconfig()->{'xs'};
  my $_verbose        = getconfig()->{'verbose'};

  if ($Math::Prime::Util::_GMPfunc{"Pi"}) {
    print "  using MPUGMP for Pi($digits)\n" if $_verbose;
    return _upgrade_to_float( Math::Prime::Util::GMP::Pi($digits) );
  }

  # We could consider looking for Math::MPFR or Math::Pari

  # This has a *much* better growth rate than the later solutions.
  if ( !$have_xdigits || ($have_bigint_gmp && $digits > 100) ) {
    print "  using Perl AGM for Pi($digits)\n" if $_verbose;
    # Brent-Salamin (aka AGM or Gauss-Legendre)
    $digits += 8;
    my $HALF = _upgrade_to_float(0.5);
    my ($an, $bn, $tn, $pn) = ($HALF->copy->bone, $HALF->copy->bsqrt($digits),
                               $HALF->copy->bmul($HALF), $HALF->copy->bone);
    while ($pn < $digits) {
      my $prev_an = $an->copy;
      $an->badd($bn)->bmul($HALF, $digits);
      $bn->bmul($prev_an)->bsqrt($digits);
      $prev_an->bsub($an);
      $tn->bsub($pn * $prev_an * $prev_an);
      $pn->badd($pn);
    }
    $an->badd($bn);
    $an->bmul($an,$digits)->bdiv(4*$tn, $digits-8);
    return _upgrade_to_float("$an");
  }

  # Spigot method in C.  Low overhead but not good growth rate.
  if ($have_xdigits) {
    print "  using XS spigot for Pi($digits)\n" if $_verbose;
    return _upgrade_to_float(Math::Prime::Util::_pidigits($digits));
  }

  # We're going to have to use the Math::BigFloat code.
  # 1) it rounds incorrectly (e.g. 761, 1372, 1509,...).
  #    Fix by adding some digits and rounding.
  # 2) AGM is *much* faster once past ~2000 digits
  # 3) It is very slow without the GMP backend.  The Pari backend helps
  #    but it still pretty bad.  With Calc it's glacial for large inputs.

  #           Math::BigFloat                AGM              spigot   AGM
  # Size     GMP    Pari  Calc        GMP    Pari  Calc        C      C+GMP
  #   500   0.04    0.60   0.30      0.08    0.10   0.47      0.09    0.06
  #  1000   0.04    0.11   1.82      0.09    0.14   1.82      0.09    0.06
  #  2000   0.07    0.37  13.5       0.09    0.34   9.16      0.10    0.06
  #  4000   0.14    2.17 107.8       0.12    1.14  39.7       0.20    0.06
  #  8000   0.52   15.7              0.22    4.63 186.2       0.56    0.08
  # 16000   2.73  121.8              0.52   19.2              2.00    0.08
  # 32000  15.4                      1.42                     7.78    0.12
  #                                   ^                        ^       ^
  #                                   |      use this THIRD ---+       |
  #                use this SECOND ---+                                |
  #                                                  use this FIRST ---+
  # approx
  # growth  5.6x    7.6x   8.0x      2.7x    4.1x   4.7x      3.9x    2.0x
  #
  # M1 Pro (2021), tested in 2026, Math::BigInt/BigFloat version 2.005003.
  # Faster machine, new Math::BigFloat is now similar to our AGM.
  #
  # 16000   0.16  ----   159.0       0.16   ----   166.8      0.53    0.0008
  #128000   2.8                      2.8                     32.0     0.004
  #
  # Same ordering: (1) GMP backend, (2) AGM if Math::BigInt::GMP, (3) C spigot.

  print "  using BigFloat for Pi($digits)\n" if $_verbose;
  _upgrade_to_float(0);
  return _upgrade_to_float(Math::BigFloat::bpi($digits+10)->round($digits));
}

################################################################################

sub _run_for_loop (&) {   ## no critic qw(ProhibitSubroutinePrototypes)
  my($code) = @_;
  my $oldforexit = Math::Prime::Util::_start_for_loop();
  my($ok, $err);
  {
    local $@;
    $ok = eval { $code->(); 1 };
    $err = $@;
  }
  Math::Prime::Util::_end_for_loop($oldforexit);
  die $err unless $ok;
}

sub _parse_forargs {
  my $name = shift;
  my $defbeg = shift;
  croak "$name: expected sub and 1 or 2 integers" if @_ != 2 && @_ != 3;
  my($sub, $beg, $end) = @_;
  croak 'Not a subroutine reference' unless _is_cref($sub);
  if (@_ == 2) {
    ($beg,$end) = ($defbeg, $beg);
  } else {
    validate_integer_nonneg($beg);
    $beg = $defbeg if $beg < $defbeg;
  }
  validate_integer_nonneg($end);
  ($sub, $beg, $end);
}

sub forprimes (&$;$) {    ## no critic qw(ProhibitSubroutinePrototypes)
  my($sub, $beg, $end) = _parse_forargs("forprimes", 2, @_);

  _run_for_loop {
    my $pp;
    local *_ = \$pp;
    for (my $p = Mnext_prime($beg-1);  $p <= $end;  $p = Mnext_prime($p)) {
      $pp = $p;
      $sub->();
      last if Math::Prime::Util::_get_forexit();
    }
  };
}

sub _forcomp_sub {
  my($what, $sub, $beg, $end) = @_;

  my $cinc = 1;
  if ($what eq 'oddcomposites') {
    $beg++ unless $beg % 2 == 1;
    $cinc = 2;
  }

  if (ref($end)) { $end = canonicalized_integer($end); }
  else           { $end = tobigint(~0) if $end == ~0;  }
  if (ref($beg)) { $beg = canonicalized_integer($beg); }
  else           { $beg = tobigint($beg) if ref($end); }

  _run_for_loop {
    my $pp;
    local *_ = \$pp;
    for (my $p = Mnext_prime($beg-1);  $beg <= $end;  $p = Mnext_prime($p)) {
      for ( ; $beg < $p && $beg <= $end ; $beg += $cinc ) {
        $pp = $beg;
        $sub->();
        last if Math::Prime::Util::_get_forexit();
      }
      $beg += $cinc;
      last if Math::Prime::Util::_get_forexit();
    }
  };
}
sub forcomposites(&$;$) { ## no critic qw(ProhibitSubroutinePrototypes)
  _forcomp_sub('composites',    _parse_forargs("forcomposites",4,@_));
}
sub foroddcomposites(&$;$) { ## no critic qw(ProhibitSubroutinePrototypes)
  _forcomp_sub('oddcomposites', _parse_forargs("foroddcomposites",9,@_));
}

sub _forfac_sub {
  my($sf, $sub, $beg, $end) = @_;

  if (ref($end)) { $end = canonicalized_integer($end); }
  else           { $end = tobigint(~0) if $end == ~0;  }
  if (ref($beg)) { $beg = canonicalized_integer($beg); }
  else           { $beg = tobigint($beg) if ref($end); }

  _run_for_loop {
    my $pp;
    local *_ = \$pp;
    while ($beg <= $end) {
      if (!$sf || Mis_square_free($beg)) {
        $pp = $beg;
        if ($sf == 2) {
          $sub->();
        } else {
          my @f = Mfactor($beg);
          $sub->(@f);
        }
        last if Math::Prime::Util::_get_forexit();
      }
      $beg++;
    }
  };
}
sub forfactored(&$;$) { ## no critic qw(ProhibitSubroutinePrototypes)
  _forfac_sub(0, _parse_forargs("forfactored",1,@_));
}
sub forsquarefree(&$;$) { ## no critic qw(ProhibitSubroutinePrototypes)
  _forfac_sub(1, _parse_forargs("forsquarefree",1,@_));
}
sub forsquarefreeint(&$;$) { ## no critic qw(ProhibitSubroutinePrototypes)
  _forfac_sub(2, _parse_forargs("forsquarefreeint",1,@_));
}

sub fordivisors (&$) {    ## no critic qw(ProhibitSubroutinePrototypes)
  my($sub, $n) = @_;
  validate_integer_nonneg($n);
  my @divisors = Mdivisors($n);
  _run_for_loop {
    my $pp;
    local *_ = \$pp;
    foreach my $d (@divisors) {
      $pp = $d;
      $sub->();
      last if Math::Prime::Util::_get_forexit();
    }
  };
}

sub forpart (&$;$) {    ## no critic qw(ProhibitSubroutinePrototypes)
  _forcompositions("forpart", @_);
}
sub forcomp (&$;$) {    ## no critic qw(ProhibitSubroutinePrototypes)
  _forcompositions("forcomp", @_);
}
sub _forcompositions {
  my($name, $sub, $n, $rhash) = @_;
  croak "$name: expected (sub,n) or (sub,n,hashref)" if @_ < 3 || @_ > 4;
  validate_integer_nonneg($n);
  croak "$name: n must fit in native signed integer" if $n > SINTMAX;
  my($mina, $maxa, $minn, $maxn, $primeq) = (1,$n,1,$n,-1);
  if (@_ == 4) {
    croak "$name second argument must be a hash reference"
      unless _is_href($rhash);
    if (defined $rhash->{amin}) {
      $mina = $rhash->{amin};
      validate_integer_nonneg($mina);
    }
    if (defined $rhash->{amax}) {
      $maxa = $rhash->{amax};
      validate_integer_nonneg($maxa);
    }
    $minn = $maxn = $rhash->{n} if defined $rhash->{n};
    $minn = $rhash->{nmin} if defined $rhash->{nmin};
    $maxn = $rhash->{nmax} if defined $rhash->{nmax};
    validate_integer_nonneg($minn);
    validate_integer_nonneg($maxn);
    if (defined $rhash->{prime}) {
      $primeq = $rhash->{prime};
      validate_integer_nonneg($primeq);
    }
   $mina = 1 if $mina < 1;
   $maxa = $n if $maxa > $n;
   $minn = 1 if $minn < 1;
   $maxn = $n if $maxn > $n;
   $primeq = 2 if $primeq != -1 && $primeq != 0;
  }

  my $doloop0 = ($n == 0 && $minn <= 1);
  my $doloopn = ($n >= $minn && $minn <= $maxn && $mina <= $maxa && $maxn > 0 && $maxa > 0);

  return if !$doloop0 && !$doloopn;

  _run_for_loop {

    $sub->() if $doloop0;

    if ($doloopn && !Math::Prime::Util::_get_forexit()) {
      my ($x, $y, $r, $k);
      my @a = (0) x ($n);
      $k = 1;
      $a[0] = $mina - 1;
      $a[1] = $n - $mina + 1;
      while ($k != 0) {
        $x = $a[$k-1]+1;
        $y = $a[$k]-1;
        $k--;
        $r = $name eq 'forpart' ? $x : 1;
        while ($r <= $y) {
          $a[$k] = $x;
          $x = $r;
          $y -= $x;
          $k++;
        }
        $a[$k] = $x + $y;
        # Restrict size
        while ($k+1 > $maxn) {
          $a[$k-1] += $a[$k];
          $k--;
        }
        next if $k+1 < $minn;
        # Restrict values
        if ($mina > 1 || $maxa < $n) {
          last if $a[0] > $maxa;
          if ($name eq 'forpart') {
            next if $a[$k] > $maxa;
          } else {
            next if Mvecany(sub{ $_ < $mina || $_ > $maxa }, @a[0..$k]);
          }
        }
        next if $primeq == 0 && Mvecany(sub{ Mis_prime($_) }, @a[0..$k]);
        next if $primeq == 2 && Mvecany(sub{ !Mis_prime($_) }, @a[0..$k]);
        last if Math::Prime::Util::_get_forexit();
        $sub->(@a[0 .. $k]);
      }
    }
  };
}

sub forcomb (&$;$) {    ## no critic qw(ProhibitSubroutinePrototypes)
  my($sub, $n, $rk) = @_;
  croak "forcomb: expected (sub,n) or (sub,n,k)" if @_ < 2 || @_ > 3;
  croak 'Not a subroutine reference' unless _is_cref($sub);
  validate_integer_nonneg($n);
  croak "forcomb: n must fit in native signed integer" if $n > SINTMAX;
  my($begk, $endk) = (0, $n);
  if (@_ == 3) {
    validate_integer_nonneg($rk);
    return if $rk > $n;
    $begk = $endk = $rk;
  }

  _run_for_loop {
    for my $k ($begk .. $endk) {
      if ($k == 0) {
        $sub->();
      } else {
        my @c = 0 .. $k-1;
        while (1) {
          $sub->(@c);
          last if Math::Prime::Util::_get_forexit();
          next if $c[-1]++ < $n-1;
          my $i = $k-2;
          $i-- while $i >= 0 && $c[$i] >= $n-($k-$i);
          last if $i < 0;
          $c[$i]++;
          while (++$i < $k) { $c[$i] = $c[$i-1] + 1; }
        }
      }
      last if Math::Prime::Util::_get_forexit();
    }
  };
}
sub _forperm {
  my($name, $sub, $n) = @_;
  croak 'Not a subroutine reference' unless _is_cref($sub);
  validate_integer_nonneg($n);
  croak "$name: n must fit in native signed integer" if $n > SINTMAX;

  if ($n <= 1) {
    return if $name eq 'forderange' && $n == 1;
    _run_for_loop {
      if ($n == 0) { $sub->(); } else { $sub->(0); }
    };
    return;
  }
  my $all_perm = $name eq 'forperm';
  my $k = $n;
  my @c = reverse 0 .. $k-1;
  my $inc = 0;
  my $send = 1;
  _run_for_loop {
    while (1) {
      if (!$all_perm) {   # Derangements via simple filtering.
        $send = 1;
        for my $p (0 .. $#c) {
          if ($c[$p] == $k-$p-1) {
            $send = 0;
            last;
          }
        }
      }
      if ($send) {
        $sub->(reverse @c);
        last if Math::Prime::Util::_get_forexit();
      }
      if (++$inc & 1) {
        @c[0,1] = @c[1,0];
        next;
      }
      my $j = 2;
      $j++ while $j < $k && $c[$j] > $c[$j-1];
      last if $j >= $k;
      my $m = 0;
      $m++ while $c[$j] > $c[$m];
      @c[$j,$m] = @c[$m,$j];
      @c[0..$j-1] = reverse @c[0..$j-1];
    }
  };
}
sub forperm (&$) {    ## no critic qw(ProhibitSubroutinePrototypes)
  _forperm("forperm", @_);
}
sub forderange (&$) {    ## no critic qw(ProhibitSubroutinePrototypes)
  _forperm("forderange", @_);
}

sub forsetproduct (&@) {    ## no critic qw(ProhibitSubroutinePrototypes)
  my($sub, @v) = @_;
  croak 'Not a subroutine reference' unless _is_cref($sub);
  croak 'Not an array reference' if grep { !_is_aref($_) } @v;
  # Exit if no arrays or any are empty.
  return if scalar(@v) == 0 || grep { !@$_ } @v;

  # We will have a local copy of the sets, so user sub changes don't impact us.
  @v = map { [ @$_ ] } @v;

  my @outv = map { $v[$_]->[0] } 0 .. $#v;
  my @cnt = (0) x @v;

  _run_for_loop {
    my $i = 0;
    while ($i >= 0) {
      $sub->(@outv);
      last if Math::Prime::Util::_get_forexit();
      for ($i = $#v; $i >= 0; $i--) {
        if ($cnt[$i] >= $#{$v[$i]}) { $cnt[$i] = 0; $outv[$i] = $v[$i]->[0]; }
        else { $outv[$i] = $v[$i]->[++$cnt[$i]]; last; }
      }
    }
  };
}

sub _multiset_permutations {
  my($sub, $prefix, $ar, $sum) = @_;

  return $sub->(@$prefix) if $sum == 0;

  # Remove any values with 0 occurances
  my @n = grep { $_->[1] > 0 } @$ar;

  if ($sum == 1) {                       # A single value
    $sub->(@$prefix, $n[0]->[0]);
  } elsif ($sum == 2) {                  # Optimize the leaf case
    my($n0,$n1) = map { $_->[0] } @n;
    if (@n == 1) {
      $sub->(@$prefix, $n0, $n0);
    } else {
      $sub->(@$prefix, $n0, $n1);
      $sub->(@$prefix, $n1, $n0) unless Math::Prime::Util::_get_forexit();
    }
  #} elsif ($sum == scalar(@n)) {         # All entries have 1 occurance
    # TODO:  Figure out a way to use this safely.  We need to capture any
    #        lastfor that was seen in the forperm.
    #my @i = map { $_->[0] } @n;
    #Math::Prime::Util::forperm(sub { $sub->(@$prefix, @i[@_]) }, 1+$#i);
  } else {                               # Recurse over each leading value
    for my $v (@n) {
      $v->[1]--;
      push @$prefix, $v->[0];
      no warnings 'recursion';
      _multiset_permutations($sub, $prefix, \@n, $sum-1);
      pop @$prefix;
      $v->[1]++;
      last if Math::Prime::Util::_get_forexit();
    }
  }
}

sub formultiperm {
  my($sub, $iref) = @_;
  croak("formultiperm first argument must be an array reference")
    unless _is_aref($iref);

  my($sum, %h, @n) = (0);
  $h{$_}++ for @$iref;
  @n = map { [$_, $h{$_}] } sort(keys(%h));
  $sum += $_->[1] for @n;

  _run_for_loop {
    _multiset_permutations($sub, [], \@n, $sum);
  };
}

sub numtoperm {
  my($n,$k) = @_;
  validate_integer_nonneg($n);
  validate_integer($k);
  return wantarray ? () : 0 if $n == 0;
  return wantarray ? (0) : 1 if $n == 1;
  croak "numtoperm: n must fit in native signed integer" if $n > SINTMAX;
  my $f = Mfactorial($n-1);
  $k = Mmodint($k,Mmulint($f,$n)) if $k < 0 || Mdivint($k,$f) >= $n;
  my @S = map { $_ } 0 .. $n-1;
  my @V;
  while ($n-- > 0) {
    my $i = Mdivint($k,$f);
    push @V, splice(@S,$i,1);
    last if $n == 0;
    $k = Msubint($k, Mmulint($i,$f));
    $f = Mdivint($f,$n);
  }
  @V;
}

sub permtonum {
  my($A) = @_;
  croak "permtonum argument must be an array reference" unless _is_aref($A);
  my $n = scalar(@$A);
  return 0 if $n == 0;
  my @P = @$A;  # Copy so validate doesn't change their input
  {
    my %S;
    for my $v (@P) {
      validate_integer_nonneg($v);
      croak "permtonum: invalid permutation array" if $v >= $n || $S{$v}++;
    }
  }
  my $f = Mfactorial($n-1);
  my $rank = 0;
  for my $i (0 .. $n-2) {
    my $k = 0;
    for my $j ($i+1 .. $n-1) {
      $k++ if $P[$j] < $P[$i];
    }
    $rank = Mmuladdint($k,$f,$rank);
    $f = Mdivint($f, $n-$i-1);
  }
  $rank;
}

sub randperm {
  my($n, $k) = _parse_k_args("randperm", undef, @_);
  validate_integer_nonneg($n);
  $k = $n if !defined($k) || $k > $n;
  croak "randperm: k must fit in native signed integer" if $k > SINTMAX;

  # If not in array context then return the count now.
  return $k unless wantarray;

  my @S;

  if ($k <= 1) {
    push @S, Murandomm($n) if $k == 1;

  } elsif ($k == $n) {  # k <= SINTMAX, so n is also in this case
    @S = (0..$n-1);
    for my $i (0 .. $n-2) {
      my $j = $i + Murandomm($n-$i);
      @S[$i,$j] = @S[$j,$i];
    }

  } elsif ($k == 2) {  # Special case for performance
    my $i = Murandomm($n);
    my $j = Madd1int(Murandomm($n-1));
    push @S, $i;
    push @S, $j == $i ? 0 : $j;

  } elsif (!ref($n)) {
    my %V;
    for my $i (0 .. $k-1) {
      my $r = $i + Murandomm($n-$i);
      my $out = exists $V{$r} ? $V{$r} : $r;
      my $vi  = exists $V{$i} ? $V{$i} : $i;
      push @S, $out;
      $V{$r} = $vi if $r != $i;
    }

  } else {
    my %V;
    for my $i (0 .. $k-1) {
      my $r = Saddint($i, Surandomm($n-$i));
      my $rkey = "$r";
      my $ikey = "$i";
      my $out = exists $V{$rkey} ? $V{$rkey} : $r;
      my $vi  = exists $V{$ikey} ? $V{$ikey} : $i;
      push @S, $out;
      $V{$rkey} = $vi if $rkey ne $ikey;
    }
  }

  @S;
}

sub shuffle {
  my @S=@_;
  return scalar(@S) unless wantarray;
  # Note: almost all the time is spent in urandomm.
  for (my $i = $#S; $i >= 1; $i--) {
    my $j = Murandomm($i+1);
    @S[$i,$j] = @S[$j,$i];
  }
  @S;
}

# randperm with the same algorithm as XS vecsample uses.
# 1. Push the last item to the front.
# 2. k rounds of Fisher-Yates selection, swapping the chosen entry into place.
# Includes an optimization for small k.
sub _randperm_rotated_fy {
  my($len, $k) = @_;

  return if $k <= 0;

  if ($k == 1) {
    my $j = Murandomm($len);
    return ($j == 0 ? $len-1 : $j-1);
  }

  my(%m,@O,$j);
  if ($k > 10000 || $k*25 > $len) {
    # Construct full index and do k selections with swapping
    my @I = ($len-1, 0 .. $len-2);
    @O = map { $j = Murandomm(scalar(@I));    # random index from remaining
               @I[0,$j] = @I[$j,0];           # move to front
               shift @I;                      # take it off
             } 1 .. $k;
  } else {
    # Don't construct the full index, track swap locations
    my $init = sub { return $_[0] == 0 ? $len-1 : $_[0]-1; };
    for my $i (0 .. $k-1) {
      my $r = $i + Murandomm($len - $i);
      my $out = exists $m{$r} ? $m{$r} : $init->($r);
      my $vi  = exists $m{$i} ? $m{$i} : $init->($i);
      push @O, $out;
      $m{$r} = $vi if $r != $i;
      delete $m{$i};
    }
  }
  @O;
}

sub vecsample ($@) {   ## no critic qw(ProhibitSubroutinePrototypes)
  my $k = shift;
  validate_integer_nonneg($k);
  return wantarray ? () : 0  if @_ == 0 || $k == 0;

  my $R = $_[0];
  my $isarr = @_ > 1 || !ref($R) || !_is_aref($R);
  my $len = $isarr  ?  scalar(@_)  :  scalar(@$R);
  $k = $len if $k > $len;
  return $k unless wantarray;
  return () if $k == 0;

  # Get the random permutation *exactly* as the XS selection is done.
  # With the same random stream these produce IDENTICAL outputs.
  my @O = _randperm_rotated_fy($len,$k);
  return $isarr  ?  @_[@O]  :  @$R[@O];
}

###############################################################################

sub vecsort {
  my(@s) = @_;
  # If we have a single array reference, unpack it.
  @s = @{$s[0]} if scalar(@s) == 1 && _is_aref($s[0]);

  # Validate and convert everything into a native int or bigint
  validate_integer($_) for @s;

  # See https://github.com/perl/perl5/issues/12803 for various discussion.
  # Optimize to skip the sorting.
  return scalar(@s) unless wantarray;

  # Before Perl 5.26, numerical sort used doubles (sigh).
  if ($] < 5.026) {
    @s = sort { 0+($a<=>$b) } @s;  # Prevent sort from using built-in compare
  } else {
    @s = sort { $a<=>$b } @s;
  }
  return @s;
}
sub vecrsort {
  if (!wantarray) { my $s = vecsort(@_); return $s; }
  reverse vecsort(@_);
}

# In-place sort.
sub vecsorti {
  my($r) = @_;
  croak 'Not an array reference' unless _is_aref($r);
  validate_integer($_) for @$r;
  if ($] < 5.026) { @$r = sort { 0+($a<=>$b) } @$r; }
  else            { @$r = sort {    $a<=>$b  } @$r; }
  return $r;
}
sub vecrsorti {
  my($r) = @_;
  croak 'Not an array reference' unless _is_aref($r);
  validate_integer($_) for @$r;
  if ($] < 5.026) { @$r = sort { 0+($b<=>$a) } @$r; }
  else            { @$r = sort {    $b<=>$a  } @$r; }
  return $r;
}

sub setbinop (&$;$) {   ## no critic qw(ProhibitSubroutinePrototypes)
  my($sub, $ra, $rb) = @_;
  croak 'Not a subroutine reference' unless _is_cref($sub);
  croak 'Not an array reference' unless _is_aref($ra);
  $ra = Mtoset(@$ra);  # local copy, validated, set-form
  if (@_ >= 3) {
    croak 'Not an array reference' unless _is_aref($rb);
    $rb = Mtoset(@$rb);  # local copy, validated, set-form
  } else {
    $rb = $ra;
  }

  my $caller = caller();
  no strict 'refs'; ## no critic(strict)
  local(*{$caller.'::a'}) = \my $a;
  local(*{$caller.'::b'}) = \my $b;

  # Typically faster and less memory to push them all instead of hashing here.
  my @set;
  for my $ia (@$ra) {
    for my $ib (@$rb) {
      # Set both here in case they modified $a in their function.
      $a = $ia;
      $b = $ib;
      push @set, scalar $sub->();
    }
  }
  Mtoset(@set);
}

sub sumset {
  my($ra,$rb) = @_;
  croak 'Not an array reference' unless _is_aref($ra);
  if (@_ >= 2) {
    croak 'Not an array reference' unless _is_aref($rb);
  } else {
    $rb = $ra;
  }
  return [] if scalar(@$ra) == 0 || scalar(@$rb) == 0;

  validate_integer($_) for @$ra;
  if ($ra != $rb) { validate_integer($_) for @$rb; }

  my @set;
  for my $x (@$ra) {
    for my $y (@$rb) {
      push @set, Maddint($x,$y);
    }
  }
  Mtoset(@set);
}

sub vecuniq {
  my %seen = ();
  my $k;
  croak 'vecuniq: all values must be defined' if grep { !defined $_ } @_;
  return grep { not $seen{$k = $_}++; } @_;
}

sub vecfreq {
  my %count = ();
  my $countundef = 0;
  my $k;
  for (@_) {
    if (defined $_) { $count{$k = $_}++; } else { $countundef++; }
  }
  return wantarray ? %count : scalar(keys %count)   if !$countundef;
  return 1 + scalar(keys %count)                    if !wantarray;
  undef $k;
  return (%count, (\$k => $countundef));
}

sub vecsingleton {
  my %count = ();
  my ($countundef,$k) = (0);
  # Filter later duplicates during the count stage for a ~10% speedup.
  # Idea from List::MoreUtil.
  return grep { (defined $_ ? $count{$k=$_} : $countundef) == 1 }
         grep { ! (defined $_ ? $count{$k = $_}++ : $countundef++) }
         @_;
}

sub vecwindow (&$$@) {    ## no critic qw(ProhibitSubroutinePrototypes)
  my($sub, $step, $size) = (shift, shift, shift);
  croak 'Not a subroutine reference' unless _is_cref($sub);
  validate_integer_positive($step);
  validate_integer_positive($size);
  if (!wantarray) {
    my $count = 0;
    for (my $i = 0; $i + $size <= @_; $i += $step) {
      my @window = map { my $v = $_; $v } @_[$i .. $i+$size-1];
      my @r = $sub->(@window);
      $count += scalar(@r);
    }
    return $count;
  } else {
    my @result;
    for (my $i = 0; $i + $size <= @_; $i += $step) {
      my @window = map { my $v = $_; $v } @_[$i .. $i+$size-1];
      push @result, $sub->(@window);
    }
    return @result;
  }
}

# SET/VEC generic.

# Assume two (sorted,uniqed,validated) sets as input, merge $T into $S.
sub _merge_sets_inplace {
  my($S,$T) = @_;

  # 1 Push set over to make room at the front.
  unshift @$S, (0) x scalar(@$T);
  # 2 walk the two arrays merging values
  my($it,$nt) = (0, scalar(@$T));
  my($is,$ns) = ($nt, scalar(@$S));
  my $i = 0;
  while ($it < $nt && $is < $ns) {
    my($SV,$TV) = ($S->[$is], $T->[$it]);
    if    ($SV == $TV) { $S->[$i++] = $SV;  $is++;  $it++; }
    elsif ($SV <  $TV) { $S->[$i++] = $SV;  $is++;           }
    else               { $S->[$i++] = $TV;          $it++; }
  }
  # 3 splice the remainder onto the end of the set
  if ($is < $ns) {      # slide the last part over
    splice(@$S, $i, $is-$i);
  } elsif ($it < $nt) { # replace everything at the end with the new values
    splice(@$S, $i, @$S-$i, @{$T}[$it..$nt-1]);
  } else {
    $#$S = $i-1;
  }
  $S;
}
sub setunion {
  my($ra,$rb) = @_;
  croak 'Not an array reference' unless _is_aref($ra) && _is_aref($rb);
  # return toset(@$ra,@$rb);
  my(%seen,$k);
  Mtoset(grep { not $seen{$k = $_}++ } @$ra,@$rb);
}
sub setintersect {
  my($ra,$rb) = @_;
  croak 'Not an array reference' unless _is_aref($ra) && _is_aref($rb);
  ($ra,$rb) = ($rb,$ra) if scalar(@$ra) > scalar(@$rb);  # Performance
  return [] if scalar(@$ra) == 0;
  my %ina;
  undef @ina{@$ra};
  Mtoset(grep { exists $ina{$_} } @$rb);
}
sub setminus {
  my($ra,$rb) = @_;
  croak 'Not an array reference' unless _is_aref($ra) && _is_aref($rb);
  return Mtoset(@$ra) if scalar(@$rb) == 0;
  my %inb;
  undef @inb{@$rb};
  Mtoset(grep { !exists $inb{$_} } @$ra);
}
sub setdelta {
  my($ra,$rb) = @_;
  croak 'Not an array reference' unless _is_aref($ra) && _is_aref($rb);
  return Mtoset(@$ra) if scalar(@$rb) == 0;
  return Mtoset(@$rb) if scalar(@$ra) == 0;
  my(%ina, %inb);
  undef @ina{@$ra};
  undef @inb{@$rb};
  my @s =  grep { !exists $inb{$_} } @$ra;
  push @s, grep { !exists $ina{$_} } @$rb;
  Mtoset(@s);
}

# Can do setminus([$min..$max],\@L) albeit 2x slower
sub _setcomplement {
  my($ra, $min, $max) = @_;
  croak 'Not an array reference' unless _is_aref($ra);
  validate_integer($min);
  validate_integer($max);
  my %ina;
  $ina{$_} = undef for @$ra;
  my @s;
  if ((ref($min) && !ref($max)) || (!ref($min) && ref($max))) {
    while ($min <= $max) {
      push @s, $min unless exists $ina{$min};
      $min = Madd1int($min);
    }
  } else {
    while ($min <= $max) {
      push @s, $min unless exists $ina{$min};
      $min++;
    }
  }
  @s;
}

sub toset {
  my(@list) = @_;
  croak "toset: expected integer list, not array reference"
    if @list == 1 && _is_aref($list[0]);
  validate_integer($_) for @list;
  return \@list if scalar(@list) <= 1;
  my($k,%seen);
  @list = grep { not $seen{$k = $_}++; } @list;
  Mvecsorti(\@list);
}

# Is the second set a subset of the first set?
sub setcontains {
  my $set = shift @_;
  croak 'Not an array reference' unless _is_aref($set);
  my $iset;
  if (@_ == 1 && _is_aref($_[0])) {
    $iset = $_[0];
  } else {
    $iset = Mtoset(@_);
  }
  return 1 if @$iset == 0;
  return 0 if @$set == 0 || @$iset > @$set || $iset->[-1] > $set->[-1] || $iset->[0] < $set->[0];

  if (@$set <= 150 || (@$set <= 250 && @$iset > 2)) {   # Linear search
    my $i = 0;
    for my $sv (@$set) {
      if ($sv >= $iset->[$i]) {
        return 0 if $sv > $iset->[$i];
        return 1 if $i == $#$iset;
        $i++;
      }
    }
    return 0;
  }

  my $newlo = 0;
  # The next value is probably in this range.  Can save a lot of steps.
  my $range = Mcdivint(scalar(@$set),(scalar(@$iset)+1) >> 1);
  for my $v (@$iset) {
    my($lo,$hi) = ($newlo,$#$set);
    $hi = $lo + $range if $hi-$lo > $range && $set->[$lo+$range] >= $v;
    while ($lo < $hi) {
      my $mid = $lo + (($hi-$lo) >> 1);
      if ($set->[$mid] < $v) { $lo = $mid+1; }
      else                   { $hi = $mid; }
    }
    return 0 if $set->[$hi] != $v;
    $newlo = $hi+1;
  }
  1;
}

sub setcontainsany {
  my($set,@in) = @_;
  croak 'Not an array reference' unless _is_aref($set);
  my $iset;
  if (@in == 1 && _is_aref($in[0])) {
    $iset = $in[0];
  } else {
    $iset = Mtoset(@in);
  }
  # For better performance, make iset the larger
  ($set,$iset) = ($iset,$set) if scalar(@$set) > scalar(@$iset);
  return 0 if @$set == 0;

  my %ina;
  undef @ina{@$set};
  for (@$iset) { return 1 if exists $ina{$_} }
  return 0;
}


sub _setinsert1 {       # UNUSED
  my($rset, $v) = @_;
  validate_integer($v);

  if (scalar(@$rset) == 0 || $v > $rset->[-1]) {
    push @$rset, $v;
  } elsif ($v < $rset->[0]) {
    unshift @$rset, $v;
  } elsif (scalar(@$rset) > 1) {
    my($lo,$hi) = (0,$#$rset);
    while ($lo < $hi) {
      my $mid = $lo + (($hi-$lo) >> 1);
      if ($rset->[$mid] < $v) { $lo = $mid+1; }
      else                    { $hi = $mid; }
    }
    return 0 if $rset->[$hi] == $v;
    croak "internal too high" if $hi > 0 && $rset->[$hi-1] >= $v;
    croak "internal too low"  if $rset->[$hi] <= $v;
    splice @$rset, $hi, 0, $v;
  } else {
    return 0;   # Single element already in list.
  }
  1;
}

sub setinsert {
  my($set, @in) = @_;
  croak 'Not an array reference' unless _is_aref($set);
  my $iset;
  if (@in == 1 && _is_aref($in[0])) {
    $iset = [ @{$in[0]} ];
  } else {
    $iset = Mtoset(@in);
  }
  return 0 if @$iset == 0;
  my $setsize = scalar(@$set);
  if ($setsize == 0 || $iset->[0] > $set->[-1]) {
    push @$set, @$iset;
  } elsif ($iset->[-1] < $set->[0]) {
    unshift @$set, @$iset;
  } elsif (@$iset > 400) {
    # $set is required to be in proper form as input.
    # @newset was run through toset() earlier, so it is in proper form.
    # Times from the 20x50k insert operation in xt/test-sets.

    # 17.09  In theory efficient, but too much redundant work
    #@$set = @{Msetunion($set,$iset)};

    # 12.48  Better but still ignores all input structure
    #@$set = @{Mtoset([@$set,@$iset])};

    #  6.04  toset inlined and with all unnecessary work removed
    #my($k,%seen);
    #@$set = grep { not $seen{$k=$_}++ } @$set,@$iset;
    #if ($] < 5.026) {  @$set = sort { 0+($a<=>$b) } @$set;  }
    #else            {  @$set = sort {    $a<=>$b  } @$set;  }

    #  5.64  as above but assume $set has no duplicates
    #my($k,%seen);
    #undef @seen{@$set};
    #push @$set, grep { !exists $seen{$k=$_} } @$iset;
    #if ($] < 5.026) {  @$set = sort { 0+($a<=>$b) } @$set;  }
    #else            {  @$set = sort {    $a<=>$b  } @$set;  }

    #  4.12  Merge two proper-form sets
    _merge_sets_inplace($set, $iset);

  } else {
    # 1. values in front and back.
    my($nbeg,$nend) = (0,0);
    my(@sbeg,@send);
    $nend++ while $nend < scalar(@$iset) && $iset->[-1 - $nend] > $set->[-1];
    @send = splice(@$iset,-$nend) if $nend > 0;
    $nbeg++ while $nbeg < scalar(@$iset) && $iset->[$nbeg] < $set->[0];
    @sbeg = splice(@$iset,0,$nbeg) if $nbeg > 0;
    # 2. values in the middle.
    my $start = 0;
    my $range = Mcdivint(scalar(@$set),(scalar(@$iset)+2) >> 1);
    for my $v (@$iset) {
      my($lo,$hi) = ($start,$#$set);
      $hi = $lo + $range if $hi-$lo > $range && $set->[$lo+$range] >= $v;
      while ($lo < $hi) {
        my $mid = $lo + (($hi-$lo) >> 1);
        if ($set->[$mid] < $v) { $lo = $mid+1; }
        else                   { $hi = $mid; }
      }
      splice @$set, $hi, 0, $v if $set->[$hi] != $v;
      $start = $hi+1;
    }
    # 3. bulk insert the front and back values we saved earlier
    unshift @$set, @sbeg if @sbeg;
    push @$set, @send if @send;
  }
  return scalar(@$set) - $setsize;
}

sub _setremove1 {
  my($rset, $v) = @_;
  #validate_integer($v);

  return 0 if scalar(@$rset) == 0 || $v > $rset->[-1] || $v < $rset->[0];

  my($lo,$hi) = (0,$#$rset);
  while ($lo < $hi) {
    my $mid = $lo + (($hi-$lo) >> 1);
    if ($rset->[$mid] < $v) { $lo = $mid+1; }
    else                    { $hi = $mid; }
  }
  return 0 if $rset->[$hi] != $v;
  splice @$rset, $hi, 1;
  1;
}

sub setremove {
  my $set = shift;
  croak 'Not an array reference' unless _is_aref($set);
  my $iset;
  if (@_ == 1 && _is_aref($_[0])) {
    $iset = [ @{$_[0]} ];
  } else {
    $iset = Mtoset(@_);
  }
  my $setsize = scalar(@$set);
  return 0 if $setsize == 0 || @$iset == 0;

  my($SMIN,$SMAX) = ($set->[0],$set->[-1]);
  pop @$iset while @$iset && $iset->[-1] > $SMAX;
  shift @$iset while @$iset && $iset->[0] < $SMIN;

  # Try to decide the most performant of the two methods.
  my $fitmin = $setsize <   170 ? 1 + ($setsize>=35) + int($setsize/30)
             : $setsize < 75000 ? int(2.7*sqrt($setsize)-28)
                                : 700;
  if (@$iset <= $fitmin) {
    _setremove1($set,$_) for @$iset;
  } else {
    my(%remove, $k);
    $remove{$k=$_}=undef for @$iset;
    my $remsize = scalar(keys(%remove));
    return 0 if $remsize == 0;
    @$set = grep { !exists $remove{$k=$_} } @$set;
  }
  return $setsize - scalar(@$set);
}

sub _setinvert1 {
  my($rset, $v) = @_;
  # No validate here.

  if (scalar(@$rset) == 0 || $v > $rset->[-1]) {
    push @$rset, $v;
  } elsif ($v < $rset->[0]) {
    unshift @$rset, $v;
  } else {
    my($lo,$hi) = (0,$#$rset);
    while ($lo < $hi) {
      my $mid = $lo + (($hi-$lo) >> 1);
      if ($rset->[$mid] < $v) { $lo = $mid+1; }
      else                    { $hi = $mid; }
    }
    if ($rset->[$hi] == $v) {
      splice @$rset, $hi, 1;
      return -1;
    }
    splice @$rset, $hi, 0, $v;
  }
  1;
}

sub setinvert {
  my($set, @in) = @_;
  croak 'Not an array reference' unless _is_aref($set);
  return 0 if @in == 0;
  my $iset;
  if (@in == 1 && _is_aref($in[0])) {
    $iset = [ @{$in[0]} ];
  } else {
    $iset = Mtoset(@in);
  }
  my $setsize = scalar(@$set);
  if ($setsize == 0) {
    @$set = @$iset;
    return scalar(@$set);
  }
  # Like setinsert and setremove, we assume the input set is in set form.

  if (@$iset <= 100) {
    _setinvert1($set,$_) for @$iset;
  } else {
    my @S;
    for my $sv (@$set) {
      push @S, shift @$iset while @$iset && $iset->[0] < $sv;
      if (@$iset && $iset->[0] == $sv) {
        shift @$iset;
      } else {
        push @S, $sv;
      }
    }
    push @S, @$iset;
    @$set = @S;
  }
  return scalar(@$set) - $setsize;
}

# For these set_is_ functions, the inputs can be unordered but no duplicates.

sub set_is_equal {
  my($s,$t) = @_;
  croak 'Not an array reference' unless _is_aref($s) && _is_aref($t);
  return 0 unless @$s == @$t;
  my($v,%ins);
  for (@$s) {
    validate_integer($v=$_);
    $ins{$v} = 0;
  }
  for (@$t) {
    validate_integer($v=$_);
    return 0 unless exists $ins{$v};
    $ins{$v}++;
  }
  for (values %ins) { return 0 unless $_ }
  1;
}
sub set_is_disjoint {
  my($s,$t) = @_;
  croak 'Not an array reference' unless _is_aref($s) && _is_aref($t);
  ($s,$t) = ($t,$s) if scalar(@$s) > scalar(@$t);
  return 1 if @$s == 0 || @$t == 0;  # Yes, this skips validation
  my($v,%ins);
  for (@$s) {
    validate_integer($v=$_);
    $ins{$v} = undef;
  }
  for (@$t) {
    validate_integer($v=$_);
    return 0 if exists $ins{$v};
  }
  1;
}
sub set_is_subset {
  my($s,$t) = @_;
  croak 'Not an array reference' unless _is_aref($s) && _is_aref($t);
  return 1 if @$t == 0;  # Yes, this skips validation
  return 0 if @$s < @$t;
  my($v,%ins);
  for (@$s) {
    validate_integer($v=$_);
    $ins{$v} = undef;
  }
  for (@$t) {
    validate_integer($v=$_);
    return 0 unless exists $ins{$v};
  }
  1;
}
sub set_is_proper_subset {
  my($s,$t) = @_;
  croak 'Not an array reference' unless _is_aref($s) && _is_aref($t);
  return 0 if @$s <= @$t;
  set_is_subset($s,$t);
}
sub set_is_superset {
  set_is_subset($_[1],$_[0]);
}
sub set_is_proper_superset {
  set_is_proper_subset($_[1],$_[0]);
}
sub set_is_proper_intersection {
  my($s,$t) = @_;
  croak 'Not an array reference' unless _is_aref($s) && _is_aref($t);
  my($v,%ins);
  for (@$s) {
    validate_integer($v=$_);
    $ins{$v} = undef;
  }
  my $intersize = 0;
  for (@$t) {
    validate_integer($v=$_);
    $intersize++ if exists $ins{$v};
  }
  my $minsize = @$s < @$t ? scalar(@$s) : scalar(@$t);
  return ($intersize > 0 && $intersize < $minsize) ? 1 : 0;
}

sub is_sidon_set {
  my($ra) = @_;
  croak 'Not an array reference' unless _is_aref($ra);

  my %sums;
  my @S = @{Mtoset(@$ra)};  # Validated, sorted, deduped.
  while (@S) {
    my $x = pop @S;
    return 0 if $x < 0;
    for my $y ($x, @S) {
      my $s = Maddint($x, $y);
      return 0 if exists $sums{$s};
      $sums{$s} = undef;
    }
  }
  1;
}

sub is_sumfree_set {
  my($ra) = @_;
  croak 'Not an array reference' unless _is_aref($ra);

  my %ina;
  my @S = @{Mtoset(@$ra)};  # Validated, sorted, deduped.
  $ina{$_}=undef for @S;
  while (@S) {
    my $x = pop @S;
    for my $y ($x, @S) {
      return 0 if exists $ina{Maddint($x,$y)};
    }
  }
  1;
}


###############################################################################

sub _foralmostprimes {
  my($k, $sub, $lo, $hi) = @_;
  return if $k == 0 || $k > Mlogint($hi, 2);
  $lo = Mvecmax($lo, Mpowint(2, $k));
  return if $lo > $hi;

  #return Math::Prime::Util::forprimes($sub,$lo,$hi) if $k == 1;

  my $estcount = almost_prime_count_approx($k,$hi) - almost_prime_count_approx($k,$lo);
  my $nsegs = "$estcount" / 1e6;
  my $len = Madd1int(Msubint($hi,$lo));
  my $segsize = ($nsegs <= 1.1) ? $len : int("$len"/$nsegs);
  if ($segsize < 5*1e6) { $segsize = 5e6; }
  # warn "  estcount $estcount   nsegs $nsegs   segsize $segsize\n";

  _run_for_loop {
    while ($lo <= $hi) {
      my $seghi = Mvecmin($hi, Maddint($lo,$segsize)-1);
      my $ap = Math::Prime::Util::almost_primes($k, $lo, $seghi);
      #my $ap = [];  _genkap($lo, $seghi, $k, 1, 2, sub { push @$ap,$_[0]; });
      # warn "  from $lo to $seghi found ",scalar(@$ap), " $k-almost-primes\n";
      {
        my $pp;
        local *_ = \$pp;
        for my $kap (@$ap) {
          $pp = $kap;
          $sub->();
          last if Math::Prime::Util::_get_forexit();
        }
      }
      $lo = Madd1int($seghi);
      last if Math::Prime::Util::_get_forexit();
    }
  };
}

sub forsemiprimes(&$;$) { ## no critic qw(ProhibitSubroutinePrototypes)
  my($sub, $beg, $end) = _parse_forargs("forsemiprimes", 4, @_);
  _foralmostprimes(2, $sub, $beg, $end);
}
sub foralmostprimes(&$$;$) { ## no critic qw(ProhibitSubroutinePrototypes)
  croak "foralmostprimes: expected sub, k, and 1 or 2 integers"
    if @_ != 3 && @_ != 4;
  my $k = splice(@_, 1, 1);
  validate_integer_nonneg($k);
  my ($sub, $beg, $end) = _parse_forargs("foralmostprimes", 1, @_);
  _foralmostprimes($k, $sub, $beg, $end);
}


###############################################################################
#       Random numbers
###############################################################################

# PPFE:  irand irand32 irand64 drand random_bytes csrand srand _is_csprng_well_seeded
sub urandomb {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "urandomb: bits must be between 0 and ",MAX_RANDOM_BITS if $n > MAX_RANDOM_BITS;
  return 0 if $n <= 0;
  return ( Mirand32() >> (32-$n) ) if $n <= 32;
  return ( Mirand64() >> (64-$n) ) if MPU_MAXBITS >= 64 && $n <= 64;
  my $nbytes = ($n+7)>>3;
  croak "urandomb: input too large" if $nbytes > 2147483646;
  my $randstr = Math::Prime::Util::random_bytes($nbytes);
  my $r = _frombytes($randstr);
  $r >>= ($nbytes*8 - $n) if $n & 7;
  return $r;
}
sub urandomm {
  my($n) = @_;
  validate_integer_positive($n);
  return 0 if $n <= 1;
  my $r;
  if ($n <= 4294967295) {
    my $rmin = (4294967295 - ($n-1)) % $n;
    do { $r = Mirand32(); } while $r < $rmin;
  } elsif (!ref($n)) {
    my $rmin = (~0 - ($n-1)) % $n;
    do { $r = Mirand64(); } while $r < $rmin;
  } else {
    my $nbytes   = (int(3.322*length("$n")) + 15) >> 3;
    my $rmax     = Msub1int(Mpowint(2, $nbytes*8));
    my $overflow = $rmax - ($rmax % $n);
    do { $r = Murandomb($nbytes*8); } while $r >= $overflow;
  }
  return $r % $n;
}

sub urandomr {
  my($lo, $hi) = @_;
  validate_integer($lo);
  validate_integer($hi);
  return undef if $lo > $hi;  ## no critic qw(ProhibitExplicitReturnUndef)
  return canonicalized_integer($lo) if $lo == $hi;
  Maddint($lo, Murandomm(Madd1int(Msubint($hi, $lo))));
}

################################################################################

# Select by index from the cached primes for a range ending at most 16383.
sub _random_small_prime {
  my($low,$high) = @_;
  return undef if $high < 2 || $low > $high;
  my $counts = _small_prime_counts();
  my $last = $counts->[$high];
  my $before = $low <= 2 ? 0 : $counts->[$low-1];
  return undef if $last <= $before;

  # The prime list may have been reset since these indices were computed.
  my $primes = \@_primes_small;
  $primes = _small_prime_list() if $last > $#$primes;
  return $primes->[$before + 1 + Murandomm($last-$before)];
}

sub random_prime {
  my($low,$high) = _parse_range_args("random_prime",2,@_);

  return canonicalized_integer(Math::Prime::Util::GMP::random_prime($low,$high))
    if ($Math::Prime::Util::_GMPfunc{"random_prime"} || 0) >= 54;

  return _random_small_prime($low,$high) if $high <= 16383;

  require Math::Prime::Util::RandomPrimes;
  return Math::Prime::Util::RandomPrimes::random_prime($low,$high);
}

sub random_ndigit_prime {
  my($digits) = @_;
  validate_integer_nonneg($digits);
  croak "random_ndigit_prime: digits must be between 1 and ",MAX_RANDOM_DIGITS if $digits < 1 || $digits > MAX_RANDOM_DIGITS;

  return maybetobigint(Math::Prime::Util::GMP::random_ndigit_prime($digits))
    if $Math::Prime::Util::_GMPfunc{"random_ndigit_prime"}
    && $Math::Prime::Util::GMP::VERSION >= 0.54
    && !getconfig()->{'nobigint'};

  require Math::Prime::Util::RandomPrimes;
  return Math::Prime::Util::RandomPrimes::random_ndigit_prime($digits);
}
sub random_nbit_prime {
  my($bits) = @_;
  validate_integer_nonneg($bits);
  croak "random_nbit_prime: bits must be between 2 and ",MAX_RANDOM_BITS if $bits < 2 || $bits > MAX_RANDOM_BITS;

  require Math::Prime::Util::RandomPrimes;
  return Math::Prime::Util::RandomPrimes::random_nbit_prime($bits);
}
sub random_safe_prime {
  my($bits) = @_;
  validate_integer_nonneg($bits);
  croak "random_safe_prime: bits must be between 3 and ",MAX_RANDOM_BITS if $bits < 3 || $bits > MAX_RANDOM_BITS;

  require Math::Prime::Util::RandomPrimes;
  return Math::Prime::Util::RandomPrimes::random_safe_prime($bits);
}
sub random_strong_prime {
  my($bits) = @_;
  validate_integer_nonneg($bits);
  croak "random_strong_prime: bits must be between 128 and ",MAX_RANDOM_BITS if $bits < 128 || $bits > MAX_RANDOM_BITS;

  require Math::Prime::Util::RandomPrimes;
  return Math::Prime::Util::RandomPrimes::random_strong_prime($bits);
}

sub is_provable_prime {
  my($n) = @_;
  validate_integer($n);

  return _is_bpsw_prime($n) ? 2 : 0
    if Mcmpint($n,"18446744073709551615") <= 0;

  my($is_prime, $cert) = Math::Prime::Util::is_provable_prime_with_cert($n);
  $is_prime;
}

sub is_provable_prime_with_cert {
  my($n) = @_;
  validate_integer($n);
  my $header = "[MPU - Primality Certificate]\nVersion 1.0\n\nProof for:\nN $n\n\n";

  return _is_bpsw_prime($n) ? (2, $header . "Type Small\nN $n\n") : (0, '')
    if Mcmpint($n,"18446744073709551615") <= 0;

  return Math::Prime::Util::GMP::is_provable_prime_with_cert($n)
    if $Math::Prime::Util::_GMPfunc{"is_provable_prime_with_cert"}
       && $Math::Prime::Util::GMP::VERSION >= 0.14;

  # Use extra-strong BPSW to reject composites before the proof step.
  return (0, '') if Mis_prob_prime($n) == 0;

  # Choice of methods for proof:
  #   ECPP         needs a fair bit of programming work
  #   APRCL        needs a lot of programming work
  #   BLS75 combo  Corollary 11 of BLS75.  Trial factor n-1 and n+1 to B, find
  #                factors F1 of n-1 and F2 of n+1.  Quit when:
  #                B > (N/(F1*F1*(F2/2)))^1/3 or B > (N/((F1/2)*F2*F2))^1/3
  #   BLS75 n+1    Requires factoring n+1 to (n/2)^1/3 (theorem 19)
  #   BLS75 n-1    Requires factoring n-1 to (n/2)^1/3 (theorem 5 or 7)
  #   Pocklington  Requires factoring n-1 to n^1/2 (BLS75 theorem 4)
  #   Lucas        Easy, requires factoring of n-1 (BLS75 theorem 1)
  #   AKS          horribly slow
  # See http://primes.utm.edu/prove/merged.html or other sources.

  require Math::Prime::Util::PrimalityProving;
  return Math::Prime::Util::PrimalityProving::primality_proof_bls75($n);
}


# random_proven_prime* uses Maurer's method.  Policy decision.

sub random_proven_prime {
  random_maurer_prime(@_);
}
sub random_proven_prime_with_cert {
  random_maurer_prime_with_cert(@_);
}


sub random_maurer_prime_with_cert {
  my($bits) = @_;
  validate_integer_nonneg($bits);
  croak "random_maurer_prime_with_cert: bits must be between 2 and ",MAX_RANDOM_BITS if $bits < 2 || $bits > MAX_RANDOM_BITS;

  if ($Math::Prime::Util::_GMPfunc{"random_maurer_prime_with_cert"} && $bits > 32) {
    my($n,$cert) = Math::Prime::Util::GMP::random_maurer_prime_with_cert($bits);
    return (maybetobigint($n), $cert);
  }

  require Math::Prime::Util::RandomPrimes;
  return Math::Prime::Util::RandomPrimes::random_maurer_prime_with_cert($bits);
}

sub random_shawe_taylor_prime_with_cert {
  my($bits) = @_;
  validate_integer_nonneg($bits);
  croak "random_shawe_taylor_prime_with_cert: bits must be between 2 and ",MAX_RANDOM_BITS if $bits < 2 || $bits > MAX_RANDOM_BITS;

  if ($Math::Prime::Util::_GMPfunc{"random_shawe_taylor_prime_with_cert"} && $bits > 32) {
    my($n,$cert) = Math::Prime::Util::GMP::random_shawe_taylor_prime_with_cert($bits);
    return (maybetobigint($n), $cert);
  }

  require Math::Prime::Util::RandomPrimes;
  return Math::Prime::Util::RandomPrimes::random_shawe_taylor_prime_with_cert($bits);
}

sub random_maurer_prime {
  my($bits) = @_;
  validate_integer_nonneg($bits);
  croak "random_maurer_prime: bits must be between 2 and ",MAX_RANDOM_BITS if $bits < 2 || $bits > MAX_RANDOM_BITS;

  require Math::Prime::Util::RandomPrimes;
  my ($n, $cert) = Math::Prime::Util::RandomPrimes::random_maurer_prime_with_cert($bits);
  croak "maurer prime $n failed certificate verification!"
        unless Math::Prime::Util::verify_prime($cert);

  return $n;
}

sub random_shawe_taylor_prime {
  my($bits) = @_;
  validate_integer_nonneg($bits);
  croak "random_shawe_taylor_prime: bits must be between 2 and ",MAX_RANDOM_BITS if $bits < 2 || $bits > MAX_RANDOM_BITS;

  require Math::Prime::Util::RandomPrimes;
  my ($n, $cert) = Math::Prime::Util::RandomPrimes::random_shawe_taylor_prime_with_cert($bits);
  croak "shawe-taylor prime $n failed certificate verification!"
        unless Math::Prime::Util::verify_prime($cert);

  return $n;
}

my @_semiprime_lastpair = (-1,0);
my @_semiprime_preds;
_register_free_sub(sub { undef @_semiprime_preds; @_semiprime_lastpair = (-1,0); });
sub random_semiprime {
  my($b) = @_;
  validate_integer_nonneg($b);
  croak "random_semiprime: bits must be between 4 and ",MAX_RANDOM_BITS if $b < 4 || $b > MAX_RANDOM_BITS;
  return 9 if $b == 4;
  return Murandomm(2) ? 25 : 21 if $b == 5;

  my ($k,$odd) = ($b >> 1, $b & 1);
  my $min = Mpowint(2,$b-1);
  my $upper = $odd ? Mlshiftint($min) : undef;
  my $plo = Mpowint(2,$k-1);
  my $phi = Msub1int(Mlshiftint($plo,1+$odd));
  # The prime just below plo is a second way to draw p*p, matching the
  # two orders for distinct factors. Cache its distance from plo.
  my ($lastk, $gap) = @_semiprime_lastpair;
  if ($lastk != $k) {
    my $cachegap = $k <= 2048; # restrict the cached array size
    unless ($cachegap && defined($gap = $_semiprime_preds[$k])) {
      $gap = Msubint($plo, Mprev_prime($plo));
      $_semiprime_preds[$k] = $gap if $cachegap;
    }
    @_semiprime_lastpair = ($k, $gap);
  }
  my $qlo = Msubint($plo,$gap);
  my $n;
  do {
    my $p = Math::Prime::Util::random_prime($plo,$phi);
    my $q = Math::Prime::Util::random_prime($qlo,$phi);
    $n = Mmulint($p, $q < $plo ? $p : $q);
  } while $n < $min || ($odd && $n >= $upper);
  $n;
}

sub random_unrestricted_semiprime {
  my($b) = @_;
  validate_integer_nonneg($b);
  croak "random_unrestricted_semiprime: bits must be between 3 and ",MAX_RANDOM_BITS if $b < 3 || $b > MAX_RANDOM_BITS;

  my $min = Mpowint(2,$b-1);
  if ($b <= MPU_MAXBITS) {
    my $n;
    do {
      $n = $min + Murandomb($b-1);
    } while !Mis_semiprime($n);
    return $n;
  }

  my $max = Msub1int(Mlshiftint($min));
  my $kmax = ($b-1) >> 1;
  my $nbands = 1 + Mlogint($kmax,2);

  while (1) {
    # Choose the exponent k of the smaller prime with weight 1/(k*(b-k)).
    # A uniform draw in a power-of-two range of k values supplies most of
    # the 1/k weighting. Rejection supplies the rest and the cofactor weight.
    my $kmin = 1 << Murandomm($nbands);
    my $k = $kmin + Murandomm($kmin);
    next if $k > $kmax;
    next if Murandomm(Mmulint($k,$b-$k)) >= Mmulint($kmin,$b-$kmax);

    my $pmin = Mlshiftint(1,$k);
    my $pmax = Msub1int(Mlshiftint($pmin));
    # Correct the estimated prime density 1/(k*log(2)) in the small bands.
    if ($k <= 8) {
      my $density = Mprime_count($pmin,$pmax) / $pmin;
      next if Mdrand() >= $density * $k * log(2);
    }
    my $p = Math::Prime::Util::random_prime($pmin,$pmax);
    my $qmax = Mdivint($max,$p);
    next if $qmax < $p;
    my $qmin = Mcdivint($min,$p);
    $qmin = $p if $qmin < $p;
    $qmin = Madd1int($qmin) unless Mis_odd($qmin);

    # There are at most 2**(b-k-2) odd cofactors in this band. Weight p by
    # the actual interval of odd candidates, including the q >= p constraint.
    my $qcount = Madd1int(Mrshiftint(Msubint($qmax,$qmin)));
    next if Murandomb($b-$k-2) >= $qcount;

    my $q = Math::Prime::Util::random_prime($qmin,$qmax);
    return Mmulint($p,$q) if defined $q;
  }
}

sub random_factored_integer {
  my($n) = @_;
  validate_integer_positive($n);

  while (1) {
    my @S = ($n);
    # make s_i chain
    push @S, 1 + Murandomm($S[-1])  while $S[-1] > 1;
    # first is n, last is 1
    @S = grep { Mis_prime($_) } @S[1 .. $#S-1];
    my $r = Mvecprod(@S);
    return ($r, Mvecsorti(\@S)) if $r <= $n && (1+Murandomm($n)) <= $r;
  }
}

sub miller_rabin_random {
  my($n, $k) = @_;
  validate_integer($n);
  if (scalar(@_) == 1 ) { $k = 1; } else { validate_integer_positive($k); }

  return 0 if $n < 2;

  # getconfig()->{'assume_rh'})  ==>  2*log(n)^2
  my $maxk = Mdivint(Mmulint(3,$n),4);
  if ($k >= $maxk) {
    $maxk = Maddint($maxk,2);
    for (my $b = 2; $b <= $maxk; $b = Madd1int($b)) {
      return 0 unless Math::Prime::Util::is_strong_pseudoprime($n, $b);
    }
    return 1;
  }
  my $brange = $n-2;
  return 0 unless Math::Prime::Util::is_strong_pseudoprime($n, Murandomm($brange)+2 );
  $k--;
  while ($k > 0) {
    my $nbases = ($k >= 20) ? 20 : $k;
    return 0 unless is_strong_pseudoprime($n, map { Murandomm($brange)+2 } 1 .. $nbases);
    $k -= $nbases;
  }
  1;
}

################################################################################

sub prime_precalc {
  my($n) = @_;
  validate_integer_nonneg($n);
  croak "prime_precalc: n must fit in native unsigned integer" if $n > INTMAX;
  _expand_prime_cache($n);
  return;
}
my @_free_subs;
sub _register_free_sub {
  push @_free_subs, shift;
}
sub prime_memfree {
  # Make the internal callbacks that reset cached data.
  $_->() for @_free_subs;
  # Call GMP's free if we have it
  # Earlier versions do not guard repeated calls before module destruction.
  eval { Math::Prime::Util::GMP::_GMP_memfree(); }
    if defined $Math::Prime::Util::GMP::VERSION && $Math::Prime::Util::GMP::VERSION >= 0.53;
}
sub _get_prime_cache_size { $_precalc_size }
sub _prime_memfreeall { prime_memfree; }

1;

__END__


# ABSTRACT: Pure Perl version of Math::Prime::Util

=pod

=encoding utf8


=head1 NAME

Math::Prime::Util::PP - Pure Perl version of Math::Prime::Util


=head1 VERSION

Version 0.76


=head1 SYNOPSIS

The functionality is basically identical to L<Math::Prime::Util>, as this
module is just the Pure Perl implementation.  This documentation will only
note differences.

  # Normally you would just import the functions you are using.
  # Nothing is exported by default.
  use Math::Prime::Util ':all';


=head1 DESCRIPTION

Pure Perl implementations of prime number utilities that are normally
handled with XS or GMP.  Having the Perl implementations (1) provides examples,
(2) allows the functions to run even if XS isn't available, and (3) gives
big number support if L<Math::Prime::Util::GMP> isn't available.

All routines should work with native integers or multi-precision numbers.
To enable big numbers, use bigint:

    use bigint;
    say prime_count_approx(1000000000000000000000000);
    # says 18435599767347541878147

Or string inputs:

    say prime_count_approx("1000000000000000000000000");
    # identical output.

Some functions will be very slow.
L<Math::Prime::Util::GMP> has much faster versions of many of these functions.
Alternately, L<Math::Pari> has a lot of these types of functions.


=head1 LIMITATIONS

The SQUFOF and P+1 factoring algorithms are not implemented yet.


=head1 PERFORMANCE

Performance compared to the XS/C code is quite poor for many operations.  Some
operations that are relatively close for small and medium-size values:

  next_prime / prev_prime
  is_prime / is_prob_prime
  is_strong_pseudoprime
  ExponentialIntegral / LogarithmicIntegral / RiemannR

Operations that are slower include:

  primes
  random_prime / random_ndigit_prime
  factor / factor_exp / divisors
  nth_prime
  prime_count
  is_aks_prime

Performance improvement in this code is still possible.  The prime sieve is
over 2x faster than other pure Perl sieves, but it still has room for
improvement.

L<Math::Prime::Util::GMP> offers C<C+XS+GMP> support for most of the important
functions, and will be vastly faster for most operations.  If you install that
module, L<Math::Prime::Util> will load it automatically, meaning you should
not have to think about what code is actually being used (C, GMP, or Perl).

Memory use will generally be higher for the PP code, and in some cases B<much>
higher.  Some of this may be addressed in a later release.

For small values (e.g. primes and prime counts under 10M) most of this will
not matter.


=head1 SEE ALSO

L<Math::Prime::Util>

L<Math::Prime::Util::GMP>


=head1 AUTHORS

Dana Jacobsen E<lt>dana@acm.orgE<gt>


=head1 COPYRIGHT

Copyright 2012-2026 by Dana Jacobsen E<lt>dana@acm.orgE<gt>

This program is free software; you can redistribute it and/or modify it under the same terms as Perl itself.

=cut
