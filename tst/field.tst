# Finite fields as matrix algebras
gap> START_TEST( "field.tst" );

#
gap> check := function(q, v)
>   local K;
>   K := MIRS_MatrixField(q, v);
>   return IsOne(K.gen^(q^v-1))
>      and ForAll(PrimeDivisors(q^v-1), p -> not IsOne(K.gen^((q^v-1)/p)))
>      and K.frob * K.gen * K.frob^-1 = K.gen^q and IsOne(K.frob^v);
> end;;
gap> ForAll(Filtered([2 .. 50], IsPrimePowerInt), q -> ForAll([1 .. 4], v -> check(q, v)));
true

# GAP knows no Conway polynomials for these fields
gap> ForAll([ [3,64], [3,100], [4,81], [7,60] ], qv -> check(qv[1], qv[2]));
true

# solutions of a^2 + b^2 = -1, also in large prime fields
gap> ForAll(Concatenation(Filtered([3 .. 1000], IsPrimeInt),
>                         List([10^12, 10^20, 10^20+100, 10^30], NextPrimeInt)), function(p)
>   local ab;
>   ab := MIRS_SumOfSquaresMinusOne(p);
>   return ab[1]^2 + ab[2]^2 = -Z(p)^0;
> end);
true

#
gap> STOP_TEST( "field.tst" );
