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

#
gap> STOP_TEST( "field.tst" );
