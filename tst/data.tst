# Consistency of the precomputed subgroups of GSp(2l,r)
gap> START_TEST( "data.tst" );

#
gap> form := function(l, r)
>   local J, i;
>   J := NullMat(2*l, 2*l, GF(r));
>   for i in [1 .. l] do
>     J[i][2*l+1-i] := Z(r)^0;
>     J[2*l+1-i][i] := -Z(r)^0;
>   od;
>   return J;
> end;;

# the scalar by which g multiplies the form, or fail
gap> multiplier := function(g, J)
>   local im;
>   im := TransposedMat(g) * J * g;
>   if im = im[1][Length(g)] * J then return im[1][Length(g)]; fi;
>   return fail;
> end;;
gap> check := function(X, l, r)
>   local J, X0, gens, points;
>   J := form(l, r);
>   X0 := MIRS_IsometrySubgroup(X, l, r);
>   gens := ShallowCopy(GeneratorsOfGroup(X0));
>   if ForAny(gens, g -> multiplier(g, J) <> Z(r)^0) then return false; fi;
>   if r > 2 then
>     Add(gens, X.multGen * Z(r)^0);
>     if multiplier(Last(gens), J) <> Z(r)^X.multiplier then return false; fi;
>   fi;
>   if (X.multiplier = 2) <> IsBound(X.isometryGensNonsquare) then return false; fi;
>   points := Difference(AsSSortedList(GF(r)^(2*l)), [Zero(gens[1][1])]);
>   return IsSolvableGroup(Group(List(gens, g -> Permutation(g, points))));
> end;;
gap> numbers := r -> List([1 .. MIRS_MaxRankGSp(r)],
>      l -> Length(MIRS_MaximalSolvableGSp(l, r)));;
gap> numbers(2);
[ 1, 2, 4, 7, 13, 22 ]
gap> numbers(3);
[ 1, 4, 6, 18 ]
gap> List([5, 7, 11, 13], numbers);
[ [ 2, 7, 15 ], [ 3, 10 ], [ 3, 11 ], [ 3 ] ]
gap> ForAll(MIRS_GSP_PRIMES, r -> ForAll([1 .. MIRS_MaxRankGSp(r)],
>      l -> ForAll(MIRS_MaximalSolvableGSp(l, r), X -> check(X, l, r))));
true
gap> ForAll(Filtered([3 .. 100], IsPrimeInt),
>      r -> ForAll(MIRS_MaximalSolvableGSp(1, r), X -> check(X, 1, r)));
true
gap> MIRS_MaximalSolvableGSp(2, 13);
Error, the subgroups of GSp(4,13) are not available

# words for elements of Sp(2l,r)
gap> v := ImmutableVector(3, [2,0,0,2] * Z(3)^0);;
gap> MIRS_EvalWordSp(MIRS_WordVectorToE1(v), 2, 3) * v = [1,0,0,0] * Z(3)^0;
true
gap> ForAll([ [1,3], [1,13], [2,3], [2,5], [3,3], [4,7] ], function(lr)
>   local l, r, G;
>   l := lr[1]; r := lr[2];
>   G := Group(Concatenation(List([1 .. l], t -> MIRS_MatC(t, l, r)),
>     List([1 .. l], t -> MIRS_MatE(t, l, r)),
>     List([2 .. l], t -> MIRS_MatD(1, t, l, r))));
>   return ForAll([1 .. 20], function(i)
>     local g;
>     g := PseudoRandom(G);
>     return MIRS_EvalWordSp(MIRS_WordSp(g), l, r) = g;
>   end);
> end);
true

#
gap> STOP_TEST( "data.tst" );
