# Comparison with the maximal groups in IRREDSOL
gap> START_TEST( "irredsol.tst" );
gap> LoadPackage("irredsol", false);
true

# all n and q with n > 1 covered by IRREDSOL
gap> differs := function(n, q)
>   local maxes, result;
>   maxes := List(IndicesMaximalAbsolutelyIrreducibleSolubleMatrixGroups(n, q),
>                 k -> IRREDSOL_DATA.GROUPS[n][q][k][4]);
>   result := SortedList(maxes) <> SortedList(List(MIRSGL(n, q), Size));
>   UnloadAbsolutelyIrreducibleSolubleGroupData(n, q);
>   return result;
> end;;
gap> pairs := Concatenation(List([2 .. 23], n -> List(Filtered(
>      [2 .. RootInt(2^24-1, n)], IsPrimePowerInt), q -> [n, q])));;
gap> Length(pairs);
761
gap> Filtered(pairs, nq -> differs(nq[1], nq[2]));
[  ]

# the groups are conjugate to those in IRREDSOL, not just of the same order
gap> ForAll([ [2,3], [2,9], [2,25], [3,4], [3,7], [3,16], [4,3], [4,5], [4,7], [4,9],
>      [5,3], [5,4], [6,2], [6,3], [6,4], [7,3], [8,2], [8,3], [9,2], [10,2],
>      [12,2] ], function(nq)
>        local n, q, ids;
>        n := nq[1]; q := nq[2];
>        ids := List(MIRSGL(n, q), IdIrreducibleSolubleMatrixGroup);
>        return IsDuplicateFreeList(ids) and Set(ids) = Set(
>          IndicesMaximalAbsolutelyIrreducibleSolubleMatrixGroups(n, q), k -> [n, q, 1, k]);
>      end);
true

#
gap> STOP_TEST( "irredsol.tst" );
