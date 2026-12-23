# Properties of the groups in small degree
gap> START_TEST( "groups.tst" );

#
gap> check := function(n, q)
>   return ForAll(MIRSGL(n, q), function(G)
>     local H;
>     H := Group(GeneratorsOfGroup(G));
>     return Size(H) = Size(G) and IsSolvableGroup(H)
>        and FieldOfMatrixGroup(H) = GF(q) and DimensionOfMatrixGroup(H) = n
>        and MTX.IsIrreducible(GModuleByMats(GeneratorsOfGroup(H), GF(q)));
>   end);
> end;;
gap> ForAll([ [1,2], [1,9], [2,2], [2,3], [2,5], [2,7], [2,9], [2,31], [3,2], [3,4],
>      [3,7], [3,13], [4,2], [4,3], [4,5], [4,7], [5,3], [6,2], [6,3], [6,4], [8,2],
>      [9,2], [10,2] ], nq -> check(nq[1], nq[2]));
true

# not all groups are absolutely irreducible
gap> List(PrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL(14, 13), G -> MTX.IsAbsolutelyIrreducible(
>      GModuleByMats(GeneratorsOfGroup(G), GF(13))));
[ true, true, true, true, false ]

# affine groups on top of a wreath product may have imprimitive linear part
gap> List(MIRS_AffineGroups(16), Size);
[ 1152, 960 ]

# the primitive groups come last
gap> ForAll([ [6,5], [8,3], [12,7] ], function(nq)
>      local all, prim;
>      all := List(MIRSGL(nq[1], nq[2]), Size);
>      prim := List(PrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL(nq[1], nq[2]), Size);
>      return all{[Length(all)-Length(prim)+1 .. Length(all)]} = prim;
>    end);
true

# a field that is not small
gap> List(MIRSGL(2, 65537), Size);
[ 8589934592, 8590196736, 1572864 ]
gap> q := NextPrimeInt(10^20);;
gap> List(MIRSGL(2, q), Size) = [ 2*(q-1)^2, 2*(q^2-1), 24*(q-1) ];
true

# arguments
gap> Filtered([1 .. 300], n -> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(n, 2) = fail);
[ 128, 169, 243, 256, 289 ]
gap> MIRSGL(0, 3);
Error, <n> must be a positive integer
gap> MIRSGL(2, 6);
Error, <q> must be a prime power
gap> MIRSGL(128, 3);
Error, the groups of degree 128 are not available

#
gap> STOP_TEST( "groups.tst" );
