# Polycyclic generating sequences
gap> START_TEST( "pcgs.tst" );

# Check that Pcgs(G) is a polycyclic generating sequence for G: the relations
# show that it generates a group whose order is at most the product of the
# relative orders, and this group contains the generators of G.
gap> checkPcgs := function(G)
>   local pcgs, orders, exps, isTail, e, i, j, g;
>   pcgs := Pcgs(G);
>   orders := RelativeOrders(pcgs);
>   if not (IsPrimeOrdersPcgs(pcgs) and Product(orders) = Size(G)) then
>     return "orders";
>   fi;
>   exps := function(g)
>     local e;
>     e := ExponentsOfPcElement(pcgs, g);
>     if e = fail or PcElementByExponents(pcgs, e) <> g then
>       Error("wrong exponents");
>     fi;
>     return e;
>   end;
>   isTail := {i, g} -> ForAll(exps(g){[1 .. i]}, e -> e = 0);
>   for i in [1 .. Length(pcgs)] do
>     if not isTail(i, pcgs[i]^orders[i]) then return "powers"; fi;
>     for j in [i+1 .. Length(pcgs)] do
>       if not isTail(i, pcgs[j]^pcgs[i]) then return "conjugates"; fi;
>     od;
>   od;
>   Perform(GeneratorsOfGroup(G), exps);
>   for i in [1 .. 10] do
>     e := List(orders, p -> Random([0 .. p-1]));
>     if exps(PcElementByExponents(pcgs, e)) <> e then return "exponents"; fi;
>   od;
>   return true;
> end;;
gap> check := {n, q} -> ForAll(MIRSGL(n, q), G -> checkPcgs(G) = true);;
gap> ForAll([ [1,2], [1,3], [1,9], [2,2], [2,3], [2,4], [2,5], [2,7], [2,17], [2,31],
>      [3,2], [3,4], [3,7], [3,13], [4,2], [4,3], [4,5], [4,7], [4,9], [5,3], [5,11],
>      [6,2], [6,3], [6,4], [6,5], [7,8], [8,2], [8,3], [9,2], [9,4] ],
>      nq -> check(nq[1], nq[2]));
true

# fields that are not small, and groups that are not absolutely irreducible
gap> check(2, 65537) and check(3, 257);
true
gap> ForAll(PrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL(14, 13),
>           G -> checkPcgs(G) = true);
true

# elements outside the group have no exponents
gap> ForAll([ [2,5], [2,7], [3,4], [4,3], [6,2] ], nq -> ForAll(MIRSGL(nq[1], nq[2]),
>   function(G)
>     local H, pcgs;
>     H := Group(GeneratorsOfGroup(G));
>     pcgs := Pcgs(G);
>     return ForAll(pcgs, g -> g in H) and ForAll([1 .. 50], function(i)
>       local g;
>       g := Random(GL(nq[1], nq[2]));
>       return (g in H) = (ExponentsOfPcElement(pcgs, g) <> fail);
>     end);
>   end));
true

# neither do matrices over a larger field, singular matrices, and those of
# another dimension
gap> ForAll([ [2,3], [4,3], [3,4], [2,5], [6,2] ], nq -> ForAll(MIRSGL(nq[1], nq[2]),
>   function(G)
>     local n, F, z, mats;
>     n := nq[1];
>     F := GF(nq[2]^2);
>     z := PrimitiveElement(F);
>     mats := [ z * One(G), z * G.1, IdentityMat(n+1, F), IdentityMat(n-1, F),
>               NullMat(n, n, F) ];
>     Append(mats, List(mats, mat -> ImmutableMatrix(F, mat)));
>     return ForAll(mats, mat -> ExponentsOfPcElement(Pcgs(G), mat) = fail);
>   end));
true

# the sequence defines the right group
gap> ForAll([ [2,3], [2,5], [2,7], [3,4], [4,2] ], nq -> ForAll(MIRSGL(nq[1], nq[2]),
>      G -> IdGroup(PcGroupWithPcgs(Pcgs(G))) = IdGroup(Group(GeneratorsOfGroup(G)))));
true

# isomorphisms to pc groups; for the last group, a permutation representation
# is not feasible
gap> checkIso := function(G)
>   local iso;
>   iso := IsomorphismPcGroup(G);
>   return IsPcGroup(Range(iso)) and Size(Range(iso)) = Size(G)
>     and IsIdenticalObj(Source(iso), G) and IsBijective(iso)
>     and ForAll([1 .. 10], function(i)
>       local g, h;
>       g := Product([1 .. 5], j -> Random(GeneratorsOfGroup(G)));
>       h := Product([1 .. 5], j -> Random(GeneratorsOfGroup(G)));
>       return ImagesRepresentative(iso, g * h)
>              = ImagesRepresentative(iso, g) * ImagesRepresentative(iso, h)
>          and PreImagesRepresentative(iso, ImagesRepresentative(iso, g)) = g;
>     end);
> end;;
gap> ForAll([ [1,2], [1,9], [2,3], [2,5], [3,4], [4,3], [6,5], [8,3] ],
>      nq -> ForAll(MIRSGL(nq[1], nq[2]), checkIso));
true
gap> checkIso(MaximalIrreducibleSolvableSubgroupOfGL(27, 4, 25));
true
gap> checkIso(MaximalIrreducibleSolvableSubgroupOfGL(47, 2, 1));
true
gap> IsomorphismPcGroup(MaximalIrreducibleSolvableSubgroupOfGL(37, 2, 1));
Error, the relative order 616318177 is too large for a pc group

# the exponents involve discrete logarithms in the field with 2^89 elements
gap> G := MaximalIrreducibleSolvableSubgroupOfGL(89, 2, 1);;
gap> RelativeOrders(Pcgs(G)) = [ 89, 2^89-1 ];
true
gap> ExponentsOfPcElement(Pcgs(G), Pcgs(G)[1]);
[ 1, 0 ]
gap> ExponentsOfPcElement(Pcgs(G), Pcgs(G)[2]);
Error, discrete logarithms in a group of order 618970019642690137449562111
  are not feasible

#
gap> STOP_TEST( "pcgs.tst" );
