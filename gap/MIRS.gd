#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
#! @Chapter Maximal irreducible solvable subgroups
#!
#! This package constructs the maximal irreducible solvable subgroups of
#! <M>GL(n,q)</M> up to conjugacy, for arbitrary prime powers <M>q</M> and all
#! <M>n \leq 127</M>, as well as many larger <M>n</M>. It is a &GAP; version of
#! the &Magma; package of the same name by Mikko Korhonen, and is based on the
#! classification in <Cite Key="Kor24"/>.
#!
#! <Q>Maximal irreducible solvable</Q> means maximal among the solvable
#! subgroups of <M>GL(n,q)</M>, and irreducible. Such a group need not be
#! absolutely irreducible, for example for <M>GL(14,13)</M>.
#!
#! The groups are available if <M>n</M> is not divisible by <M>2^7</M>,
#! <M>3^5</M>, <M>5^4</M>, <M>7^3</M>, <M>11^3</M>, or <M>r^2</M> for a prime
#! <M>r \geq 13</M>. The smallest degrees excluded by this are 128, 169, 243,
#! 256 and 289.
#!
#! The package &IRREDSOL; provides <E>all</E> irreducible solvable subgroups of
#! <M>GL(n,q)</M>, and functions to identify a given group among them, but only
#! for <M>q^n &lt; 2^{24}</M>.
#!
#! @Section Constructing the groups

#! @BeginGroup MIRSGLGroup
#! @Arguments n, q
#! @Returns a list of matrix groups
#! @Description
#!   Returns representatives of the conjugacy classes of maximal irreducible
#!   solvable subgroups of <M>GL(n,q)</M>. The primitive groups come last.
#!   The order of each group is known.
#!
#!   The short name <C>MIRSGL</C> is that of the corresponding function in the
#!   &Magma; package. The <M>i</M>-th group has the same order as the
#!   <M>i</M>-th group returned there, but the generators are different.
#! @BeginExampleSession
#! gap> L := MaximalIrreducibleSolvableSubgroupRepsOfGL(4, 3);;
#! gap> List(L, Size);
#! [ 4608, 320, 2304, 640 ]
#! @EndExampleSession
DeclareGlobalFunction( "MaximalIrreducibleSolvableSubgroupRepsOfGL" );
#! @Arguments n, q
DeclareSynonym( "MIRSGL", MaximalIrreducibleSolvableSubgroupRepsOfGL );
#! @EndGroup

#! @Arguments n, q
#! @Returns a positive integer or <K>fail</K>
#! @Description
#!   Returns the number of groups in the list returned by
#!   <Ref Func="MaximalIrreducibleSolvableSubgroupRepsOfGL"/>, without
#!   constructing them, or <K>fail</K> if the groups of degree <A>n</A> are not
#!   available.
#! @BeginExampleSession
#! gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(4, 3);
#! 4
#! gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(120, 7);
#! 240
#! gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(128, 3);
#! fail
#! @EndExampleSession
DeclareGlobalFunction( "NrMaximalIrreducibleSolvableSubgroupRepsOfGL" );

#! @Arguments n, q, i
#! @Returns a matrix group
#! @Description
#!   Returns the <A>i</A>-th group in the list returned by
#!   <Ref Func="MaximalIrreducibleSolvableSubgroupRepsOfGL"/>, without
#!   constructing the others.
#! @BeginExampleSession
#! gap> Size(MaximalIrreducibleSolvableSubgroupOfGL(4, 3, 2));
#! 320
#! @EndExampleSession
DeclareGlobalFunction( "MaximalIrreducibleSolvableSubgroupOfGL" );

#! @Arguments n, q
#! @Returns an iterator
#! @Description
#!   Returns an iterator over the groups in the list returned by
#!   <Ref Func="MaximalIrreducibleSolvableSubgroupRepsOfGL"/>, which constructs
#!   each group only when it is needed.
#! @BeginExampleSession
#! gap> iter := IteratorMaximalIrreducibleSolvableSubgroupRepsOfGL(4, 3);;
#! gap> Size(NextIterator(iter));
#! 4608
#! @EndExampleSession
DeclareGlobalFunction( "IteratorMaximalIrreducibleSolvableSubgroupRepsOfGL" );

#! @Section Primitive groups

#! @Arguments n, q
#! @Returns a list of matrix groups
#! @Description
#!   Returns the primitive groups among those returned by
#!   <Ref Func="MaximalIrreducibleSolvableSubgroupRepsOfGL"/>, that is, those
#!   which do not preserve a nontrivial direct sum decomposition of the natural
#!   module.
#! @BeginExampleSession
#! gap> List(PrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL(4, 3), Size);
#! [ 320, 2304, 640 ]
#! @EndExampleSession
DeclareGlobalFunction( "PrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL" );

#! @Arguments n, q
#! @Returns a non-negative integer or <K>fail</K>
#! @Description
#!   Returns the number of groups in the list returned by
#!   <Ref Func="PrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL"/>, without
#!   constructing them, or <K>fail</K> if the groups of degree <A>n</A> are not
#!   available.
#! @BeginExampleSession
#! gap> NrPrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL(4, 3);
#! 3
#! @EndExampleSession
DeclareGlobalFunction( "NrPrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL" );

#! @Section Polycyclic generating sequences
#!
#! The generators of the groups returned by the functions in this chapter do not
#! form a polycyclic generating sequence in general. However, the package
#! provides methods for <Ref Attr="Pcgs" BookName="ref"/> and
#! <Ref Attr="IsomorphismPcGroup" BookName="ref"/> for these groups. They
#! use the known structure of the group instead of a permutation
#! representation, and hence are also suitable for large <M>n</M> and <M>q</M>.
#! They are only used if the group was returned by a function of this package,
#! and not for another group with the same generators.
#!
#! The function <Ref Oper="ExponentsOfPcElement" BookName="ref"/> returns
#! <K>fail</K> for elements which are not in the group. It may have to compute
#! discrete logarithms in the fields with <M>q^v</M> elements, where <M>v</M>
#! divides <M>n</M>. If <M>q^v-1</M> has a prime divisor greater than
#! <M>2^{44}</M>, then this can lead to an error.
#! @BeginExampleSession
#! gap> G := MaximalIrreducibleSolvableSubgroupOfGL(27, 4, 25);;
#! gap> pcgs := Pcgs(G);;
#! gap> RelativeOrders(pcgs);
#! [ 2, 5, 2, 2, 2, 2, 2, 3, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3 ]
#! gap> g := Product(GeneratorsOfGroup(G));;
#! gap> PcElementByExponents(pcgs, ExponentsOfPcElement(pcgs, g)) = g;
#! true
#! gap> iso := IsomorphismPcGroup(G);;
#! gap> Size(Range(iso)) = Size(G);
#! true
#! @EndExampleSession

# How a group was constructed, for use by the Pcgs method: a record with
# components H and W for the wreath product of H and W, else with components
#   K, mu, twist  as in MIRS_PrimitiveGroup
#   primePowers   the pairs [r, l] such that r^l exactly divides mu
#   nrLifts       for each of them the number of generators for X0
DeclareAttribute( "MIRS_Structure", IsMatrixGroup );
