#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
#! @Chapter Introduction
#!
#! This package constructs the maximal irreducible solvable subgroups of
#! <M>GL(n,q)</M> up to conjugacy, for arbitrary prime powers <M>q</M> and all
#! <M>n \leq 127</M>, as well as many larger <M>n</M>; see
#! <Ref Func="IsAvailableMIRSGL"/>. It is a &GAP; version of the &Magma; package
#! of the same name by Mikko Korhonen, and is based on the classification
#! in <Cite Key="Kor24"/>.
#!
#! <Q>Maximal irreducible solvable</Q> means maximal among the solvable
#! subgroups of <M>GL(n,q)</M>, and irreducible. Such a group need not be
#! absolutely irreducible, for example for <M>GL(14,13)</M>.
#!
#! The package &IRREDSOL; provides <E>all</E> irreducible solvable subgroups of
#! <M>GL(n,q)</M>, and functions to identify a given group among them, but only
#! for <M>q^n &lt; 2^{24}</M>.
#!
#! @Chapter Maximal irreducible solvable subgroups
#! @Section Constructing the groups

#! @Arguments n, q
#! @Returns a list of matrix groups
#! @Description
#!   Returns representatives of the conjugacy classes of maximal irreducible
#!   solvable subgroups of <M>GL(n,q)</M>. The imprimitive groups come first.
#!   The order of each group is known.
#!
#!   The <M>i</M>-th group has the same order as the <M>i</M>-th group returned by
#!   the &Magma; package, but the generators are different.
#! @BeginExampleSession
#! gap> List(MIRSGL(4,3), Size);
#! [ 4608, 320, 2304, 640 ]
#! @EndExampleSession
DeclareGlobalFunction( "MIRSGL" );

#! @Arguments n, q
#! @Returns a list of matrix groups
#! @Description
#!   Returns the primitive groups among those returned by
#!   <Ref Func="MIRSGL"/>, that is, those which do not preserve a nontrivial
#!   direct sum decomposition of the natural module.
#! @BeginExampleSession
#! gap> List(PrimitiveMIRSGL(4,3), Size);
#! [ 320, 2304, 640 ]
#! @EndExampleSession
DeclareGlobalFunction( "PrimitiveMIRSGL" );

#! @Arguments n
#! @Returns <K>true</K> or <K>false</K>
#! @Description
#!   Returns whether <Ref Func="MIRSGL"/> supports degree <A>n</A>. This is the
#!   case if <A>n</A> is not divisible by <M>2^7</M>, <M>3^5</M>, <M>5^4</M>,
#!   <M>7^3</M>, <M>11^3</M>, or <M>r^2</M> for a prime <M>r \geq 13</M>.
#!   In particular, all <M>n \leq 127</M> are supported.
#! @BeginExampleSession
#! gap> Filtered([1..300], n -> not IsAvailableMIRSGL(n));
#! [ 128, 169, 243, 256, 289 ]
#! @EndExampleSession
DeclareGlobalFunction( "IsAvailableMIRSGL" );
