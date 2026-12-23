# Access to the groups without constructing all of them
gap> START_TEST( "access.tst" );

# numbers
gap> List([1 .. 8], n -> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(n, 3));
[ 1, 1, 2, 4, 2, 5, 2, 11 ]
gap> List([1 .. 8], n -> NrPrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL(n, 3));
[ 1, 1, 1, 3, 1, 2, 1, 6 ]
gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(128, 3);
fail
gap> NrPrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL(128, 3);
fail

# this must not construct any groups or fields
gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(100003, NextPrimeInt(10^20));
2

# the i-th group and the iterator agree with the list
gap> ForAll([ [1,2], [1,9], [2,2], [2,3], [4,3], [6,4], [8,3], [9,4], [12,5], [16,3] ],
>   function(nq)
>     local n, q, gens, nr, iter;
>     n := nq[1]; q := nq[2];
>     gens := List(MaximalIrreducibleSolvableSubgroupRepsOfGL(n, q), GeneratorsOfGroup);
>     nr := NrMaximalIrreducibleSolvableSubgroupRepsOfGL(n, q);
>     iter := IteratorMaximalIrreducibleSolvableSubgroupRepsOfGL(n, q);
>     return Length(gens) = nr
>        and gens = List([1 .. nr], i ->
>              GeneratorsOfGroup(MaximalIrreducibleSolvableSubgroupOfGL(n, q, i)))
>        and gens = List(iter, GeneratorsOfGroup);
>   end);
true

# copies of an iterator are independent
gap> iter := IteratorMaximalIrreducibleSolvableSubgroupRepsOfGL(4, 3);;
gap> Size(NextIterator(iter));
4608
gap> copy := ShallowCopy(iter);;
gap> List([1 .. 3], i -> Size(NextIterator(iter)));
[ 320, 2304, 640 ]
gap> IsDoneIterator(iter);
true
gap> List([1 .. 3], i -> Size(NextIterator(copy)));
[ 320, 2304, 640 ]
gap> NextIterator(iter);
Error, <iter> is exhausted

# arguments
gap> MaximalIrreducibleSolvableSubgroupOfGL(4, 3, 5);
Error, <i> must be an integer in [ 1 .. 4 ]
gap> MaximalIrreducibleSolvableSubgroupOfGL(4, 3, 0);
Error, <i> must be an integer in [ 1 .. 4 ]
gap> MaximalIrreducibleSolvableSubgroupOfGL(128, 3, 1);
Error, the groups of degree 128 are not available
gap> IteratorMaximalIrreducibleSolvableSubgroupRepsOfGL(128, 3);
Error, the groups of degree 128 are not available
gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(2, 6);
Error, <q> must be a prime power
gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(2, -3);
Error, <q> must be a prime power
gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(0, 3);
Error, <n> must be a positive integer

#
gap> STOP_TEST( "access.tst" );
