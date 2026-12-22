# Comparison with the Magma package MIRS
gap> START_TEST( "magma.tst" );
gap> ReadPackage("MIRS", "tst/magma.g");
true
gap> Filtered(MIRS_MAGMA_ORDERS, x -> List(MIRSGL(x[1], x[2]), Size) <> x[3]);
[  ]
gap> Filtered(MIRS_MAGMA_NUMBERS, x -> Length(MIRSGL(x[1], x[2])) <> x[3]);
[  ]
gap> Filtered(MIRS_MAGMA_NUMBERS, x ->
>      NrMaximalIrreducibleSolvableSubgroupRepsOfGL(x[1], x[2]) <> x[3] or
>      NrPrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL(x[1], x[2]) <> x[4]);
[  ]

#
gap> STOP_TEST( "magma.tst" );
