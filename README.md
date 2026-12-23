# The GAP package MIRS

This package constructs the maximal irreducible solvable subgroups of GL(n,q)
up to conjugacy, for arbitrary prime powers q and all n ≤ 127, as well as many
larger n. It is a GAP version of the Magma package
[MIRS](https://github.com/korhonenmikko/MIRS) by Mikko Korhonen, and is based
on the classification in his book [*Maximal Solvable Subgroups of Finite
Classical Groups*](https://doi.org/10.1007/978-3-031-62915-0) (Lecture Notes in
Mathematics 2346, Springer, 2024).

    gap> LoadPackage("MIRS");
    gap> NrMaximalIrreducibleSolvableSubgroupRepsOfGL(4, 3);
    4
    gap> L := MaximalIrreducibleSolvableSubgroupRepsOfGL(4, 3);;
    gap> List(L, Size);
    [ 4608, 320, 2304, 640 ]

Run `gap makedoc.g` to build the manual.

## Background

The mathematics in this package is the work of Mikko Korhonen: the
classification in the book, the construction of the groups derived from it, and
the precomputed data on subgroups of symplectic groups. The latter two come from
his Magma package and are used with his permission. Max Horn ported it to GAP
and maintains the GAP version.

## Contact

Please report issues at <https://github.com/gap-packages/MIRS/issues>.

## License

MIRS is free software; you can redistribute it and/or modify it under the terms
of the GNU General Public License as published by the Free Software Foundation;
either version 2 of the License, or (at your option) any later version. See the
file `LICENSE` for details.
