#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
# This file is a script which compiles the package manual.
#
if fail = LoadPackage("AutoDoc", "2019.07.17") then
    Error("AutoDoc version 2019.07.17 or newer is required.");
fi;

AutoDoc( rec(
    scaffold := rec(
        bib := "MIRS.bib",
        TitlePage := rec(
            Copyright := """
                &copyright; 2024-2026 by Mikko Korhonen and Max Horn<P/>
                &MIRS; is free software; you can redistribute it and/or modify
                it under the terms of the GNU General Public License as
                published by the Free Software Foundation; either version 2 of
                the License, or (at your option) any later version.
                """,
            Acknowledgements := """
                The mathematics in this package is the work of Mikko Korhonen:
                the classification in <Cite Key="Kor24"/>, the construction of
                the groups derived from it, and the precomputed data on
                subgroups of symplectic groups. The latter two come from his
                &Magma; package
                <URL Text="MIRS">https://github.com/korhonenmikko/MIRS</URL>.
                Max Horn ported it to &GAP; and maintains the &GAP; version.
                """,
        ),
        entities := rec(
            Magma := "<Package>Magma</Package>",
            IRREDSOL := "<Package>IRREDSOL</Package>",
        ),
    ),
    autodoc := true,
    extract_examples := true,
) );
