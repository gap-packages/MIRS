#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
# Metrically completely reducible maximal solvable subgroups of GSp(2l,r).
# See data/GSp.g for the record format.
#

# The primes r with precomputed data for some l > 1.
BindGlobal("MIRS_GSP_PRIMES", [2, 3, 5, 7, 11]);

# The largest l for which these groups are available.
BindGlobal("MIRS_MaxRankGSp", function(r)
    if r in MIRS_GSP_PRIMES then
        return Length(MIRS_GSP_DATA[r]);
    fi;
    return 1;
end);

# Two elements a, b of GF(p), p odd, with a^2 + b^2 = -1.
BindGlobal("MIRS_SumOfSquaresMinusOne", function(p)
    local one, a;

    one := Z(p)^0;
    if p mod 4 = 1 then
        return [Z(p)^((p-1)/4), 0*one];
    fi;
    a := 1;
    while Legendre(-1-a^2, p) <> 1 do
        a := a + 1;
    od;
    a := a * one;

    # for squares, raising to the power (p+1)/4 yields a square root; RootFFE
    # would compute a discrete logarithm
    return [a, (-one - a^2)^((p+1)/4)];
end);

# The maximal irreducible solvable subgroups of GSp(2,r) = GL(2,r), r odd. Here
# <multGen> is a matrix over GF(r).
BindGlobal("MIRS_MaximalSolvableGSp2", function(r)
    local result, one, zero, z, zz, tr, t, s, ab, A, B, C, E, root, gens, h;

    result := [];
    z := Z(r);
    one := z^0;
    zero := 0*z;

    # GL(1,r) wr S_2
    if not r in [3, 5] then
        Add(result, rec(
            isometryGens := [ MIRS_WordSp([ [z, zero], [zero, z^-1] ]), [ [0,1,1] ] ],
            multGen := [ [z, zero], [zero, one] ],
            multiplier := 1, type := "+", maximalXcirc := r <> 7 ));
    fi;

    # GammaL(1,r^2)
    if r <> 3 then
        zz := PrimitiveRoot(GF(r^2));
        tr := zz + zz^r;
        t := [ [zero, -zz^(r+1)], [one, tr] ];
        s := [ [one, tr], [zero, -one] ];
        Add(result, rec(
            isometryGens := [ MIRS_WordSp(t^(r-1)), MIRS_WordSp(t^((r-1)/2) * s) ],
            multGen := t,
            multiplier := 1, type := "+", maximalXcirc := r <> 7 ));
    fi;

    # the normaliser of an extraspecial group 2_-^{1+2}
    ab := MIRS_SumOfSquaresMinusOne(r);
    A := [ [ab[1], ab[2]], [ab[2], -ab[1]] ];
    B := [ [zero, -one], [one, zero] ];
    C := A + B;
    E := A + A^0;
    if Legendre(2, r) = 1 then
        root := RootFFE(GF(r), 2*one, 2);
        gens := [A, B, C/root, E/root];
        h := [ [z, zero], [zero, one] ];
        Add(result, rec(
            isometryGens := List(gens, MIRS_WordSp),
            isometryGensNonsquare := List(gens, g -> MIRS_WordSp(h * g * h^-1)),
            multGen := [ [z, zero], [zero, z] ],
            multiplier := 2, type := "+", maximalXcirc := true ));
    else
        Add(result, rec(
            isometryGens := List([A, B, C*E^-1], MIRS_WordSp),
            multGen := C * RootFFE(GF(r), z/2, 2),
            multiplier := 1, type := "+", maximalXcirc := true ));
    fi;

    return result;
end);

# Representatives of the metrically completely reducible maximal solvable
# subgroups of GSp(2l,r); for r = 2 of those in GO^+(2l,2) and GO^-(2l,2).
BindGlobal("MIRS_MaximalSolvableGSp", function(l, r)
    if l > MIRS_MaxRankGSp(r) then
        Error("the subgroups of GSp(", 2*l, ",", r, ") are not available");
    fi;
    if r > 2 and l = 1 then
        return MIRS_MaximalSolvableGSp2(r);
    fi;
    return MIRS_GSP_DATA[r][l];
end);

# The intersection of X with Sp(2l,r), as a matrix group.
BindGlobal("MIRS_IsometrySubgroup", function(X, l, r)
    if r = 2 then
        return Group(List(X.isometryGens, w -> MIRS_EvalWordGO(w, l, X.type)));
    fi;
    return Group(List(X.isometryGens, w -> MIRS_EvalWordSp(w, l, r)));
end);
