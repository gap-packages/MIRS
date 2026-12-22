#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
# The field GF(q^v) as a subalgebra of the matrices of degree v over GF(q).
#
# Working with matrices over GF(q) avoids GF(q^v) itself, which GAP can only
# construct if the corresponding Conway polynomial is known.
#

# The coefficients of the first monic primitive polynomial of degree v over
# GF(q) with constant term (-1)^v * Z(q). There is always one, because some
# primitive element of GF(q^v) has norm Z(q).
BindGlobal("MIRS_PrimitivePolynomial", function(q, v)
    local F, one, x, N, exps, hasExponent, k, f;

    F := GF(q);
    one := One(F);
    if v = 1 then
        return [-Z(q), one];
    fi;

    # does x^e = 1 hold modulo f?
    hasExponent := function(e, f)
        local pow;

        pow := PowerModCoeffs(x, e, f);
        return IsOne(pow[1]) and ForAll([2 .. Length(pow)], i -> IsZero(pow[i]));
    end;

    x := ImmutableVector(F, [0*one, one]);
    N := q^v - 1;
    # FactInt has tables for numbers of this form; do not split it up first
    exps := List(PrimeDivisors(N), p -> N/p);
    k := 0;
    repeat
        # the coefficients of x, ..., x^(v-1) are the base q digits of k
        k := k + 1;
        f := List([1 .. v-1], i -> QuoInt(k, q^(i-1)) mod q);
        f := List(f, function(c)
            if c = 0 then
                return 0*one;
            fi;
            return Z(q)^(c-1);
        end);
        f := ImmutableVector(F, Concatenation([(-1)^v * Z(q)], f, [one]));

        # the order of x modulo f is q^v-1 if and only if f is primitive
    until hasExponent(N, f) and not ForAny(exps, e -> hasExponent(e, f));
    return f;
end);

# Returns a record with components
#   q, v
#   zero, one   zero and identity matrix of degree v over GF(q)
#   gen         matrix generating a cyclic group of order q^v-1
#   frob        matrix with frob * gen * frob^-1 = gen^q and frob^v = 1
BindGlobal("MIRS_MatrixField", function(q, v)
    local F, f, gen, x, pow, rows, i, frob;

    F := GF(q);
    f := MIRS_PrimitivePolynomial(q, v);
    gen := NullMat(v, v, F);
    for i in [1 .. v-1] do
        gen[i][i+1] := One(F);
    od;
    gen[v] := -f{[1 .. v]};

    # row i holds the coefficients of (x^(i-1))^q modulo f
    if v = 1 then
        frob := IdentityMat(1, F);
    else
        x := ImmutableVector(F, [Zero(F), One(F)]);
        rows := NullMat(v, v, F);
        rows[1][1] := One(F);
        for i in [2 .. v] do
            pow := PowerModCoeffs(x, q*(i-1), f);
            rows[i]{[1 .. Length(pow)]} := pow;
        od;
        frob := rows^-1;
    fi;

    return rec(
        q := q,
        v := v,
        zero := NullMat(v, v, F),
        one := IdentityMat(v, F),
        gen := ImmutableMatrix(F, gen),
        frob := ImmutableMatrix(F, frob) );
end);

# The matrix over GF(q) with mu x mu blocks of size v x v, where <row> maps
# i in [0 .. mu-1] to the list of pairs [j, block] describing the nonzero
# blocks in row i, with j in [0 .. mu-1].
BindGlobal("MIRS_BlockMatrix", function(K, mu, row)
    local mat, i, entry;

    mat := NullMat(mu * K.v, mu * K.v, GF(K.q));
    for i in [0 .. mu-1] do
        for entry in row(i) do
            mat{[i*K.v+1 .. (i+1)*K.v]}{[entry[1]*K.v+1 .. (entry[1]+1)*K.v]} := entry[2];
        od;
    od;
    return ImmutableMatrix(GF(K.q), mat);
end);
