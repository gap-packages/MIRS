#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
# The primitive maximal irreducible solvable subgroups of GL(n,q).
#
# Each of them is determined by a factorization n = mu * v and, for each prime
# power r^l exactly dividing mu, a subgroup X of GSp(2l,r), where r divides
# q^v-1. It normalises the field K = GF(q^v) and has the normal series
#
#   K^*  <=  K^* * R  <=  C  <=  G,   C = C_G(K^*) = G \cap GL(mu,K),
#
# where R is a product of extraspecial groups r^{1+2l}, C / (K^* * R) is the
# product of the groups X0 = X \cap Sp(2l,r), and G / C is cyclic of order v
# or v/2.
#

# Generators for the normaliser of an extraspecial group R of order r^{1+2l} in
# GL(r^l,K), modulo K^*, where K is as returned by MIRS_MatrixField. They act on
# one factor of the tensor product K^mu.
#
# We index the rows and columns of matrices over K by i in [0 .. mu-1], and let
# x_t(i) be the digit of i in base r with place value weights[t]. Acting on
# column vectors, the generators are
#
#   A_t = diag( th^(x_t) ),   B_t: x_t -> x_t + 1
#
# for the extraspecial group itself, and
#
#   C_t = ( th^(x_t * y_t) ),   D_{s,t} = diag( th^(x_s * x_t) ),
#   E_t = diag( th^binomial(x_t, 2) )
#
# where th is a root of unity of order r. For type "-" the operators with index
# t = l are different, and D_{s,l} acts as A_l if x_s = 1, trivially otherwise.
#
# For g = C_t, D_{s,t}, E_t, the map y -> g * y * g^-1 induces the element of
# the same name in gap/symplectic.gi on R / Z(R), where e_t and f_t are the
# images of A_t and B_t.
#
# Returns a record with components A and B, and functions C, D and E.
BindGlobal("MIRS_ExtraspecialNormalizer", function(K, mu, r, weights, type)
    local l, th, pow, digit, diagonal, onDigit, gens, ab, minus, C, D, E;

    l := Length(weights);
    th := K.gen^((K.q^K.v - 1) / r);
    pow := List([0 .. r-1], i -> th^i);
    digit := {t, i} -> QuoInt(i, weights[t]) mod r;

    diagonal := func -> MIRS_BlockMatrix(K, mu, i -> [ [i, pow[func(i) mod r + 1]] ]);

    # the r x r matrix <mat> over K acting on the digit x_t
    onDigit := function(t, mat)
        return i -> List([0 .. r-1], y ->
            [i + (y - digit(t, i)) * weights[t], mat[digit(t, i) + 1, y + 1]]);
    end;

    gens := rec();
    gens.A := List([1 .. l], t -> diagonal(i -> digit(t, i)));
    gens.B := List([1 .. l], t -> MIRS_BlockMatrix(K, mu, function(i)
        local x;

        x := digit(t, i);
        return [ [i + ((x-1) mod r - x) * weights[t], K.one] ];
    end));

    C := t -> MIRS_BlockMatrix(K, mu,
        onDigit(t, List([0 .. r-1], x -> List([0 .. r-1], y -> pow[x*y mod r + 1]))));
    D := {s, t} -> diagonal(i -> digit(s, i) * digit(t, i));
    E := t -> diagonal(i -> Binomial(digit(t, i), 2));

    if type = "+" then
        gens.C := C;
        gens.D := D;
        gens.E := E;
        return gens;
    fi;

    ab := MIRS_SumOfSquaresMinusOne(SmallestRootInt(K.q));
    minus := rec( A := [ [ab[1], ab[2]], [ab[2], -ab[1]] ],
                  B := [ [0, -1], [1, 0] ] * Z(K.q)^0 );
    minus.C := minus.A + minus.B;
    minus.E := minus.A + minus.A^0;
    minus := List([minus.A, minus.B, minus.C, minus.E],
        m -> onDigit(l, List(m, row -> List(row, x -> x * K.one))));

    gens.A[l] := MIRS_BlockMatrix(K, mu, minus[1]);
    gens.B[l] := MIRS_BlockMatrix(K, mu, minus[2]);
    gens.C := function(t)
        if t < l then
            return C(t);
        fi;
        return MIRS_BlockMatrix(K, mu, minus[3]);
    end;
    gens.D := function(s, t)
        if t < l then
            return D(s, t);
        fi;
        return MIRS_BlockMatrix(K, mu, function(i)
            if digit(s, i) = 0 then
                return [ [i, K.one] ];
            fi;
            return minus[1](i);
        end);
    end;
    gens.E := t -> MIRS_BlockMatrix(K, mu, minus[4]);  # only used for t = l
    return gens;
end);

# Returns a function evaluating words, as described in gap/symplectic.gi, in
# the generators returned by MIRS_ExtraspecialNormalizer. The letters are
# stored, because words are long but contain few different letters.
BindGlobal("MIRS_WordEvaluator", function(gens, l, one)
    local letters, letter;

    letters := NewDictionary([1, 1, 1], true);
    letter := function(w)
        local mat;

        mat := LookupDictionary(letters, w);
        if mat <> fail then
            return mat;
        fi;
        if Length(w) = 3 then
            if w[1] = 0 then
                mat := gens.C(w[2])^w[3];
            elif w[2] = 0 then
                mat := gens.E(w[1])^w[3];
            else
                mat := gens.D(w[1], w[2])^w[3];
            fi;
        elif w[1] = 0 then
            mat := gens.E(l);
        elif w[1] = w[2] then
            mat := gens.C(w[1]);
        else
            mat := gens.D(w[1], w[2]);
        fi;
        AddDictionary(letters, w, mat);
        return mat;
    end;

    return word -> Product(List(word, letter), one);
end);

# The group determined by mu, K and the list Xs of subgroups of GSp(2l,r), one
# for each prime power r^l exactly dividing mu.
BindGlobal("MIRS_PrimitiveGroup", function(K, mu, Xs)
    local q, factors, one, gens, order, twist, last, weight, i, r, l, X,
          normalizer, eval, exp, mat, G;

    q := K.q;
    factors := Collected(Factors(mu));
    if mu = 1 then
        factors := [];
    fi;
    one := IdentityMat(mu * K.v, GF(q));

    # The group contains an element inducing x -> x^q on K, unless some X only
    # contains elements scaling the form by squares, and q is a nonsquare mod r.
    twist := 1;
    if ForAny([1 .. Length(factors)],
              i -> Xs[i].multiplier = 2 and Legendre(q, factors[i][1]) = -1) then
        twist := 2;
    fi;

    gens := [ MIRS_BlockMatrix(K, mu, i -> [ [i, K.gen] ]) ];
    order := (q^K.v - 1) * mu^2 * K.v / twist;
    last := one;
    weight := mu;
    for i in [1 .. Length(factors)] do
        r := factors[i][1];
        l := factors[i][2];
        X := Xs[i];

        normalizer := MIRS_ExtraspecialNormalizer(K, mu, r,
            List([1 .. l], t -> weight / r^t), X.type);
        weight := weight / r^l;
        eval := MIRS_WordEvaluator(normalizer, l, one);
        Append(gens, normalizer.A);
        Append(gens, normalizer.B);
        Append(gens, List(X.isometryGens, eval));
        order := order * Size(MIRS_IsometrySubgroup(X, l, r));

        # x -> x^(q^twist) scales the form for r by q^twist; correct this by
        # a suitable element of X.
        if r > 2 then
            exp := LogFFE(q^twist * Z(r)^0, Z(r)) / X.multiplier;
            mat := (X.multGen * Z(r)^0)^exp
                * DiagonalMat(Concatenation(ListWithIdenticalEntries(l, (q * Z(r)^0)^-twist),
                                            ListWithIdenticalEntries(l, Z(r)^0)));
            last := last * eval(MIRS_WordSp(mat));
        fi;
    od;
    Add(gens, last * MIRS_BlockMatrix(K, mu, i -> [ [i, K.frob^twist] ]));

    G := Group(List(gens, g -> ImmutableMatrix(GF(q), g)));
    SetSize(G, order);
    SetIsSolvableGroup(G, true);
    SetMIRS_Structure(G, rec( K := K, mu := mu, twist := twist, primePowers := factors,
                              nrLifts := List(Xs, X -> Length(X.isometryGens)) ));
    return G;
end);

# All ways to choose one entry from each list; the first entry varies fastest.
BindGlobal("MIRS_Tuples",
    lists -> List(Cartesian(Reversed(lists)), Reversed));

# Whether the group determined by q, mu and Xs is maximal solvable. Only the
# subgroups of GSp(2l,7) can violate this.
BindGlobal("MIRS_IsMaximalSolvableChoice", function(q, primes, Xs)
    local pos;

    pos := Position(primes, 7);
    if pos = fail or Xs[pos].maximalXcirc then
        return true;
    fi;
    return Legendre(q, 7) = -1
        and not ForAny([1 .. Length(primes)],
                       i -> Xs[i].multiplier = 2 and Legendre(q, primes[i]) = -1);
end);

# If X has multiplier 2 then its intersection with Sp(2l,r) has a conjugate X'
# in GSp(2l,r) that is not conjugate to it in Sp(2l,r). Returns representatives
# for the conjugacy classes of groups obtained by replacing some X by X'.
#
# Replacing all X with q a nonsquare mod r at once yields a conjugate group, so
# we never replace the first of these.
BindGlobal("MIRS_ConjugateChoices", function(q, primes, Xs)
    local fixed;

    fixed := PositionProperty([1 .. Length(primes)],
        i -> Xs[i].multiplier = 2 and Legendre(q, primes[i]) = -1);
    return MIRS_Tuples(List([1 .. Length(primes)], function(i)
        local other;

        if Xs[i].multiplier = 1 or i = fixed then
            return [ Xs[i] ];
        fi;
        other := ShallowCopy(Xs[i]);
        other.isometryGens := Xs[i].isometryGensNonsquare;
        other.isometryGensNonsquare := Xs[i].isometryGens;
        return [ Xs[i], other ];
    end));
end);

# Describes the primitive maximal irreducible solvable subgroups of GL(n,q),
# without constructing them, by records with the components mu, v and Xs.
BindGlobal("MIRS_PrimitiveTypes", function(n, q)
    local result, mu, v, factors, primes, Xs, Ys;

    result := [];
    for mu in DivisorsInt(n) do
        v := n / mu;
        if mu = 1 then
            # GammaL(1,9) < GL(2,3) is not maximal solvable
            if [n, q] <> [2, 3] then
                Add(result, rec( mu := 1, v := n, Xs := [] ));
            fi;
            continue;
        fi;

        factors := Collected(Factors(mu));
        primes := List(factors, f -> f[1]);
        if ForAny(primes, r -> PowerModInt(q, v, r) <> 1) then
            continue;
        fi;
        # not maximal solvable
        if q = 3 and v = 2 then
            continue;
        fi;

        for Xs in MIRS_Tuples(List(factors, f -> MIRS_MaximalSolvableGSp(f[2], f[1]))) do
            if not MIRS_IsMaximalSolvableChoice(q, primes, Xs) then
                continue;
            fi;
            for Ys in MIRS_ConjugateChoices(q, primes, Xs) do
                Add(result, rec( mu := mu, v := v, Xs := Ys ));
            od;
        od;
    od;
    return result;
end);

# Returns a function that constructs the subgroup of GL(n,q) of a given type.
# It stores the fields GF(q^v), because many types share them.
BindGlobal("MIRS_PrimitiveGroupConstructor", function(q)
    local fields;

    fields := [];
    return function(type)
        if not IsBound(fields[type.v]) then
            fields[type.v] := MIRS_MatrixField(q, type.v);
        fi;
        return MIRS_PrimitiveGroup(fields[type.v], type.mu, type.Xs);
    end;
end);
