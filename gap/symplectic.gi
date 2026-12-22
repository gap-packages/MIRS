#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
# Words in generators of Sp(2l,r) and GO^{+,-}(2l,2), r prime.
#
# With respect to the basis e_1, ..., e_l, f_l, ..., f_1, where (e_i, f_i) are
# hyperbolic pairs, and matrices acting on column vectors, the generators are:
#
#   C_t      e_t -> -f_t,  f_t -> e_t
#   D_{s,t}  f_t -> f_t + e_s,  f_s -> f_s + e_t     (s < t)
#   E_t      f_t -> f_t + e_t
#
# A word is a list of triples, multiplied from left to right:
#
#   [0,t,x] = C_t^x,   [t,0,x] = E_t^x,   [s,t,x] = D_{s,t}^x
#
# For r = 2 a word is a list of pairs, and all exponents are 1:
#
#   [t,t] = C_t,   [s,t] = D_{s,t},   [0,0] = E_l
#
# In GO^-(2l,2) we have Q(e_l) = Q(f_l) = 1, and D_{t,l} additionally maps
# f_t -> f_t + e_t.
#

# The matrix over GF(r) that differs from the identity by the given entries [i,j,x].
BindGlobal("MIRS_Elementary", function(r, dim, entries)
    local mat, e;

    mat := IdentityMat(dim, GF(r));
    for e in entries do
        mat[e[1]][e[2]] := mat[e[1]][e[2]] + e[3] * Z(r)^0;
    od;
    return mat;
end);

BindGlobal("MIRS_MatC", function(t, l, r)
    local u;

    u := 2*l + 1 - t;
    return MIRS_Elementary(r, 2*l, [ [t,t,-1], [t,u,1], [u,t,-1], [u,u,-1] ]);
end);

BindGlobal("MIRS_MatD",
    {s, t, l, r} -> MIRS_Elementary(r, 2*l, [ [s, 2*l+1-t, 1], [t, 2*l+1-s, 1] ]));

BindGlobal("MIRS_MatDMinus",
    {t, l} -> MIRS_Elementary(2, 2*l, [ [t, l+1, 1], [l, 2*l+1-t, 1], [t, 2*l+1-t, 1] ]));

BindGlobal("MIRS_MatE",
    {t, l, r} -> MIRS_Elementary(r, 2*l, [ [t, 2*l+1-t, 1] ]));

# The element of Sp(2l,r), r odd, given by a word.
BindGlobal("MIRS_EvalWordSp", function(word, l, r)
    local mat, w;

    mat := IdentityMat(2*l, GF(r));
    for w in word do
        if w[1] = 0 then
            mat := mat * MIRS_MatC(w[2], l, r)^w[3];
        elif w[2] = 0 then
            mat := mat * MIRS_MatE(w[1], l, r)^w[3];
        else
            mat := mat * MIRS_MatD(w[1], w[2], l, r)^w[3];
        fi;
    od;
    return mat;
end);

# The element of GO^type(2l,2) given by a word.
BindGlobal("MIRS_EvalWordGO", function(word, l, type)
    local mat, w;

    mat := IdentityMat(2*l, GF(2));
    for w in word do
        if w[1] = 0 then
            mat := mat * MIRS_MatE(l, l, 2);
        elif w[1] = w[2] then
            mat := mat * MIRS_MatC(w[1], l, 2);
        elif type = "-" and w[2] = l then
            mat := mat * MIRS_MatDMinus(w[1], l);
        else
            mat := mat * MIRS_MatD(w[1], w[2], l, 2);
        fi;
    od;
    return mat;
end);

BindGlobal("MIRS_InverseWord",
    word -> List(Reversed(word), w -> [w[1], w[2], -w[3]]));

# Embed a word for Sp(2l-2,r) into Sp(2l,r), acting trivially on e_1 and f_1.
BindGlobal("MIRS_ShiftWord", function(word)
    local shift;

    shift := function(i)
        if i = 0 then
            return 0;
        fi;
        return i + 1;
    end;
    return List(word, w -> [shift(w[1]), shift(w[2]), w[3]]);
end);

# A word for g in Sp(2,r) = SL(2,r): writes g = F^c1 * E^c2 * F^c3 * E^c4 with
#
#   E = [ 1 1 ]    F = C * E^-1 * C^-1 = [ 1 0 ]
#       [ 0 1 ]                          [ 1 1 ]
#
BindGlobal("MIRS_WordSp2", function(g)
    local a, b, c, d, exps, word, i;

    a := g[1][1];
    b := g[1][2];
    c := g[2][1];
    d := g[2][2];
    if IsZero(c) then
        exps := [-1, 1-d, a, (b+d-1)/a];
    else
        exps := [0, a*(1-d)/c + b, c, (d-1)/c];
    fi;
    exps := List(exps, x -> Int(x * One(a)));

    word := [];
    for i in [1, 3] do
        if exps[i] <> 0 then
            Append(word, [ [0,1,1], [1,0,-exps[i]], [0,1,-1] ]);
        fi;
        if exps[i+1] <> 0 then
            Add(word, [1, 0, exps[i+1]]);
        fi;
    od;
    return word;
end);

DeclareGlobalName("MIRS_WordVectorToE1");

# A word mapping the nonzero vector v to e_1; the empty word if v is zero.
BindGlobal("MIRS_WordVectorToE1", function(v)
    local l, c, d, zero, rest, word;

    if IsZero(v) then
        return [];
    fi;

    l := Length(v) / 2;
    c := v[1];
    d := v[2*l];
    if l = 1 then
        zero := Zero(c);
        if IsZero(c) then
            return MIRS_InverseWord(MIRS_WordSp2([ [zero, -d^-1], [d, zero] ]));
        fi;
        return MIRS_InverseWord(MIRS_WordSp2([ [c, zero], [d, c^-1] ]));
    fi;

    # not v{[2 .. 2*l-1]}, which before GAP 4.17 may inherit IsZero from v
    rest := List([2 .. 2*l-1], i -> v[i]);
    if IsZero(rest) then
        return MIRS_WordVectorToE1([c, d]);
    fi;

    # map the component in <e_2, f_2, ..., e_l, f_l> to e_2
    word := MIRS_ShiftWord(MIRS_WordVectorToE1(rest));
    if IsZero(c) and IsZero(d) then
        # e_2 -> e_1
        return Concatenation(
            [ [0,1,1], [1,2,-1], [0,2,1], [0,1,-1], [1,2,1], [0,2,-1] ], word);
    fi;

    # map the component in <e_1, f_1> to e_1, then e_1 + e_2 -> e_1
    return Concatenation(
        [ [0,1,1], [1,2,-1], [0,1,-1] ], MIRS_WordVectorToE1([c, d]), word);
end);

DeclareGlobalName("MIRS_WordSp");

# A word for g in Sp(2l,r), r odd.
BindGlobal("MIRS_WordSp", function(g)
    local l, r, word, h, c, rest;

    l := Length(g) / 2;
    if l = 1 then
        return MIRS_WordSp2(g);
    fi;
    r := Characteristic(g);

    # find a word h with h*g*e_1 = e_1 and h*g*f_1 = f_1
    word := MIRS_WordVectorToE1(TransposedMat(g)[1]);
    h := MIRS_EvalWordSp(word, l, r) * g;
    c := h[1][2*l];
    if not IsZero(c) then
        word := Concatenation([ [1, 0, Int(-c)] ], word);
    fi;
    rest := List([2 .. 2*l-1], i -> h[i][2*l]);
    if not IsZero(rest) then
        word := Concatenation(
            [ [1,2,-1] ], MIRS_ShiftWord(MIRS_WordVectorToE1(rest)), word);
    fi;

    h := MIRS_EvalWordSp(word, l, r) * g;
    h := h{[2 .. 2*l-1]}{[2 .. 2*l-1]};
    return Concatenation(MIRS_InverseWord(word), MIRS_ShiftWord(MIRS_WordSp(h)));
end);
