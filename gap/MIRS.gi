#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
# Implementations
#

# The primitive maximal solvable permutation groups of prime power degree s.
BindGlobal("MIRS_AffineGroups", function(s)
    local p, k, points, toPerm, translation;

    p := SmallestRootInt(s);
    k := LogInt(s, p);
    points := AsSSortedList(GF(p)^k);
    toPerm := g -> Permutation(g, points, OnRight);

    # the linear part is irreducible, so one translation suffices
    translation := Permutation(points[2], points, {x, y} -> x + y);

    return List(MIRSGL(k, p), function(H)
        local G;

        G := Group(Concatenation(List(GeneratorsOfGroup(H), toPerm), [translation]));
        SetSize(G, s * Size(H));
        return G;
    end);
end);

DeclareGlobalName("MIRS_PrimePowerSequences");

# The ways to write m as an ordered product of prime powers greater than 1.
BindGlobal("MIRS_PrimePowerSequences", function(m)
    local result, f, j;

    if m = 1 then
        return [ [] ];
    fi;
    result := [];
    for f in Collected(Factors(m)) do
        for j in [1 .. f[2]] do
            Append(result, List(MIRS_PrimePowerSequences(m / f[1]^j),
                                seq -> Concatenation([f[1]^j], seq)));
        od;
    od;
    return result;
end);

# Whether H wr K is maximal solvable, where H is a primitive maximal
# irreducible solvable subgroup of GL(d,q), and K an iterated wreath product of
# primitive maximal solvable permutation groups with degrees given by <seq>.
BindGlobal("MIRS_IsMaximalSolvableWreathProduct", function(d, q, seq)
    # S_2 wr S_2 < S_4
    if ForAny([2 .. Length(seq)], i -> seq[i-1] = 2 and seq[i] = 2) then
        return false;
    fi;
    if d > 1 then
        return true;
    fi;
    # GL(1,2) wr K is reducible; the other cases are contained in solvable
    # primitive groups
    return q <> 2
        and not (seq[1] = 2 and q in [3, 5])
        and not (seq[1] = 3 and q = 4)
        and not (seq[1] = 4 and q = 3);
end);

# The groups A_1 wr ( A_2 wr ( ... wr A_k ) ).
BindGlobal("MIRS_IteratedWreathProduct", function(groups)
    local W, i, order;

    W := Last(groups);
    for i in [Length(groups)-1, Length(groups)-2 .. 1] do
        order := Size(groups[i])^NrMovedPoints(W) * Size(W);
        W := WreathProduct(groups[i], W);
        SetSize(W, order);
    od;
    return W;
end);

BindGlobal("MIRS_ImprimitiveGroups", function(n, q)
    local result, d, bases, seq, W, H, G;

    result := [];
    for d in DivisorsInt(n) do
        if d = n then
            continue;
        fi;
        bases := PrimitiveMIRSGL(d, q);
        for seq in MIRS_PrimePowerSequences(n / d) do
            if not MIRS_IsMaximalSolvableWreathProduct(d, q, seq) then
                continue;
            fi;
            for W in List(MIRS_Tuples(List(seq, MIRS_AffineGroups)),
                          MIRS_IteratedWreathProduct) do
                for H in bases do
                    G := WreathProductOfMatrixGroup(H, W);
                    G := Group(List(GeneratorsOfGroup(G), g -> ImmutableMatrix(GF(q), g)));
                    SetSize(G, Size(H)^(n/d) * Size(W));
                    SetIsSolvableGroup(G, true);
                    Add(result, G);
                od;
            od;
        od;
    od;
    return result;
end);

BindGlobal("MIRS_CheckArguments", function(n, q)
    if not IsPosInt(n) then
        Error("<n> must be a positive integer");
    fi;
    if not IsPrimePowerInt(q) then
        Error("<q> must be a prime power");
    fi;
    if not IsAvailableMIRSGL(n) then
        Error("the groups of degree ", n, " are not available");
    fi;
end);

InstallGlobalFunction( IsAvailableMIRSGL,
function(n)
    if not IsPosInt(n) then
        Error("<n> must be a positive integer");
    fi;
    return n = 1 or ForAll(Collected(Factors(n)), f -> f[2] <= MIRS_MaxRankGSp(f[1]));
end );

InstallGlobalFunction( PrimitiveMIRSGL,
function(n, q)
    MIRS_CheckArguments(n, q);
    return MIRS_PrimitiveGroups(n, q);
end );

InstallGlobalFunction( MIRSGL,
function(n, q)
    MIRS_CheckArguments(n, q);
    return Concatenation(MIRS_ImprimitiveGroups(n, q), MIRS_PrimitiveGroups(n, q));
end );
