#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
# Implementations
#

# The primitive maximal solvable permutation groups of prime power degree s.
BindGlobal("MIRS_AffineGroups", MemoizePosIntFunction(function(s)
    local p, k, points, toPerm, translation;

    p := SmallestRootInt(s);
    k := LogInt(s, p);
    points := AsSSortedList(GF(p)^k);
    toPerm := g -> Permutation(g, points, OnRight);

    # the linear part is irreducible, so one translation suffices
    translation := Permutation(points[2], points, {x, y} -> x + y);

    return List(MaximalIrreducibleSolvableSubgroupRepsOfGL(k, p), function(H)
        local G;

        G := Group(Concatenation(List(GeneratorsOfGroup(H), toPerm), [translation]));
        SetSize(G, s * Size(H));
        return G;
    end);
end));

BindGlobal("MIRS_NrAffineGroups", MemoizePosIntFunction(function(s)
    local p;

    p := SmallestRootInt(s);
    return NrMaximalIrreducibleSolvableSubgroupRepsOfGL(LogInt(s, p), p);
end));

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
# primitive maximal solvable permutation groups with degrees given by <seq>. If
# <seq> is empty, this is H itself.
BindGlobal("MIRS_IsMaximalSolvableWreathProduct", function(d, q, seq)
    if IsEmpty(seq) then
        return true;
    fi;
    # S_2 wr S_2 < S_4
    if ForAny([2 .. Length(seq)], i -> seq[i-1] = 2 and seq[i] = 2) then
        return false;
    fi;
    if d > 1 then
        return true;
    fi;
    # GL(1,2) wr K is reducible; in the other cases, GL(1,q) wr S_{seq[1]} is
    # contained in a solvable primitive group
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

# Describes the maximal irreducible solvable subgroups of GL(n,q), without
# constructing them. They are the groups H wr W, where H is a primitive subgroup
# of GL(d,q), and W an iterated wreath product of affine groups. We collect the
# groups with the same d and the same degrees of the affine groups in a block.
#
# Returns a record with components
#   q
#   nr          number of groups
#   construct   constructs a primitive group from its type
#   blocks      list of records with components
#     types     types of the groups H
#     degrees   degrees of the affine groups; empty in the last block
#     nr        number of groups in this block
BindGlobal("MIRS_Catalogue", function(n, q)
    local blocks, d, types, seq;

    blocks := [];
    for d in DivisorsInt(n) do
        types := MIRS_PrimitiveTypes(d, q);
        for seq in MIRS_PrimePowerSequences(n / d) do
            if MIRS_IsMaximalSolvableWreathProduct(d, q, seq) then
                Add(blocks, rec(
                    types := types,
                    degrees := seq,
                    nr := Length(types) * Product(seq, MIRS_NrAffineGroups) ));
            fi;
        od;
    od;
    return rec( q := q, nr := Sum(blocks, block -> block.nr), blocks := blocks,
                construct := MIRS_PrimitiveGroupConstructor(q) );
end);

# The i-th group of a catalogue.
BindGlobal("MIRS_GroupInCatalogue", function(cat, i)
    local block, H, groups, s, affine, W, F, G;

    for block in cat.blocks do
        if i <= block.nr then
            break;
        fi;
        i := i - block.nr;
    od;

    # H varies fastest, followed by the affine groups from left to right
    i := i - 1;
    H := cat.construct(block.types[i mod Length(block.types) + 1]);
    if IsEmpty(block.degrees) then
        return H;
    fi;
    i := QuoInt(i, Length(block.types));
    groups := [];
    for s in block.degrees do
        affine := MIRS_AffineGroups(s);
        Add(groups, affine[i mod Length(affine) + 1]);
        i := QuoInt(i, Length(affine));
    od;
    W := MIRS_IteratedWreathProduct(groups);

    F := GF(cat.q);
    G := WreathProductOfMatrixGroup(H, W);
    G := Group(List(GeneratorsOfGroup(G), g -> ImmutableMatrix(F, g)));
    SetSize(G, Size(H)^Product(block.degrees) * Size(W));
    SetIsSolvableGroup(G, true);
    SetMIRS_Structure(G, rec( H := H, W := W ));
    return G;
end);

BindGlobal("MIRS_CheckArguments", function(n, q)
    if not IsPosInt(n) then
        Error("<n> must be a positive integer");
    fi;
    if not (IsPosInt(q) and IsPrimePowerInt(q)) then
        Error("<q> must be a prime power");
    fi;
end);

BindGlobal("MIRS_IsAvailableDegree",
    n -> n = 1 or ForAll(Collected(Factors(n)), f -> f[2] <= MIRS_MaxRankGSp(f[1])));

BindGlobal("MIRS_CheckAvailable", function(n, q)
    MIRS_CheckArguments(n, q);
    if not MIRS_IsAvailableDegree(n) then
        Error("the groups of degree ", n, " are not available");
    fi;
end);

InstallGlobalFunction( NrMaximalIrreducibleSolvableSubgroupRepsOfGL,
function(n, q)
    MIRS_CheckArguments(n, q);
    if not MIRS_IsAvailableDegree(n) then
        return fail;
    fi;
    return MIRS_Catalogue(n, q).nr;
end );

InstallGlobalFunction( NrPrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL,
function(n, q)
    MIRS_CheckArguments(n, q);
    if not MIRS_IsAvailableDegree(n) then
        return fail;
    fi;
    return Length(MIRS_PrimitiveTypes(n, q));
end );

InstallGlobalFunction( MaximalIrreducibleSolvableSubgroupOfGL,
function(n, q, i)
    local cat;

    MIRS_CheckAvailable(n, q);
    cat := MIRS_Catalogue(n, q);
    if not i in [1 .. cat.nr] then
        Error("<i> must be an integer in [ 1 .. ", cat.nr, " ]");
    fi;
    return MIRS_GroupInCatalogue(cat, i);
end );

InstallGlobalFunction( MaximalIrreducibleSolvableSubgroupRepsOfGL,
function(n, q)
    local cat;

    MIRS_CheckAvailable(n, q);
    cat := MIRS_Catalogue(n, q);
    return List([1 .. cat.nr], i -> MIRS_GroupInCatalogue(cat, i));
end );

InstallGlobalFunction( PrimitiveMaximalIrreducibleSolvableSubgroupRepsOfGL,
function(n, q)
    MIRS_CheckAvailable(n, q);
    return List(MIRS_PrimitiveTypes(n, q), MIRS_PrimitiveGroupConstructor(q));
end );

InstallGlobalFunction( IteratorMaximalIrreducibleSolvableSubgroupRepsOfGL,
function(n, q)
    MIRS_CheckAvailable(n, q);
    return IteratorByFunctions(rec(
        cat := MIRS_Catalogue(n, q),
        pos := 0,
        IsDoneIterator := iter -> iter!.pos = iter!.cat.nr,
        NextIterator := function(iter)
            if IsDoneIterator(iter) then
                Error("<iter> is exhausted");
            fi;
            iter!.pos := iter!.pos + 1;
            return MIRS_GroupInCatalogue(iter!.cat, iter!.pos);
        end,
        ShallowCopy := iter -> rec( cat := iter!.cat, pos := iter!.pos ) ));
end );
