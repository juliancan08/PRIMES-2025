-- Polynomial system for n = 2 over the rationals
-- Run in a fresh Macaulay2 session. The CSV follows the ring variable order.

R = QQ[B1, C11, C12, S1, B2, C21, C22, S2];

I = ideal(
    -- Relation between the two indices
    B1*(B2 - C21) - B2*C12,

    -- Products within rows and across opposite entries
    B1*(B1 - S1),
    C11*(C11 - S1),
    C12*C21,
    C12*(C12 - S1),
    B2*(B2 - S2),
    C22*(C22 - S2),
    C21*(C21 - S2),

    -- Linear relations
    S1 - (B1 + C11 - 1/2*(B1 - C11 + C21 - B2 - 1)),
    S2 - (B2 + C22 - 1/2*(B2 - C22 + C12 - B1 - 1))
);

-- Compute the minimal primes of the radical.
time J = radical I;
time comps = decompose J;
print ("Number of components = " | toString(#comps));

-- Reduce each variable modulo the component's Groebner basis.
-- For rational point ideals, these residues give the point coordinates.
varsR = flatten entries vars R;
coordsFromMaxIdeal = P -> (
    G := gb P;
    apply(varsR, v -> v % G)
);

solutions = apply(comps, coordsFromMaxIdeal);
print "First five rows (or fewer):";
scan(min(5, #solutions), i -> print(toString(solutions#i)));

-- Write the column names and the coordinates in the same order.
outfile = "solutionsn2.csv";
f = openOut outfile;
writeRow = row -> (
    for i from 0 to (#row - 1) do (
        if i > 0 then f << ",";
        f << toString(row#i);
    );
    f << "\n";
);
writeRow(varsR);
scan(solutions, writeRow);
close f;
print ("Wrote " | outfile);
