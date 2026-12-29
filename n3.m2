-- Polynomial system for n = 3 over the rationals
-- Run in a fresh Macaulay2 session. The CSV follows the ring variable order.

R = QQ[B1, C11, C12, C13, S1, B2, C21, C22, C23, S2, B3, C31, C32, C33, S3];

I = ideal(
    -- Linear relations
    S1 - B1 - C11 + 1/2*(B1 - C11 + C21 + C31 - B2 - B3 - 1),
    S2 - B2 - C22 + 1/2*(B2 - C22 + C12 + C32 - B1 - B3 - 1),
    S3 - B3 - C33 + 1/2*(B3 - C33 + C23 + C13 - B1 - B2 - 1),

    -- Relations between pairs of indices
    B1*(B2 - C21) - B2*C12,
    B2*(B1 - C12) - B1*C21,
    B1*(B3 - C31) - B3*C13,
    B3*(B1 - C13) - B1*C31,
    B2*(B3 - C32) - B3*C23,
    B3*(B2 - C23) - B2*C32,

    -- Products within rows and across opposite entries
    B1*(B1 - S1),
    C11*(C11 - S1),
    C12*(C12 - S1),
    C13*(C13 - S1),
    C12*C21,
    C13*C31,
    C32*C23,
    B2*(B2 - S2),
    C21*(C21 - S2),
    C22*(C22 - S2),
    C23*(C23 - S2),
    B3*(B3 - S3),
    C31*(C31 - S3),
    C32*(C32 - S3),
    C33*(C33 - S3),

    -- Relations involving three distinct indices
    C12*C23 - (C23 - C21)*C13,
    C13*C32 - (C32 - C31)*C12,
    C21*C13 - (C13 - C12)*C23,
    C23*C31 - (C31 - C32)*C21,
    C31*C12 - (C12 - C13)*C32,
    C32*C21 - (C21 - C23)*C31
);

-- Compute the minimal primes of the radical.
time J = radical I;
time comps = decompose J;
print ("Number of components = " | toString(#comps));
-- Original conjectured count for n = 3, retained as a diagnostic.
if #comps != 512 then print "Warning: expected 512 components.";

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
outfile = "solutionsn3.csv";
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
