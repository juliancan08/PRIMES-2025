-- system of equations for n=2

R = QQ[B1, C11, C12, S1, B2, C21, C22, S2];

I = ideal(
    B1*(B2 - C21) - B2*C12,
    B1*(B1 - S1),
    C11*(C11 - S1),
    C12*C21,
    C12*(C12 - S1),
    B2*(B2 - S2),
    C22*(C22 - S2),
    C21*(C21 - S2),
    S1 - (B1 + C11 - 1/2*(B1 - C11 + C21 - B2 - 1)),
    S2 - (B2 + C22 - 1/2*(B2 - C22 + C12 - B1 - 1))
);

time J = radical I;
time comps = decompose J;
print ("Number of components = " | toString(#comps));

varsR = flatten entries vars R;
coordsFromMaxIdeal = P -> (
    G := gb P;
    apply(varsR, v -> v % G)
);

solutions = apply(comps, coordsFromMaxIdeal);
print "First five rows (or fewer):";
scan(min(5, #solutions), i -> print(toString(solutions#i)));

