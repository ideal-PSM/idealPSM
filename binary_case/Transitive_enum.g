for N in [3..31] do
    Gs := AllTransitiveGroups(NrMovedPoints,N);;
    filename := Concatenation("inputFiles/",String(N),".txt");;
    PrintTo(filename);;
    AppendTo(filename,Size(Gs),"\n");;
    for G in Gs do
        gens := GeneratorsOfGroup(G);;
        AppendTo(filename, "Size:",Size(G),"/",gens, "\n");;
    od;
od;