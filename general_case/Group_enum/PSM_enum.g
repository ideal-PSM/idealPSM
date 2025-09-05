ValidPSM := function(N1,N2)
    local Gs1,Gs2,filename,S,e1,e2,G1,iso, homs,hom,G1gens,G2,gens,g1,g2,Gs_conjugate,G,repG,flag;;
    Gs1 := AllTransitiveGroups(NrMovedPoints,N1);;
    Gs2 := AllTransitiveGroups(NrMovedPoints,N2);;
    filename := Concatenation(String(N1),"_",String(N2),"_PSM.txt");;
    PrintTo(filename);;
    S := DirectProduct(SymmetricGroup(N1),SymmetricGroup(N2));;
    e1 := Embedding(S,1);;
    e2 := Embedding(S,2);;
    for G1 in Gs1 do
        G1gens := GeneratorsOfGroup(G1);;
        homs := AllHomomorphismClasses(G1,G1);;
        for G2 in Gs2 do
            iso := IsomorphismGroups(G1,G2);;
            if not iso = fail then
                for hom in homs do
                    if IsBijective(hom) then
                        gens := [];;
                        for g1 in G1gens do
                            g2 := Image(iso,Image(hom,g1));;
                            Append(gens,[Image(e1,g1)*Image(e2,g2)]);;
                        od;
                        G := Group(gens);;
                        AppendTo(filename,Size(G),"/",G,"\n");;
                    fi;
                od;
            fi;
        od;
    od;
end;;

for N1 in [3..15] do
    for N2 in [3..15] do
        if N1 <= N2 then
            if not (N1 = 12 and N2 = 12) then
                if N1 = 12 then;
                    ValidPSM(N2,N1);;
                fi;
                if not (N1 = 12) then
                    ValidPSM(N1,N2);;
                fi;
            fi;
        fi;
    od;
od;
