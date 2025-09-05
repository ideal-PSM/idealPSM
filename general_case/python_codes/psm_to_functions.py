from lib import *

for N1 in range(3, 16):
    for N2 in range(3, 16):
        input_filename = f"../Group_enum/{N1}_{N2}_PSM.txt"
        output_filename = f"../Candidates/{N1}_{N2}_Functions.txt"
        output_filename_formemo = f"../AllFunctions/{N1}_{N2}_Functions_withNote.md"
        try:
            contents = preprocessing(input_filename)
            Gs = []
            for content in tqdm.tqdm(contents):
                sizeG, gens = content.split("/")
                G = Group(N1, N2, gens)
                G.size = int(sizeG)
                Gs.append(G)
            save_functions(output_filename, Gs)
            save_functions(output_filename_formemo, Gs)
        except:
            continue