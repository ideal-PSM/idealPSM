class Permutation:
    def __init__(self, pi_string: str, deg:int):
        self.deg = deg 
        self.pi = [i for i in range(self.deg)] # self.pi[i] = pi(i)
        pi_string = pi_string.replace(" ","")
        pi_string = pi_string[1:-1]
        cycles = pi_string.split(")(")
        for cycle in cycles:
            indices = cycle.split(",")
            s = len(indices) # length of the cycle
            for i in range(s):
                self.pi[int(indices[i])-1] = int(indices[(i+1) % s])-1 # modify index (1-index in GAP -> 0-index in Python)
class PermutationGroup:
    def __init__(self,line:str,deg:int):
        # Take strings (size + generators) outputed by GAP as input
        self.deg = deg
        # size
        size,gens_string = line.split("/")
        self.size = int(size[5:])
        # generators
        gens_string = gens_string.replace(" ","") 
        gens_string = gens_string.replace("\n","") 
        self.gens_string = gens_string
        gens_string = gens_string.replace("[","") 
        gens_string = gens_string.replace("]","") 
        gens_string = gens_string.replace("),(",")),((") 
        gens = gens_string.split("),(")
        self.gens = []
        for i in range(len(gens)):
            if gens[i] == "()":
                continue
            self.gens.append(Permutation(gens[i],deg))
    def print(self, file = None):
        out = f"deg : {self.deg}, size : {self.size}, gens : "+self.gens_string
        if file == None:
            print(out)
        else:
            print(out,file=file)
    def print_generator(self, file = None):
        out = f"{len(self.gens)}\n"
        for i in range(len(self.gens)):
            for pos in self.gens[i].pi:
                out += f"{pos} "
            out +=  "\n"
        if file == None:
            print(out,end="")
        else:
            print(out,file=file,end="")

def process_file(n:int) -> list[PermutationGroup]:
    """ 
    Make list of permutation groups from output file of Transitive_enum.g
    Args:
        n (int): degree of the permutation group

    Returns:
        list[PermutationGroup]: list of permutation groups
    """
    with open(f"./inputFiles/{n}.txt") as f:
        num = int(f.readline())
        Gs = [0] * num
        for i in range(num):
            line = f.readline()
            Gs[i] = PermutationGroup(line,n)
    return Gs
        
if __name__ == "__main__":
    for n in range(3,32):
        with open(f"cpp/input/forcpp_{n}.txt","w") as f:
            Gs = process_file(n)
            print(len(Gs),file = f)
            for G in Gs:
                G.print_generator(f)
