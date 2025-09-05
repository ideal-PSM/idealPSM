import ast
from math import factorial
import itertools
import tqdm


class UnionFind:
    def __init__(self, N):
        self.N = N
        self.num_group = N
        self.parent = [i for i in range(N)]

    def root(self, x):
        if self.parent[x] == x:
            return x
        self.parent[x] = self.root(self.parent[x])
        return self.parent[x]

    def unite(self, x, y):
        root_x = self.root(x)
        root_y = self.root(y)
        if root_x != root_y:
            self.parent[root_x] = root_y
            self.num_group -= 1

    def labeling(self):
        root_dic = {}
        label = 0
        for x in range(self.N):
            if self.root(x) == x:
                root_dic[x] = label
                label += 1
        return [root_dic[self.root(x)] for x in range(self.N)]


class Group:
    def __init__(self, N1, N2, gens):
        self.N1 = N1
        self.N2 = N2
        self.original_gens = gens
        self.gens = self.from_string(gens)
        self.calc_F()

    def from_string(self, gens):
        gens = gens.replace("),(", ") (").split()
        gen_perms = []
        for gen in gens:
            cycles = gen.replace(")(", ") (").split()
            perm = [i for i in range(self.N1 + self.N2)]
            for cycle in cycles:
                cycle = list(ast.literal_eval(cycle))
                for i in range(len(cycle) - 1):
                    perm[cycle[i] - 1] = cycle[i + 1] - 1
                perm[cycle[len(cycle) - 1] - 1] = cycle[0] - 1
            gen_perms.append(perm)
        return gen_perms

    def calc_F(self):
        UF = UnionFind(self.N1 * self.N2)
        for gen in self.gens:
            for x in range(self.N1):
                for y in range(self.N2):
                    preimage = x * self.N2 + y
                    image = gen[x] * self.N2 + gen[y + self.N1] - self.N1
                    UF.unite(preimage, image)
        self.F = UF.labeling()
        self.Type = [0] * UF.num_group
        for i in range(UF.num_group):
            self.Type[i] = self.F.count(i)
        self.Type.sort()

        self.row_vectors = [0] * self.N1
        self.column_vectors = [0] * self.N2
        num_types = len(self.Type)
        for x in range(self.N1):
            val = 0
            for y in range(self.N2):
                val += self.F[x * self.N2 + y]
                val *= num_types
            self.row_vectors[x] = val
        for y in range(self.N2):
            val = 0
            for x in range(self.N1):
                val += self.F[x * self.N2 + y]
                val *= num_types
            self.column_vectors[y] = val

    def print_F(self):
        for x in range(self.N1):
            for y in range(self.N2):
                print(self.F[x * self.N2 + y], end=",")
            print("")
        print("")

    def is_duplicated(self):
        N1 = self.N1
        N2 = self.N2
        F = self.F
        for x in range(N1):
            for xx in range(x):
                flag = True
                for y in range(N2):
                    if F[x * N2 + y] != F[xx * N2 + y]:
                        flag = False
                        break
                if flag:
                    return True
        for y in range(N2):
            for yy in range(y):
                flag = True
                for x in range(N1):
                    if F[x * N2 + y] != F[x * N2 + yy]:
                        flag = False
                if flag:
                    return True
        return False

    def __lt__(self, other):
        if self.Type < other.Type:
            return True
        elif self.Type > other.Type:
            return False
        else:
            return self.size < other.size

    def size_Gtilde(self):
        if self.N1 == self.N2 and self.Type == [self.N1, self.N1**2 - self.N1]:
            return factorial(self.N1)
        complexity = 1
        max_N = max(self.N1, self.N2)
        for x in self.Type:
            complexity *= factorial(x // max_N)
        if complexity * self.N1 * self.N2 > 100000000:
            return None
        if self.N1 <= self.N2:
            index_list = [0] * len(self.Type)
            for val in range(len(self.Type)):
                index_list[val] = []
                for x in range(self.N1):
                    if self.F[x * self.N2] == val:
                        index_list[val].append(x)
            each_perm_list = [
                list(itertools.permutations(index_list[val]))
                for val in range(len(self.Type))
            ]
            counter = 0
            for pseudo_perm in itertools.product(*each_perm_list):
                perm = [0] * self.N1
                for val in range(len(self.Type)):
                    for i in range(len(index_list[val])):
                        perm[index_list[val][i]] = pseudo_perm[val][i]
                if self._check(perm, "X"):
                    counter += 1
            return counter * self.N2
        else:
            index_list = [0] * len(self.Type)
            for val in range(len(self.Type)):
                index_list[val] = []
                for y in range(self.N2):
                    if self.F[y] == val:
                        index_list[val].append(y)
            each_perm_list = [
                list(itertools.permutations(index_list[val]))
                for val in range(len(self.Type))
            ]
            counter = 0
            for pseudo_perm in itertools.product(*each_perm_list):
                perm = [0] * self.N2
                for val in range(len(self.Type)):
                    for i in range(len(index_list[val])):
                        perm[index_list[val][i]] = pseudo_perm[val][i]
                if self._check(perm, "Y"):
                    counter += 1
            return counter * self.N1

    def _check(self, perm, axis):
        num_types = len(self.Type)
        if axis == "X":
            for y in range(self.N2):
                val = 0
                for x in range(self.N1):
                    val += self.F[perm[x] * self.N2 + y]
                    val *= num_types
                if val not in self.column_vectors:
                    return False
            return True
        else:
            for x in range(self.N1):
                val = 0
                for y in range(self.N2):
                    val += self.F[x * self.N2 + perm[y]]
                    val *= num_types
                if val not in self.row_vectors:
                    return False
            return True


def preprocessing(filename):
    try:
        with open(filename, "r") as f:
            lines = f.readlines()
            content = ""
            for line in lines:
                content += line
        content = content.replace("\n", "")
        content = content.replace(" ", "")
        if content == "":
            return []
        content = content.replace("])", "\n")
        content = content[:-1]
        content = content.replace("Group([", "")
        return content.split("\n")
    except Exception:
        return []


def save_functions(filename, Gs):
    Gs.sort()
    Gs.reverse()
    with open(filename, "w") as f:
        content = ""
        for G in Gs:
            content += f"size:{G.size}\ngens:{G.original_gens}\n"
            content += f"Type:{G.Type}\n"
            for x in range(G.N1):
                for y in range(G.N2):
                    content += f"{G.F[x*G.N2 + y]},"
                content += "\n"
            content += "\n"
        f.write(content)


def save_groups(filename, Gs):
    Gs.sort()
    Gs.reverse()
    with open(filename, "w") as f:
        content = "Gs := ["
        for G in Gs:
            content += f"Group([{G.original_gens}]),\n"
        content = content[:-1]
        content += "];;"
        f.write(content)


def enum_Gs(N):
    input_filename = f"../GAP_output/{N}_{N}_PSM.txt"
    contents = preprocessing(input_filename)
    Gs = []

    for content in tqdm.tqdm(contents):
        sizeG, gens = content.split("/")
        G = Group(N, N, gens)
        G.size = int(sizeG)
        if G.is_duplicated():
            continue
        size_Gtilde = G.size_Gtilde()
        if size_Gtilde:
            if size_Gtilde == G.size:
                Gs.append(G)
        else:
            Gs.append(G)
    return Gs


def Division(G1: Group, G2: Group):
    # F_G1がF_G2の細分になっている場合，X,Y上の置換を返す．そうでなければNone
    if G1.N1 != G2.N1 or G1.N2 != G2.N2:
        return None
    N1 = G1.N1
    N2 = G1.N2
    if len(G1.Type) <= len(G2.Type):
        return None
    if factorial(min(N1, N2)) > 100000000:
        return -1

    mappings = []
    if N1 <= N2:
        for m in itertools.permutations(range(N1)):
            val_mapping = [-1] * len(G1.Type)
            flag = True
            for i in range(N1):
                G1_val = G1.F[m[i] * N2]
                G2_val = G2.F[i * N2]
                if val_mapping[G1_val] == -1:
                    val_mapping[G1_val] = G2_val
                elif val_mapping[G1_val] != G2_val:
                    flag = False
                    break
            if not flag:
                continue

            flag = True
            Y_mapping = [-1] * N2
            Y_mapping[0] = 0
            vecs = []
            for y in range(1, N2):
                vec_val = 0
                for xx in range(N1):
                    x = m[xx]
                    vec_val += val_mapping[G1.F[x * N2 + y]]
                    vec_val *= len(G2.Type)
                if vec_val not in G2.column_vectors:
                    flag = False
                    break
                elif vec_val in vecs:
                    flag = False
                    break
                else:
                    vecs.append(vec_val)
                    Y_mapping[y] = G2.column_vectors.index(vec_val)
            if flag:
                mappings.append((m, Y_mapping))
        if len(mappings) == 0:
            return None
        return mappings
    else:
        for m in itertools.permutations(range(N2)):
            val_mapping = [-1] * len(G1.Type)
            flag = True
            for i in range(N2):
                G1_val = G1.F[m[i]]
                G2_val = G2.F[i]
                if val_mapping[G1_val] == -1:
                    val_mapping[G1_val] = G2_val
                elif val_mapping[G1_val] != G2_val:
                    flag = False
                    continue
            if flag:
                continue
            flag = True
            X_mapping = [-1] * N1
            X_mapping[0] = 0
            vecs = []
            for x in range(1, N1):
                vec_val = 0
                for yy in range(N2):
                    y = m[yy]
                    vec_val += val_mapping[G1.F[x * N2 + y]]
                    vec_val *= len(G2.Type)
                if vec_val not in G2.row_vectors:
                    flag = False
                    continue
                elif vec_val in vecs:
                    flag = False
                    break
                else:
                    X_mapping[y] = G2.row_vectors.index(vec_val)
                    vecs.append(vec_val)
            if flag:
                mappings.append((m, Y_mapping))
        if len(mappings) == 0:
            return None
        return mappings


def division_check(N):
    input_filename = f"{N}_{N}_Functions_withNote.md"
    Gs: list[Group] = []
    with open(input_filename, "r") as f:
        lines = f.readlines()
        for line in lines:
            if line[0] == "g":
                gens = line[5:-1]
                Gs.append(Group(N, N, gens))

    content = ""
    parents = [[] for _ in range(len(Gs))]
    for i in tqdm.tqdm(range(len(Gs) - 1, -1, -1)):
        G1 = Gs[i]
        content += f"{i} :{G1.original_gens}, Type={G1.Type}\n"
        for j in tqdm.tqdm(range(len(Gs)), leave=False):
            G2 = Gs[j]
            flag = False
            for p in parents[i]:
                parents[i] += parents[p]
                if j in parents[p]:
                    flag = True
            if flag:
                continue
            mappings = Division(G2, G1)
            if mappings:
                for mapping in mappings:
                    content += f"  {j}:{mapping}\n"
                    if mapping != -1:
                        parents[i].append(j)
                        break
    output_file = f"./Division_check/{N}_{N}.txt"
    with open(output_file, "w") as f:
        f.write(content)
