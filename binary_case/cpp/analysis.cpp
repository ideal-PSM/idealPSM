#include <iostream>
#include <vector>
#include <fstream>
#include <set>
#include <queue>

using namespace std;

struct Permutation{
    int n;
    vector<int> pi;
    Permutation(){};
    Permutation(int _n, vector<int> &_pi): n(_n), pi(_pi){}
    Permutation(int _n, ifstream &ifs): n(_n){
        pi = vector<int>(n);
        for(int i=0;i<n;i++){
            ifs >> pi[i];
        }
    }
    uint64_t apply(uint64_t x){
        vector<uint64_t> vec(n);
        for(int i=0;i<n;i++){
            vec[i] = x % 2;
            x /= 2;
        }
        uint64_t ans=0;
        for(int i=0;i<n;i++){
            ans += vec[i] << pi[i];
        }
        return ans;
    }

};

struct PermutationGroup{
    int n; // degree
    vector<Permutation> gens; // generators
    PermutationGroup(){};
    PermutationGroup(int _n, vector<Permutation> &_gens): n(_n), gens(_gens){}
    PermutationGroup(int _n, ifstream &ifs): n(_n){
        int num_gen;
        ifs >> num_gen;
        gens = vector<Permutation>(num_gen);
        for(int i=0;i<num_gen;i++){
            gens[i] = Permutation(n,ifs);
        }
    }
};

struct UnionFind{
    uint64_t num_nodes; 
    vector<uint64_t> parents;
    vector<uint64_t> size;
    UnionFind(){};
    UnionFind(uint64_t n): num_nodes(n){
        parents = vector<uint64_t>(num_nodes);
        size = vector<uint64_t>(num_nodes);
        for(uint64_t i=0;i<num_nodes;i++){
            parents[i] = i;
            size[i] = 1;
        }
    }
    uint64_t root(uint64_t x){
        if (parents[x] == x){
            return x;
        }
        uint64_t rt = root(parents[x]);
        parents[x] = rt;
        return rt;
    }
    bool is_same(uint64_t x, uint64_t y){
        return root(x) == root(y);
    }
    void unite(uint64_t x, uint64_t y){
        if (is_same(x,y)){
            return;
        }
        uint64_t rt_x = root(x);
        uint64_t rt_y = root(y);
        parents[rt_y] = rt_x;
        size[rt_x] += size[rt_y];
    }
};

struct Analyzer{
    int n; //degree of permutation groups
    uint64_t N1; // The number of vertices in UF1. 2^n
    uint64_t N2; // The number of vertices in UF2. n * 2^n
    PermutationGroup G; //transitive permutation group
    UnionFind UF1; //Vertices set : [2^n]. Edge defined by G.
    UnionFind UF2; //Vertices set : [2^n]. Edge defined by G.
    Analyzer(PermutationGroup &_G): G(_G){
        n = G.n;
        N1 = (((uint64_t)1) << n); 
        N2 = (((uint64_t)1) << n) * (uint64_t) n; 
        UF1 = UnionFind(N1);
        UF2 = UnionFind(N2);
        for (auto &&pi : G.gens){
            for (uint64_t i=0;i<N1;i++){
                uint64_t new_i = pi.apply(i);
                // i<->new_i is connected in UF1
                UF1.unite(i,new_i);
                for (int j=0;j<n;j++){
                    // (i,j)<->(new_i,pi.pi[j]) is connected in UF2
                    UF2.unite(_to_index(i,j),_to_index(new_i,pi.pi[j]));
                }
            }
        }
    }
    uint64_t _to_index(uint64_t x,int i){
        return x*(uint64_t)n + (uint64_t)i;
    }
    uint64_t _to_integer(uint64_t index){
        return index/(uint64_t)n;
    }
    bool is_IdealPSM(uint64_t rt){
        // Check whether the connected component of rt is PSM or not.
        // This code does not check whether the component is degenerate or not.
        // Assume followings for simplicity:
        // d : hamming weight of rt.
        // 1. log n<=UF1.size[rt]<=n (Corresponds to |X_0|<=|X_1|.)
        // 2. 1< d <= n/2. (d=1 corresponds to equality function.)
        if (UF1.parents[rt] != rt){
            return false;
        }
        if (UF1.size[rt] > n || (1<<UF1.size[rt]) < n){
            // does not satisfy the condition 1
            return false;
        }
        int d = _hamming_weight(rt);
        if (d<=1 || 2*d>n){
            // does not satisfy the condition 1
            return false;
        }
        uint64_t temp = rt;
        for(int i=0;i<n;i++){
            int b = temp%2;
            temp /= 2;
            if (UF2.size[UF2.root(_to_index(rt,i))] != UF1.size[rt] * (b * d + (1-b)*(n-d))){
                return false;
            }
        }
        return true;        
    }
    int _hamming_weight(uint64_t x){
        int w = 0;
        for (int i=0;i<n;i++){
            w += x%2;
            x /= 2;
        }
        return w;
    }
    void output_IdealPSMs(ofstream &ofs){
        // output an ideal PSM as a truth table 
        for (uint64_t rt = 0;rt < N1;rt++){
            if (is_IdealPSM(rt)){
                _create_function_set(rt,ofs);
            }
        }
        return;
    }
    void _create_function_set(uint64_t rt,ofstream &ofs){
        set<uint64_t> vals;
        queue<uint64_t> unprocess;
        vals.insert(rt);
        unprocess.push(rt);
        while(!unprocess.empty()){
            uint64_t x = unprocess.front();
            unprocess.pop();
            for (auto &&pi : G.gens){
                uint64_t new_x = pi.apply(x);
                if (vals.find(new_x) == vals.end()){
                    vals.insert(new_x);
                    unprocess.push(new_x);
                }
            }
        }
        // degeneration check
        vector<uint64_t> row_vector(n);
        for (auto &&x : vals){
            uint64_t temp = x;
            for(int i=0;i<n;i++){
                row_vector[i] = 2*row_vector[i] + (temp%2);
                temp = temp/2;
            }
        }
        set<uint64_t> redundancy_check;
        for(int i=0;i<n;i++){
            redundancy_check.insert(row_vector[i]);
        }
        if(redundancy_check.size() != n){
            return;
        }else{
            for (auto &&x : vals){
                uint64_t temp = x;
                for(int i=0;i<n;i++){
                    ofs << temp%2 << " ";
                    temp /= 2;
                }ofs<<endl;
            }ofs<<endl;
            return;
        }
    }
};

void analyze(int n, ifstream &ifs,ofstream &ofs){
    // Format of the file
    // First line : number of transitive permutation group
    // Following : Repetation of PermutationGroup
    int num_groups;
    ifs >> num_groups;
    ofs<<num_groups<<endl;
    cout <<n<<" "<< num_groups<< " groups:"<<endl;
    for(int i=0;i<num_groups;i++){
        if( (i % (num_groups/10 + 1)) == 0){
            cout << "O" << flush;
        }
        ofs<<i<<" ----------------"<<endl;
        PermutationGroup G(n,ifs);
        Analyzer A(G);
        A.output_IdealPSMs(ofs);
    }cout<<" done"<<endl;
    return ;
}

int main(){
    for (int i=20;i<24;i++){
        ifstream ifs("input/forcpp_"+to_string(i)+".txt");
        ofstream ofs("Candidates/"+to_string(i)+".txt");
        analyze(i,ifs,ofs);
        ifs.close();
        ofs.close();
    }
    return 0;
}