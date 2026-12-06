// Vertex extension generates simple graphs up to isomorphism on at most eight vertices.
// Canonical key: sort the vertices by degree, then minimize over all tie permutations.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
int edge(int a,int b){if(a<b)swap(a,b);return a*(a-1)/2+b;}
uint32_t canonical(uint32_t mask,int n){
    int degrees[8]={},matrix[8][8]={};
    for(int i=1;i<n;i++)for(int j=0;j<i;j++)if(mask>>edge(i,j)&1){
        ++degrees[i];++degrees[j];matrix[i][j]=matrix[j][i]=1;}
    vector<int> order(n);for(int i=0;i<n;i++)order[i]=i;
    sort(order.begin(),order.end(),[&](int i,int j){return degrees[i]<degrees[j]||(degrees[i]==degrees[j]&&i<j);});
    vector<pair<int,int>> ties;
    for(int i=0;i<n;){int j=i+1;while(j<n&&degrees[order[i]]==degrees[order[j]])j++;
        if(j-i>1)ties.emplace_back(i,j);i=j;}
    uint32_t best=UINT32_MAX;
    auto visit=[&](auto& self,int k)->void{
        if(k==(int)ties.size()){
            uint32_t key=0;
            for(int i=n-1;i>=1;i--)for(int j=i-1;j>=0;j--)key=(key<<1)|matrix[order[i]][order[j]];
            best=min(best,key);return;
        }
        auto [a,b]=ties[k];do{self(self,k+1);}while(next_permutation(order.begin()+a,order.begin()+b));
    };
    visit(visit,0);return best;
}
int main(){
    set<uint32_t> current{0};
    for(int n=2;n<=8;n++){
        set<uint32_t> next;
        for(auto m:current)for(uint32_t neighbors=0;neighbors<(1u<<(n-1));neighbors++)
            next.insert(canonical(m|(neighbors<<((n-1)*(n-2)/2)),n));
        current.swap(next);cout<<n<<" vertices: "<<current.size()<<" simple graphs"<<endl;
    }
    if(current.size()!=12346)throw runtime_error("catalogue count");
    ofstream out("work/independent8.g6");
    for(auto m:current){
        out<<'G';for(int k=0;k<30;k+=6){
            int v=0;for(int j=0;j<6;j++)v=(v<<1)|((m>>(k+j))&1);out<<char(63+v);
        }out<<"\n";
    }
}
