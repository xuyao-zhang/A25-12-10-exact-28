// Independent first-stage check. Matrices are reduced modulo a prime greater
// than the Hadamard bound. All genuine positive definite cases are retained.
#include <array>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using I=int64_t;using U=uint64_t;
constexpr int p=2000003,maxdet=1679616;
int reciprocals[p],gram[8][8],modmat[8][8];
int mod(I x){int r=x%p;return r<0?r+p:r;}
struct Group {I scale;U required;unordered_map<I,U> levels;};
struct Choice {int g;I dividend,factor;};
vector<Group> groups;vector<vector<Choice>> eligible(maxdet+1);
void setup(){
    reciprocals[1]=1;
    for(int v=2;v<p;v++)reciprocals[v]=mod(-I(p/v)*reciprocals[p%v]);
    for(int v=1;v<p;v++)if(mod(I(v)*reciprocals[v])!=1)throw runtime_error("field");
    int a,b,c,d,k;I scale,sf;U required;ifstream in("work/fourtypes.dat");
    while(in>>a>>b>>c>>d>>scale>>sf>>required>>k){
        Group g{scale,required,{}};
        for(int j=0;j<k;j++){I z;U m;in>>z>>m;g.levels[z]=m;}
        unordered_map<I,bool> possible;
        for(I n=1;n*n*sf<=maxdet;n++){
            I det=n*n*sf,den=25*det,div=gcd(den,scale),f=scale/div;
            if(!possible.contains(f)){
                U acc=0;for(auto [num,bits]:g.levels)if(num%f==0)acc|=bits;
                possible[f]=(acc==required);
            }
            if(possible[f])eligible[det].push_back({(int)groups.size(),den/div,f});
        }
        groups.push_back(move(g));
    }
    if(groups.size()!=1820)throw runtime_error("missing group types");
}
I cases=0,output_count=0;ofstream out;
void process(int total){
    int four[8]={};for(int i=0;i<8;i++){
        int degree=0;
        for(int j=0;j<8;j++)if(i!=j){
            degree-=gram[i][j];
            if(gram[i][j]==-4){
                four[i]|=1<<j;
                for(int k=0;k<8;k++)if(k!=i&&k!=j&&gram[i][k]+gram[j][k]<-3)return;
            }}
        if(degree>24-total)return;
    }
    cases++;
    for(int i=0;i<8;i++)copy(gram[i],gram[i]+8,modmat[i]);
    int det=1;
    for(int k=0;k<8;k++){
        int pivot=mod(modmat[k][k]);if(!pivot)return;
        det=mod(I(det)*pivot);
        for(int i=k+1;i<8;i++){
            int factor=mod(I(reciprocals[pivot])*modmat[k][i]);
            if(!factor)continue;
            for(int j=i;j<8;j++)modmat[i][j]=mod(modmat[i][j]-I(factor)*modmat[k][j]);
        }
    }
    if(det>maxdet||eligible[det].empty())return;
    int a[8][16]={};
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){a[i][j]=mod(gram[i][j]);a[i][j+8]=int(i==j);}
    for(int k=0;k<8;k++){
        int inv=reciprocals[a[k][k]];
        for(int j=0;j<16;j++)a[k][j]=mod(I(inv)*a[k][j]);
        for(int i=0;i<8;i++)if(i!=k){int f=a[i][k];if(!f)continue;
            for(int j=0;j<16;j++)a[i][j]=mod(a[i][j]-I(f)*a[k][j]);}
    }
    I adj[8][8],rows[8]={},base=0;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){
        adj[i][j]=mod(I(det)*a[i][8+j]);rows[i]+=adj[i][j];base+=4*adj[i][j];
    }
    // Evaluate the integer quadratic form by updating in Gray-code order.
    vector<pair<int,I>> values;I proj=base,gradient[8];
    for(int i=0;i<8;i++)gradient[i]=-2*rows[i];
    int prev=0;
    for(int ix=0;ix<256;ix++){
        int m=ix^(ix>>1);
        if(ix){int f=countr_zero((unsigned)(m^prev));int change=(m&(1<<f))?5:-5;
            proj+=2*change*gradient[f]+25*adj[f][f];
            for(int j=0;j<8;j++)gradient[j]+=change*adj[j][f];}
        prev=m;if(proj<0||proj>25LL*det)continue;
        bool ok=true;for(int j=0;j<8;j++)if((m>>j&1)&&(m&four[j]))ok=false;
        if(ok)values.emplace_back(m,proj);
    }
    for(auto o:eligible[det]){
        const Group &g=groups[o.g];U mask=0;int ones=0,zeros=0,count=0;
        for(auto [x,n]:values)if(n%o.dividend==0){
            auto it=g.levels.find((n/o.dividend)*o.factor);
            if(it!=g.levels.end()){count++;ones|=x;zeros|=(255^x);mask|=it->second;}
        }
        if(count>=9&&ones==255&&zeros==255&&mask==g.required){
            output_count++;out<<o.g<<" "<<det<<" ";
            for(int i=1;i<8;i++)for(int j=0;j<i;j++)out<<-gram[i][j];out<<"\n";
        }
    }
}
vector<pair<int,int>> edges;
void decorate(int k,int spare,int used){
    if(k==(int)edges.size()){process(used);return;}
    auto [i,j]=edges[k];
    for(int n=0;n<=min(spare,3);n++){
        gram[i][j]=gram[j][i]=-1-n;decorate(k+1,spare-n,used+n);
    }
}
int main(){
    setup();out.open("work/modscan.hits");ifstream in("work/independent8.g6");string line;int graph_count=0;
    while(in>>line){
        for(int i=0;i<8;i++){fill(gram[i],gram[i]+8,0);gram[i][i]=6;}
        edges.clear();int b=0;
        for(int i=1;i<8;i++)for(int j=0;j<i;j++,b++)
            if(((line[1+b/6]-63)>>(5-b%6))&1)edges.emplace_back(i,j);
        reverse(edges.begin(),edges.end());int e=edges.size();if(e<=17)decorate(0,17-e,e);
        if(++graph_count%2000==0)cout<<graph_count<<" graphs, "<<cases<<" matrices"<<endl;
    }
    if(graph_count!=12346)throw runtime_error("incomplete catalogue");
    cout<<"Independent modular scan: "<<cases<<" matrices, "<<output_count<<" candidate rows."<<endl;
}
