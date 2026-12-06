#include <algorithm>
#include <array>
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
using I=int64_t; using U=uint64_t;
constexpr int N=8, bound=1679616;
struct Type { I scale; U all; unordered_map<I,U> lookup; };
struct Option {int group; I step,mult;};
vector<Type> types;
vector<vector<Option>> options(bound+1);
I h[N][N],deg[N]; vector<pair<int,int>> edges;
ofstream found;
I tested=0,squareOK=0,hitforms=0,hits=0;
void prepare(){
    ifstream in("work/fourtypes.dat");int a,b,c,d,count;I scale,sf;U all;
    while(in>>a>>b>>c>>d>>scale>>sf>>all>>count){
        Type t{scale,all,{}};int id=types.size();
        for(int i=0;i<count;i++){I q;U mask;in>>q>>mask;t.lookup[q]=mask;}
        unordered_map<I,bool> viable;
        for(I k=1;k*k*sf<=bound;k++){
            I det=k*k*sf,den=25*det,g=gcd(den,scale),mult=scale/g,step=den/g;
            if(!viable.contains(mult)){U cover=0; for(auto [q,m]:t.lookup)if(q%mult==0)cover|=m;
                viable[mult]=(cover==all);}
            if(viable[mult])options[det].push_back({id,step,mult});
        }
        types.push_back(move(t));
    }
    if(types.size()!=1820)throw runtime_error("type input");
}
I determinant(){
    I a[N][N];for(int i=0;i<N;i++)copy(h[i],h[i]+N,a[i]);I prev=1;
    for(int k=0;k<N-1;k++){
        I pivot=a[k][k];if(pivot<=0)return 0;
        for(int i=k+1;i<N;i++)for(int j=i;j<N;j++)a[i][j]=(a[i][j]*pivot-a[k][i]*a[k][j])/prev;
        prev=pivot;
    }
    return a[N-1][N-1];
}
void adjugate(I adj[N][N]){
    I a[N][2*N]={};for(int i=0;i<N;i++)for(int j=0;j<N;j++){a[i][j]=h[i][j];a[i][N+j]=(i==j);}
    I prev=1;
    for(int k=0;k<N;k++){
        I p=a[k][k];
        for(int i=0;i<N;i++)if(i!=k){
            I f=a[i][k];
            for(int j=0;j<2*N;j++)if(j!=k)a[i][j]=(a[i][j]*p-f*a[k][j])/prev;
            a[i][k]=0;
        }
        prev=p;
    }
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)adj[i][j]=a[i][N+j];
}
void screen(int total){
    if(*max_element(deg,deg+N)>24-total)return;
    tested++;I det=determinant();
    if(det<=0||det>bound||options[det].empty())return;
    squareOK++;I adj[N][N];adjugate(adj);
    I val[256],row[N]={},initial=0;
    int disjoint[N]={};
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){
        initial+=4*adj[i][j];row[i]+=adj[i][j];if(h[i][j]==-4)disjoint[i]|=1<<j;
    }
    val[0]=initial;bool valid[256]={true};
    for(int m=1;m<256;m++){
        int i=countr_zero((unsigned)m),r=m&(m-1);I z=0;
        for(int bits=r;bits;bits&=bits-1)z+=adj[i][countr_zero((unsigned)bits)];
        val[m]=val[r]-20*row[i]+25*adj[i][i]+50*z;
        valid[m]=valid[r]&&!(disjoint[i]&r);
    }
    bool counted=false;
    for(auto o:options[det]){
        auto& t=types[o.group];U cover=0;int seen=0,unionmask=0,intersection=255;
        for(int m=0;m<256;m++)if(valid[m]&&val[m]>=0&&val[m]<=25*det&&val[m]%o.step==0){
            auto it=t.lookup.find((val[m]/o.step)*o.mult);
            if(it==t.lookup.end())continue;
            cover|=it->second;seen++;unionmask|=m;intersection&=m;
        }
        if(seen<9||cover!=t.all||unionmask!=255||intersection)continue;
        if(!counted){hitforms++;counted=true;}hits++;
        found<<o.group<<" "<<det<<" ";
        for(int i=1;i<N;i++)for(int j=0;j<i;j++)found<<char('0'-h[i][j]);
        found<<"\n";
    }
}
void assign(int at,int remaining,int total){
    if(at==(int)edges.size()){screen(total);return;}
    auto [a,b]=edges[at];int limit=min(4,remaining-int(edges.size())+at+1);
    for(int x=1;x<=limit;x++){
        bool ok=true;
        for(int j=0;j<N;j++)if(j!=a&&j!=b){
            if((x==4&&-h[a][j]-h[b][j]>3)||(h[a][j]==-4&&x-h[b][j]>3)||(h[b][j]==-4&&x-h[a][j]>3)){ok=false;break;}
        }
        if(!ok)continue;
        h[a][b]=h[b][a]=-x;deg[a]+=x;deg[b]+=x;
        assign(at+1,remaining-x,total+x);
        h[a][b]=h[b][a]=0;deg[a]-=x;deg[b]-=x;
    }
}
#ifndef A25_REUSE_SCAN
int main(){
    found.open("work/scan8.hits");prepare();ifstream in("work/graph8.g6");string s;int n=0;
    for(int i=0;i<N;i++)h[i][i]=6;
    while(in>>s){
        if(s.size()!=6||s[0]!='G')throw runtime_error("graph6 input");
        edges.clear();int k=0;
        for(int i=1;i<N;i++)for(int j=0;j<i;j++,k++)if(((s[1+k/6]-63)>>(5-k%6))&1)edges.push_back({i,j});
        if(edges.size()<=17)assign(0,17,0);
        if(++n%1000==0){found.flush();cout<<n<<" "<<tested<<" "<<squareOK<<" "<<hitforms<<" "<<hits<<endl;}
    }
    if(n!=12346)throw runtime_error("graph count");
    cout<<"DONE "<<n<<" "<<tested<<" "<<squareOK<<" "<<hitforms<<" "<<hits<<endl;
    return 0;
}
#endif
