#define A25_REUSE_SCAN
#include "scan8.cpp"
I adj8[N][N],D,diagval[256],quadcount=0,restored=0,covercount=0,xorcount=0;
int delta[8],budget,valid_g;
I rowtotal[8],sumvec[256];
U cov[256],columns[512],rhs0;
ofstream finalists("work/restore.hits");
string graphstr;
U features(int mask){
    U x=1|((U)mask<<1);int k=10;
    for(int i=1;i<9;i++)for(int j=0;j<i;j++,k++)
        if((mask>>i&1)&&(mask>>j&1))x|=1ULL<<k;
    return x;
}
void check9(int sum){
    quadcount++;I linear[8]={},w=0;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++)linear[i]+=adj8[i][j]*delta[j];
    for(int i=0;i<8;i++)w+=linear[i];
    I c=2*(D+w);if(c%5)return;c/=5;
    int supported[256],nn=0,uni=0,all=511;U covered=0;
    sumvec[0]=0;
    for(int m=0;m<256;m++){
        if(m)sumvec[m]=sumvec[m&(m-1)]+linear[countr_zero((unsigned)m)];
        if(!cov[m])continue;
        I val=c-sumvec[m];if(val!=0&&val!=D)continue;
        int mask=m|((val==D)?256:0);
        supported[nn++]=mask;uni|=mask;all&=mask;covered|=cov[m];
    }
    if(nn<9||uni!=511||all||covered!=types[valid_g].all)return;
    covercount++;
    U piv[46]={};for(int j=0;j<nn;j++){
        U x=columns[supported[j]];
        while(x){int bit=countr_zero(x);if(!piv[bit]){piv[bit]=x;break;}x^=piv[bit];}
    }
    U rhs=rhs0;
    for(int i=0;i<8;i++)if(delta[i]&1)rhs|=1ULL<<(38+i);
    while(rhs){int bit=countr_zero(rhs);if(!piv[bit])return;rhs^=piv[bit];}
    xorcount++;
    finalists<<valid_g<<" "<<D<<" "<<graphstr<<" ";
    for(int x:delta)finalists<<x;
    finalists<<" "<<nn<<"\n";
}
void extend(int i,int sum,I quad,bool hasfour){
    if(i==8){
        if(sum<7||quad!=6*D)return;
        for(int k=0;k<8;k++)if(deg[k]+delta[k]>sum)return;
        check9(sum);return;
    }
    I cross=0;for(int j=0;j<i;j++)cross+=adj8[i][j]*delta[j];
    for(int x=0;x<=4&&sum+x<=budget;x++){
        if(x==4&&hasfour)break;
        bool ok=true;for(int j=0;j<i;j++){
            int z=-h[i][j],y=delta[j];
            if((x==4&&z+y>3)||(y==4&&z+x>3)||(z==4&&x+y>3)){ok=false;break;}
        }
        if(!ok)continue;
        I q=quad+x*(2*cross+x*adj8[i][i]);if(q>6*D)break;
        delta[i]=x;extend(i+1,sum+x,q,hasfour||x==4);
    }
}
int main(int argc,char**argv){
    prepare();ifstream in(argc>1?argv[1]:"work/scan8.hits");
    if(!in)throw runtime_error("missing scan results");
    for(int m=0;m<512;m++)columns[m]=features(m);
    while(in>>valid_g>>D>>graphstr){
        fill(deg,deg+8,0);budget=24;rhs0=1;int p=0;
        for(int i=0;i<8;i++){h[i][i]=6;
            for(int j=0;j<i;j++,p++){
                int z=graphstr[p]-'0';h[i][j]=h[j][i]=-z;deg[i]+=z;deg[j]+=z;budget-=z;
                if(z&1)rhs0|=1ULL<<(10+p);
            }}
        if(determinant()!=D)throw runtime_error("determinant mismatch");
        adjugate(adj8);auto &t=types[valid_g];
        I den=25*D,g=gcd(den,t.scale),step=den/g,mult=t.scale/g;
        for(int m=0;m<256;m++){
            cov[m]=0;bool good=true;I n=0;
            for(int i=0;i<8;i++)for(int j=0;j<8;j++){
                int a=m>>i&1,b=m>>j&1;if(a&&b&&h[i][j]==-4)good=false;
                n+=(5*a-2)*(5*b-2)*adj8[i][j];
            }
            if(good&&n<=25*D&&n%step==0){auto it=t.lookup.find(n/step*mult);if(it!=t.lookup.end())cov[m]=it->second;}
        }
        extend(0,0,0,false);restored++;
    }
    cout<<"cases "<<restored<<" squared-norm candidates "<<quadcount<<" covered "<<covercount<<" parity survivors "<<xorcount<<endl;
}
