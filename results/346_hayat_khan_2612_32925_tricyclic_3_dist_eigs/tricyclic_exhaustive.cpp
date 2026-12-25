// Independent clean-room finite search. Compile with g++ -O3 -std=c++17.
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <string>
#include <cstdint>
#include <cstdlib>
#include <sstream>
#include <numeric>
using namespace std;
using E=pair<int,int>; using Tup=array<int,7>; using DD=array<array<int,5>,5>;
int q,m,lim,role=-1,task,shard=0,parts=1; vector<E> ed; vector<vector<int>> sym;
long long raw=0,passA=0,passB=0,tries=0,low=0,base=0,poscnt=0;
const int P=65521; int inv[P];
void fail(string s){cerr<<s<<endl;exit(2);}
void makegroup(){
 vector<int> v(q);iota(v.begin(),v.end(),0); do{
 vector<int> p(m);iota(p.begin(),p.end(),0);do{
 bool ok=true; for(int i=0;i<m&&ok;i++){auto [u,w]=ed[i];ok=(minmax(v[u],v[w])==minmax(ed[p[i]].first,ed[p[i]].second));}if(ok)sym.push_back(p);
 }while(next_permutation(p.begin(),p.end()));
 }while(next_permutation(v.begin(),v.end()));
 sort(sym.begin(),sym.end());sym.erase(unique(sym.begin(),sym.end()),sym.end());
}
DD floyd(const Tup &v,int used){
 DD d{};int n=q;for(int i=0;i<n;i++)for(int j=0;j<n;j++)d[i][j]=(i==j?0:999);
 for(int i=0;i<used;i++){auto [a,b]=ed[i];d[b][a]=d[a][b]=min(d[a][b],v[i]);}
 for(int k=0;k<n;k++)for(int i=0;i<n;i++)for(int j=0;j<n;j++)d[i][j]=min(d[i][j],d[i][k]+d[k][j]);return d;
}
bool Aok(int l,int d){return l-d<4||l+d<9;}
uint32_t tbl[45][89]{},full[45]{};
uint32_t remaining(int a,int b,int l,const DD& d,int n){
 if(l<7)return 0; unsigned rem=full[l];
 for(int u=0;u<n&&rem;u++)if(d[a][b]<l||(u!=a&&u!=b)) rem&=~tbl[l][44+d[u][b]-d[u][a]];
 return rem;
}
struct Graph{
 Graph(int order,const string& line):n(order),dist(order*order,99){int h=0,k;for(int i=0;i<n;i++)dist[i*n+i]=0;int cnt=0;for(int j=1;j<n;j++)for(int i=0;i<j;i++){if((line[1+h/6]-63)&(32>>(h%6))){dist[i*n+j]=dist[j*n+i]=1;cnt++;}h++;}if(cnt!=n+2)fail("graph6 size");for(int k=0;k<n;k++)for(int i=0;i<n;i++)for(int j=0;j<n;j++)dist[i*n+j]=min<int>(dist[i*n+j],dist[i*n+k]+dist[k*n+j]);if(*max_element(dist.begin(),dist.end())==99)fail("graph6 disconnected");}
 int n;vector<unsigned char> dist; int supp=-1;
 Graph(const vector<E>& es,const Tup& v,int k,int nn,int s=-1):n(nn){
 vector<array<int,6>> nb(160);array<int,160> deg{};
 auto link=[&](int a,int b){nb[a][deg[a]++]=b;nb[b][deg[b]++]=a;};
 for(int i=0;i<k;i++){int a=es[i].first,b=es[i].second,u=a;for(int t=1;t<v[i];t++){int w=n++;if(i==k-1&&s==t)supp=w;link(u,w);u=w;}link(u,b);}
 if(n>=160)fail("bound");dist.resize(n*n);
 for(int i=0;i<n;i++){auto row=dist.data()+i*n;fill(row,row+n,255);row[i]=0;array<int,160> que;que[0]=i;int end=1;
 for(int h=0;h<end;h++){int u=que[h];for(int j=0;j<deg[u];j++){int w=nb[u][j];if(row[w]==255){row[w]=row[u]+1;que[end++]=w;}}}if(end!=n)fail("disconnected");}
 }
 Graph(const Graph& g,int z):n(g.n+1),dist(n*n){
 for(int i=0;i<n-1;i++){copy_n(g.dist.data()+i*g.n,g.n,dist.data()+i*n);dist[i*n+n-1]=dist[(n-1)*n+i]=1+g.dist[i*g.n+z];}
 }
 bool kry(int root,int K)const{
 int vs[5][160]{}, pivs[5]{},rows[5][5]{};bool used[5]{};
 if(root>=0)vs[0][root]=1;else for(int i=0;i<n;i++)vs[0][i]=((i+2)*(i+7)+19*i)%701;
 for(int k=1;k<K;k++)for(int i=0;i<n;i++){const auto *p=dist.data()+i*n; int64_t x=0;for(int j=0;j<n;j++)x+=int(p[j])*vs[k-1][j];vs[k][i]=x%P;}
 int rank=0;for(int i=0;i<n;i++){int a[5];for(int k=0;k<K;k++)a[k]=vs[k][i];for(int k=0;k<K;k++)if(a[k]){
 if(!used[k]){int z=inv[a[k]];for(int h=k;h<K;h++)rows[k][h]=int64_t(a[h])*z%P;used[k]=true;if(++rank==K)return true;break;}
 int z=a[k];for(int h=k;h<K;h++){int z2=(int64_t(z)*rows[k][h])%P;a[h]-=z2;if(a[h]<0)a[h]+=P;}
 }}return false;}
};
void check(const Graph& g,const Tup& v,int support){
 tries++;if(g.kry(0,4)||g.kry(-1,4))return;
 for(int i=1;i<g.n;i++)if(g.kry(i,4))return;
 // Neither modular failure nor a small rooted rank is an acceptance.
 cout<<"MATRIX "<<g.n<<' ';const char* hex="0123456789abcdef";
 for(auto b:g.dist){cout<<hex[b>>4]<<hex[b&15];}cout<<" role="<<task<<" support="<<support<<" lengths=";for(int i=0;i<m;i++)cout<<v[i]<<',';cout<<'\n';
}
void basic(const Tup& v){
 raw++;DD d=floyd(v,m);for(int i=0;i<m;i++)if(!Aok(v[i],d[ed[i].first][ed[i].second]))return;passA++;
 for(int i=0;i<m;i++)if(remaining(ed[i].first,ed[i].second,v[i],d,q))return;passB++;
 Graph g(ed,v,m,q);check(g,v,-1);
 if(role!=-1){Graph x(g,role);check(x,v,role);}else for(int j=0;j<q;j++){Graph x(g,j);check(x,v,j);}
}
void internal(Tup v){
 raw++;DD h=floyd(v,5); int a=ed[5].first,b=ed[5].second,other=accumulate(v.begin(),v.begin()+5,0),endS=min(44,134-other);
 // Increasing S can only increase d for the five unchanged edges.
 for(int i=0;i<5;i++){auto [u,w]=ed[i];if(!Aok(v[i],h[u][w]))return;}
 for(int S=2;S<=endS;S++){DD d=h;
 for(int i=0;i<4;i++)for(int j=0;j<i;j++)d[i][j]=d[j][i]=min({h[i][j],h[i][a]+S+h[b][j],h[i][b]+S+h[a][j]});
 int lower[5],upper[5];bool ok=true;for(int i=0;i<5;i++){auto [u,w]=ed[i];if(!Aok(v[i],d[u][w])){ok=false;break;}
 unsigned x=remaining(u,w,v[i],d,4);lower[i]=-44;upper[i]=44;if(x){lower[i]=2*(31-__builtin_clz(x))-v[i]-4;upper[i]=2*__builtin_ctz(x)-v[i]+4;if(lower[i]>upper[i]){ok=false;break;}}}
 if(!ok)continue;
 int good[44],ng=0;for(int t=max(1,S-22);t<=min(22,S-1);t++){
 int z=S-t; for(int i=0;i<4;i++){d[i][4]=d[4][i]=min(d[i][a]+t,d[i][b]+z);}
 if(!Aok(t,d[a][4])||!Aok(z,d[b][4]))continue;
 bool fit=true;for(int i=0;i<5;i++){auto [u,w]=ed[i];int val=d[4][w]-d[4][u];if(val<lower[i]||val>upper[i]){fit=false;break;}}
 if(!fit||remaining(a,4,t,d,5)||remaining(4,b,z,d,5))continue;
 good[ng++]=t;
 }
 if(!ng)continue;base++;poscnt+=ng;v[5]=S;Graph g(ed,v,6,4);
 if(g.kry(task==7?2:0,5))continue;low++;
 for(int k=0;k<ng;k++){int off=4+other-5+good[k]-1;Graph x(g,off);check(x,v,off);}
 }
}
void loop(int ix,Tup& v,int k){
 if(ix==k){if(task<7)basic(v);else internal(v);return;}
 int start=1;for(int j=0;j<ix;j++)if(ed[j]==ed[ix]&&v[j]==1)start=2;
 for(int t=start;t<=lim;t++){if(ix==0&&(t-1)%parts!=shard)continue;v[ix]=t;
 bool ok=true;for(auto &p:sym){if(task>=7&&p[5]!=5)continue;for(int j=0;j<=ix&&p[j]<=ix;j++){if(v[j]!=v[p[j]]){if(v[j]>v[p[j]])ok=false;break;}}if(!ok)break;}
 if(ok)loop(ix+1,v,k);}
}

void crosscheck(){
 uint32_t state=0x963d2e;auto rnd=[&](){state=1664525*state+1013904223;return state;};
 long long yes=0,no=0;for(int count=0;count<330088;count++){
 q=4;E A{0,1},B{0,2},C{0,3},F{1,2},G{1,3},H{2,3};
 if(count%3==0)ed={B,C,F,G,H,A};else if(count%3==1)ed={B,G,H,H,A,A};else ed={A,A,H,H,G,B};
 int cap=count%2?22:8;Tup v{};for(int i=0;i<7;i++)v[i]=1+((rnd()>>7)%cap);
 int t=v[5],z=v[6],S=z+t;auto[a,b]=ed[5];DD h=floyd(v,5),d=h;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)d[i][j]=min({h[i][j],h[i][a]+S+h[b][j],h[i][b]+S+h[a][j]});
 for(int i=0;i<4;i++)d[4][i]=d[i][4]=min(d[i][a]+t,d[i][b]+z);
 bool fast=accumulate(v.begin(),v.end(),0)<=134;
 for(int i=0;i<5;i++){auto[u,w]=ed[i];unsigned x=remaining(u,w,v[i],d,4);int r=d[4][w]-d[4][u];
 if(!Aok(v[i],h[u][w])||!Aok(v[i],d[u][w])||(x&&(2*(31-__builtin_clz(x))-v[i]-4>r||2*__builtin_ctz(x)-v[i]+4<r)))fast=false;}
 if(!Aok(t,d[a][4])||!Aok(z,d[b][4])||remaining(a,4,t,d,5)||remaining(4,b,z,d,5))fast=false;
 ed[5]={a,4};ed.push_back({4,b});q=5;DD u=floyd(v,7);bool slow=accumulate(v.begin(),v.end(),0)<=134;
 if(u!=d)fail("generic Floyd discrepancy");
 for(int i=0;i<7;i++){auto[x,y]=ed[i];int L=v[i];if(L-u[x][y]>=4&&L+u[x][y]>=9)slow=false;
 if(L>=7)for(int j=2;j<=L-2;j++){bool clean=true;for(int k=0;k<5;k++)if(x!=k&&y!=k||L!=u[x][y])
 if(abs(2*j-L-u[k][y]+u[k][x])<5)clean=false;if(clean)slow=false;}}
 if(slow!=fast)fail("split test discrepancy");(slow?yes:no)++;
 }cout<<"CROSS "<<yes<<" "<<no<<endl;
}

int main(int argc,char**argv){
 if(argc<2)return 2;task=stoi(argv[1]);if(argc==4){shard=stoi(argv[2]);parts=stoi(argv[3]);}
 inv[1]=1;for(int i=2;i<P;i++)inv[i]=P-int64_t(P/i)*inv[P%i]%P;
 for(int l=7;l<=22;l++)for(int j=2;j<=l-2;j++){
 full[l]|=1u<<j;for(int r=-44;r<=44;r++)if(abs(2*j-l-r)<=4)tbl[l][44+r]|=1u<<j;}
 if(task==11){crosscheck();return 0;}
 if(task==10){ios::sync_with_stdio(false);cin.tie(nullptr);string line;Tup v{};long long num[15]{};while(getline(cin,line)){if(line.empty())continue;int n=line[0]-63;if(n<4||n>14||int(line.size())!=1+(n*(n-1)/2+5)/6)fail("graph6 line");Graph g(n,line);num[n]++;check(g,v,-1);}cout<<"GENG";for(int n=4;n<=14;n++)cout<<" "<<num[n];cout<<endl;return 0;}
 E ab{0,1},ac{0,2},ad{0,3},bc{1,2},bd{1,3},cd{2,3};
 if(task==0){q=2;ed={ab,ab,ab,ab};}
 if(task==1){q=3;ed={ab,ab,ab,ac,bc};role=2;}
 if(task==2){q=3;ed={ab,ab,ac,ac,bc};}
 if(task==3){q=4;ed={ab,ac,ac,bc,ad,bd};role=3;}
 if(task==4){q=4;ed={ab,ab,ac,ac,bd,cd};role=3;}
 if(task==5){q=4;ed={ab,ab,cd,cd,ac,bd};}
 if(task==6){q=4;ed={ab,ac,ad,bc,bd,cd};}
 if(task==7){q=4;ed={ac,ad,bc,bd,cd,ab};}
 if(task==8){q=4;ed={ac,bd,cd,cd,ab,ab};}
 if(task==9){q=4;ed={ab,ab,cd,cd,bd,ac};}
 if(ed.empty())fail("bad task");m=ed.size();lim=task<7?5*q-3:22;
 makegroup();Tup v{};loop(0,v,task<7?m:5);
 cout<<"ROW "<<task<<" "<<raw<<" "<<passA<<" "<<passB<<" "<<base<<" "<<poscnt<<" "<<low<<" "<<tries<<endl;
}
