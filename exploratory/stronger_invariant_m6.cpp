// Bounded exploratory search: M=6, normalized distinct nonconstant types, n<=6.
#include <iostream>
#include <unordered_map>
#include <vector>
#include <array>
#include <algorithm>
#include <cstdint>
using namespace std;
constexpr int M=6, K=31, N=(1<<M);
uint32_t crossmask[N]; vector<int> pairs; long long checked=0,eligible=0,collisions=0;
int leaf(uint32_t c,int s,int b, int memo[N][M]) {if(b==0 || __builtin_popcount(s)==1) return 1; int &v=memo[s][b]; if(v) return v; v=1;for(int j=0;j<K;++j) if(c>>j&1) {int t=2*(j+1),a=s&t,z=s&~t;if(a&&z)v=max(v,leaf(c,a,b-1,memo)+leaf(c,z,b-1,memo));}return v;}
vector<int> prof(uint32_t c){int memo[N][M]={};vector<int> v;for(int b=0;b<M;++b)v.push_back(leaf(c,N-1,b,memo));return v;}
int main(){for(int s=1;s<N;++s){if(__builtin_popcount(s)==2)pairs.push_back(s); for(int j=0;j<K;++j)if((s&(2*(j+1)))&&(s&~(2*(j+1))))crossmask[s]|=1u<<j;}
for(int n=1;n<=6;++n){unordered_map<string,uint32_t> seen; uint32_t c=(1u<<n)-1;
while(c<(1u<<K)){++checked;string key;bool ok=true;for(int s:pairs){int h=__builtin_popcount(c&crossmask[s]);if(!h){ok=false;break;}key.push_back(char(h));}if(ok){++eligible;int coef[7]={};for(int s=1;s<N;++s){int h=__builtin_popcount(c&crossmask[s]);coef[h]+=__builtin_popcount(s)%2?1:-1;}for(int h=0;h<=n;++h) key.push_back(char(coef[h]+64));auto [it,fresh]=seen.emplace(key,c);if(!fresh){++collisions;auto a=prof(it->second),b=prof(c);if(a!=b){cout<<"WITNESS "<<n<<" "<<checked<<" "<<eligible<<" "<<collisions<<"\n";for(auto u:{it->second,c}){for(int j=0;j<K;++j)if(u>>j&1)cout<<2*(j+1)<<" ";cout<<"\n";}return 0;}}}
uint32_t low=c&-c,next=c+low;c=(((next^c)>>2)/low)|next;}cerr<<"n="<<n<<" checked="<<checked<<" eligible="<<eligible<<" collisions="<<collisions<<"\n";}
cout<<"NO_WITNESS "<<checked<<" "<<eligible<<" "<<collisions<<"\n";
}
