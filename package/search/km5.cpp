// Prescribed-automorphism (Kramer-Mesner) search for relative difference families, many candidate groups per run.
// stdin lines:  k q1,q2,..  hole(-|i,j,..)  e11,e12,..;e21,e22,..      argv: solveSeconds seed poolCap
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <random>
#include <chrono>
#include <set>
#include <map>
#include <string>
#include <iostream>
#include <sstream>
#include <numeric>
using namespace std; typedef long long ll; typedef unsigned long long u64; static const int W=4;
struct Mk{u64 w[W]; Mk(){memset(w,0,sizeof w);} bool operator<(const Mk&o)const{for(int i=0;i<W;i++) if(w[i]!=o.w[i]) return w[i]<o.w[i]; return false;} bool operator==(const Mk&o)const{return !memcmp(w,o.w,sizeof w);} void set(int i){w[i>>6]|=1ull<<(i&63);} bool get(int i)const{return w[i>>6]>>(i&63)&1;} bool any()const{for(int i=0;i<W;i++) if(w[i]) return true; return false;} };
static inline bool disj(const Mk&a,const Mk&b){for(int i=0;i<W;i++) if(a.w[i]&b.w[i]) return false; return true;}
double now(){static auto T=chrono::steady_clock::now(); return chrono::duration<double>(chrono::steady_clock::now()-T).count();}
struct F{int q,p,a; vector<int> lg,ex,ad,ng; F(int Q):q(Q){ p=2; while(q%p) p++; a=0; for(int t=q;t>1;t/=p)a++; lg.assign(q,-1); ex.assign(max(q-1,1),0); auto dig=[&](int x){vector<int> d(a);for(int i=0;i<a;i++){d[i]=x%p;x/=p;}return d;}; auto und=[&](const vector<int>&d){int x=0;for(int i=a-1;i>=0;i--)x=x*p+d[i];return x;};
    if(a==1){ for(int g=(p==2?1:2);g<p;g++){ ll x=1; int n=0; do{x=x*g%p;n++;}while(x!=1); if(n==p-1){ x=1; for(int i=0;i<p-1;i++){ex[i]=x;lg[x]=i;x=x*g%p;} break;} } }
    else { int tot=q; bool done=false; for(int c=1;c<tot&&!done;c++){ vector<int> C=dig(c); if(!C[0]) continue; vector<int> cur(a,0); cur[0]=1; vector<int> seq; vector<char> S(q,0); bool ok=true; for(int i=0;i<q-1;i++){ int u=und(cur); if(S[u]){ok=false;break;} S[u]=1; seq.push_back(u); int top=cur[a-1]; for(int j=a-1;j>0;j--) cur[j]=(cur[j-1]+top*C[j])%p; cur[0]=top*C[0]%p; } if(ok){ for(int i=0;i<q-1;i++){ex[i]=seq[i];lg[seq[i]]=i;} done=true; } } }
    ad.resize(q*q); ng.resize(q); for(int x=0;x<q;x++){ auto X=dig(x); auto Y=X; for(auto&c:Y)c=(p-c)%p; ng[x]=und(Y); for(int y=0;y<q;y++){ auto Z=dig(y); for(int i=0;i<a;i++) Z[i]=(Z[i]+X[i])%p; ad[x*q+y]=und(Z);} } }
  int mulg(int x,int e)const{ return x?ex[(lg[x]+e)%(q-1)]:0; } };
struct Cd{Mk m; int cnt,type; vector<short> B;};
struct Solver{ vector<Cd> pool; vector<int> sol; ll nodes=0; double tend; int N; 
 bool rec(vector<int>&act,Mk un,mt19937&rng,ll&budget){ nodes++; if(!un.any()) return true; if(--budget<0||((nodes&63)==0&&now()>tend)) {budget=-1;return false;} int cnt[64*W]; memset(cnt,0,sizeof(int)*N);
  for(int c:act) for(int w=0;w<W;w++){u64 m=pool[c].m.w[w]; while(m){cnt[w*64+__builtin_ctzll(m)]++; m&=m-1;}}
  int b=-1; for(int i=0;i<N;i++) if(un.get(i)&&(b<0||cnt[i]<cnt[b])) b=i; if(!cnt[b]) return false;
  vector<int> br; for(int c:act) if(pool[c].m.get(b)) br.push_back(c); shuffle(br.begin(),br.end(),rng); vector<int> nx;
  for(int c:br){ nx.clear(); for(int d:act) if(disj(pool[d].m,pool[c].m)) nx.push_back(d); Mk u2=un; for(int w=0;w<W;w++) u2.w[w]&=~pool[c].m.w[w]; sol.push_back(c); if(rec(nx,u2,rng,budget)) return true; sol.pop_back(); if(budget<0) return false; } return false; } };

struct Fast{ typedef unsigned __int128 U; int N; vector<vector<U>> lv; vector<vector<int>> ix; vector<int> sol; ll nodes=0; double tend; mt19937*rng; ll bud;
 static inline int low(U m){u64 l=(u64)m; return l?__builtin_ctzll(l):64+__builtin_ctzll((u64)(m>>64));}
 bool rec(int d,U un){ if(!un) return true; nodes++; if(--bud<0||((nodes&255)==0&&now()>tend)){bud=-1;return false;} auto&A=lv[d]; auto&I=ix[d]; int n=A.size(); int cnt[128]={0}; for(int i=0;i<n;i++){ u64 l=(u64)A[i],h=(u64)(A[i]>>64); while(l){cnt[__builtin_ctzll(l)]++;l&=l-1;} while(h){cnt[64+__builtin_ctzll(h)]++;h&=h-1;} }
  int b=-1; U t=un; while(t){int i=low(t); t&=t-1; if(b<0||cnt[i]<cnt[b]) b=i;} if(!cnt[b]) return false; vector<int> br; U bit=(U)1<<b; for(int i=0;i<n;i++) if(A[i]&bit) br.push_back(i); shuffle(br.begin(),br.end(),*rng);
  if((int)lv.size()<=d+1){lv.emplace_back();ix.emplace_back();} for(int c:br){ U m=lv[d][c]; sol.push_back(ix[d][c]); U u2=un&~m; if(!u2) return true; auto&A0=lv[d]; auto&I0=ix[d]; auto&B=lv[d+1]; auto&J=ix[d+1]; B.resize(n); J.resize(n); int k=0; for(int i=0;i<n;i++){ B[k]=A0[i]; J[k]=I0[i]; u64 x=((u64)A0[i]&(u64)m)|((u64)(A0[i]>>64)&(u64)(m>>64)); k+=(x==0);} B.resize(k); J.resize(k); if(k&&rec(d+1,u2)) return true; sol.pop_back(); if(bud<0) return false; } return false; } };
static vector<int> parse(const string&s){vector<int> r; string t; for(char c:s+","){ if(c==','){ if(!t.empty()) r.push_back(atoi(t.c_str())); t.clear(); } else t+=c;} return r;}
int main(int argc,char**av){ double ts=atof(av[1]); mt19937 rng(atoi(av[2])); ll cap=atoll(av[3]); int verbose=argc>4?atoi(av[4]):0; double bt=argc>5?atof(av[5]):0.6; string line; while(getline(cin,line)){ double t0=now(); istringstream is(line); int k; string sq,sh,sg; is>>k>>sq>>sh>>sg; if(sq.empty()) continue;
  vector<F> fs; for(int q:parse(sq)) fs.emplace_back(q); int r=fs.size(); int v=1; for(auto&f:fs) v*=f.q; vector<int> st(r,1); for(int i=r-2;i>=0;i--) st[i]=st[i+1]*fs[i+1].q; vector<int> cp(v*r); for(int x=0;x<v;x++) for(int i=0;i<r;i++) cp[x*r+i]=x/st[i]%fs[i].q;
  auto sub=[&](int x,int y){int z=0; for(int i=0;i<r;i++) z+=st[i]*fs[i].ad[cp[x*r+i]*fs[i].q+fs[i].ng[cp[y*r+i]]]; return z;}; vector<int> neg(v); for(int x=0;x<v;x++) neg[x]=sub(0,x); vector<short> SB; if(v<=4000){SB.resize((size_t)v*v); for(int x=0;x<v;x++)for(int y=0;y<v;y++) SB[(size_t)x*v+y]=sub(x,y);} auto sb=[&](int x,int y)->int{return SB.empty()?sub(x,y):SB[(size_t)x*v+y];};
  vector<char> hol(r,0); if(sh[0]!='-') for(int h:parse(sh)) hol[h]=1; vector<vector<int>> gens; {string t; for(char c:sg+";"){ if(c==';'){ if(!t.empty()) gens.push_back(parse(t)); t.clear(); } else t+=c; }}
  auto norm=[&](vector<int> e){for(int i=0;i<r;i++){int m=max(fs[i].q-1,1); e[i]=((e[i]%m)+m)%m;} return e;}; auto addv=[&](vector<int> a,const vector<int>&b){for(int i=0;i<r;i++)a[i]+=b[i];return norm(a);};
  auto clos=[&](const vector<vector<int>>&g){ set<vector<int>> S; S.insert(vector<int>(r,0)); vector<vector<int>> q(1,vector<int>(r,0)); for(size_t i=0;i<q.size();i++) for(auto&h:g){auto x=addv(q[i],h); if(S.insert(x).second) q.push_back(x);} return S;};
  auto act=[&](const vector<int>&e,int x){int z=0;for(int i=0;i<r;i++) z+=st[i]*fs[i].mulg(cp[x*r+i],e[i]);return z;};
  set<vector<int>> M=clos(gens); vector<vector<int>> Mv(M.begin(),M.end()); int mo=Mv.size(); vector<int> cls(v,-1),sz; vector<char> pre; bool bad=false;
  for(int d=1;d<v;d++) if(cls[d]<0){ set<int> o; for(auto&e:Mv){int y=act(e,d);o.insert(y);o.insert(neg[y]);} bool in=true; for(int i=0;i<r;i++) if(cp[d*r+i]&&!hol[i]) in=false; for(int y:o) cls[y]=sz.size(); if(neg[d]==d&&!in) bad=true; sz.push_back(o.size()/2); pre.push_back(in);} int N=sz.size(); int need=0; for(char c:pre) need+=!c;
  if(bad||N>64*W){ printf("SKIP %s N=%d bad=%d\n",line.c_str(),N,bad); continue; }
  set<set<vector<int>>> subs; for(auto&a:Mv) subs.insert(clos({a})); { vector<set<vector<int>>> cy(subs.begin(),subs.end()); for(size_t i=0;i<cy.size();i++)for(size_t j=i+1;j<cy.size();j++){ vector<vector<int>> g(cy[i].begin(),cy[i].end()); g.insert(g.end(),cy[j].begin(),cy[j].end()); subs.insert(clos(g)); } }
  Solver Z; Z.N=N; vector<int> nc(N,0); 
  for(auto&S:subs){ int so=S.size(); if(so>200) continue; vector<vector<int>> orb; vector<char> seen(v,0); map<int,vector<int>> bys; for(int x=0;x<v;x++) if(!seen[x]){ vector<int> o; for(auto&e:S){int y=act(e,x); if(!seen[y]){seen[y]=1;o.push_back(y);}} if((int)o.size()<=k){ bys[o.size()].push_back(orb.size()); orb.push_back(o);} }
    vector<int> allow(N); bool any=false; for(int c=0;c<N;c++){ ll s=sz[c]; allow[c]=(!pre[c]&&s*so%mo==0)?(int)(s*so/mo):0; if(allow[c]) any=true; } if(!any) continue;
    vector<int> szs; for(auto&p:bys) szs.push_back(p.first); vector<vector<int>> comps; vector<int> cur; auto gen=[&](auto&&self,size_t i,int left)->void{ if(!left){comps.push_back(cur);return;} if(i==szs.size())return; int mx=min<int>(left/szs[i],bys[szs[i]].size()); for(int c=0;c<=mx;c++){ for(int j=0;j<c;j++)cur.push_back(szs[i]); self(self,i+1,left-c*szs[i]); for(int j=0;j<c;j++)cur.pop_back(); } }; gen(gen,0,k);
    for(auto&co:comps){ // self-check of a single orbit, then exhaustive or random choice
      int L=co.size(); double lc=0; {map<int,int> c; for(int s:co)c[s]++; for(auto&p:c){int n=bys[p.first].size(),m=p.second; if(p.first==1){n--;m--;} for(int i=0;i<m;i++) lc+=log((double)(n-i)/(i+1));}}
      map<Mk,vector<short>> have; vector<int> B(k); int touched[64],nt; ll tries=0;
      auto addorb=[&](int o,int&n)->bool{ for(int y:orb[o]){ for(int j=0;j<n;j++){ int c=cls[sb(y,B[j])]; if(!nc[c]) touched[nt++]=c; if(++nc[c]>allow[c]) return false; } B[n++]=y; } return true; };
      auto fin=[&](){ Mk m; for(int i=0;i<nt;i++){ if(nc[touched[i]]!=allow[touched[i]]) return; m.set(touched[i]); } have.emplace(m,vector<short>(B.begin(),B.end())); };
      auto clr=[&](int from){ for(int i=from;i<nt;i++) nc[touched[i]]=0; nt=from; }; nt=0;
      if(lc<log(3e5)){ // exhaustive DFS with undo by recomputation
        vector<int> pick(L); auto dfs=[&](auto&&self,int i,int n)->void{ if((ll)have.size()>=cap||tries>400000) return; if(i==L){fin();return;} auto&LL=bys[co[i]]; int s0=(i>0&&co[i]==co[i-1])?pick[i-1]+1:0; int s1=(co[i]==1&&i==0)?1:LL.size(); for(int x=s0;x<s1;x++){ pick[i]=x; tries++; vector<int> save(nt); for(int j=0;j<nt;j++) save[j]=nc[touched[j]]; int nt0=nt,n0=n; bool g=addorb(LL[x],n); if(g) self(self,i+1,n); for(int j=nt0;j<nt;j++) nc[touched[j]]=0; nt=nt0; for(int j=0;j<nt;j++) nc[touched[j]]=save[j]; n=n0; } }; dfs(dfs,0,0); }
      else { ll mt=so==1?(ll)(4e5):60*cap; double t1=now(); while((ll)have.size()<cap&&tries<mt){ if(tries==30000&&have.empty()) break; if((tries&1023)==0&&now()-t1>bt) break; tries++; int n=0; nt=0; bool g=true; int pk[16]; for(int i=0;i<L&&g;i++){ auto&LL=bys[co[i]]; pk[i]=(co[i]==1&&i==0)?LL[0]:LL[rng()%LL.size()]; for(int j=0;j<i;j++) if(pk[j]==pk[i]) g=false; if(g) g=addorb(pk[i],n); } if(g) fin(); clr(0); } }
      if(!have.empty()){ if(verbose){ printf("   |S|=%d type",so); for(int s:co)printf(" %d",s); int c0=0;{const Mk&m=have.begin()->first; for(int i=0;i<N;i++)c0+=m.get(i);} printf(": %zu blocks, ~%d classes each\n",have.size(),c0);} for(auto&h:have){ Cd c; c.m=h.first; c.type=so; c.cnt=0; c.B=h.second; Z.pool.push_back(c); } } } }
  sort(Z.pool.begin(),Z.pool.end(),[](const Cd&a,const Cd&b){return a.m<b.m;}); Z.pool.erase(unique(Z.pool.begin(),Z.pool.end(),[](const Cd&a,const Cd&b){return a.m==b.m;}),Z.pool.end());
  vector<char> cov(N,0); for(auto&c:Z.pool) for(int i=0;i<N;i++) if(c.m.get(i)) cov[i]=1; int unc=0; for(int i=0;i<N;i++) if(!pre[i]&&!cov[i]) unc++; double tb=now()-t0; if(unc){ printf("UNCOV %s |M|=%d need=%d pool=%zu uncovered=%d t=%.1f\n",line.c_str(),mo,need,Z.pool.size(),unc,tb); fflush(stdout); continue; }
  Fast FS; FS.N=N; FS.rng=&rng; Mk un; for(int i=0;i<N;i++) if(!pre[i]) un.set(i); if(N>128){printf("N>128 %s\n",line.c_str());continue;} Fast::U U0=((Fast::U)un.w[1]<<64)|un.w[0]; Z.tend=now()+ts; FS.tend=Z.tend; int rs=0; bool ok=false,exh=false; FS.lv.reserve(64); FS.ix.reserve(64);
  while(now()<Z.tend){ FS.sol.clear(); FS.lv.assign(1,{}); FS.ix.assign(1,{}); FS.lv.reserve(64); FS.ix.reserve(64); for(size_t i=0;i<Z.pool.size();i++){ FS.lv[0].push_back(((Fast::U)Z.pool[i].m.w[1]<<64)|Z.pool[i].m.w[0]); FS.ix[0].push_back(i);} FS.bud=20000000; rs++; if(FS.rec(0,U0)){ok=true;break;} if(FS.bud>=0&&now()<Z.tend){exh=true;break;} } Z.sol=FS.sol; Z.nodes=FS.nodes;
  printf("%s %s |M|=%d need=%d pool=%zu restarts=%d nodes=%lld build=%.1fs total=%.1fs\n",ok?"FOUND":exh?"EXHAUSTED-POOL":"OPEN",line.c_str(),mo,need,Z.pool.size(),rs,Z.nodes,tb,now()-t0);
  if(ok){ printf("SOL %s ||",line.c_str()); for(int s:Z.sol){ printf(" %d:",Z.pool[s].type); for(size_t j=0;j<Z.pool[s].B.size();j++) printf("%s%d",j?",":"",Z.pool[s].B[j]); } puts("");
    // full base-block family: every image of each chosen block under the multiplier group M
    printf("BASE %s ||",line.c_str()); for(int s:Z.sol){ set<vector<int>> imgs; for(auto&e:Mv){ vector<int> b; for(short y:Z.pool[s].B) b.push_back(act(e,y)); sort(b.begin(),b.end()); imgs.insert(b);} for(auto&b:imgs){ printf(" "); for(size_t j=0;j<b.size();j++) printf("%s%d",j?",":"",b[j]); } } puts(""); } fflush(stdout); } }
