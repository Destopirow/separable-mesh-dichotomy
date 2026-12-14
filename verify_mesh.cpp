#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

static constexpr int N=10;
using Perm=std::array<uint8_t,N>;
using Cnt=uint64_t;
using T=std::tuple<int,int,int>;
using State=std::map<T,Cnt>;
static const char* names[]={"S3","S4","S6","S7","S8","S15","S81",
 "S85","S89","S93","S97","S101","S105","S109"};
static const std::vector<int> sketches[]={{0,2,11,20,22},{1,10,12,21},
 {0,2,20,22},{11},{},{10,12},{0,11,12,20},{0,11,20},{0,12,20},
 {0,20},{1,10,11,21},{1,10,21},{10,11},{10}};
static const int BB=3;
static constexpr int bit(int x,int y){return 1<<(x+BB*y);}
static constexpr int point(int x,int y){return 1<<(x+2*y);}
static inline bool lit(int m,int x,int y){return (m&bit(x,y))!=0;}
static inline int left_mask(int m){
    int a=0;
    for(int x=0;x<2;++x)for(int y=0;y<2;++y)if(lit(m,x,y))a|=point(x,y);
    return a;
}
static inline int right_mask(int m){
    int a=0;
    for(int x=0;x<2;++x)for(int y=0;y<2;++y)if(lit(m,x+1,y+1))a|=point(x,y);
    return a;
}
static inline bool wide(int a){return !(a&9)||!(a&6);}
static int rotation(int m){
    int a=0;
    for(int x=0;x<3;++x)for(int y=0;y<3;++y)if(lit(m,x,y))a|=bit(2-x,2-y);
    return a;
}
static bool sep(const Perm&p,int n){
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)
      for(int k=j+1;k<n;++k)for(int l=k+1;l<n;++l){
        if(p[k]<p[i]&&p[i]<p[l]&&p[l]<p[j])return false;
        if(p[j]<p[l]&&p[l]<p[i]&&p[i]<p[k])return false;
      }
    return true;
}
static std::array<int,512> literal_scores(const Perm&p,int n){
    std::array<int,512> h{};
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)if(p[i]<p[j]){
        int occ=0;
        for(int k=0;k<n;++k)if(k!=i&&k!=j){
            const int xx=k<i?0:k<j?1:2;
            const int yy=p[k]<p[i]?0:p[k]<p[j]?1:2;
            occ|=bit(xx,yy);
        }
        ++h[occ];
    }
    for(int b=1;b<512;b<<=1)
        for(int j=0;j<512;j+=2*b)for(int k=0;k<b;++k)h[j+k+b]+=h[j+k];
    return h;
}
static std::vector<Perm> terms[N+1][3]; // leaf, first direct, first skew
static std::map<int,std::vector<std::vector<Cnt>>> distributions;
static Cnt S[N+1]{};
static void generate(){
    terms[1][0].push_back(Perm{1});
    for(int n=1;n<=N;++n){
      if(n>1)for(int i=1;i<n;++i)for(int sign=1;sign<=2;++sign)
        for(int a=0;a<=2;++a)if(a!=sign)for(const Perm&u:terms[i][a])
          for(int b=0;b<=2;++b)for(const Perm&v:terms[n-i][b]){
            Perm w{};
            for(int j=0;j<i;++j)w[j]=u[j]+(sign==2?n-i:0);
            for(int j=i;j<n;++j)w[j]=v[j-i]+(sign==1?i:0);
            terms[n][sign].push_back(w);
          }
      std::vector<std::vector<Cnt>> D(512,std::vector<Cnt>(n*(n-1)/2+1));
      std::set<Perm> oracle_check;
      for(int s=0;s<3;++s)for(const Perm&p:terms[n][s]){
         if(n<=8)assert(oracle_check.insert(p).second);
         auto h=literal_scores(p,n);
         for(int m=0;m<512;++m)++D[m][h[511^m]];
         ++S[n];
      }
      if(n<=8){
        Perm p{};
        for(int i=0;i<n;++i)p[i]=i+1;
        do {if(sep(p,n))assert(oracle_check.erase(p)==1);}
        while(std::next_permutation(p.begin(),p.begin()+n));
        assert(oracle_check.empty());
      }
      const Cnt known[]={0,1,2,6,22,90,394,1806,8558,41586,206098};
      assert(S[n]==known[n]);
      distributions.emplace(n,std::move(D));
    }
}

static int max_score(int n,int m){
    return wide(left_mask(m))&&wide(right_mask(m))
           ? ((m&(bit(0,0)|bit(1,1)|bit(2,2)))?n*n/4:n*(n-1)/2)
           :n-1;
}
static Cnt top_count(int n,int m){
    if(n<=1||!(m&(bit(0,0)|bit(1,1)|bit(2,2))))return 1;
    if(!lit(m,0,0)&&!lit(m,2,2))return n%2?n:n/2;
    int a=n/2,b=n-a;
    auto product=[&](int i,int j){return (left_mask(m)?1:S[i])*(right_mask(m)?1:S[j]);};
    return product(a,b)+(a==b?0:product(b,a));
}
static void check_all_masks(){
    int quadratic=0,sharp=0,bounds=0,nearby=0;
    for(int m=0;m<512;++m){
      bool big=wide(left_mask(m))&&wide(right_mask(m));
      quadratic+=big;
      for(int n=1;n<=N;++n){
        const auto &D=distributions.at(n)[m];
        const int d=max_score(n,m);
        for(int k=d+1;k<int(D.size());++k)assert(D[k]==0);
        ++bounds;
        if(!big)continue;
        assert(D[d]==top_count(n,m));
        ++sharp;
        if(n>=6&&n%2==0&&(left_mask(m)==0||right_mask(m)==0)
           && (m&(bit(0,0)|bit(1,1)|bit(2,2)))){
           int mf=right_mask(m)==0?m:rotation(m);
           assert(right_mask(mf)==0&&lit(mf,0,0));
           int j=n/2;
           assert(D[d-1]==S[j+1]+(1+!lit(mf,0,2)+!lit(mf,2,0))*S[j-1]);
           ++nearby;
        }
      }
    }
    std::cout<<"All masks: "<<quadratic<<" quadratic, "<<512-quadratic
     <<" linear; "<<bounds<<" upper bounds, "<<sharp
     <<" extreme counts, "<<nearby<<" secondary extreme counts.\n";
}
static T combine(int m,int sign,T a,T b){
    auto [xa,la,ra]=a;auto [xb,lb,rb]=b;
    const int l=left_mask(m),r=right_mask(m);
    if(sign==1)return {
       !lit(m,2,2)*xa+!lit(m,0,0)*xb+la*rb,
       !(l&point(1,1))*la+!(l&point(0,0))*lb,
       !(r&point(1,1))*ra+!(r&point(0,0))*rb};
    return {!lit(m,2,0)*xa+!lit(m,0,2)*xb,
       !(l&point(1,0))*la+!(l&point(0,1))*lb,
       !(r&point(1,0))*ra+!(r&point(0,1))*rb};
}
static Cnt choose(int n,int k){
    if(k<0||k>n)return 0;
    Cnt z=1;
    for(int j=1;j<=k;++j)z=z*(n-k+j)/j;
    return z;
}
static void check_catalogue(){
    int verified=0;
    int checks=0;
    for(int idx=0;idx<14;++idx){
      int m=0;
      for(int v:sketches[idx])m|=bit(v/10,v%10);
      State d[N+1][3];
      d[1][0][{0,1,1}]=1;
      Cnt factor[N+1]{},f81[N+1][N+1]{};
      if(idx==6){
        for(int i=1;i<=N;++i){f81[0][i]=S[i];factor[i]=(S[i]+(i==1))/2;}
        for(int k=1;k<=N;++k)for(int i=1;i<=N;++i)
          for(int j=1;j<i;++j)f81[k][i]+=factor[j]*f81[k-1][i-j];
      }
      for(int n=1;n<=N;++n){
        if(n>1)for(int i=1;i<n;++i)for(int sign=1;sign<=2;++sign)
          for(int s=0;s<3;++s)if(s!=sign)for(const auto &[a,an]:d[i][s])
            for(int r=0;r<3;++r)for(const auto &[b,bn]:d[n-i][r])
              d[n][sign][combine(m,sign,a,b)]+=an*bn;
        const auto &B=distributions.at(n)[m];
        std::vector<Cnt>A(B.size());
        for(int s=0;s<3;++s)for(const auto &[a,c]:d[n][s])A[std::get<0>(a)]+=c;
        assert(A==B);++verified;
        if(idx==6){
          assert(A[0]==(n==1?1:S[n-1]));
          for(int k=1;k<int(A.size());++k){assert(A[k]==(k<=N?f81[k][n]:0));++checks;}
        }
        if(idx==10){
          for(int k=0;k<int(A.size());++k){
             assert(A[k]==(k<n?choose(n,k)*choose(2*n-k-2,n-k-1)/n:0));++checks;
          }
        }
      }
      std::cout<<names[idx]<<": n="<<N<<", final states "
               <<d[N][0].size()+d[N][1].size()+d[N][2].size()<<", coeffs";
      for(int k=0;k<=max_score(N,m);++k)std::cout<<" "<<distributions.at(N)[m][k];
      std::cout<<"\n";
    }
    std::cout<<"PASS: exhaustive literal scores n<=10, with independent all-permutation host check "
                "n<=8; "<<verified<<" three-state distribution vectors, "<<checks
             <<" closed-form coefficient checks.\n";
}
int main(){generate();check_all_masks();check_catalogue();}

