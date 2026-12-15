// Independent stress tests of the ordering inequalities for Taylor coefficients.
// The graph for a coefficient is a star plus a loopless pairing of free slots.
// A variance contains two such stars linked by at least one paired edge.
// We search over vertex orders. No block or ear decomposition is used.
#include <array>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <cstdint>
#include <map>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
static const int LIMIT = 14;
using Mask = unsigned;
struct G {
    int n;
    Mask marked, cheap, good;
    array<Mask,LIMIT> nb{};
    int deg[LIMIT]{}; int adj[LIMIT][LIMIT]{};
    void add(int i,int j){
        assert(i!=j); ++adj[i][j];++adj[j][i];
        nb[i]|=1u<<j; nb[j]|=1u<<i;
    }
    bool zero()const {
        for(int i=0;i<n;++i)
            if(((marked>>i)&1)&&__builtin_popcount(nb[i])==1) return true;
        return false;
    }
    bool connected() const {
        Mask seen=0, now=1;
        while(seen!=now){
            seen=now;
            for(int i=0;i<n;++i) if(seen>>i & 1) now|=nb[i];
        }
        return seen==(1u<<n)-1;
    }
    // Internal sextics give 1, expensive quartics 2, cheap vertices 1/2.
    // Marked vertices give R >= 2. DP keeps the highest unmarked
    // credit for each number of internal marks, in half units.
    // A two-edge cut with invariant interior vanishes at the attaching
    // primitive tensor. We use only this special case of the cut rule.
    bool vanishes()const{
        for(int i=0;i<n;++i) if(deg[i]>=4){
            Mask left=((1u<<n)-1)^(1u<<i);
            while(left){
                Mask c=left&(-left), old=0;
                while(c!=old){
                    old=c;
                    for(int j=0;j<n;++j) if(c>>j&1)c|=nb[j]&left;
                }
                left^=c;
                if(c&(cheap|good|marked))continue;
                int v=0;
                for(int j=0;j<n;++j) if(c>>j&1)v+=adj[i][j];
                if(v==2)return true;
            }
        }
        return false;
    }
    bool order(int ordinary_x4, int marked_x4)const{
        static uint16_t best[1<<LIMIT][LIMIT+1];
        const Mask full=(1u<<n)-1;
        for(int j=0;j<=n;++j) best[0][j]=0;
        best[0][0]=1;
        for(Mask A=1;A<=full;++A){
            auto dst=best[A];
            fill(dst,dst+n+1,0);
            Mask w=A;
            while(w){
                Mask b=w&(-w); w-=b;
                Mask rem=A^b;
                int v=__builtin_ctz(b);
                bool internal=(nb[v]&rem)&&(nb[v]&~A);
                int takeMark=internal && (marked&b), takeOrd=(!internal||takeMark)?0:((cheap&b)?1:((good&b)?4:2));
                int upto=__builtin_popcount(rem&marked);
                for(int j=0;j<=upto;++j){
                    auto x=best[rem][j];
                    if(x) dst[j+takeMark]=max(int(dst[j+takeMark]),int(x)+takeOrd);
                }
            }
        }
        for(int j=0;j<=n;++j){
            int h=best[full][j]-1;
            if(h>=0&&4*j>=marked_x4&&2*h+8*j>=2*marked_x4+ordinary_x4)return true;
        }
        return false;
    }
};
mt19937_64 rng(128064);
uint64_t walks=0, tests=0, zeros=0,cuts=0, rejects=0, disconnected=0;
struct Check{
    int s, copies; vector<int> degrees;
    void visit(const G& g){
        ++walks; for(int i=0;i<g.n;i++)assert(accumulate(g.adj[i],g.adj[i]+g.n,0)==g.deg[i]);
        if(!g.connected()){++disconnected;return;}
        if(g.zero()){++zeros;return;}
        if(g.vanishes()){++cuts;return;}
        ++tests;
        int l=0,q=0;
        for(int a=1;a<=s;++a){
            l+=((g.marked>>a)&1);
            q+=((g.cheap>>a)&1);
        }
        int r=s-q-l;
        bool good=g.order((2*r+q)*(copies==1?1:4),l*2*copies);
        if(!good){
            ++rejects;
            cerr<<"failure "<<s<<" "<<copies<<" "<<g.marked<<"\n";
            for(int j=0;j<g.n;++j) cerr<<g.nb[j]<<" ";
            cerr<<"\n"; exit(1);
        }
    }
    void exhaustive(G g,vector<int>& rem){
        int pivot=0;
        while(pivot<g.n && !rem[pivot]) ++pivot;
        if(pivot==g.n){visit(g); return;}
        int j=pivot;
        for(int i=pivot+1;i<g.n;++i)if(rem[i]>rem[j]) j=i;
        int sum=accumulate(rem.begin(),rem.end(),0);
        if(2*rem[j]>sum)return;
        expand(g,rem,pivot,pivot+1);
    }
    void expand(G g,vector<int>& rem,int i,int j){
        if(!rem[i]){exhaustive(g,rem); return;}
        if(j>=g.n) return;
        int h=min(rem[i],rem[j]);
        expand(g,rem,i,j+1);
        if(!h) return;

        for(int t=1;t<=h;++t){
            g.add(i,j);--rem[i];--rem[j];expand(g,rem,i,j+1);
        }
        rem[i]+=h;rem[j]+=h;
    }
    void create(bool all){
        G g;g.n=(s+1)*copies;g.marked=g.cheap=g.good=0;
        vector<int> rem;
        for(int i=0;i<g.n;++i){
            int a=i%(s+1);
            int degree=degrees[a];
            if(degree==-2)g.marked|=1u<<i;
            if(degree==-4)g.good|=1u<<i;
            if(degree==2||degree==4)g.cheap|=1u<<i;
            degree=abs(degree);g.deg[i]=degree;
            int z=degree-(a==0?s:1);
            if (z<0)return;
            rem.push_back(z);
            if(a!=0)g.add(i,i-a);
        }
        if(all){exhaustive(g,rem);return;}
        int L=accumulate(rem.begin(),rem.end(),0);
        while(L){
            int a=-1;
            vector<int> ids;
            for(int i=0;i<g.n;++i) if(rem[i]&&(a<0||rem[i]>=rem[a])){
                if(a<0||rem[i]>rem[a]){a=i;ids.clear();}
                ids.push_back(i);
            }
            a=ids[rng()%ids.size()];
            if(2*rem[a]>L) return;
            int r=rng()%(L-rem[a]),b=0;
            for(;b<g.n;++b) if(a!=b && (r-=rem[b])<0)break;
            assert(b<g.n);g.add(a,b);--rem[a];--rem[b]; L-=2;
        }
        visit(g);
    }
    void patterns(int start=0){
        if(int(degrees.size())==s+1){create(true);return;}
        for(int j=start;j<5;++j){
            int d=std::array<int,5>{-2,2,4,-4,6}[j];
            bool first=degrees.empty();
            if(first&&abs(d)<s) continue;
            degrees.push_back(d);
            patterns(first?0:j);
            degrees.pop_back();
        }
    }
};
int main(){
    for(int c:{1,2})for(int s=(c==1?2:1);s<=6;++s){
        Check t{s,c,{}};
        uint64_t before=tests, total=walks;
        bool all=(c==1 && s<=5)||(c==2&&s<=2);
        if(all)t.patterns();
        else{
            int loops=(c==1?15000: (s==3?5000:(s==4?2500:(s==5?1400:650))));
            for(int l=0;l<loops;++l){
                t.degrees={6};
                if(s<=4&&rng()%2)t.degrees[0]=(rng()%2)?4:-4;
                for(int j=0;j<s;++j)t.degrees.push_back(array<int,5>{-2,2,4,-4,6}[rng()%5]);
                t.create(false);
            }
        }
        cout<<(c==1?"mean":"variance")<<" order "<<s<<" "<<(all?"exhaustive":"sampled")<<" generated "<<walks-total<<" tested "<<tests-before<<" PASS\n"<<flush;
    }
    cout<<"Generated "<<walks<<" disconnected "<<disconnected<<" forced zero "<<zeros<<" zero_cut "<<cuts<<" tested "<<tests<<" failures "<<rejects<<"\n";
}
