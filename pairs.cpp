// Two-site BFS using five explicit symplectic generators.
// Classifies ordered label pairs before looking at the count formula.
#include <array>
#include <vector>
#include <numeric>
#include <iostream>
#include <cassert>
#include <cstdint>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
int c(int d) {
    int v=1;
    for(int p=2;p<=d;++p)if(d%p==0){
        int a=0,b=1;
        while(d%p==0){++a;b*=p;d/=p;}
        v*= (a+1)*b-a*(b/p);
    }
    return v;
}
int main(){
    for(int d=2;d<=8;++d){
        int N=d*d*d*d;
        auto at=[d](int a,int b,int x,int y){
            int h=1,s=0;
            for(int v:{a,b,x,y}){s+=((v+d)%d)*h;h*=d;}
            return s;
        };
        vector<array<int,5>> move(N);
        vector<int> ord(N);
        int count[10][10]{};
        for(int v=0;v<N;++v){
            int a=v%d,b=v/d%d,x=v/d/d%d,y=v/d/d/d;
            move[v]={at(b,a,y,x),at(-x,b,a,y),at(a,b,x+a,y),
                      at(a,b,x+b,y+a),at(a+b,b,x,y-x)};
            ord[v]=d/gcd(d,gcd(gcd(a,b),gcd(x,y)));
        }
        vector<unsigned short> seen(N*N);
        int orbits=0;
        vector<int> st;
        for(int v=0;v<N*N;++v)if(!seen[v]){
            ++orbits; ++count[ord[v/N]][ord[v%N]];
            seen[v]=orbits; st.push_back(v);
            while(!st.empty()){
                int u=st.back(); st.pop_back();
                int a=u/N,b=u%N;
                for(int j=0;j<5;++j){
                    int k=move[a][j]*N+move[b][j];
                    if(!seen[k]){seen[k]=orbits;st.push_back(k);}
                    assert(seen[k]==orbits);
                }
            }
        }
        for(int a=1;a<=d;++a)for(int b=1;b<=d;++b){
            assert(count[a][b]==(d%a||d%b?0:c(gcd(a,b))));
        }
        cout<<"d "<<d<<", pairs "<<N*N<<", orbits "<<orbits<<", all order pairs PASS"<<endl;
    }
}
