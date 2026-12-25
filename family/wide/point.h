#pragma once
#include "box.h"
namespace Scalar{
using U=uint64_t;
struct Report{
    I visited[5]{},iso=0,fail=0,resets=0,rays=0;
    I high=0,maxlimit=0,minus=0,plus=0,both=0,extra=0;
    void merge(const Report&r){
        for(int j=0;j<=4;j++)visited[j]+=r.visited[j];
        plus+=r.plus;minus+=r.minus;both+=r.both;extra+=r.extra;iso+=r.iso;fail+=r.fail;resets+=r.resets;rays+=r.rays;
        high=max(high,r.high);maxlimit=max(maxlimit,r.maxlimit);
    }
    void show(ostream&o){
        o<<"rays "<<rays<<" max "<<high<<" maxlimit "<<maxlimit<<" retries "<<resets<<"\n";
        o<<"visits";for(I n:visited)o<<" "<<n;
        o<<"\niso "<<iso<<" plus "<<plus<<" minus "<<minus<<" both "<<both<<" extra "<<extra<<" full_fail "<<fail<<"\n";
    }
};
// Unsigned determinant, used ONLY as an exclusion modulo 2^64.
U detmod(const IntMat&g){
    U a=g[0][0],b=g[1][1],c=g[2][2],d=g[3][3],
      e=g[0][1],f=g[0][2],h=g[1][2],x=g[0][3],y=g[1][3],z=g[2][3];
    return (a*b*c+2*e*f*h-a*h*h-b*f*f-c*e*e)*d
          -x*x*(b*c-h*h)-y*y*(a*c-f*f)-z*z*(a*b-e*e)
          -2*x*y*(f*h-e*c)-2*x*z*(e*h-b*f)-2*y*z*(e*f-a*h);
}
I index(const IntMat&m){
    V a{0,1,2,3};W h=0;
    do{
        W u=1;
        for(int i=0;i<4;i++){
            assert(abs(m[i][a[i]])<=1000000);
            u*=m[i][a[i]];
            for(int j=0;j<i;j++)if(a[j]>a[i])u=-u;
        }
        h+=u;
    }while(next_permutation(a.begin(),a.end()));
    return safe(h<0?-h:h);
}
struct Increase{};
struct Engine{
    V w;
    I B;U D;
    // Bound and vectors are shared by all nodes for the same scalar input.
    struct Layer{I h;P vec;};
    vector<Layer> L;
    unordered_map<I,int> lookup;
    Report totals;
    set<IntMat> excess;
    int locate(I h)const{
        auto i=lookup.find(h);
        return i==lookup.end()?-1:i->second;
    }
    void prepare(){
        L.clear();lookup.clear();
        map<I,P> bycost;
        model(w,B,[&](V v){bycost[dot(w,prod(v,v))].push_back(v);});
        for(auto&kv:bycost){lookup[kv.first]=int(L.size());L.push_back({kv.first,move(kv.second)});}
    }
    bool maps(const IntMat&m,int side)const{
        IntMat u{};
        auto rec=[&](auto&&self,int i)->bool{
            if(i==4)return index(u)==144;
            assert(i>=0&&i<4);
            int id=locate(m[i][i]/2);assert(id>=0);
            for(V vv:L[id].vec)for(int s:{1,-1}){
                V v=side>0?vv:flip(vv);
                if(!i&&s<0)continue;
                bool ok=true;
                for(int j=0;j<i;j++)if(2*s*dot(w,prod(u[j],v))!=m[i][j]){ok=false;break;}
                if(ok){u[i]=s*v;if(self(self,i+1))return true;}
            }
            return false;
        };
        return rec(rec,0);
    }
    bool deficit(const IntMat&m)const{
        vector<int> used(L.size(),0);
        // Fixed subset of compulsory rival vectors. Every rejection is a strict overcount.
        for(int h=1;h<=4;h++)for(int a=0;a<=h;a++)for(int b=-h;b<=h;b++)
        for(int c=-h;c<=h;c++)for(int d=-h;d<=h;d++){
            V x{a,b,c,d};if(!rep(x)||max({a,abs(b),abs(c),abs(d)})!=h)continue;
            I t=0;
            for(int i=0;i<4;i++)for(int j=0;j<4;j++)t+=x[i]*x[j]*m[i][j];
            if(t<=0)return true; // no positive lattice can have this Gram
            assert(!(t&1));
            if(t/2>B)continue;
            int u=locate(t/2);
            if(u<0||++used[u]>int(L[u].vec.size()))return true;
        }
        return false;
    }
    void node(const IntMat&m,int k){
        totals.visited[k]++;
        if(k==4){
            if(detmod(m)!=D)return;
            bool pos=maps(m,1),neg=maps(m,-1);
            if(pos||neg){totals.iso++;totals.plus+=pos;totals.minus+=neg;totals.both+=pos&&neg;return;}
            if(!deficit(m)){excess.insert(m);totals.extra++;return;}
            totals.fail++;return;
        }
        vector<int> used(L.size(),0);int j=0;
        if(k&&!through(m,k,B,[&](V,I h){
            int t=locate(h);
            return t>=0&&++used[t]<=int(L[t].vec.size());
        }))return;
        while(j<int(L.size())&&used[j]==int(L[j].vec.size()))++j;
        if(j==int(L.size()))throw Increase{};
        I r=L[j].h;
        if(k&&2*r<m[k-1][k-1])return;
        if(k&&r+m[k-1][k-1]>B)throw Increase{};
        IntMat next=m;next[k][k]=2*r;
        vector<I> opts[3];
        for(int i=0;i<k;i++){
            I a=m[i][i]/2;
            for(int l=j;l<int(L.size())&&L[l].h<=r+a;l++){
                if(used[l]>=int(L[l].vec.size()))continue;
                I s=r+a-L[l].h;
                int z=locate(r+a+s);
                if(z>=0&&used[z]<int(L[z].vec.size()))opts[i].push_back(s);
            }
            if(opts[i].empty())return;
        }
        auto assign=[&](auto&&self,int i,bool neg)->void{
            if(i==k){
                if(k<3&&minor3(next,k+1)<=0)return;
                node(next,k+1);return;
            }
            assert(0<=i&&i<3);
            for(I s:opts[i])for(int sign:{1,-1}){
                if(sign<0&&(!s||!neg))continue;
                next[k][i]=next[i][k]=sign*s;
                self(self,i+1,neg||s);
            }
        };
        assign(assign,0,false);
    }
    Report check(V p){
        w=p;D=16*144*144;I s=0;
        for(I v:w){assert(v>0);D*=U(v);s+=v;}
        for(int t=0;t<=5;t++){
            B=6*s*(1LL<<t);assert(B<500000000000LL);prepare();
            totals=Report{};excess.clear();
            try{node({},0);}
            catch(const Increase&){continue;}
            assert(totals.plus>0&&totals.minus>0);
            totals.rays=1;totals.high=w[3];totals.maxlimit=B;totals.resets=t;
            return totals;
        }
        cerr<<"UNRESOLVED scalar "<<p<<"\n";throw logic_error("unresolved scalar");
    }
};
}
