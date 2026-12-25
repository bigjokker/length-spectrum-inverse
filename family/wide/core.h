// Nonzero closed rational cones, with strictly positive weights. Four variables.
#pragma once
#ifdef NDEBUG
#error No disabled assertions
#endif
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
using I=int64_t;
using W=__int128_t;
using V=array<I,4>;
using P=vector<V>;
constexpr V zero{};
constexpr V unit(int i){V v{};v[i]=1;return v;}
I safe(W z) { if(z< -W(10000000000000000LL)||z>W(10000000000000000LL))throw logic_error("wide value");return I(z);}
V operator+(V x,V y){for(int i=0;i<4;i++)x[i]=safe(W(x[i])+y[i]);return x;}
V operator-(V x,V y){for(int i=0;i<4;i++)x[i]=safe(W(x[i])-y[i]);return x;}
V operator*(I k,V y){for(auto&t:y)t=safe(W(k)*t);return y;}
V prod(V x,V y){for(int i=0;i<4;i++)x[i]=safe(W(x[i])*y[i]);return x;}
I dot(V x,V y){W w=0;for(int i=0;i<4;i++)w+=W(x[i])*y[i];return safe(w);}
ostream& operator<<(ostream&os,V x){return os<<"["<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]<<"]";}
ostream& operator<<(ostream&os,const P&p){os<<"[";for(size_t i=0;i<p.size();i++){if(i)os<<",";os<<p[i];}return os<<"]";}
template<class T> void distinct(vector<T>&p){sort(p.begin(),p.end());p.erase(unique(p.begin(),p.end()),p.end());}
W wgcd(W a,W b){return !b?a:wgcd(b,a%b);}
V norm(V a){I g=0;for(I x:a)g=gcd(g,x);if(g)for(I&t:a)t/=g;return a;}
V normal(V a){a=norm(a);for(I x:a)if(x)return x>0?a:-1*a;return a;}
V crosscut(V r,V s,I u,I v){
    assert(u>0&&v<0); W d[4],g=0;
    for(int j=0;j<4;j++){d[j]=W(s[j])*u-W(r[j])*v;assert(d[j]>0);g=wgcd(g,d[j]);}
    for(int j=0;j<4;j++)r[j]=safe(d[j]/g);
    return r;
}
template<class T> int iz(T t){return t>0?1:t<0?-1:0;}
// Independent guard on cone clipping. Every discarded mixed pair must have
// a certificate as a nonnegative combination of at most three returned rays.
using Zbig=mpz_class;
using Triple=array<Zbig,3>;
Zbig volume(Triple a,Triple b,Triple c){
    return a[0]*(b[1]*c[2]-b[2]*c[1])
          +a[1]*(b[2]*c[0]-b[0]*c[2])
          +a[2]*(b[0]*c[1]-b[1]*c[0]);
}
void combination(V a0,V b0,I u,I v,V cut,const P&face){
    // Inputs bounded by 1e16. The unnormalized point has digits <= 2e32.
    // A signed volume involving it only once is below 1.2e65.
    assert(dot(a0,cut)==u&&dot(b0,cut)==v&&u>0&&v<0);
    int omit=0;
    while(omit<4&&!cut[omit])omit++;
    assert(omit<4);
    auto project=[&](V x){
        Triple u{};
        for(int i=0,j=0;i<4;i++)if(i!=omit){
            assert(0<x[i]&&x[i]<=10000000000000000LL);u[j++]=x[i];
        }
        return u;
    };
    Triple p=project(a0),s=project(b0);
    for(int j=0;j<3;j++)p[j]=s[j]*u-p[j]*v;
    for(size_t i=0;i<face.size();i++){
        assert(!dot(face[i],cut));
        Triple a=project(face[i]);
        auto wedge=[](Triple x,Triple y,int k)->Zbig{return x[0]*y[k]-x[k]*y[0];};
        if(!wedge(a,p,1)&&!wedge(a,p,2))return;
        for(size_t j=0;j<i;j++){
            Triple b=project(face[j]);
            int l=wedge(a,b,1)?1:2;Zbig d=wedge(a,b,l);assert(d);
            Zbig x=wedge(p,b,l),y=wedge(a,p,l);
            if((!x||iz(x)==iz(d))&&(!y||iz(y)==iz(d))&&
               x*a[3-l]+y*b[3-l]==d*p[3-l])return;
            for(size_t k=0;k<j;k++){
                Triple c=project(face[k]);Zbig v=volume(a,b,c);
                if(!v)continue;
                if(iz(volume(p,b,c))*iz(v)>=0&&iz(volume(a,p,c))*iz(v)>=0
                    &&iz(volume(a,b,p))*iz(v)>=0)return;
            }
        }
    }
    throw logic_error("uncertified interpolation");
}
// Incremental integral elimination, using wide products before removing the gcd.
struct Span {
    V b[4]{}; int n=0;
    bool add(V x){
        for(int i=0;i<4;i++)if(x[i]){
            if(!b[i][i]){b[i]=normal(x);++n;return true;}
            W g=0,a[4]{};
            for(int j=i+1;j<4;j++){
                a[j]=W(x[j])*b[i][i]-W(b[i][j])*x[i];
                g=wgcd(g,a[j]<0?-a[j]:a[j]);
            }
            if(!g)return false;
            x[i]=0;for(int j=i+1;j<4;j++)x[j]=safe(a[j]/g);
        }
        return false;
    }
};
struct Cone {
    P r,bds; // primitive extreme rays and nonredundant-for-adjacency active normals
    Cone()=default;
    Cone(V w):r{w}{}
    bool empty()const{return r.empty();}
    int dim()const{if(r.size()<=2)return (int)r.size();Span s;for(V v:r)if(s.add(v)&&s.n==4)break;return s.n;}
    V rep()const{V v{};for(auto w:r)v=v+w;return norm(v);}
    bool sign(V t,int which=0)const{
        for(V q:r){I v=dot(t,q);if((which==0?v!=0:(which==1?v<0:v<=0)))return false;}return true;
    }
    bool positive(V t)const{return sign(t,2);}
    bool weak(V t)const{return sign(t,1);}
    bool vanishes(V t)const{return t==zero||sign(t);}
    bool intersects(V t)const{
        int m=0;for(V q:r){int s=iz(dot(t,q));if(!s||s==-m)return true;m=s;}return false;
    }
    bool adjacent(V x,V y)const{
        if(r.size()==2)return true;
        V a{};
        for(V h:bds)if(!dot(h,x)&&!dot(h,y)){
            if(a!=zero&&a!=h)return true;
            a=h;
        }
        return false;
    }
    bool slice(V t,bool eq=false){ // t>=0 or equality
        if(t==zero)return true;
        vector<pair<V,I>> lo,hi; P out;
        for(V v:r){
            I n=dot(v,t);
            if(!n)out.push_back(v);
            else if(n<0)lo.emplace_back(v,n);else hi.emplace_back(v,n);
        }
        if(lo.empty()&&(!eq||hi.empty()))return !r.empty();
        if(!eq)for(auto &z:hi)out.push_back(z.first);
        for(const auto&[x,a]:hi)for(const auto&[y,b]:lo)if(adjacent(x,y))out.push_back(crosscut(x,y,a,b));
        distinct(out);
        if(!hi.empty()&&!lo.empty()){
            P face;
            for(V v:out)if(!dot(t,v))face.push_back(v);
            for(const auto&[x,a]:hi)for(const auto&[y,b]:lo)
                if(!adjacent(x,y))combination(x,y,a,b,t,face);
                else assert(find(face.begin(),face.end(),crosscut(x,y,a,b))!=face.end());
        }
        r.swap(out);if(r.empty())return false;
        if(r.size()<=2){bds.clear();return true;}
        P h;h.push_back(normal(t));
        for(V a:bds)if(!positive(a)&&!positive(-1*a))h.push_back(a);
        distinct(h);bds.swap(h);return true;
    }
    bool eq(V t){return slice(t,true);}
    static Cone range(V low, V high){
        // low[i]/low[3] <= weight[i+1]/weight[i] <= high[i]/high[3]
        Cone z;
        for(int i=0;i<3;i++){
            z.bds.push_back(normal(low[3]*unit(i+1)-low[i]*unit(i)));
            z.bds.push_back(normal(high[3]*unit(i+1)-high[i]*unit(i)));
        }
        for(int b=0;b<8;b++){
            V x{1,0,0,0};
            for(int i=0;i<3;i++){
                V s=(b>>i&1)?high:low;
                x[i+1]=dot(unit(i),x);
                I y=x[i+1];
                x=s[3]*x;x[i+1]=safe(W(s[i])*y);x=norm(x);
            }
            z.r.push_back(x);
        }
        distinct(z.r);distinct(z.bds);
        return z;
    }
};
using Mat=array<array<V,4>,4>;
struct Form {
    int k=0; Mat g{}; // twice inner products
    V d(int i)const{V t=g[i][i];for(auto&x:t){assert(!(x&1));x/=2;}return t;}
    void push(V h){g[k][k]=2*h;k++;}
    void set(int i,V t){assert(i<k-1);g[k-1][i]=g[i][k-1]=t;}
    V at(V x)const{
        V t{};for(int i=0;i<k;i++){
            t=t+(x[i]*x[i])*d(i);
            for(int j=0;j<i;j++)t=t+(x[i]*x[j])*g[i][j];
        }return t;
    }
    P data()const{
        P v;for(int i=0;i<k;i++)for(int j=0;j<=i;j++)v.push_back(g[i][j]);return v;
    }
};
// Conway--Sloane Theorem 1. The physical squared lengths are multiplied by 12.
using Grid=array<V,4>;
constexpr Grid skew={V{0,-1,-1,-1},V{1,0,1,-1},V{1,-1,0,1},V{1,1,-1,0}};
bool member(V x,int sigma=1){
    for(int i=0;i<4;++i)if((dot(x,skew[i])+3*sigma*x[i])%12)return false;
    return true;
}
V flip(V x){
    for(int i=0;i<4;i++)if(x[i]%3==0){x[i]=-x[i];return x;}
    throw logic_error("tetracode");
}
bool rep(V x){for(I i:x)if(i)return i>0;return false;}
I rem(I x,I m){return ((x%m)+m)%m;}
int isq(I t){
    assert(t>=0&&t<=10000000000LL);
    int x=(int)sqrt(double(t));
    while(I(x+1)*(x+1)<=t)++x;
    while(I(x)*x>t)--x;
    return x;
}
// Any chosen pair mod 3 determines the other two. Mod 4 fixes the last digit.
int get_b(I c,I d){
    for(int b=(int)rem(c,2);b<6;b+=2)if((b+c+d)%3==0)return b;
    throw logic_error("bad mod 6");
}
int get_a(I b,I c,I d){return int(rem(d-c-3*b,12));}
template<class F>
void model(V w,I B,F fn){
    for(I d=0;d*d*w[3]<=B;d++){
        I t=B-d*d*w[3],q=isq(t/w[2]);
        I c0=d?-q:0;
        for(I c=c0+rem(d-c0,2);c<=q;c+=2){
            I r=t-c*c*w[2],j=isq(r/w[1]);
            I b0=c||d?-j:0;
            for(I b=b0+rem(get_b(c,d)-b0,6);b<=j;b+=6){
                I p=isq((r-b*b*w[1])/w[0]);
                I a0=b||c||d?-p:1;
                for(I a=a0+rem(get_a(b,c,d)-a0,12);a<=p;a+=12){
                    V x{a,b,c,d};fn(x);
                }
            }
        }
    }
}
void test(){
    int count=0;
    for(I a=0;a<12;a++)for(I b=0;b<12;b++)for(I c=0;c<12;c++)for(I d=0;d<12;d++){
        V x{a,b,c,d};
        bool generated=!((c-d)&1)&&get_b(c,d)==b%6&&get_a(b,c,d)==a;
        assert(generated==member(x,1));
        if(generated){++count;assert(member(flip(x),-1)&&flip(flip(x))==x);}
        if(member(x,-1))assert(member(flip(x)));
    }
    assert(count==144);
}
P all_model(const Cone&C,V bound){
    P v;
    for(V w:C.r)model(w,dot(w,bound),[&](V x){v.push_back(x);});
    distinct(v);return v;
}
using Emb=array<V,4>;
bool embed(const Cone&C,const Form&A,Emb&u,int variant=1){
    if(!A.k)return true;
    V w=C.rep();
    P opts[4];
    model(w,dot(w,A.d(A.k-1)),[&](V x){
        if(variant<0)x=flip(x);
        V f=prod(x,x);
        for(int i=0;i<A.k;i++)if(C.vanishes(A.d(i)-f))opts[i].push_back(x);
    });
    for(int i=0;i<A.k;i++)if(opts[i].empty())return false;
    auto go=[&](auto&&self,int i){
        if(i==A.k)return true;
        assert(i>=0&&i<4);
        for(V x:opts[i])for(int sign:{1,-1}){
            if(!i&&sign<0)continue;
            u[i]=sign*x;bool yes=true;
            for(int j=0;j<i;j++)if(!C.vanishes(2*prod(u[j],u[i])-A.g[i][j])){yes=false;break;}
            if(yes&&self(self,i+1))return true;
        }
        return false;
    };
    return go(go,0);
}
P mini_base(){
    P v;
    for(I a=-12;a<=12;a++)for(I b=-12;b<=12;b++)for(I c=-12;c<=12;c++)for(I d=-12;d<=12;d++){
        V x{a,b,c,d};if(member(x)&&rep(x))v.push_back(x);
    }
    return v;
}
static const P short_list=mini_base();
P missing(const Cone&C,int k,const Emb&u,bool first,V bound={},int variant=1){
    Span sp;
    for(int i=0;i<k;i++)assert(sp.add(u[i]));
    P v;
    auto check=[&](V x){
        if(variant<0)x=flip(x);
        auto t=sp;if(t.add(x))v.push_back(prod(x,x));
    };
    if(first){for(V x:short_list)check(x);}
    else {for(V x:all_model(C,bound))check(x);}
    return v;
}
