// A second reconstruction. This implementation works with plane polygon sections.
#pragma once
#ifdef NDEBUG
#error assertions required
#endif
#include <array>
#include <vector>
#include <set>
#include <map>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <numeric>
#include <cassert>
#include <stdexcept>
#include <cstdint>
#include <limits>
#include <string>
#include <sstream>
#include <iomanip>
#include <functional>
#include <utility>
using namespace std;
typedef int64_t J;
typedef __int128_t Big;
typedef array<J,4> Row;
typedef array<Row,4> Matrix;
typedef array<Matrix,4> Pencil; // matrices of twice bilinear forms, by coordinate
typedef vector<Row> Region;
constexpr Row unity={1,1,1,1};
J checked(Big q){
    if(q<-1000000000000LL||q>1000000000000LL)throw range_error("linear quantity");
    return J(q);
}
Row sum_of(Row x,Row y){for(int i=0;i<4;i++)x[i]=checked(Big(x[i])+y[i]);return x;}
Row minus_of(Row x,Row y){for(int i=0;i<4;i++)x[i]=checked(Big(x[i])-y[i]);return x;}
Row times(Row x,J n){for(J&a:x)a=checked(Big(a)*n);return x;}
Row sq(Row x){for(J&a:x)a=checked(Big(a)*a);return x;}
J pair_at(Row f,Row a){
    Big n=0;for(int i=0;i<4;i++)n+=Big(a[i])*f[i];return checked(n);
}
Row values(const Region&r,Row f){
    Row p{};for(size_t i=0;i<r.size()&&i<4;++i)p[i]=pair_at(r[i],f);return p;
}
Row totalling(const Region&r){return accumulate(r.begin(),r.end(),Row{},sum_of);}
Row coprime(Row a){
    J g=0;for(J i:a)g=gcd(g,i);assert(g!=0);for(J&i:a)i/=g;return a;
}
ostream&operator<<(ostream&out,Row v){
    out<<'(';for(J q:v)out<<q<<',';return out<<')';
}
Big common(Big x,Big y){while(y){Big t=x%y;x=y;y=t;}return x;}
Row between(Row x,J a,Row y,J b){
    assert(a>0&&b<0);
    Big s[4],g=0;
    for(int i=0;i<4;i++){
        s[i]=a*Big(y[i])-b*Big(x[i]);
        assert(s[i]>0);g=common(s[i],g);
    }
    for(int i=0;i<4;i++)x[i]=checked(s[i]/g);
    return x;
}
bool at_least(const Region&r,Row p,Row q){
    Row d=minus_of(p,q);for(auto&v:r)if(pair_at(d,v)<0)return false;
    return true;
}
bool identical(const Region&r,Row f){for(auto&v:r)if(pair_at(f,v))return false;return true;}
bool zero_meet(const Region&r,Row f){
    int t=0;
    for(auto&v:r){J a=pair_at(f,v);if(!a)return true;t|=a>0?1:2;if(t==3)return true;}
    return false;
}
// Cut every positive-negative pair of generators, including NONEDGES.
// The new wall is at most three-dimensional. Its rays are all positive,
// so in a section by one surviving coordinate the wall is an ordinary
// plane polygon. Remove only its non-extreme points by two monotone chains.
void hull(Region&v,Row f){
    if(v.size()<=1)return;
    int j=0;while(j<4&&!f[j])j++;
    assert(j<4);
    int b=(j+1)%4,x=(j+2)%4,y=(j+3)%4;
    for(const auto&s:v){
        assert(pair_at(f,s)==0);
        for(J i:s)assert(i>=1&&i<=1000000000000LL);
    }
    auto wedge=[&](Row a,Row c,int l){return Big(a[l])*c[b]-Big(c[l])*a[b];};
    sort(v.begin(),v.end(),[&](Row a,Row c){
        Big h=wedge(a,c,x);
        return h<0||(h==0&&wedge(a,c,y)<0);
    });
    v.erase(unique(v.begin(),v.end()),v.end());
    if(v.size()<=2)return;
    auto area=[&](Row u,Row w,Row z){
        return Big(u[b])*(Big(w[x])*z[y]-Big(w[y])*z[x])
             - Big(u[x])*(Big(w[b])*z[y]-Big(w[y])*z[b])
             + Big(u[y])*(Big(w[b])*z[x]-Big(w[x])*z[b]);
    };
    Region result;
    for(int k=0;k<2;k++){
        Region half;
        for(auto a:v){
            while(half.size()>=2&&area(half[half.size()-2],half.back(),a)<=0)half.pop_back();
            half.push_back(a);
        }
        result.insert(result.end(),half.begin(),half.end()-1);
        reverse(v.begin(),v.end());
    }
    assert(result.size()>=2);v.swap(result);
}
template<class F>
void clip(const Region&r,Row f,bool eq,F&& keep){
    Region pos,neg,face;
    for(auto a:r){
        J t=pair_at(f,a);
        (t<0?neg:t>0?pos:face).push_back(a);
    }
    if(neg.empty()&&(!eq||pos.empty())){keep(r);return;}
    if(!neg.empty()&&!pos.empty()){
        for(Row a:pos)for(Row b:neg)face.push_back(between(a,pair_at(f,a),b,pair_at(f,b)));
        hull(face,f);
    }
    if(!eq)face.insert(face.end(),pos.begin(),pos.end());
    if(!face.empty())keep(face);
}
template<class F>
void poly(const Region&r,const Region&ineq,size_t j,F&& keep){
    for(;j<ineq.size();++j)if(!at_least(r,ineq[j],{})){
        clip(r,ineq[j],false,[&](const Region&v){poly(v,ineq,j+1,keep);});
        return;
    }
    keep(r);
}
template<class F> void tets(Row low,Row high,F send){
    array<int,3> order{0,1,2};
    do{
        int mask=0;Region root;
        for(int k=0;k<=3;k++){
            Row v=unity;
            for(int j=0;j<3;j++){
                Row h=(mask&(1<<j))?high:low;
                for(int i=0;i<=j;i++)v[i]*=h[3];
                for(int i=j+1;i<4;i++)v[i]*=h[j];
            }
            root.push_back(coprime(v));
            if(k<3)mask|=1<<order[k];
        }
        send(order,root);
    }while(next_permutation(order.begin(),order.end()));
}
Row diagonal(const Pencil&u,int j){
    Row q{};
    for(int i=0;i<4;i++){assert(u[i][j][j]%2==0);q[i]=u[i][j][j]/2;}
    return q;
}
Matrix specialize(const Pencil&u,Row w){
    Matrix t{};
    for(int i=0;i<4;i++)for(int j=0;j<4;j++){
        Big x=0;for(int e=0;e<4;e++)x+=Big(w[e])*u[e][i][j];t[i][j]=checked(x);
    }return t;
}
J normat(const Matrix&t,Row x){
    Big z=0;
    for(int i=0;i<4;i++)if(x[i]){
        for(int j=0;j<4;j++)z+=Big(x[i])*t[i][j]*x[j];
    }
    assert(!(z%2));return checked(z/2);
}
Row cost(const Pencil&u,Row x){
    Row q;for(int i=0;i<4;i++)q[i]=normat(u[i],x);return q;
}
template<class F>
void signed_cube(int k,int R,F output){
    for(int i=0;i<=R;i++)
    for(int j=k<2?0:-R;j<=(k<2?0:R);j++)
    for(int l=k<3?0:-R;l<=(k<3?0:R);l++)
    for(int m=k<4?0:-R;m<=(k<4?0:R);m++){
        Row x{i,j,l,m};
        if(x>Row{})output(x);
    }
}
int rt(J b){
    assert(b>=0&&b<=10000000000LL);
    J l=0,h=1;while(h*h<=b)h*=2;
    while(h-l>1){J q=(h+l)/2;if(q*q<=b)l=q;else h=q;}
    return int(l);
}
// Generate every residue directly from the orthogonal integral basis.
struct Residues{
    vector<int> first[12][12][12];
    Residues(int e){
        int H[4][4]={{3*e,-1,-1,-1},{1,3*e,1,-1},{1,-1,3*e,1},{1,1,-1,3*e}};
        int count=0;
        for(int i=0;i<12;i++)for(int j=0;j<12;j++)for(int k=0;k<12;k++)for(int l=0;l<12;l++){
            bool valid=true;
            for(auto&r:H)if((i*r[0]+j*r[1]+k*r[2]+l*r[3])%12)valid=false;
            if(valid){
                first[l][k][j].push_back(i);count++;
            }
        }
        assert(count==144);
    }
};
Residues plusRows(1),minusRows(-1);
int rd(int x){return ((x%12)+12)%12;}
template<class F>void generate(const Residues&D,Row w,J t,F push){
    assert(t>=0);
    for(int l=0;l<=rt(t/w[3]);l++){
        J u=t-J(l)*l*w[3];int p=rt(u/w[2]);
        for(int k=l?-p:0;k<=p;k++){
            J v=u-J(k)*k*w[2];int s=rt(v/w[1]);
            for(int j=(l||k)?-s:0;j<=s;j++){
                auto&L=D.first[rd(l)][rd(k)][rd(j)];
                if(L.empty())continue;
                int h=rt((v-J(j)*j*w[1])/w[0]);
                int i0=(l||k||j)?-h:1;
                for(int e:L){
                    for(int i=i0+rd(e-i0);i<=h;i+=12)push(Row{i,j,k,l});
                }
            }
        }
    }
}
template<class F>void pattern(Row w,J t,F push){generate(plusRows,w,t,push);}
Big det(const Matrix&m,int k){
    if(!k)return 1;
    if(k==1)return m[0][0];
    array<int,4> p{0,1,2,3};
    Big ans=0;
    do{
        Big u=1;
        for(int j=0;j<k;j++){
            J z=m[j][p[j]];
            assert(abs(z)<=(k==4?500000000LL:1000000000000LL));
            u*=z;
            for(int h=0;h<j;h++)if(p[j]<p[h])u*= -1;
        }
        ans+=u;
    }while(next_permutation(p.begin(),p.begin()+k));
    return ans;
}
Big cofact(Matrix x,int k,int j){
    swap(x[j],x[k-1]);
    for(auto&r:x)swap(r[j],r[k-1]);
    return det(x,k-1);
}
template<class F>bool ell(const Matrix&m,int k,J B,F process){
    if(!k)return true;
    assert(k>=1&&k<=4&&B>0&&B<=(k==4?250000000LL:1000000000000LL));
    Big D=det(m,k);assert(D>0);
    int s[4]{};
    for(int i=0;i<k;i++){
        assert(det(m,i+1)>0);
        Big h=2*Big(B)*cofact(m,k,i)/D;
        assert(h>=0&&h<=10000000000LL);s[i]=rt(J(h));
    }
    for(int d=-s[3];d<=s[3];d++)
    for(int c=-s[2];c<=s[2];c++)
    for(int b=-s[1];b<=s[1];b++)
    for(int a=0;a<=s[0];a++){
        Row v{a,b,c,d};if(v<=Row{})continue;
        Big n=0;for(int i=0;i<k;i++)if(v[i])for(int j=0;j<k;j++)n+=Big(m[i][j])*v[i]*v[j];
        assert(n>0&&n%2==0);
        if(n<=2*B&&!process(v,J(n/2)))return false;
    }
    return true;
}

// Extreme generators. Any three are independent. Move a fourth
// outside their span to the front whenever it exists.
int prepare(Region&r){
    sort(r.begin(),r.end());assert(!r.empty());
    if(r.size()<4)return int(r.size());
    for(size_t j=3;j<r.size();j++){
        if(det({r[0],r[1],r[2],r[j]},4)){
            swap(r[j],r[3]);return 4;
        }
    }
    return 3;
}
int spanof(const Region&r){
    if(r.size()<=3)return int(r.size());
    return det({r[0],r[1],r[2],r[3]},4)?4:3;
}
