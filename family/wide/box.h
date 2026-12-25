#pragma once
#include "core.h"
// Primitive input to ellipsoid enumeration is twice a Gram. Lengths are not doubled.
using IntMat=array<V,4>;
W minor3(const IntMat&m,int k,int skip=-1){
    int p[4]{},n=0;
    for(int i=0;i<k;i++)if(i!=skip)p[n++]=i;
    if(!n)return 1;
    assert(0<n&&n<=3);
    int a=p[0],b=p[1],c=p[2];
    W u=m[a][a],v=m[b][b],w=m[c][c],x=m[a][b],y=m[a][c],z=m[b][c];
    return n==1?u:n==2?u*v-x*x:u*v*w+2*x*y*z-u*z*z-v*y*y-w*x*x;
}
int bound_root(W top,W bottom){
    assert(top>=0&&bottom>0);
    W h=top/bottom;
    assert(h<=10000000000LL);
    I x=sqrt(double(h));
    while(W(x+1)*(x+1)<=h)++x;
    while(W(x)*x>h)--x;
    assert(W(x)*x<=h&&W(x+1)*(x+1)>h);
    return int(x);
}
// The determinant arithmetic below has at most 6 terms, each at most 10^36.
// The box is exact; stopping early means the callback has already refuted the test.
template<class F>
bool through(const IntMat&m,int k,I B,F visit){
    assert(1<=k&&k<=3&&0<=B&&B<=1000000000000LL);
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)assert(abs(m[i][j])<=1000000000000LL);
    W g=minor3(m,k);assert(g>0&&m[0][0]>0&&(k<2||minor3(m,2)>0));
    int s[3]{};
    for(int i=0;i<k;i++)s[i]=bound_root(2*W(B)*minor3(m,k,i),g);
    V v{};
    for(int a=0;a<=s[0];a++){
        v[0]=a;W h0=W(a)*a*m[0][0];
        for(int b=(a?-s[1]:0);b<=s[1];b++){
            v[1]=b; W h=h0+W(b)*(W(b)*m[1][1]+2*W(a)*m[0][1]);
            for(int c=(a||b?-s[2]:1);c<=s[2];c++){
                v[2]=c;W n=h+W(c)*(W(c)*m[2][2]+2*(W(a)*m[0][2]+W(b)*m[1][2]));
                assert(n>0&&!(n&1));
                if(n<=2*W(B)&&!visit(v,I(n/2)))return false;
            }
        }
    }
    return true;
}
IntMat evaluate(const Form&A,V r){
    IntMat m{};
    for(int i=0;i<A.k;i++)for(int j=0;j<A.k;j++)m[i][j]=dot(r,A.g[i][j]);
    return m;
}
