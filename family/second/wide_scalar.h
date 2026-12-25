#pragma once
#include "wide_simplex.h"
// A second, determinant-exact, scalar end test. Keeps a whole prefix in each layer.
// The gram used here is twice the integral quadratic form, not a floating approximation.
namespace rational{
typedef vector<Matrix> Family;
const map<Row,Family> bank={
{Row{1,10,46,115},Family{Matrix{Row{24,6,8,2},Row{6,30,-10,7},Row{8,-10,40,6},Row{2,7,6,42}},Matrix{Row{24,6,8,2},Row{6,30,14,13},Row{8,14,40,14},Row{2,13,14,46}},Matrix{Row{24,6,8,10},Row{6,30,14,9},Row{8,14,40,-2},Row{10,9,-2,46}}}},
{Row{1,22,34,187},Family{Matrix{Row{24,8,6,2},Row{8,40,-2,-10},Row{6,-2,42,15},Row{2,-10,15,70}},Matrix{Row{24,8,6,6},Row{8,40,-2,-6},Row{6,-2,42,-11},Row{6,-6,-11,70}},Matrix{Row{24,8,6,10},Row{8,40,6,14},Row{6,6,42,17},Row{10,14,17,74}}}},
{Row{1,28,52,91},Family{Matrix{Row{24,6,8,2},Row{6,30,-6,-7},Row{8,-6,56,-10},Row{2,-7,-10,66}},Matrix{Row{24,6,8,6},Row{6,30,10,13},Row{8,10,56,18},Row{6,13,18,70}},Matrix{Row{24,6,8,10},Row{6,30,10,-5},Row{8,10,56,14},Row{10,-5,14,70}}}},
{Row{2,5,23,230},Family{Matrix{Row{24,6,8,2},Row{6,30,-10,7},Row{8,-10,40,6},Row{2,7,6,42}},Matrix{Row{24,6,8,2},Row{6,30,14,13},Row{8,14,40,14},Row{2,13,14,46}},Matrix{Row{24,6,8,10},Row{6,30,14,9},Row{8,14,40,-2},Row{10,9,-2,46}}}},
{Row{2,11,17,374},Family{Matrix{Row{24,8,6,2},Row{8,40,-2,-10},Row{6,-2,42,15},Row{2,-10,15,70}},Matrix{Row{24,8,6,6},Row{8,40,-2,-6},Row{6,-2,42,-11},Row{6,-6,-11,70}},Matrix{Row{24,8,6,10},Row{8,40,6,14},Row{6,6,42,17},Row{10,14,17,74}}}},
{Row{4,7,13,364},Family{Matrix{Row{24,6,8,2},Row{6,30,-6,-7},Row{8,-6,56,-10},Row{2,-7,-10,66}},Matrix{Row{24,6,8,6},Row{6,30,10,13},Row{8,10,56,18},Row{6,13,18,70}},Matrix{Row{24,6,8,10},Row{6,30,10,-5},Row{8,10,56,14},Row{10,-5,14,70}}}}
};

struct Retest {};
struct Result{
    J splits=0,rejections=0,witnesses=0,third=0;int prefix=0;
};
struct Solver{
    struct Layer{
        J n;Region vectors;
    };
    vector<Layer> layers;
    vector<Region> minus;
    bool anchor(const Matrix&g)const;
    Row w;
    J B;
    Big disc;
    Result data;
    int lower(J n)const{
        int lo=0,hi=(int)layers.size();
        while(lo<hi){int mid=(lo+hi)/2;if(layers[mid].n<n)lo=mid+1;else hi=mid;}
        return lo;
    }
    bool is_face(const Matrix&g,bool second)const{
        Matrix Y{};
        auto go=[&](auto&& self,int j)->bool{
            if(j<0){Big d=det(Y,4);return d==144||d==-144;}
            assert(j<4);
            int id=lower(g[j][j]/2);
            assert(id<int(layers.size())&&layers[id].n==g[j][j]/2);
            for(Row z:(second?minus[id]:layers[id].vectors)){
                for(int s:{-1,1}){
                    if(j==3&&s>0)continue;
                    bool fits=true;
                    for(int i=j+1;i<4;i++){
                        Big x=0;
                        for(int l=0;l<4;l++)x+=Big(w[l])*z[l]*Y[i][l];
                        if(x*2*s!=g[i][j]){fits=false;break;}
                    }
                    if(fits){Y[j]=times(z,s);if(self(self,j-1))return true;}
                }
            }
            return false;
        };
        return go(go,3);
    }
    void extend(const Matrix&g,int k){
        data.splits++;
        if(k==4){
            if(det(g,k)!=disc)return;
            if(is_face(g,false)||is_face(g,true)){data.witnesses++;return;}if(anchor(g)){data.third++;return;}
        }
        vector<int> free;
        free.reserve(layers.size());
        for(auto&l:layers)free.push_back((int)l.vectors.size());
        if(!ell(g,k,B,[&](Row,J t){
            int a=lower(t);
            return a<int(layers.size())&&layers[a].n==t&&--free[a]>=0;
        })){
            if(k==4)data.rejections++;
            return;
        }
        int p=0;while(p<int(free.size())&&!free[p])p++;
        if(k==4){if(p==int(free.size()))throw Retest{};data.rejections++;return;}
        if(p==int(free.size()))throw Retest{};
        J n=layers[p].n;
        if(k&&2*n<g[k-1][k-1])return;
        Matrix h=g;h[k][k]=2*n;
        if(k&&n+g[k-1][k-1]>B)throw Retest{};
        // Assign inner products in descending order of the old rows.
        auto guess=[&](auto&&self,int i,int fixed)->void{
            if(i<0){
                if(k<3&&det(h,k+1)<=0)return;
                extend(h,k+1);return;
            }
            assert(i<3);J center=n+g[i][i]/2;
            for(int j=p;j<int(free.size())&&layers[j].n<=center;j++)if(free[j]){
                J t=center-layers[j].n;
                int q=lower(center+t);
                if(q==int(free.size())||layers[q].n!=center+t||!free[q])continue;
                for(int sign:{1,-1}){
                    if(sign<0&&(!fixed||!t))continue;
                    h[i][k]=h[k][i]=sign*t;self(self,i-1,fixed||t);
                }
            }
        };
        guess(guess,k-1,0);
    }
    Result check(Row p){
        w=p;disc=331776;J base=0;
        for(J v:w){assert(v>0&&v<100000000);disc*=v;base+=v;}
        for(int loop=1;loop<=128;loop*=2){
            B=6*base*loop;if(B>=600000000)break;
            map<J,Region> models;
            pattern(w,B,[&](Row x){models[pair_at(w,sq(x))].push_back(x);});
            layers.clear();for(auto&[n,seq]:models)layers.push_back({n,move(seq)});
            minus.assign(layers.size(),Region{});
            generate(minusRows,w,B,[&](Row x){
                J h=pair_at(w,sq(x));int j=lower(h);
                assert(j<int(layers.size())&&layers[j].n==h);minus[j].push_back(x);
            });
            for(size_t j=0;j<minus.size();j++)assert(minus[j].size()==layers[j].vectors.size());
            data={};data.prefix=loop;
            try{extend(Matrix{},0);}catch(const Retest&){continue;}
            assert(data.witnesses>0&&((data.third>0)==bool(bank.count(w))));
            return data;
        }
        cerr<<"unresolved weight "<<p<<endl;
        throw logic_error("incomplete isolated check");
    }
};
bool Solver::anchor(const Matrix&g)const{
    auto it=bank.find(w);
    if(it==bank.end())return false;
    for(Matrix M:it->second){
        J c=1;while(Big(c)*c*c*c*det(M,4)<disc)c++;
        assert(Big(c)*c*c*c*det(M,4)==disc);
        for(Row&r:M)for(J&v:r)v*=c;
        Region V[4];Matrix y{};
        ell(M,4,g[3][3]/2,[&](Row x,J h){
            for(int i=0;i<4;i++)if(g[i][i]==2*h){V[i].push_back(x);V[i].push_back(times(x,-1));}
            return true;
        });
        auto fit=[&](auto&&self,int i)->bool{
            if(i==4){Big d=det(y,4);return d==1||d==-1;}
            assert(i>=0&&i<4);
            for(Row x:V[i]){
                bool good=true;
                for(int j=0;j<i;j++){
                    J t=0;for(int u=0;u<4;u++)for(int v=0;v<4;v++)t+=x[u]*M[u][v]*y[j][v];
                    if(t!=g[i][j])good=false;
                }
                y[i]=x;
                if(good&&self(self,i+1))return true;
            }
            return false;
        };
        if(fit(fit,0))return true;
    }
    return false;
}
}
