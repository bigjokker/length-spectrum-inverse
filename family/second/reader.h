// Independent, section polygon reconstruction. No facets, flag, genus or level are inputs.
#include "plane.h"
#include <chrono>
#include <omp.h>
using Clock=chrono::steady_clock;
struct Ledger{
    Region special;
    array<array<J,5>,5> counts{},fall{};
    J matched=0,ternary=0,extended=0;
    void stats(ostream&out){
        for(int i=0;i<=4;i++){
            out<<i<<" nodes / cuts";
            for(int j=2;j<=4;j++)out<<"  "<<counts[i][j]<<"/"<<fall[i][j];
            out<<"\n";
        }
        out<<"embedded "<<matched<<" ternary "<<ternary<<" extensions "<<extended<<" points "<<special.size()<<"\n"<<flush;
    }
};
template<class T>void reduce(vector<T>&v){
    sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());
}
bool placed(const Region&r,const Pencil&u,bool ternary,bool neg=false){
    int k=ternary?3:4;
    Region basis[4];
    J B=pair_at(r.front(),diagonal(u,k-1));
    generate(neg?minusRows:plusRows,r.front(),B,[&](Row x){
        if(ternary&&x[3])return;
        for(int i=0;i<k;i++)if(identical(r,minus_of(sq(x),diagonal(u,i))))basis[i].push_back(x);
    });
    Matrix m{};
    auto solve=[&](auto&& self,int i)->bool{
        if(i==k){
            if(!ternary){Big a=det(m,4);return a==144||a==-144;}
            Big a=det(m,3);return a==144||a==-144; // horizontal kernel, determinant in ordinary coordinates
        }
        assert(0<=i&&i<4);
        for(Row x:basis[i])for(int s:{1,-1}){
            if(i==0&&s<0)continue;
            m[i]=times(x,s);
            bool ok=true;
            for(int j=0;j<i&&ok;j++){
                Row z{};
                for(int v=0;v<4;v++)z[v]=2*m[i][v]*m[j][v]-u[v][i][j];
                if(!identical(r,z))ok=false;
            }
            if(ok&&self(self,i+1))return true;
        }
        return false;
    };
    return solve(solve,0)||(!neg&&placed(r,u,ternary,true));
}
struct Balance{int total=0;Row form{};};
using Inventory=map<Row,Balance>;
void weigh(Inventory&inv,const Region&r,Row f,int n){
    Balance&b=inv[values(r,f)];b.total+=n;b.form=f;
}
Row obligation(const Region&r,const Inventory&inv){
    // Any negative total constrains all remaining solutions to collisions.
    Row pick{};J smallest=INT64_MAX;
    for(const auto&[t,b]:inv)if(b.total<0){
        J z=pair_at(t,unity);
        if(z<smallest){smallest=z;pick=b.form;}
    }
    if(smallest==INT64_MAX)return {};
    assert(pick!=Row{});for(Row w:r)assert(pair_at(pick,w)>0);return pick;
}
Row shortage(const Region&r,const Pencil&u,int k,int depth){
    Inventory want;
    J mx=0;Row w=r.front();
    signed_cube(k,depth,[&](Row x){
        auto f=cost(u,x);mx=max(mx,pair_at(f,w));weigh(want,r,f,-1);
    });
    pattern(w,mx,[&](Row x){
        Row t=values(r,sq(x));auto it=want.find(t);
        if(it!=want.end())it->second.total++;
    });
    return obligation(r,want);
}
// Keep every vector in the prefix of at least one vertex, once up to sign.
// This pairs projections as forms, before tying any more lengths.
Inventory compare(const Region&r,const Pencil&u,int k,Row upper){
    Region left,right;
    for(Row w:r){
        J B=pair_at(upper,w);
        pattern(w,B,[&](Row x){left.push_back(x);});
        if(k)ell(specialize(u,w),k,B,[&](Row x,J){right.push_back(x);return true;});
    }
    reduce(left);reduce(right);
    Inventory inv;
    for(Row x:left)weigh(inv,r,sq(x),1);
    for(Row x:right)weigh(inv,r,cost(u,x),-1);
    return inv;
}
bool impossible(const Region&r,const Pencil&u){
    if(r.size()!=2)return false;
    Matrix a=specialize(u,r[0]),b=specialize(u,r[1]);
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)
        if(abs(a[i][j])>100000000||abs(b[i][j])>100000000)return false;
    Big coeff[5]{};
    for(int mask=0;mask<16;mask++){
        Matrix m{};Big d=331776;
        for(int i=0;i<4;i++){
            int j=(mask>>i)&1;
            m[i]=(j?b:a)[i];
            if(r[j][i]>10000000)return false;
            d*=r[j][i];
        }
        coeff[__builtin_popcount(mask)]+=det(m,4)-d;
    }
    if(!coeff[0]||!coeff[4])return false;
    for(int i=1;i<=4;i++)if(coeff[i]&&((coeff[i]<0)!=(coeff[0]<0)))return false;
    return true;
}
struct Reader{
    Ledger stat;
    J budget=10000000,used=0;
    int limit=4;
    set<Region> seen;
    set<Row> pending;
    void branch(Region r,const Pencil&u,int k);
    void point(Row w){pending.insert(w);}
    void force(const Region&r,const Pencil&u,int k,Row f){
        ++stat.fall[k][spanof(r)];
        Region cond;
        for(Row w:r)pattern(w,pair_at(w,f),[&](Row x){
            Row line=minus_of(sq(x),f);
            if(zero_meet(r,line)&&!identical(r,line))cond.push_back(line);
        });
        reduce(cond);
        for(Row line:cond)clip(r,line,true,[&](Region s){
            assert(prepare(s)<spanof(r));
            branch(move(s),u,k);
        });
    }
    void pair_entries(const Region&r,Pencil&u,int k,int i,bool signed_before,const Region&pool){
        if(r.size()==1){
            if(k==3&&i==k){
                Matrix z=specialize(u,r[0]);Big d=331776;bool ok=true;
                for(int m=0;m<4;m++){
                    if(r[0][m]>10000000)ok=false;
                    if(ok)d*=r[0][m];
                    for(J y:z[m])if(abs(y)>100000000)ok=false;
                }
                if(ok&&det(z,4)!=d)return;
            }
            point(r[0]);return;
        }
        const Row d=diagonal(u,k);
        if(i==k){
            Region checks;
            signed_cube(k,1,[&](Row x){
                for(int s:{1,-1}){
                    x[k]=s;
                    Row test=minus_of(cost(u,x),d);
                    if(!at_least(r,test,{}))checks.push_back(test);
                }
            });
            poly(r,checks,0,[&](const Region&s){branch(s,u,k+1);});
            return;
        }
        Row m=sum_of(d,diagonal(u,i));
        for(Row f:pool){
            if(!zero_meet(r,minus_of(m,f))&&at_least(r,f,m))continue;
            Region bounds{minus_of(f,d),minus_of(m,f)};
            poly(r,bounds,0,[&](const Region&s){
                if(s.size()==1){point(s[0]);return;}
                Row g=minus_of(times(m,2),f),z=minus_of(m,f);
                auto enter=[&](const Region&t){
                    bool nonzero=!identical(t,z);
                    for(int h:{-1,1}){
                        if(h>0&&(!nonzero||!signed_before))continue;
                        for(int j=0;j<4;j++)u[j][k][i]=u[j][i][k]=h*z[j];
                        pair_entries(t,u,k,i+1,signed_before||nonzero,pool);
                    }
                };
                Region constraints;
                for(Row a:pool){
                    Row p=minus_of(g,a);
                    if(identical(s,p)){enter(s);return;}
                    if(zero_meet(s,p))constraints.push_back(p);
                }
                for(Row p:constraints)clip(s,p,true,enter);
            });
        }
    }
    Ledger run(const Region&root){
        branch(root,Pencil{},0);
        stat.special=Region(pending.begin(),pending.end());
        return move(stat);
    }
};
void Reader::branch(Region r,const Pencil&u,int k){
    if(r.size()==1){point(r[0]);return;}
    prepare(r);
    if(k<4){
        Region key=r;
        for(int i=0;i<k;i++)for(int j=i;j<k;j++){
            Row f{};
            for(int t=0;t<4;t++)f[t]=u[t][i][j];
            key.push_back(values(r,f));
        }
        // Anchor the key by dimensions as well.
        key.push_back(Row{k,(J)r.size(),-1,-1});
        if(!seen.insert(move(key)).second)return;
    }
    if(++used>budget){stat.stats(cerr);throw logic_error("symbolic budget");}
    ++stat.counts[k][spanof(r)];
    if(k==4&&impossible(r,u))return;
    if(k>=2){
        Row f=shortage(r,u,k,1);
        if(f!=Row{}){force(r,u,k,f);return;}
        if(k==4){
            if(placed(r,u,false)){stat.matched++;return;}
            f=shortage(r,u,k,2);
            if(f==Row{})f=shortage(r,u,k,3);
            if(f==Row{})throw logic_error("unresolved full");
            force(r,u,k,f);return;
        }
        if(k==3&&at_least(r,Row{0,0,0,3},Row{0,0,38,0})&&placed(r,u,true)){stat.ternary++;return;}
    }
    if(k>=limit)return;
    Row last=k?diagonal(u,k-1):Row{};
    Region pool;
    for(J j=1;j<=64;j*=2){
        // Guarantee d<=B everywhere via one formally positive profile,
        // then every two-entry test uses only the interval up to B+2*last.
        Row B=times(unity,j),top=sum_of(B,times(last,2));
        auto inv=compare(r,u,k,top);
        auto bad=obligation(r,inv);
        if(bad!=Row{}){force(r,u,k,bad);return;}
        pool.clear();bool valid=false;
        for(const auto&[key,a]:inv)if(a.total>0){
            pool.push_back(a.form);
            if(at_least(r,B,a.form))valid=true;
        }
        if(!valid){pool.clear();stat.extended++;continue;}
        break;
    }
    if(pool.empty())throw logic_error("missing upper");
    Region mins;
    for(Row f:pool){
        bool include=true;
        for(Row g:pool)if(f!=g&&at_least(r,f,g)){include=false;break;}
        if(include)mins.push_back(f);
    }
    assert(!mins.empty());
    for(Row f:mins){
        Region h{minus_of(f,last)};
        for(Row g:mins)if(f!=g)h.push_back(minus_of(g,f));
        Pencil t=u;
        for(int j=0;j<4;j++)t[j][k][k]=2*f[j];
        poly(r,h,0,[&](const Region&s){pair_entries(s,t,k,0,false,pool);});
    }
}
