// Statistics on rays of a binary weight cone. For a possible greedy basis
// the Gram determinant is 2^4 144^2 times the product of the weights.
#pragma once
#include "point.h"
using Signed=__int128_t;
bool compatible(const Form&A,V r){
    uint64_t t=331776;
    for(auto x:r)t*=uint64_t(x);
    return Scalar::detmod(evaluate(A,r))==t;
}
bool quartic_stop(const Cone&C,const Form&A){
    if(C.r.size()!=2)return false;
    V u=C.r.front(),v=C.r.back();
    for(V p:C.r){
        for(I x:p)if(x>1000000)return false;
        for(auto row:evaluate(A,p))for(I x:row)if(abs(x)>100000000)return false;
    }
    auto value=[&](V p)->Signed{
        auto m=evaluate(A,p);
        Signed a=m[0][0],b=m[1][1],c=m[2][2],d=m[3][3],
            e=m[0][1],f=m[0][2],h=m[1][2],x=m[0][3],y=m[1][3],z=m[2][3];
        Signed t=331776;
        for(I q:p)t*=q;
        return (a*b*c+2*e*f*h-a*h*h-b*f*f-c*e*e)*d
          -x*x*(b*c-h*h)-y*y*(a*c-f*f)-z*z*(a*b-e*e)
          -2*x*y*(f*h-e*c)-2*x*z*(e*h-b*f)-2*y*z*(e*f-a*h)-t;
    };
    Signed a=value(u),e=value(v);
    if(!a||iz(a)!=iz(e))return false;
    Signed f=value(u+v),g=value(u-v);
    Signed c=(f+g)/2-a-e;
    Signed l=(f-g)/2; // b+d
    Signed k=value(2*u+v)-16*a-4*c-e; // 8b+2d
    assert((k-2*l)%6==0);
    Signed b=(k-2*l)/6,d=l-b;
    assert(a+b+c+d+e==f&&a-b+c-d+e==g);
    return iz(b)*iz(a)>=0&&iz(c)*iz(a)>=0&&iz(d)*iz(a)>=0;
}
struct Task{
    Cone c;Form a;Emb u;int variant;
    bool operator<(const Task&o)const{
        if(c.r!=o.c.r)return c.r<o.c.r;
        return a.g<o.a.g;
    }
};

struct Counts{
    vector<Task> pending;
    map<string,I> n;
    set<V> points;
    set<pair<P,P>> seen;

    void touch(string tag,int k,int dim){n[tag+"_"+to_string(k)+"."+to_string(dim)]++;}
    void show(ostream&o=cout){
        I maxw=0; for(auto q:points)maxw=max(maxw,q[3]);o<<"high "<<maxw<<"\n";
        o<<"points "<<points.size()<<"\n";
        for(auto&[k,v]:n){o<<k<<" "<<v<<"\n";}o.flush();
    }
};
thread_local Counts ct;
I step_limit=3000000;
thread_local I states=0;
int maxlevel=4;
P extremes(const Cone&C,P vals){
    P out;distinct(vals);
    for(auto t:vals){
        if(any_of(out.begin(),out.end(),[&](auto w){return C.weak(t-w);}))continue;
        out.erase(remove_if(out.begin(),out.end(),[&](auto w){return C.weak(w-t);}),out.end());
        out.push_back(t);
    }
    return out;
}
P moments(const Cone&C,const P&f){
    P sig;
    for(auto t:f){
        for(size_t i=0;i<C.r.size();i++){
            if(i%4==0)sig.push_back(V{});
            sig.back()[i%4]=dot(t,C.r[i]);
        }
    }
    return sig;
}
bool signcheck(Cone&c, const Form&A){
    int b=A.k-1;
    V x{};x[b]=1;
    auto stab=[&](auto&&self,int i){
        if(i==b)return c.slice(A.at(x)-A.d(b));
        assert(i>=0&&i<4);
        for(int j=-1;j<=1;j++){x[i]=j;if(!self(self,i+1))return false;}
        return true;
    };
    return stab(stab,0);
}
void go(Cone C,Form A);
// Called only after the fast partial test has failed to exhibit a deficit.
struct Supply{
    V t;
    int value;
};
using Table=map<P,Supply>;
void grow(Table&occ,const Cone&C,V f,int inc){
    auto&v=occ[moments(C,{f})];
    v.t=f;
    v.value+=inc;
}
template<class F> void model_residual(const Cone&C,const Form&A,const P&edges,V bound,F use){
    Table occ;
    P u,v;
    for(V w:edges){
        I B=dot(bound,w);
        model(w,B,[&](V x){u.push_back(x);});
        through(evaluate(A,w),A.k,B,[&](V x,I){v.push_back(x);return true;});
    }
    distinct(u);distinct(v);
    for(V x:u)grow(occ,C,prod(x,x),1);
    for(V x:v)grow(occ,C,A.at(x),-1);
    for(auto&kv:occ)if(kv.second.value)use(kv.second);
}
void collision(const Cone&C,const Form&A,V t){
    P eq;
    assert(C.positive(t));
    for(V y:all_model(C,t)){
        V q=t-prod(y,y);
        if(C.intersects(q)&&!C.vanishes(q))eq.push_back(normal(q));
    }
    distinct(eq);
    set<P> done;
    for(auto q:eq){
        Cone u=C;assert(u.eq(q));if(done.insert(u.r).second)go(u,A);
    }
}
// Returns a complete possible first residual list, or delegates all real solutions to hyperplanes.
P next_unplaced(const Cone&C,const Form&A){
    assert(A.k<=3&&A.k>=1);
    V w=C.rep(),q{};
    I best=LLONG_MAX;
    for(I i=1;i<=128;i*=2){
        model_residual(C,A,{w},i*A.d(A.k-1),[&](Supply s){
            if(s.value>0&&dot(w,s.t)<best){
                best=dot(w,s.t);q=s.t;
            }
        });
        if(q!=zero)break;
    }
    assert(q!=zero);
    P out;V deficit{};best=LLONG_MAX;
    model_residual(C,A,C.r,q,[&](Supply s){
        if(s.value>0)out.push_back(s.t);
        if(s.value<0&&dot(w,s.t)<best){best=dot(w,s.t);deficit=s.t;}
    });
    if(deficit!=zero){
        collision(C,A,deficit);
        ct.touch("morecut",A.k,C.dim());
        return {};
    }
    assert(!out.empty());
    ct.touch("unplaced",A.k,C.dim());
    return extremes(C,out);
}
// Compare a short compulsory sample on the rival to the entire target at the cone barycentre.
bool restrict_bad(const Cone&C, const Form&A,int depth=1){
    map<P,pair<int,V>> need;
    V x{};
    auto list=[&](auto&&self,int i){
        if(i==A.k){
            if(!rep(x))return;
            V t=A.at(x);auto&item=need[moments(C,{t})];item.first++;item.second=t;
            return;
        }
        assert(i>=0&&i<4);
        for(int m=-depth;m<=depth;m++){x[i]=m;self(self,i+1);}
    };
    list(list,0);
    V w=C.rep();I B=0;
    for(auto&pr:need)B=max(B,dot(w,pr.second.second));
    model(w,B,[&](V y){
        V f=prod(y,y);
        auto k=need.find(moments(C,{f}));
        if(k!=need.end())k->second.first--;
    });
    V target{};I h=LLONG_MAX;
    for(auto&pr:need)if(pr.second.first>0&&dot(pr.second.second,w)<h){
        target=pr.second.second;h=dot(w,target);
    }
    if(h==LLONG_MAX)return false;
    collision(C,A,target);
    return true;
}
void assignq(Cone C,Form A,int i,bool prev,const Emb*u,int var){
    int k=A.k-1;
    if(i==k){
        if(signcheck(C,A))go(C,A);
        return;
    }
    if(C.r.size()==1){ct.points.insert(C.r[0]);return;}
    V t=A.d(k),d=A.d(i),m=t+d;
    P all;
    if(u)all=missing(C,k,*u,false,t+2*d,var);
    else for(V y:all_model(C,t+2*d))all.push_back(prod(y,y));
    distinct(all);
    for(V f:all){
        if(C.positive(f-m))continue;
        Cone c=C;if(!c.slice(m-f)||!c.slice(f-t))continue;
        vector<Cone> poss;
        V want=2*m-f;
        for(V g:all){
            if(c.vanishes(g-want)){poss={c};break;}
            if(!c.intersects(g-want))continue;
            Cone v=c;assert(v.eq(g-want));
            if(find_if(poss.begin(),poss.end(),[&](auto&w){return w.r==v.r;})==poss.end())poss.push_back(v);
        }
        for(auto&v:poss){
            bool nz=!v.vanishes(m-f);
            for(int j:{1,-1}){
                if(j<0&&(!nz||!prev))continue;
                A.set(i,j*(m-f));
                assignq(v,A,i+1,prev||nz,u,var);
            }
        }
    }
}
void go(Cone C,Form A){
    if(C.empty()||A.k>maxlevel)return;
    if(C.r.size()==1){
        if(A.k<4||compatible(A,C.r.front()))ct.points.insert(C.r.front());
        else ct.n["ray_det"]++;
        return;
    }
    if(A.k<4&&!ct.seen.emplace(C.r,moments(C,A.data())).second)return;
    if(++states>step_limit)throw runtime_error("step budget");
    int k=A.k,d=C.dim();
    ct.touch("entered",k,d);
    if(k==4&&quartic_stop(C,A)){ct.touch("quartic",k,d);return;}
    Emb u{};P pool;
    int var=1;
    bool placed=embed(C,A,u);
    if(!placed&&k>1){var=-1;placed=embed(C,A,u,var);}
    if(!placed){
        if(restrict_bad(C,A)){ct.touch("cut",k,d);return;}
        if(restrict_bad(C,A,2)){ct.touch("cut2",k,d);return;}
        if(k==4){
            if(restrict_bad(C,A,3)){ct.touch("cut3",k,d);return;}
            cerr<<"unresolved cone "<<C.r<<" twice Gram "<<A.data()<<"\n";
            throw logic_error("unresolved candidate");
        }
        pool=next_unplaced(C,A);
        if(pool.empty())return;
    }else{
        ct.touch("embed",k,d);
        if(k==4)return;
        if(k==3 && u[0][3]==0 && u[1][3]==0 && u[2][3]==0) {
            // Height lemma. The current embedding exhibits the saturated horizontal T.
            V f=38*unit(2)-3*unit(3);
            if(!C.positive(f)) {
                ct.touch("layer",k,d);
                if(C.weak(-1*f)||!C.slice(f))return;
                if(C.r.size()==1){ct.points.insert(C.r.front());return;}
            }
        }
        pool=extremes(C,missing(C,k,u,true,{},var));
    }
    assert(!pool.empty());
    for(V t:pool){
        Cone cur=C;bool ok=true;
        for(V p:pool)if(!cur.slice(p-t)){ok=false;break;}
        if(!ok)continue;
        if(k&&!cur.slice(t-A.d(k-1)))continue;
        Form f=A;f.push(t);
        if(k<maxlevel)ct.pending.push_back(Task{cur,f,u,placed?var:0});
    }
}

void staged(Cone C,int nt){
    Counts master;
    go(C,Form());
    swap(ct,master);
    for(int k=1;k<=maxlevel;k++){
        auto list=move(master.pending);
        master.pending.clear();
        sort(list.begin(),list.end());
        list.erase(unique(list.begin(),list.end(),[](const Task&a,const Task&b){
            return a.c.r==b.c.r&&a.a.g==b.a.g;}),list.end());
        cerr<<"ready "<<k<<" initial tasks "<<list.size()<<endl;
        vector<Counts> jobs(nt);
        #pragma omp parallel
        {
            #pragma omp for schedule(dynamic,1)
            for(size_t i=0;i<list.size();i++){
                const Task&t=list[i];
                assert(t.a.k==k);
                ct.seen.clear();
                states=0;
                auto start=omp_get_wtime();
                assignq(t.c,t.a,0,false,t.variant?&t.u:nullptr,t.variant);
                double sec=omp_get_wtime()-start;
                if(sec>4.0){
                    #pragma omp critical
                    cerr<<"long "<<k<<" "<<i<<" "<<sec<<" "<<t.c.r<<" "<<t.a.data()<<endl;
                }
            }
            ct.seen.clear();
            swap(ct,jobs[omp_get_thread_num()]);
        }
        for(auto&z:jobs){
            for(auto&[q,f]:z.n)master.n[q]+=f;
            master.pending.insert(master.pending.end(),make_move_iterator(z.pending.begin()),make_move_iterator(z.pending.end()));
            master.points.merge(z.points);
            z.points.clear();
        }
        cerr<<"finished "<<k<<" pending "<<master.pending.size()<<" rays "<<master.points.size()<<" t "<<omp_get_wtime()<<endl;
    }
    assert(master.pending.empty());
    swap(ct,master);
}
