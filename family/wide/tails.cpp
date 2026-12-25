#include "point.h"
#include <omp.h>
#include "tails.h"
int main(int argc,char**argv){
    try{
        assert(argc==14);
        test();
        int nt=atoi(argv[1]);assert(nt>=1&&nt<=16);omp_set_num_threads(nt);
        {
            auto start=omp_get_wtime();
            step_limit=atoll(argv[2]);maxlevel=atoi(argv[3]);
            V lo{},hi{};for(int i=0;i<4;i++){lo[i]=atoll(argv[i+5]);hi[i]=atoll(argv[i+9]);}
            int extra=atoi(argv[13]);
            if(maxlevel>=0){
                Cone C=Cone::range(lo,hi);cout<<"range "<<C.r<<endl;
                staged(C,nt);
            }
            if(extra==1){
                V tests[]={{1,1,1,1},{1,2,3,4},{1,2,3,7},{1,1,2,4},
                {1,10,46,115},{2,5,23,230},{1,28,52,91},{4,7,13,364},{1,22,34,187},{2,11,17,374}};
                for(V v:tests)ct.points.insert(v);
            }
            ct.show();
            for(auto&kv:ct.n)if(kv.first.find("stuck")!=string::npos||kv.first.find("limit")!=string::npos)throw logic_error("incomplete");
            cerr<<"symbolic seconds "<<omp_get_wtime()-start<<endl;
        }
        if(!atoi(argv[4]))return 0;
        map<V,set<IntMat>> excess;
        P weights(ct.points.begin(),ct.points.end()); ct.seen.clear();ct.points.clear();
        vector<Scalar::Report> logs(weights.size());
        auto start=omp_get_wtime();
        #pragma omp parallel for schedule(dynamic,32)
        for(size_t i=0;i<weights.size();i++){
            Scalar::Engine e;
            logs[i]=e.check(weights[i]);
            if(!e.excess.empty()){
                #pragma omp critical
                excess.emplace(weights[i],e.excess);
            }
        }
        Scalar::Report sum;
        for(auto&r:logs)sum.merge(r);
        sum.show(cout);
        cerr<<"point seconds "<<omp_get_wtime()-start<<endl;
        ofstream out("rays.tsv");
        for(size_t i=0;i<weights.size();i++){
            for(I x:weights[i])out<<x<<'\t';
            for(I v:logs[i].visited)out<<v<<'\t';
            out<<logs[i].iso<<'\t'<<logs[i].fail<<'\t'<<logs[i].resets<<"\n";
        }
        out.close();assert(out);
        ofstream ex("open.tsv");
        for(auto&[w,items]:excess)for(auto&m:items){
            for(I x:w)ex<<x<<'\t';
            for(int i=0;i<4;i++)for(int j=0;j<=i;j++)ex<<m[i][j]<<(i==3&&j==3?'\n':'\t');
        }
        ex.close();assert(ex);cout<<"unmapped rows held for review at "<<excess.size()<<" inputs"<<endl;
    }catch(const exception&e){ct.show();cerr<<e.what()<<endl;return 1;}
    return 0;
}
