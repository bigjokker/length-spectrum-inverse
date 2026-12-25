#include "wide_scalar.h"
#include <omp.h>
int main(int argc,char**argv){
    assert(argc==4);
    int t=stoi(argv[1]);assert(t>0&&t<=16);
    assert(ifstream(argv[2]).good());
    ifstream f(argv[2]);ofstream out(argv[3]);
    size_t n=0;
    J cnt=0,success=0,extra=0,bad=0,steps=0;
    Region seq;
    while(f){
        seq.clear();
        Row v;
        while(seq.size()<60000&&f>>v[0]>>v[1]>>v[2]>>v[3])seq.push_back(v);
        vector<rational::Result> data(seq.size());
        #pragma omp parallel for num_threads(t) schedule(dynamic,64)
        for(size_t j=0;j<seq.size();j++)data[j]=rational::Solver().check(seq[j]);
        for(auto&z:data){
            extra+=z.third;success+=z.witnesses;cnt+=z.splits;bad+=z.rejections;steps+=z.prefix>1;
            out<<z.splits<<" "<<z.rejections<<" "<<z.witnesses<<" "<<z.prefix<<" "<<z.third<<"\n";
        }
        n+=seq.size();
    }
    out.close();assert(out&&f.eof());
    cout<<"checked "<<n<<" nodes "<<cnt<<" maps "<<success<<" known extra "<<extra<<" exclusions "<<bad<<" increased "<<steps<<endl;
}
