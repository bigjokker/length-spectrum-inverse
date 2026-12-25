#include "reader.h"
int main(int argc,char**argv){
    assert(argc==13);
    int threads=stoi(argv[1]),cap=stoi(argv[2]),depth=stoi(argv[3]),from=stoi(argv[4]);
    Row low{},high{};
    for(int i=0;i<4;i++){low[i]=stoi(argv[i+5]);high[i]=stoi(argv[i+9]);}
    assert(threads>=1&&threads<=16&&cap>0&&depth>0&&depth<=4&&from<6);
    for(int i=0;i<3;i++)assert(low[i]>=low[3]&&low[i]*high[3]<high[i]*low[3]);
    vector<Region> root;
    tets(low,high,[&](auto perm,const Region&s){(void)perm;root.push_back(s);});
    if(from==-2){Region orig;for(auto&v:root)orig.insert(orig.end(),v.begin(),v.end());reduce(orig);root[0]=orig;from=0;}
    vector<Ledger> data(6);
    auto start=Clock::now();
    #pragma omp parallel for schedule(dynamic) num_threads(threads)
    for(int i=0;i<6;i++)if(from<0||i==from){
        Reader r;r.limit=depth;r.budget=cap;
        data[i]=r.run(root[i]);
        ostringstream msg;
        msg<<"tet "<<i<<" t "<<chrono::duration<double>(Clock::now()-start).count()<<"\n";
        data[i].stats(msg);
        #pragma omp critical
        {cout<<msg.str()<<flush;}
    }
    Region all;
    for(auto&x:data)all.insert(all.end(),x.special.begin(),x.special.end());
    reduce(all);
    ofstream file("list.txt");J z=0;
    for(Row v:all){
        file<<v[0]<<" "<<v[1]<<" "<<v[2]<<" "<<v[3]<<"\n";
        z=max(z,v[3]);
    }
    file.close();assert(file);
    cout<<"distinct "<<all.size()<<" high "<<z<<" depth "<<depth<<endl;
}
