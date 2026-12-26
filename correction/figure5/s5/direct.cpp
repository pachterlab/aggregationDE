// Evaluate the historical implementation on precomputed equivalence classes.
#include "EMAlgorithm.h"
#include <fstream>
#include <chrono>
using namespace std;
template<typename T> void rd(ifstream& F,T* addr,int n){F.read((char*)addr,n*sizeof(T));if(!F) abort();}
int main(int argc,char** argv){
 ProgramOptions op;op.single_end=true;op.fld=100;op.sd=70;
 KmerIndex idx(op);
 ifstream is("build/info.bin",ios::binary);int n,m,l;rd(is,&n,1);rd(is,&m,1);rd(is,&l,1);
 idx.num_trans=n;idx.target_names_.resize(n);idx.target_lens_.resize(n);
 rd(is,idx.target_lens_.data(),n);vector<int> sz(m);rd(is,sz.data(),m);
 idx.ecmap.resize(m);
 for(int j=0;j<m;j++){idx.ecmap[j].resize(sz[j]);rd(is,idx.ecmap[j].data(),sz[j]);}
 ifstream cm("build/ct.bin",ios::binary);
 MinCollector tc(idx,op);tc.init_mean_fl_trunc(100,70);
 auto means=get_frag_len_means(idx.target_lens_,tc.mean_fl_trunc);
 for(int i=atoi(argv[1]);i<24;i+=atoi(argv[2])){
  auto t=chrono::steady_clock::now();cm.seekg(i*m*sizeof(int));rd(cm,tc.counts.data(),m);
  vector<int> x=tc.counts;string file="build/direct"+to_string(i)+".bin";
  if(argc>3){ifstream bb(argv[3],ios::binary);rd(bb,x.data(),m);file=string(argv[3])+".res";}
  EMAlgorithm em(x,idx,tc,means,op);em.run(10000,50,true,false);
  ofstream fo(file,ios::binary);fo.write((char*)em.alpha_.data(),n*sizeof(double));fo.close();
  if(i==0){ofstream ef("build/eff.bin",ios::binary);ef.write((char*)em.eff_lens_.data(),n*sizeof(double));}
  cerr<<i<<" elapsed "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<endl;
 }
}
