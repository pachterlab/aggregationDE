// Sparse traversal of kallisto 0.43.1's EM without bias correction.
// Skip zero-count ECs and compact zero-abundance entries between iterations.
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include <string>
#include <thread>
#include <mutex>
#include <atomic>
#include <random>
#include <fstream>
#include <iostream>
#include <numeric>
#include <chrono>
#include <limits>
using namespace std;
using I=vector<int>;using D=vector<double>;
template<typename T> void rd(ifstream& f, T* a,size_t n){f.read((char*)a,n*sizeof(T));if(!f)abort();}
template<typename T> void save(string s,vector<T>& x){ofstream f(s,ios::binary);f.write((char*)x.data(),x.size()*sizeof(T));if(!f)abort();}
struct data_t{
 int n,m,l;I sz,tx,first,counts;D len;
 data_t(){
  ifstream f("build/info.bin",ios::binary);rd(f,&n,1);rd(f,&m,1);rd(f,&l,1);f.seekg(n*4,ios::cur);
  sz.resize(m);rd(f,sz.data(),m);tx.resize(l);rd(f,tx.data(),l);
  first.resize(m+1);partial_sum(sz.begin(),sz.end(),first.begin()+1);
  len.resize(n);ifstream ff("build/eff.bin",ios::binary);rd(ff,len.data(),n);
  counts.resize(m*24);ifstream fc("build/ct.bin",ios::binary);rd(fc,counts.data(),m*24);
 }
 I sample(int k,int bs){
  auto c=counts.data()+m*k;I out(m);
  if(!bs){copy(c,c+m,out.begin());return out;}
  std::mt19937_64 rng(2018+1000*k+bs);
  int left=accumulate(c,c+m,0),draws=left;
  for(int j=0;j<m&&draws>0;++j)if(c[j]){
   out[j]=(left==c[j])?draws:binomial_distribution<int>(draws,double(c[j])/left)(rng);
   draws-=out[j];left-=c[j];
  }
  if(draws)abort();return out;
 }
 D em(int k,const I& x,int& round){
  auto count=counts.data()+m*k;I member,ends,obs;D w,cur(n,1.0/n),nxt(n),one(x.begin(),x.begin()+n);
  member.reserve(1400000);w.reserve(1400000);ends.reserve(200000);obs.reserve(200000);
  for(int j=n;j<m;++j)if(x[j]){
   for(int r=first[j];r<first[j+1];++r){int h=tx[r];member.push_back(h);w.push_back(count[j]/len[h]);}
   ends.push_back(member.size());obs.push_back(x[j]);
  }
  bool finish=false;
  for(round=0;round<10000;++round){
   copy(one.begin(),one.end(),nxt.begin());int begin=0;
   for(int j=0;j<(int)ends.size();++j){
    int end=ends[j];double denom=0.;
    for(int r=begin;r<end;++r)denom+=cur[member[r]]*w[r];
    if(denom>0){
     double factor=obs[j]/denom;
     for(int r=begin;r<end;++r)nxt[member[r]]+=(w[r]*cur[member[r]])*factor;
    } begin=end;
   }
   cur.swap(nxt);
   if(finish)break;
   if(round>50){
    int j=0;
    for(;j<n;++j)if(cur[j]>.01&&abs(cur[j]-nxt[j])/cur[j]>.01)break;
    if(j==n){finish=true;for(auto& val:cur)if(val<1e-8)val=0;}
   }
   if(round==20 || round==150 || round==500){
    int past=0,to=0;for(int j=0;j<(int)ends.size();++j){
     int end=ends[j];
     for(int r=past;r<end;++r)if(cur[member[r]]!=0){member[to]=member[r];w[to]=w[r];++to;}
     ends[j]=to;past=end;
    }
   }
  }
  return cur;
 }
};
int main(int argc,char**argv){
 data_t a;atomic<int> idx{atoi(argv[1])};int lim=atoi(argv[2]);mutex guard;vector<thread> pool;
 for(int u=0;u<atoi(argv[3]);++u)pool.emplace_back([&](){
  while(true){
   int i=idx++;if(i>=lim)return;int k=i%24,b=i/24;
   auto t=chrono::steady_clock::now();
   auto ct=a.sample(k,b);if(b==1&&k<2)save("build/btest"+to_string(k),ct);
   int rounds;D result=a.em(k,ct,rounds);double total=accumulate(result.begin(),result.end(),0.);
   if(!isfinite(total)||abs(total-accumulate(ct.begin(),ct.end(),0.))>0.1)abort();
   save("build/m"+to_string(i)+".bin",result);
   lock_guard<mutex> lk(guard);
   cout<<i<<" "<<k<<" "<<b<<" "<<rounds<<" "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<endl;
  }
 });
 for(auto& t:pool)t.join();
}
