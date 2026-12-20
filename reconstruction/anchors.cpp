// Exact, strand-independent 25-mer anchors. Coordinates are zero based.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct Anchor {int id,x,sign,copies=0,hits=0,y=0,dir=0,scaffold=0;};
unordered_map<U,Anchor> index25;
bitset<(1<<27)> present;
unsigned hash27(U k){return (k*11400714819323198485ull)>>37;}
template<class F> void scan(const string &s,F visit){
 U a=0,b=0; int valid=0;
 for(int i=0;i<(int)s.size();i++){
  int d;
  switch(toupper(s[i])){
   case 'A':d=0;break; case 'C':d=1;break;case 'G':d=2;break;case 'T':d=3;break;
   default:valid=0; a=b=0;continue;
  }
  a=((a<<2)|d)&((1ull<<50)-1); b=(b>>2)|(U(3-d)<<48);
  if(++valid>=25)visit(min(a,b),i-24,a<b?1:-1);
 }
}
template<class F> void fasta(string path,F visit){
 ifstream f(path);string l,h,s;int id=0;
 while(getline(f,l)){
  if(l[0]=='>'){if(!s.empty())visit(++id,h,s); h=l.substr(1);s.clear();}
  else s+=l;
 }
 if(!s.empty())visit(++id,h,s);
 if(!id)throw runtime_error(path);
}
int main(int argc,char**argv){
 string p=argv[1],mac=p+".fa";index25.reserve(6000000);
 ofstream info(p+".info"),out(p+".hits");
 fasta(mac,[&](int id,string h,string &s){
  for(char &c:s)c=toupper(c);
  string acc,word,name;istringstream header(h);header>>acc;
  while(header>>word)if(word.find("Contig")==0)name=word;
  info<<id<<'\t'<<acc<<'\t'<<name<<'\t'<<s.size()<<'\t'
      <<count(s.begin(),s.end(),'G')+count(s.begin(),s.end(),'C')<<'\t'
      <<(s.substr(0,60).find("CCCCAAAACCCC")!=string::npos &&
         s.substr(s.size()>60?s.size()-60:0).find("GGGGTTTTGGGG")!=string::npos)<<'\n';
  scan(s,[&](U k,int x,int sign){if(x%12==0){index25[k]={id,x,sign};present.set(hash27(k));}});
 });
 fasta(mac,[](int,string,const string &s){
  scan(s,[](U k,int,int){auto a=index25.find(k);if(a!=index25.end())a->second.copies++;});
 });
 fasta(p+"m.fa",[](int id,string,const string &s){
  scan(s,[&](U k,int y,int sign){
   if(!present[hash27(k)])return;
   auto it=index25.find(k);if(it==index25.end())return;
   auto &a=it->second;a.hits++;a.y=y;a.dir=a.sign*sign;a.scaffold=id;
  });
 });
 for(auto &[k,a]:index25)if(a.copies==1)
  out<<a.id<<'\t'<<a.x<<'\t'<<(a.hits==1?a.scaffold:0)<<'\t'<<a.y<<'\t'<<a.dir<<'\n';
 out.close();
}
