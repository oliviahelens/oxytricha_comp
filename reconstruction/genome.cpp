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
  a=((a<<2)|d)&((1ull<<62)-1); b=(b>>2)|(U(3-d)<<60);
  if(++valid>=31)visit(min(a,b),i-30,a<b?1:-1);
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
int main(){
 ifstream in("motifs");string a,b;int i;
 unordered_map<U,vector<int>> table;
 while(in>>i>>a>>b){
 scan(a,[&](U v,int,int){table[v].push_back(i);present.set(hash27(v));});}
 cout<<"row,genome,contig,start\n";
 for(string file:{"Om","O"})fasta(file+".fa",[&](int id,string name,string &s){
 scan(s,[&](U v,int x,int){
 if(present[hash27(v)]&&table.count(v))for(int j:table[v])cout<<j<<","<<file<<","<<id<<","<<x<<"\n";});});
}
