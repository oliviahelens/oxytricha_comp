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
  a=((a<<2)|d)&((1ull<<38)-1); b=(b>>2)|(U(3-d)<<36);
  if(++valid>=19)visit(min(a,b),i-18,a<b?1:-1);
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
 ios::sync_with_stdio(false);cin.tie(nullptr);
 unordered_set<U> keys;ifstream t("targets");string g;
 int k,x;map<int,vector<int>> pos;
 while(t>>g>>k>>x)if(g=="Om")pos[k].push_back(x);
 fasta("Om.fa",[&](int i,string h,string &s){
 for(auto p:pos[i])scan(s.substr(max(0,p-110),221),[&](U v,int,int){keys.insert(v);present.set(hash27(v));});});
 string a,b,c,d;
 while(getline(cin,a)&&getline(cin,b)&&getline(cin,c)&&getline(cin,d)){
 bool take=false;
 scan(b,[&](U v,int,int){if(!take&&present[hash27(v)]&&keys.count(v))take=true;});
 if(take)cout<<a<<'\n'<<b<<'\n'<<c<<'\n'<<d<<'\n';}
}
