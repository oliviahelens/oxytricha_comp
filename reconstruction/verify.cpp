#include<bits/stdc++.h>
using namespace std;
string rc(string s){
 reverse(s.begin(),s.end());for(auto &c:s)c=c=='A'?'T':c=='C'?'G':c=='G'?'C':'A';return s;
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int i;string a,b,c,d;ifstream f("queries");
 vector<set<string>> result;
 unordered_map<string_view,vector<pair<int,string>>> idx;
 vector<string> queries;
 while(f>>i>>a>>b){result.emplace_back();queries.push_back(argv[1][0]=='M'?a:b);}
 vector<string> rev;for(auto &s:queries)rev.push_back(rc(s));
 for(int j=0;j<queries.size();j++)for(auto p:{&queries[j],&rev[j]})
 idx[string_view(*p).substr(0,15)].push_back({j,*p});
 while(getline(cin,a)&&getline(cin,b)&&getline(cin,c)&&getline(cin,d)){
 for(int j=0;j+15<=b.size();j++){
 auto it=idx.find(string_view(b).substr(j,15));if(it==idx.end())continue;
 for(auto &[k,t]:it->second)if(b.compare(j,t.size(),t)==0)result[k].insert(a.substr(0,a.find(' ')));
 }}
 for(auto &v:result)cout<<v.size()<<"\n";
}
