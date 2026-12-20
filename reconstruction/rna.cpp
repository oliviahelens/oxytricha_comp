#include<bits/stdc++.h>
using namespace std;
string rc(string s){
 reverse(s.begin(),s.end());for(auto &c:s)c=c=='A'?'T':c=='C'?'G':c=='G'?'C':'A';return s;
}
int main(int argc,char**argv){
 ifstream in("motifs");int i;string a,b;
 unordered_map<string,vector<pair<int,int>>> idx;
 vector<array<int,12>> res;
 while(in>>i>>a>>b){
 res.resize(i+1);
 for(auto m:{a,b})for(auto &p:{m,rc(m)})idx[p].push_back({i,m!=a});}
 for(int k=1;k<=6;k++)for(string pre:{"","v"}){
 ifstream f(string(argv[1])+"/"+pre+to_string(k)+".txt");if(!f)throw runtime_error("RNA reads missing");
 string s;while(getline(f,s))for(int j=0;j+31<=s.size();j++){
 auto it=idx.find(s.substr(j,31));if(it!=idx.end())for(auto [n,l]:it->second)res[n][2*k-2+l]++;}}
 for(auto &r:res){for(int n:r)cout<<n<<" ";cout<<"\n";}
}
