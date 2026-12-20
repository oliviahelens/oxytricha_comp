#include<bits/stdc++.h>
using namespace std;
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 vector<vector<array<unsigned,4>>> count(100000);
 ifstream q("O.info");string a,b,c,name,seq,bases="ACGT";int k,n,x,d;
 while(q>>k>>a>>b>>n>>x>>d)count[k].resize(n);
 while(cin>>k>>x>>seq>>name>>d){
 for(char b:seq){auto j=bases.find(b);if(j<4)count[k][x][j]++;x++;}}
 for(k=1;k<count.size();k++)for(x=0;x<count[k].size();x++){
 auto h=count[k][x],s=h;sort(s.rbegin(),s.rend());
 if(s[1]>=2 && s[1]*4>=s[0] && s[2]<=1){
 cout<<k<<' '<<x<<' ';for(int j=0;j<4;j++)if(h[j]>=s[1])cout<<bases[j];cout<<' '<<s[0]<<' '<<s[1]<<'\n';}}
}
