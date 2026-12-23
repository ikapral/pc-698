// Independent fourth order symmetric splitting for all three physical modes.
// stdin: one run per line. Output times are slow time s=g*t.
#include <iostream>
#include <iomanip>
#include <cmath>
using namespace std;
struct Rot { double c[3],s[3]; };
int main(){
 double g,h,limit,w[3],f[3][3],x[3],p[3]; int id;
 cout<<setprecision(16);
 while(cin>>id>>g>>h>>limit){
  for(double &t:w)cin>>t;
  for(auto &row:f)for(double &t:row)cin>>t;
  for(double &t:x)cin>>t; // x=wQ
  for(double &t:p)cin>>t;
  if(!cin)return 2;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)f[i][j]/=w[j];
  auto make=[&](double dt){Rot r;for(int j=0;j<3;j++){r.c[j]=cos(w[j]*dt);r.s[j]=sin(w[j]*dt);}return r;};
  auto turn=[&](const Rot &r){for(int j=0;j<3;j++){double q=x[j];x[j]=r.c[j]*q+r.s[j]*p[j];p[j]=r.c[j]*p[j]-r.s[j]*q;}};
  auto kick=[&](double dt){double D[3];
   for(int i=0;i<3;i++){double q=0;for(int j=0;j<3;j++)q+=f[i][j]*x[j];D[i]=q*q*q;}
   for(int j=0;j<3;j++){double z=0;for(int i=0;i<3;i++)z+=f[i][j]*D[i];p[j]-=g*dt*w[j]*z;}};
  auto energy=[&](){double E=0;for(int i=0;i<3;i++){E+=.5*(x[i]*x[i]+p[i]*p[i]);double q=0;
   for(int j=0;j<3;j++)q+=f[i][j]*x[j];E+=.25*g*q*q*q*q;}return E;};
  double a=h/(2-cbrt(2.)),b=h-2*a;
  auto A=make(a/2),B=make((a+b)/2);
  double drift=abs(energy()-3),old=0;int event=0;
  for(long long n=1;n*h*g<limit&&event<17;n++){
    turn(A);kick(a);turn(B);kick(b);turn(B);kick(a);turn(A);
    if(n%31==1)drift=max(drift,abs(energy()-3));
    double E=.5*(x[2]*x[2]+p[2]*p[2]),cut=event%2?.2:.5;
    if((event%2==0&&E>=cut)||(event%2==1&&E<=cut)){
       cout<<id<<' '<<event<<' '<<(n-1+(cut-old)/(E-old))*h*g<<' '<<drift<<'\n';event++;
    } old=E;
  }
  cout.flush();
 }
}
