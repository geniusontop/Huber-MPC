// C++17 scalar controller. Units in the UDP interface are K and mol/L.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cmath>
#include <ctime>
#include <vector>
#include <random>
#include <string>
#include <stdexcept>
#include <arpa/inet.h>
#include <unistd.h>
using namespace std;
using stamp=long long;
stamp now(){ timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec*1000000000LL+t.tv_nsec; }
constexpr double B=.6625555695203866, TC=350.0754078282178, CS=.498885472298941, L=43.361222047957554;
struct Line {double start,k,d;};
struct Law {
 double a,b,d,U,M,K,step; int n;
 vector<Line> lines{{0,0,0}};
 Law(double a=1.9,double b=.025,int n=4,double d=1.,double U=5*B):a(a),b(b),d(d),U(U),n(n) {
   if(n>12||n<1||a<=1||b<=0||d<=0||U<=0)throw invalid_argument("design");
   double norm=0;
   for(int j=0;j<n;++j){
     vector<Line> v;
     auto append=[&](double y, Line l){
       double r=a*l.k+(y<d?b:0), c=a*l.d+(y<d?0:b*d);
       v.push_back({((1+r)*y+c)/a,a*r/(1+r),c/(1+r)});
     };
     for(size_t i=0;i<lines.size();++i){
       auto l=lines[i]; append(l.start,l);
       if(l.start<d && (i+1==lines.size()||lines[i+1].start>d))append(d,l);
     }
     lines.swap(v);
     norm+=(n-j)*pow(a,2*j);
   }
   K=lines.front().k; M=min(U,lines.back().d); step=2/(2+b*norm);
 }
 // Strong convexity >=1, smoothness <=1+beta*||G||_F^2.
 // Reverse accumulation of the state derivatives over all moves.
 double optimize(double z,bool huber,double cap)const{
   double u[12]={},y[12];
   for(int it=0;it<10000;++it){
     double x=z,lambda=0,err=0;
     for(int i=0;i<n;i++){x=a*x+u[i];y[i]=huber?clamp(x,-d,d):x;}
     for(int i=n-1;i>=0;--i){
       lambda=a*lambda+b*y[i];
       double h=clamp(u[i]-step*(u[i]+lambda),-cap,cap);
       err=max(err,abs(h-u[i]));u[i]=h;
     }
     if(err<=step*1e-11)return u[0];
   }
   throw runtime_error("solver iteration limit");
 }
 __attribute__((noinline)) double command(int method,double z)const {
   if(method==6)return clamp(-(a-1/a)*z,-M,M);
   if(method==0)return optimize(z,true,U);
   if(method==1){
     double x=abs(z),v=U;
     for(const auto &l:lines)v=min(v,l.k*x+l.d);
     return -copysign(v,z);
   }
   if(method==3||method==5)return optimize(z,false,method==3?U:M);
   double cap=method==2?M:U;
   return clamp(-K*z,-cap,cap);
 }
};
extern "C" double feedback(int method,double z){static const Law law;return law.command(method,z);}
int main(int argc,char**argv){
 Law law; string mode=argc>1?argv[1]:"";
 if(mode=="test"){
   int m,n;double a,b,d,U,z;
   while(scanf("%d%lf%lf%d%lf%lf%lf",&m,&a,&b,&n,&d,&U,&z)==7)
     printf("%.17g\n",Law(a,b,n,d,U).command(m,z));
   return 0;
 }
 if(mode=="bench"){
   mt19937 gen(61742);array<int,6> order{0,1,2,3,4,5};
   volatile double sink=0;
   puts("block,method,ns_per_call,sum");
   for(int i=-100;i<1200;i++){
     double x[256];
     for(int j=0;j<256;++j)x[j]=uniform_real_distribution<double>(-1.,1.)(gen)*(j%2?5:.4);
     shuffle(order.begin(),order.end(),gen);
     for(int m:order){
       double s=0;auto t=now();
       for(double z:x)s+=law.command(m,z);
       auto end=now(); sink=s;
       if(i>=0)printf("%d,%d,%.9f,%.16g\n",i,m,(end-t)/256.,s);
     }
   }
   return !isfinite(sink);
 }
 if(mode!="udp")return 1;
 int fd=socket(AF_INET,SOCK_DGRAM,0); sockaddr_in addr{};
 addr.sin_family=AF_INET;addr.sin_addr.s_addr=htonl(INADDR_LOOPBACK);
 addr.sin_port=htons(argc>2?stoi(argv[2]):0);
 if(bind(fd,(sockaddr*)&addr,sizeof(addr)))return 2;
 socklen_t len=sizeof(addr);getsockname(fd,(sockaddr*)&addr,&len);
 printf("%d\n",ntohs(addr.sin_port));fflush(stdout);
 stamp last=-1;
 for(;;){
   char msg[512];sockaddr_in src{};
   auto size=recvfrom(fd,msg,511,0,(sockaddr*)&src,&len);
   if(size<=0)continue;
   msg[size]=0;
   stamp seq,ts;int m;double T,c;
   bool predict=msg[0]=='P';
   double prev=0;
   int fields=predict ? sscanf(msg,"P1 %lld %lld %d %lf %lf %lf",&seq,&ts,&m,&T,&c,&prev)
                      : sscanf(msg,"M1 %lld %lld %d %lf %lf",&seq,&ts,&m,&T,&c);
   if(fields!=(predict?6:5)||!isfinite(prev)||abs(prev)>5.000001||m<0||m>6||
      !isfinite(T)||!isfinite(c)||abs(c)>1e9||abs(T)>1e9)continue;
   if(seq<=last){
     int l=snprintf(msg,sizeof(msg),"E1 %lld %s",seq,seq==last?"duplicate":"stale");
     sendto(fd,msg,l,0,(sockaddr*)&src,len);continue;
   }
   stamp gap=seq-last-1;last=seq;
   auto start=now();
   double report=(T-TC)+L*(c-CS);
   if(predict)report=law.a*report+B*prev;
   double out=law.command(m,report)/B;
   auto stop=now();
   int l=snprintf(msg,sizeof(msg),"C1 %lld %lld %lld %lld %.17g %lld",seq,ts,start,stop,out,gap);
   sendto(fd,msg,l,0,(sockaddr*)&src,len);
 }
}
