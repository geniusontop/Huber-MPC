// Offline screening only. RK4 in seconds. Accelerated loops share the compiled control laws.
#include "controller.cpp"
constexpr double DT=13.551741898311473;
struct State {
 double c,T,j,f,h;
 State add(State d,double a)const{return {c+a*d.c,T+a*d.T,j+a*d.j,f+a*d.f,h+a*d.h};}
};
extern "C" void batch(int count, int m,double beta,const double *cfg,const double *draws,double *results,int parts){
 Law law(1.9,beta);
 double jump=cfg[0], spike=cfg[1], burst=cfg[2],ft=cfg[3],fc=cfg[4],tj=cfg[5],ts=cfg[6],rate=cfg[7],
 nt=cfg[8],nc=cfg[9],bias=cfg[10],ua=cfg[11],kin=cfg[12],delay=cfg[13],lag=cfg[14],jitter=cfg[15],loss=cfg[16];
 for(int trial=0;trial<count;++trial,draws+=408,results+=13) {
   State y{CS,TC+jump*draws[0],0,CS,TC+jump*draws[0]};
   double peak=abs(y.T-TC),pJ=0,iae=0,ise=0,i1=0,i2=0,time=0,lastbad=0,prev=0,oldz=0,viol=0,missing=0;
   bool failed=peak>=5;
   int streak=0; double estimate=0;
   for(int k=0;k<100&&!failed;++k){
     auto d=draws+8+4*k;
     double duration=DT*(1+jitter*d[2]);
     double z=(ts>0?y.h:y.T)-TC+L*((ts>0?y.f:y.c)-CS)
         +(k<burst?spike*draws[1]:0)+bias*draws[2]+nt*d[0]+L*nc*d[1];
     double report=(lag&&k?oldz:z);
     if (cfg[17]&&lag&&k) report=1.9*oldz+B*prev;
     double u=law.command(m,report)/B;
     // Optional residual cancellation. Retain the same total peak for each policy.
     if(cfg[18]>0 && k){
       double residual=clamp(z-1.9*oldz-B*prev,-cfg[18],cfg[18]);
       if(cfg[19]>0){
         estimate += cfg[19]*(residual-estimate);
         residual=estimate;
       }
       double p=(m==3||m==4 ? law.U : law.M)-abs(residual);
       u=(clamp(B*u,-p,p)-residual)/B;
     }
     oldz=z;
     if((1+d[3])/2<loss){u=prev;missing++;}
     if(abs(u)>5+1e-10)viol++;
     for(int phase=0;phase<2&&!failed;++phase){
       double cmd=phase?u:prev, len=phase?duration-delay:delay;
       if(!len)continue;
       int n=ceil(parts*len/duration);
       double dt=len/n;
       auto rhs=[&](State x){
         double r=x.c*(1+kin*draws[4])*7.2e10*exp(-(72750/8.314)/x.T);
         double thermal=(50000./23900)*(1+ua*draws[3])*(300+(tj>0?x.j:cmd)-x.T);
         return State{(1+(k?0:fc*draws[6])-x.c-r)/60,
            (350+(k?0:ft*draws[5])-x.T+50000./239*r+thermal)/60,
            tj>0?clamp((cmd-x.j)/tj,-rate,rate):0,
            ts>0?(x.c-x.f)/ts:0,ts>0?(x.T-x.h)/ts:0};
       };
       for(int i=0;i<n;++i){
         auto a=rhs(y),b=rhs(y.add(a,dt/2)),c=rhs(y.add(b,dt/2)),e=rhs(y.add(c,dt));
         y=y.add(a,dt/6).add(b,dt/3).add(c,dt/3).add(e,dt/6);
         double err=abs(y.T-TC),j=abs(tj>0?y.j:cmd);
         peak=max(peak,err);pJ=max(pJ,j);
         time+=dt;iae+=dt*err/60;ise+=dt*err*err/60;i1+=dt*j/60;i2+=dt*j*j/60;
         if(err>=5){failed=true;break;}
       }
     }
     prev=u;
     if(abs(y.T-TC)<=.1 && abs(y.c-CS)<=.001)streak++;
     else {lastbad=time;streak=0;}
   }
   bool ok=!failed&&streak>=10;
   double row[]={double(ok),double(failed),ok?lastbad:NAN,time,peak,pJ,iae,ise,i1,i2,viol,missing,y.T};
   copy(row,row+13,results);
 }
}
