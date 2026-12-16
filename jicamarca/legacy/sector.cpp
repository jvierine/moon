#include <cmath>
#include <complex>
using C=std::complex<float>;
extern "C" void bp(int n,int nt,C *v,double *params,float *pixels,C *o,int mode,float *table,double *screen){
 #pragma omp parallel for schedule(dynamic,64)
 for(int p=0;p<n;p++){
  auto a=pixels+20*p;
  double x=a[0],y=a[1],z=a[2],g=a[3],r0=a[4];
  C s[4]={};
  for(int i=0;i<nt;i++){
   auto b=params+7*i;
   double dr=(x*b[0]+y*b[1]+z*b[2]+b[3]*(x*x+y*y))/r0;
   double idx=2*(g+dr/1498.96229+b[6]);
   int k=idx;
   auto window=table+24*int((idx-k)*4096+.5);
   double ph=dr*(4*M_PI*49920000/299792458.);
   auto h=screen+i*15;ph+=h[0]+(x*h[1]+y*h[2])*8./7.;for(int m=0;m<12;m++)ph+=a[5+m]*h[3+m];auto r=screen+15*nt+int(a[17])*nt;auto t=screen+15*nt+((int(a[17])+1)%48)*nt;ph+=a[18]*r[i]+a[19]*t[i]; C w(cos(ph),sin(ph));
   auto q=(float*)(v+(i*3072+k-11)*4);
   float val[8]={};
   for(int j=0;j<24;j++)for(int c=0;c<8;c++)val[c]+=window[j]*q[j*8+c];
   for(int j=0;j<4;j++)s[j]+=w*C(val[2*j],val[2*j+1]);
   if(mode==2 && i%16==15)for(int j=0;j<4;j++){o[(p*(nt/16)+i/16)*4+j]=s[j];s[j]=0;}
  }
  if(mode==0)for(int j=0;j<4;j++)o[p*4+j]=s[j];
 }
}
