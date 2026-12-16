#include <cmath>
#include <complex>
using C=std::complex<float>;
extern "C" void bp(int n,int nt,C *v,double *params,float *pixels,C *o,int mode){
 #pragma omp parallel for schedule(dynamic,32)
 for(int p=0;p<n;p++){
  auto a=pixels+5*p;
  double x=a[0],y=a[1],z=a[2],g=a[3],r0=a[4];
  C s[4]={};
  for(int i=0;i<nt;i++){
   auto b=params+7*i;
   double dr=(x*b[0]+y*b[1]+z*b[2]+b[3]*(1-z*z))/r0;
   if(mode==1) dr=(x*b[4]+y*b[5])/r0;
   float idx=2*(g+dr/1498.96229+b[6]);
   int k=idx;float f=idx-k;
   double ph=dr*(4*M_PI*49920000/299792458.);
   C w(cos(ph),sin(ph));
   auto q=v+(i*3072+k)*4;
   for(int j=0;j<4;j++)s[j]+=w*(q[j]+f*(q[j+4]-q[j]));
  }
  for(int j=0;j<4;j++)o[p*4+j]=s[j];
 }
}
