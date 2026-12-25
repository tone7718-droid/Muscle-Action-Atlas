// 소프트웨어 래스터라이저: GPU 없이 뼈·근육 메시를 그린다.  gcc -O3 -march=native -ffast-math -shared -fPIC raster.c -o raster.so -lm
#include <math.h>
#include <stdlib.h>
#include <string.h>
static inline float cl(float x){return x<0?0:x>1?1:x;}
// v: n*3 (screen x,y in px, z depth: larger = nearer), nr: n*3 camera-space normals (x right,y up,z toward viewer), col n*3
// fid: per-face object id ; layer: per-face 0 opaque / 1 ghost
void render(int W,int H,const float*v,const float*nr,const float*col,const int*f,const int*fid,const float*falpha,int nf,
            float pxsize,float*out /*W*H*4*/,int*ids,float*zb){
  int N=W*H; float*nb=calloc(N*3,4); float*gz=malloc(N*4); float*ga=calloc(N*4,4);
  for(int i=0;i<N;i++){zb[i]=-1e9f;ids[i]=-1;gz[i]=-1e9f;} memset(out,0,N*16);
  for(int pass=0;pass<2;pass++)
  for(int k=0;k<nf;k++){
    float al=falpha[k]; if((al<0.999f)!=pass) continue;
    const float*a=v+3*f[3*k],*b=v+3*f[3*k+1],*c=v+3*f[3*k+2];
    float x0=fminf(a[0],fminf(b[0],c[0])),x1=fmaxf(a[0],fmaxf(b[0],c[0])),y0=fminf(a[1],fminf(b[1],c[1])),y1=fmaxf(a[1],fmaxf(b[1],c[1]));
    if(x1<0||y1<0||x0>=W||y0>=H) continue;
    int ix0=x0<0?0:(int)x0,ix1=x1>=W-1?W-1:(int)x1+1,iy0=y0<0?0:(int)y0,iy1=y1>=H-1?H-1:(int)y1+1;
    float d=(b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1]); if(fabsf(d)<1e-9f) continue; float id=1/d;
    const float*na=nr+3*f[3*k],*nbv=nr+3*f[3*k+1],*nc=nr+3*f[3*k+2],*ca=col+3*f[3*k],*cb=col+3*f[3*k+1],*cc=col+3*f[3*k+2];
    for(int y=iy0;y<=iy1;y++)for(int x=ix0;x<=ix1;x++){
      float px=x+.5f,py=y+.5f;
      float w1=((px-a[0])*(c[1]-a[1])-(c[0]-a[0])*(py-a[1]))*id, w2=((b[0]-a[0])*(py-a[1])-(px-a[0])*(b[1]-a[1]))*id, w0=1-w1-w2;
      if(w0<-1e-5f||w1<-1e-5f||w2<-1e-5f) continue;
      float z=w0*a[2]+w1*b[2]+w2*c[2]; int p=y*W+x;
      if(pass==0? z<=zb[p] : (z<=zb[p]||z<=gz[p])) continue;
      float n[3]; for(int j=0;j<3;j++) n[j]=w0*na[j]+w1*nbv[j]+w2*nc[j];
      float l=1/(sqrtf(n[0]*n[0]+n[1]*n[1]+n[2]*n[2])+1e-9f); for(int j=0;j<3;j++) n[j]*=l;
      if(n[2]<0){n[0]=-n[0];n[1]=-n[1];n[2]=-n[2];}
      if(pass==0){ zb[p]=z; ids[p]=fid[k]; for(int j=0;j<3;j++){nb[3*p+j]=n[j]; out[4*p+j]=w0*ca[j]+w1*cb[j]+w2*cc[j];} out[4*p+3]=1; }
      else { gz[p]=z; float fr=1-n[2]; float A=cl(al*(0.55f+1.6f*fr*fr)); float s=0.75f+0.25f*n[2];
        for(int j=0;j<3;j++) ga[4*p+j]=(w0*ca[j]+w1*cb[j]+w2*cc[j])*s; ga[4*p+3]=A; }
    }
  }
  // shade
  const float L[3]={-0.42f,0.62f,0.66f}, F[3]={0.75f,0.1f,0.65f};
  static const int S=16; float ox[16],oy[16]; for(int i=0;i<S;i++){float r=0.012f*(0.25f+0.75f*i/(S-1))/pxsize,a=i*2.39996f;ox[i]=r*cosf(a);oy[i]=r*sinf(a);}
  float*sh=malloc(N*4);
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){int p=y*W+x; sh[p]=1; if(ids[p]<0)continue; float occ=0;
    for(int i=0;i<S;i++){int xx=x+(int)ox[i],yy=y+(int)oy[i]; if(xx<0||yy<0||xx>=W||yy>=H)continue; int q=yy*W+xx; if(ids[q]<0)continue;
      float dx=(xx-x)*pxsize,dy=(y-yy)*pxsize,dz=zb[q]-zb[p]; float dd=sqrtf(dx*dx+dy*dy+dz*dz)+1e-6f; float c=(dx*nb[3*p]+dy*nb[3*p+1]+dz*nb[3*p+2])/dd-0.12f; if(c>0) occ+=c/(1+dd*dd*900);}
    sh[p]=1-cl(occ/S*1.7f);}
  for(int p=0;p<N;p++){ if(ids[p]<0)continue; float*n=nb+3*p; float k=n[0]*L[0]+n[1]*L[1]+n[2]*L[2]; k=cl(k*0.7f+0.3f); float fl=cl(n[0]*F[0]+n[1]*F[1]+n[2]*F[2]);
    float I=(0.40f+0.56f*k+0.13f*fl)*(0.35f+0.65f*sh[p]); float sp=0; {float hx=L[0],hy=L[1],hz=L[2]+1;float l=1/sqrtf(hx*hx+hy*hy+hz*hz);float s=(n[0]*hx+n[1]*hy+n[2]*hz)*l; if(s>0) sp=powf(s,40)*0.10f;}
    for(int j=0;j<3;j++) out[4*p+j]=cl(out[4*p+j]*I+sp);
  }
  // outline: silhouette/id change/depth jump
  for(int y=1;y<H-1;y++)for(int x=1;x<W-1;x++){int p=y*W+x; int q[4]={p-1,p+1,p-W,p+W}; float e=0;
    for(int i=0;i<4;i++){ if(ids[q[i]]!=ids[p]&&(zb[q[i]]<zb[p]||ids[q[i]]<0)) {e=fmaxf(e,ids[q[i]]<0?0.85f:0.6f);} else if(ids[p]>=0&&ids[q[i]]==ids[p]&&zb[p]-zb[q[i]]>0.006f) e=fmaxf(e,0.45f);}
    if(ids[p]>=0&&e>0) for(int j=0;j<3;j++) out[4*p+j]=out[4*p+j]*(1-e)+(j==2?0.17f:0.12f)*e; }
  for(int p=0;p<N;p++){ float A=ga[4*p+3]; if(A>0){ for(int j=0;j<3;j++) out[4*p+j]=out[4*p+3]>0? out[4*p+j]*(1-A)+ga[4*p+j]*A : ga[4*p+j]; if(out[4*p+3]==0) out[4*p+3]=A; } }
  free(nb);free(gz);free(ga);free(sh);
}
