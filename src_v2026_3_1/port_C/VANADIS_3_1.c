/* Vanadis 3D v3.1.0, DR stabilization, theta=2/3.
 * Direct C translation from VANADIS(20261210-103757).FOR.
 * Copyright (c) 1995-2026 Marek Chodorski.
 * GPL-3.0 / commercial licensing, see original project LICENSE.md.
 * C90 computational core; OpenMP directives are optional extensions.
 * The CUDA BiCG kernel is EXTERNAL and unchanged.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
/* MSVC provides isfinite; other C90 compilers need a fallback. */
#ifndef _MSC_VER
#define isfinite(x) ((x)==(x) && fabs(x)<=DBL_MAX)
#endif
#include <ctype.h>
#include <errno.h>
#include <time.h>
#include <sys/stat.h>
#ifdef _WIN32
#include <direct.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
#define NX 7
#define NY 20
#define NZ 20
#define NN (NX*NY*NZ)
#define NE ((NX-1)*(NY-1)*(NZ-1))
#define NT 2000
#define DT 100
#define DIAG_QA 0
#define MASS_QA 1
#define ELEM(e,a) conn[(a)*NE+(e)]
#define FACE(e,f) face[(f)*NE+(e)]
#define A8(a,i,j) (a)[(i)*8+(j)]
#define FATAL(msg) do { fprintf(stderr,"ERROR: %s\n",(msg)); exit(1); } while(0)

/* Same pointer-by-reference ABI as current Fortran CUDA wrapper, 15 args. */
extern void kernel_dbcg_simple_(int *,double *,double *,double *,
    int *,int *,double *,double *,int *,double *,int *,int *,int *,int *,int *);

static double cfg_q,cfg_k,cfg_p,cfg_v1,cfg_v2,cfg_v3,cfg_alpha;
static double gg[27][4], g3[3]={-0.774596669241483,0.0,0.774596669241483};
static double gw3[3]={0.555555555555556,0.888888888888889,0.555555555555556};
static const int fnodes[6][4]={{0,1,2,3},{4,5,6,7},{0,3,7,4},{1,2,6,5},{3,2,6,7},{0,1,5,4}};
static double xground[NY][NZ], dygrid[NY], dzgrid[NZ];
static int conn[8*NE], face[6*NE];
static double xx[NN],yy[NN],zz[NN],u[NN],u_prev[NN],bb[64*NE];

typedef struct { double n[8],w[8],dx[8],dy[8],dz[8];
    double lambda[3],v[3],det,x,y,z; } GP;
typedef struct { double hnew[64],hold[64],mnew[64],mold[64],
    fnew[8],fold[8],pnew,pold; } Elem;
typedef struct { double q,in,out,div,p,alpha; } Rates;
typedef struct { double q,in,out,div,p,alpha,dir,eps; } Totals;

static double clock_sec(void)
{
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return (double)clock()/CLOCKS_PER_SEC;
#endif
}
static void *xmalloc(size_t n) {void *p=malloc(n);if (!p) FATAL("out of memory"); return p;}
static double min2(double a,double b){return a<b?a:b;}
static double max2(double a,double b){return a>b?a:b;}
static void init_gauss(void)
{
    int i,j,k,t=0;
    for(i=0;i<3;i++)for(j=0;j<3;j++)for(k=0;k<3;k++){
        gg[t][0]=g3[i];gg[t][1]=g3[j];gg[t][2]=g3[k];
        gg[t][3]=gw3[i]*gw3[j]*gw3[k]; t++;
    }
}
static void read_cfg(void)
{
    FILE *f=fopen("vanadis.cfg","r");char line[512],*p,*end,answer[32];
    double vals[7];int i,n=0,j;
    if(!f) FATAL("cannot open vanadis.cfg");
    for(i=0;i<5;i++)if(!fgets(line,sizeof(line),f)) FATAL("cfg header");
    while(n<7 && fgets(line,sizeof(line),f)){
        p=line;
        while(*p && n<7){
            while(isspace((unsigned char)*p))p++;
            if(!*p)break;
            for(j=0;p[j] && !isspace((unsigned char)p[j]);j++){
                if(p[j]=='D'||p[j]=='d')p[j]='E';
            }
            vals[n]=strtod(p,&end);
            if(end==p){while(*p && !isspace((unsigned char)*p))p++;}
            else {n++;p=end;}
        }
    }
    fclose(f);if(n!=7)FATAL("cfg expected seven numbers");
    cfg_q=vals[0];cfg_k=vals[1];cfg_p=vals[2];cfg_v1=vals[3];
    cfg_v2=vals[4];cfg_v3=vals[5];cfg_alpha=vals[6];
    printf("\n Configuration parameters:\n Q=%g K=%g P=%g V1=%g V2=%g V3=%g ALPHA=%g\n",
        cfg_q,cfg_k,cfg_p,cfg_v1,cfg_v2,cfg_v3,cfg_alpha);
    printf(" v,K,alpha evaluated locally at Gauss points.\n IS IT CORRECT? [Y/N]\n");
    if(!fgets(answer,sizeof(answer),stdin)||tolower((unsigned char)answer[0])!='y')exit(0);
}
static void make_output_dir(void)
{
#ifdef _WIN32
    if(_mkdir("output")!=0 && errno!=EEXIST) FATAL("mkdir output");
#else
    if(mkdir("output",0777)!=0 && errno!=EEXIST) FATAL("mkdir output");
#endif
}
static void grid_init(void)
{
    static const double dx[NX]={0,20,35,85,135,230,420};
    static const double dh[NY]={-4000,-1500,-900,-700,-500,-400,-270,-180,-90,-25,
        25,90,180,270,400,500,700,900,1500,4000};
    int i,j,k,e=0,n;
    for(i=0;i<NY;i++)for(j=0;j<NZ;j++)xground[i][j]=0.0;
    xground[9][9]=0;xground[10][9]=1;
    xground[9][10]=4;xground[10][10]=7;
    for(i=0;i<NY;i++)dygrid[i]=dh[i];
    for(j=0;j<NZ;j++)dzgrid[j]=dh[j];
    n=0;
    for(k=0;k<NZ;k++)for(j=0;j<NY;j++)for(i=0;i<NX;i++){
        double r=(dx[i]-dx[0])/(dx[NX-1]-dx[0]);
        xx[n]=dx[i]+(1.0-r)*(xground[j][k]-dx[0]);
        yy[n]=dh[j];zz[n]=dh[k];n++;
    }
    for(k=0;k<NZ-1;k++)for(j=0;j<NY-1;j++)for(i=0;i<NX-1;i++){
        int a=i+NX*j+NX*NY*k;
        ELEM(e,0)=a+1;ELEM(e,1)=a+2;
        ELEM(e,2)=a+NX+2;ELEM(e,3)=a+NX+1;
        ELEM(e,4)=a+NX*NY+1;ELEM(e,5)=a+NX*NY+2;
        ELEM(e,6)=a+NX*NY+NX+2;ELEM(e,7)=a+NX*NY+NX+1;
        for(n=0;n<6;n++)FACE(e,n)=0;
        if(k==0)FACE(e,0)=1;
        if(k==NZ-2)FACE(e,1)=2;
        if(i==0)FACE(e,2)=3;
        if(i==NX-2)FACE(e,3)=4;
        if(j==NY-2)FACE(e,4)=5;
        if(j==0)FACE(e,5)=6;
        e++;
    }
    if(e!=NE||n<0)FATAL("grid topology");
}
static void terrain_geometry(double y,double z,double *h,double *hy,double *hz)
{
    int j=NY-2,k=NZ-2,i;double r,s,a,b,c,d;
    y=max2(dygrid[0],min2(y,dygrid[NY-1]));
    z=max2(dzgrid[0],min2(z,dzgrid[NZ-1]));
    for(i=0;i<NY-1;i++)if(y<=dygrid[i+1]){j=i;break;}
    for(i=0;i<NZ-1;i++)if(z<=dzgrid[i+1]){k=i;break;}
    r=(y-dygrid[j])/(dygrid[j+1]-dygrid[j]);
    s=(z-dzgrid[k])/(dzgrid[k+1]-dzgrid[k]);
    a=xground[j][k];b=xground[j+1][k];
    c=xground[j][k+1];d=xground[j+1][k+1];
    *h=(1-r)*(1-s)*a+r*(1-s)*b+(1-r)*s*c+r*s*d;
    *hy=((1-s)*(b-a)+s*(d-c))/(dygrid[j+1]-dygrid[j]);
    *hz=((1-r)*(c-a)+r*(d-b))/(dzgrid[k+1]-dzgrid[k]);
}
static void velocity_field(int t,double x,double y,double z,double v[3])
{
    double h,hy,hz;(void)t;(void)x;
    terrain_geometry(y,z,&h,&hy,&hz);
    v[1]=cfg_v2;v[2]=cfg_v3;v[0]=v[1]*hy+v[2]*hz;
}
static double velocity_divergence(int t,double x,double y,double z)
{
    double v1[3],v2[3],h,d=0.0;
    h=max2(1e-5,1e-5*(1+fabs(x)));
    velocity_field(t,x+h,y,z,v1);velocity_field(t,x-h,y,z,v2);
    d=(v1[0]-v2[0])/(2*h);
    h=max2(1e-5,1e-5*(1+fabs(y)));
    velocity_field(t,x,y+h,z,v1);velocity_field(t,x,y-h,z,v2);
    d+=(v1[1]-v2[1])/(2*h);
    h=max2(1e-5,1e-5*(1+fabs(z)));
    velocity_field(t,x,y,z+h,v1);velocity_field(t,x,y,z-h,v2);
    d+=(v1[2]-v2[2])/(2*h);
    return d;
}
static void diffusion_field(int t,double x,double y,double z,double a[3])
{(void)t;(void)x;(void)y;(void)z;a[0]=a[1]=a[2]=cfg_k;}
static void alpha_field(int t,double x,double y,double z,double *a,double *q)
{(void)t;(void)x;(void)y;(void)z;*a=cfg_alpha;*q=0.0;}
static double source_term(int t,int e){return t>=0 && e==1082?cfg_q:0.0;}
static double licz_p(double c){return cfg_p+(cfg_p/5e-6)*fabs(c);}
static void element_nodes(int e,double x[8],double y[8],double z[8])
{int i,n;for(i=0;i<8;i++){n=ELEM(e,i)-1;x[i]=xx[n];y[i]=yy[n];z[i]=zz[n];}}
static void shape8(double xi,double eta,double zeta,double n[8],double d[3][8])
{
    static const int sign[8][3]={{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
                                 {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
    int a;double r,s,t;
    for(a=0;a<8;a++){
        r=1+sign[a][0]*xi;s=1+sign[a][1]*eta;t=1+sign[a][2]*zeta;
        n[a]=.125*r*s*t;
        d[0][a]=.125*sign[a][0]*s*t;
        d[1][a]=.125*sign[a][1]*r*t;
        d[2][a]=.125*sign[a][2]*r*s;
    }
}
static double jacobian(double d[3][8],const double x[8],
    const double y[8],const double z[8],double j[3][3])
{
    int a,b,i;double det;
    for(i=0;i<3;i++)for(b=0;b<3;b++)j[i][b]=0;
    for(a=0;a<8;a++)for(b=0;b<3;b++){
        j[0][b]+=x[a]*d[b][a];j[1][b]+=y[a]*d[b][a];j[2][b]+=z[a]*d[b][a];
    }
    det=j[0][0]*(j[1][1]*j[2][2]-j[1][2]*j[2][1])
       -j[0][1]*(j[1][0]*j[2][2]-j[1][2]*j[2][0])
       +j[0][2]*(j[1][0]*j[2][1]-j[1][1]*j[2][0]);
    return det;
}
static void gauss_dr(int time,double xi,double eta,double zeta,
    const double xn[8],const double yn[8],const double zn[8],GP *p)
{
    double d[3][8],j[3][3],vnorm,jn[3],jscale,jf=0,invf=0;
    double inv[3][3],invdet,ex,ey,ez,gx,gy,gz,gnorm,h,ls,adv,pe,beta,tau=0;
    int a,b;
    shape8(xi,eta,zeta,p->n,d);
    p->x=p->y=p->z=0.0;
    for(a=0;a<8;a++){
        p->x+=p->n[a]*xn[a];p->y+=p->n[a]*yn[a];p->z+=p->n[a]*zn[a];
    }
    velocity_field(time,p->x,p->y,p->z,p->v);
    diffusion_field(time,p->x,p->y,p->z,p->lambda);
    for(a=0;a<3;a++)if(p->lambda[a]<0)FATAL("negative diffusion");
    p->det=jacobian(d,xn,yn,zn,j);
    for(a=0;a<3;a++){
        jn[a]=sqrt(j[a][0]*j[a][0]+j[a][1]*j[a][1]+j[a][2]*j[a][2]);
    }
    jscale=jn[0]*jn[1]*jn[2];
    if(jscale<=0||p->det<=0||fabs(p->det)/jscale<1e-12)FATAL("invalid Jacobian");
    invdet=1.0/p->det;
    inv[0][0]=invdet*(j[1][1]*j[2][2]-j[1][2]*j[2][1]);
    inv[0][1]=invdet*(j[0][2]*j[2][1]-j[0][1]*j[2][2]);
    inv[0][2]=invdet*(j[0][1]*j[1][2]-j[0][2]*j[1][1]);
    inv[1][0]=invdet*(j[1][2]*j[2][0]-j[1][0]*j[2][2]);
    inv[1][1]=invdet*(j[0][0]*j[2][2]-j[0][2]*j[2][0]);
    inv[1][2]=invdet*(j[0][2]*j[1][0]-j[0][0]*j[1][2]);
    inv[2][0]=invdet*(j[1][0]*j[2][1]-j[1][1]*j[2][0]);
    inv[2][1]=invdet*(j[0][1]*j[2][0]-j[0][0]*j[2][1]);
    inv[2][2]=invdet*(j[0][0]*j[1][1]-j[0][1]*j[1][0]);
    for(a=0;a<3;a++)for(b=0;b<3;b++){
        jf+=j[a][b]*j[a][b];invf+=inv[a][b]*inv[a][b];
    }
    if(sqrt(jf)*sqrt(invf)>1e12)FATAL("ill-conditioned Jacobian");
    for(a=0;a<8;a++){
        p->dx[a]=inv[0][0]*d[0][a]+inv[1][0]*d[1][a]+inv[2][0]*d[2][a];
        p->dy[a]=inv[0][1]*d[0][a]+inv[1][1]*d[1][a]+inv[2][1]*d[2][a];
        p->dz[a]=inv[0][2]*d[0][a]+inv[1][2]*d[1][a]+inv[2][2]*d[2][a];
    }
    vnorm=sqrt(p->v[0]*p->v[0]+p->v[1]*p->v[1]+p->v[2]*p->v[2]);
    ex=ey=ez=0.0;
    if(vnorm>1e-14){ex=p->v[0]/vnorm;ey=p->v[1]/vnorm;ez=p->v[2]/vnorm;}
    gx=inv[0][0]*ex+inv[0][1]*ey+inv[0][2]*ez;
    gy=inv[1][0]*ex+inv[1][1]*ey+inv[1][2]*ez;
    gz=inv[2][0]*ex+inv[2][1]*ey+inv[2][2]*ez;
    gnorm=sqrt(gx*gx+gy*gy+gz*gz);
    h=(vnorm>1e-14&&gnorm>1e-14)?2.0/gnorm:0.0;
    ls=p->lambda[0]*ex*ex+p->lambda[1]*ey*ey+p->lambda[2]*ez*ez;
    if(vnorm>1e-14&&h>0){
        adv=.5*vnorm*h;
        if(ls==0)tau=.5*h/vnorm;
        else if(ls<adv/50.0){beta=1.0-ls/adv;tau=.5*h/vnorm*beta;}
        else{
            pe=adv/ls;
            if(pe<1e-3)beta=pe/3.0-pow(pe,3.0)/45.0+2.0*pow(pe,5.0)/945.0;
            else beta=1.0/tanh(pe)-1.0/pe;
            tau=.5*h/vnorm*beta;
        }
    }
    for(a=0;a<8;a++){
        p->w[a]=p->n[a]+tau*(p->v[0]*p->dx[a]+p->v[1]*p->dy[a]+p->v[2]*p->dz[a]);
    }
}
static double surface_jac(const double x[4],const double y[4],const double z[4],double r,double s)
{
    double dr[4],ds[4],xr=0,xs=0,yr=0,ys=0,zr=0,zs=0,cx,cy,cz;
    int a;dr[0]=-(1-s)/4;dr[1]=(1-s)/4;dr[2]=(1+s)/4;dr[3]=-(1+s)/4;
    ds[0]=-(1-r)/4;ds[1]=-(1+r)/4;ds[2]=(1+r)/4;ds[3]=(1-r)/4;
    for(a=0;a<4;a++){
        xr+=dr[a]*x[a];xs+=ds[a]*x[a];yr+=dr[a]*y[a];ys+=ds[a]*y[a];
        zr+=dr[a]*z[a];zs+=ds[a]*z[a];
    }
    cx=yr*zs-zr*ys;cy=zr*xs-xr*zs;cz=xr*ys-yr*xs;
    return sqrt(cx*cx+cy*cy+cz*cz);
}
static void assemble_element(int time,int e,const double *unl,const double *un,Elem *out)
{
    double xn[8],yn[8],zn[8],pnew,pold,q,qold,vol=0,qn,qo;
    double z1[4],z2[4],z3[4],a1,a0,qs1,qs0,detjs,wgt;
    GP g,gold;int a,b,k,i,j,oldtime=time-DT;
    memset(out,0,sizeof(*out));
    pnew=pold=0;
    for(a=0;a<8;a++){
        int idx=ELEM(e,a)-1;
        xn[a]=xx[idx];yn[a]=yy[idx];zn[a]=zz[idx];
        pnew+=unl[idx]/8.0;pold+=un[idx]/8.0;
    }
    out->pnew=licz_p(pnew);out->pold=licz_p(pold);
    q=source_term(time,e);qold=source_term(oldtime,e);
    for(k=0;k<27;k++){
        gauss_dr(time,gg[k][0],gg[k][1],gg[k][2],xn,yn,zn,&g);
        vol+=g.det*gg[k][3];
    }
    if(vol<=0)FATAL("nonpositive element volume");
    qn=q/vol;qo=qold/vol;
    for(k=0;k<27;k++){
        double d1,d0;wgt=gg[k][3];
        gauss_dr(time,gg[k][0],gg[k][1],gg[k][2],xn,yn,zn,&g);
        gauss_dr(oldtime,gg[k][0],gg[k][1],gg[k][2],xn,yn,zn,&gold);
        d1=g.det*wgt;d0=gold.det*wgt;
        for(i=0;i<8;i++){
            out->fnew[i]+=qn*g.w[i]*d1;
            out->fold[i]+=qo*gold.w[i]*d0;
            for(j=0;j<8;j++){
                double dnew=g.dx[i]*g.lambda[0]*g.dx[j]
                    +g.dy[i]*g.lambda[1]*g.dy[j]+g.dz[i]*g.lambda[2]*g.dz[j];
                double dold=gold.dx[i]*gold.lambda[0]*gold.dx[j]
                    +gold.dy[i]*gold.lambda[1]*gold.dy[j]
                    +gold.dz[i]*gold.lambda[2]*gold.dz[j];
                double adv=g.v[0]*g.dx[j]+g.v[1]*g.dy[j]+g.v[2]*g.dz[j];
                double advo=gold.v[0]*gold.dx[j]+gold.v[1]*gold.dy[j]+gold.v[2]*gold.dz[j];
                A8(out->hnew,i,j)+=(dnew+g.w[i]*adv
                    +g.w[i]*g.n[j]*out->pnew)*d1;
                A8(out->hold,i,j)+=(dold+gold.w[i]*advo
                    +gold.w[i]*gold.n[j]*out->pold)*d0;
                A8(out->mnew,i,j)+=g.w[i]*g.n[j]*d1;
                A8(out->mold,i,j)+=gold.w[i]*gold.n[j]*d0;
            }
        }
    }
    if(FACE(e,2)==3){
        for(a=0;a<4;a++){
            int node=fnodes[2][a];
            z1[a]=xn[node];z2[a]=yn[node];z3[a]=zn[node];
        }
        for(i=0;i<3;i++)for(j=0;j<3;j++){
            detjs=surface_jac(z1,z2,z3,g3[i],g3[j]);
            wgt=gw3[i]*gw3[j]*detjs;
            gauss_dr(time,-1,g3[i],g3[j],xn,yn,zn,&g);
            gauss_dr(oldtime,-1,g3[i],g3[j],xn,yn,zn,&gold);
            alpha_field(time,g.x,g.y,g.z,&a1,&qs1);
            alpha_field(oldtime,gold.x,gold.y,gold.z,&a0,&qs0);
            for(a=0;a<8;a++){
                out->fnew[a]+=qs1*g.n[a]*wgt;
                out->fold[a]+=qs0*gold.n[a]*wgt;
                for(b=0;b<8;b++){
                    A8(out->hnew,a,b)+=a1*g.n[a]*g.n[b]*wgt;
                    A8(out->hold,a,b)+=a0*gold.n[a]*gold.n[b]*wgt;
                }
            }
        }
    }
}
static void ascii_heatmap_ppm(void)
{
    const int width=300,height=300;
    double *h=(double*)calloc((size_t)width*height,sizeof(double));
    double sx=(double)NN/width,sy=(double)NN/height,maxh=0,val;
    int e,i,j,ix,iy,dx,dy,k,r,g,b;
    FILE *f;
    if(!h)FATAL("heatmap memory");
    for(e=0;e<NE;e++)for(i=0;i<8;i++){
        iy=(int)((ELEM(e,i)-1)/sy);
        if(iy>=height)iy=height-1;
        for(j=0;j<8;j++){
            ix=(int)((ELEM(e,j)-1)/sx);
            if(ix>=width)ix=width-1;
            val=fabs(bb[e*64+i*8+j])*0.0625;
            for(dy=0;dy<4&&iy+dy<height;dy++)
                for(dx=0;dx<4&&ix+dx<width;dx++)
                    h[(iy+dy)*width+(ix+dx)]+=val;
        }
    }
    for(k=0;k<width*height;k++)if(h[k]>maxh)maxh=h[k];
    if(maxh==0)maxh=1;
    f=fopen("heatmap.ppm","w");if(!f)FATAL("heatmap file");
    fprintf(f,"P3\n%d %d\n255\n",width,height);
    for(iy=0;iy<height;iy++)for(ix=0;ix<width;ix++){
        val=h[iy*width+ix]/maxh;
        if(val<=.25){r=0;g=(int)(1020*val);b=255;}
        else if(val<=.5){r=0;g=255;b=(int)(255-1020*(val-.25));}
        else if(val<=.75){r=(int)(1020*(val-.5));g=255;b=0;}
        else{r=255;g=(int)(255-1020*(val-.75));b=0;}
        fprintf(f,"%d %d %d\n",r,g,b);
    }
    fclose(f);free(h);
}
#if DIAG_QA
static void diag_dominance(int *dominant,double *factor)
{
    double *d=(double*)calloc(NN,sizeof(double)),*s=(double*)calloc(NN,sizeof(double));
    int e,i,j,k;double m=0;
    if(!d||!s)FATAL("diagnostic memory");
    for(e=0;e<NE;e++)for(i=0;i<8;i++)for(j=0;j<8;j++){
        double val=fabs(bb[e*64+i*8+j]);
        int a=ELEM(e,i)-1,b=ELEM(e,j)-1;
        if(a==b)d[a]+=val;else s[a]+=val;
    }
    *dominant=1;
    for(k=0;k<NN;k++){
        if(d[k]<=s[k])*dominant=0;
        if(d[k]>0)m=max2(m,s[k]/d[k]);
    }
    *factor=m;free(d);free(s);
}
#endif
static void build_bc(int bc[NN])
{
    int e,f,a;
    memset(bc,0,NN*sizeof(int));
    for(e=0;e<NE;e++)for(f=0;f<6;f++){
        if(f!=2 && FACE(e,f)==f+1){
            for(a=0;a<4;a++)bc[ELEM(e,fnodes[f][a])-1]=1;
        }
    }
}
/* The BiCG CUDA interface expects Fortran column-major ISS (NE,8) and
 * element blocks stored in their original (i outer, j inner) order. */
static void dirichlet_reaction(const double *x,const int *bc,
    double *axsum)
{
    int e,i,j;double sum=0;
    for(e=0;e<NE;e++)for(i=0;i<8;i++){
        int ii=ELEM(e,i)-1;
        if(bc[ii])for(j=0;j<8;j++){
            sum+=bb[e*64+i*8+j]*x[ELEM(e,j)-1];
        }
    }
    *axsum=sum;
}
/* CPU analogue of current Fortran BiCG for testing WITHOUT changing
 * the external CUDA path. Only selected by -DVANADIS_CPU_TEST. */
#ifdef VANADIS_CPU_TEST
static void matvec_cpu(double *vin,double *vout,const int *bc,int transpose)
{
    int e,i,j,ii,jj;memset(vout,0,NN*sizeof(double));
    for(ii=0;ii<NN;ii++)if(bc[ii])vin[ii]=0.0;
    for(e=0;e<NE;e++)for(i=0;i<8;i++){
        ii=ELEM(e,i)-1;
        for(j=0;j<8;j++){
            jj=ELEM(e,j)-1;
            vout[ii]+=bb[e*64+(transpose?j*8+i:i*8+j)]*vin[jj];
        }
    }
    for(ii=0;ii<NN;ii++)if(bc[ii])vout[ii]=0.0;
}
static double norm_cpu(const double *x)
{int i;double r=0;for(i=0;i<NN;i++)r+=x[i]*x[i];return sqrt(r);}
static void kernel_cpu(int *n,double *rhs,double *sol,double *tol,
    int *itmax,int *iter,double *err,double *bmat,int *indices,double *diag,
    int *nx,int *ny,int *nz,int *bc,int *istat)
{
    double *p=(double*)xmalloc(8*NN*sizeof(double));
    double *pp=p+NN,*r=pp+NN,*rr=r+NN,*z=rr+NN,*zz=z+NN;
    double *ap=zz+NN,*at=ap+NN;
    double bn,bkden=0,akden,bknum,bk,ak,rn;int i,k;
    (void)n;(void)bmat;(void)indices;(void)nx;(void)ny;(void)nz;
    *iter=0;*istat=0;
    for(i=0;i<NN;i++)if(!isfinite(diag[i])||fabs(diag[i])<=1e-30){*istat=2;goto done;}
    matvec_cpu(sol,r,bc,0);
    for(i=0;i<NN;i++){r[i]=rhs[i]-r[i];rr[i]=r[i];z[i]=r[i]/diag[i];zz[i]=rr[i]/diag[i];}
    bn=norm_cpu(rhs);rn=norm_cpu(r);*err=bn>1e-30?rn/bn:rn;
    if(*err<=*tol)goto done;
    for(k=1;k<=*itmax;k++){
        *iter=k;bknum=0;
        for(i=0;i<NN;i++)bknum+=z[i]*rr[i];
        if(k==1){for(i=0;i<NN;i++){p[i]=z[i];pp[i]=zz[i];}}
        else{
            if(fabs(bkden)<=1e-30*max2(1,fabs(bknum))){*istat=3;goto done;}
            bk=bknum/bkden;
            for(i=0;i<NN;i++){p[i]=z[i]+bk*p[i];pp[i]=zz[i]+bk*pp[i];}
        }
        bkden=bknum;
        matvec_cpu(p,ap,bc,0);akden=0;
        for(i=0;i<NN;i++)akden+=ap[i]*pp[i];
        if(!isfinite(akden)||fabs(akden)<=1e-30*max2(1,fabs(bknum)))
        {*istat=3;goto done;}
        ak=bknum/akden;
        for(i=0;i<NN;i++){sol[i]+=ak*p[i];r[i]-=ak*ap[i];}
        matvec_cpu(pp,at,bc,1);
        for(i=0;i<NN;i++){
            rr[i]-=ak*at[i];z[i]=r[i]/diag[i];zz[i]=rr[i]/diag[i];
        }
        rn=norm_cpu(r);*err=bn>1e-30?rn/bn:rn;
        if(!isfinite(*err)){*istat=4;goto done;}
        if(*err<=*tol)goto done;
    }
    *istat=1;
done:
    free(p);
}
#endif
/* Fortran E12.5: 0.dddddE+xx rather than C 1.ddddE+xx. */
static void e12_5(double value,char buf[32])
{
    int exponent=0;double mantissa=0;
    if(value!=0.0){
        exponent=(int)floor(log10(fabs(value)))+1;
        mantissa=value/pow(10.0,(double)exponent);
    }
    sprintf(buf,"% .5fE%+03d",mantissa,exponent);
}
static void write_solution(int time)
{
    int i;char path[80],a[32],b[32],c[32],d[32];FILE *f;
    sprintf(path,"output/T_%05d.TXT",time);
    f=fopen(path,"w");if(!f)FATAL("write solution");
    for(i=0;i<NN;i++){
        e12_5(xx[i],a);e12_5(yy[i],b);
        e12_5(zz[i],c);e12_5(u[i]*1e6,d);
        fprintf(f,"%s  %s  %s  %s\n",a,b,c,d);
    }
    fclose(f);
}
static double advance_step(int *time,int mass_qa)
{
    double *prev=(double*)xmalloc(NN*sizeof(double));
    double *nl=(double*)xmalloc(NN*sizeof(double));
    double *rhs=(double*)xmalloc(NN*sizeof(double));
    double *diag=(double*)xmalloc(NN*sizeof(double));
    int *bc=(int*)xmalloc(NN*sizeof(int));
    double minp,maxp,t0,t1,dir=0,rsum,asum,err,ttol=1e-8;
    double nnum,nden,nerr;
    double pelem[NE]; /* Per-element P(S), OpenMP 2.0 compatible. */
    int niter=0,e,i,iter,istat,ilimit=1000,nn=NN;
    int nx=NX,ny=NY,nz=NZ;
    memcpy(prev,u,NN*sizeof(double));memcpy(nl,u,NN*sizeof(double));
    (*time)+=DT;
    for(niter=1;niter<=20;niter++){
        memset(rhs,0,NN*sizeof(double));memset(diag,0,NN*sizeof(double));
        memset(bb,0,sizeof(bb));minp=DBL_MAX;maxp=-DBL_MAX;
        t0=clock_sec();
/* Each thread has private element scratch. Atomic nodal accumulation
 * replaces the Fortran OpenMP array reduction without quadratic memory. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for(e=0;e<NE;e++){
            Elem cell;double me[64],rold[8],fnew[8];int a,b;
            assemble_element(*time,e,nl,prev,&cell);
            pelem[e]=cell.pnew;
            for(a=0;a<8;a++){
                rold[a]=prev[ELEM(e,a)-1];
                for(b=0;b<8;b++){
                    me[a*8+b]=(cell.mold[a*8+b]+2*cell.mnew[a*8+b])/DT;
                    bb[e*64+a*8+b]=2*cell.hnew[a*8+b]+me[a*8+b];
                }
            }
            for(a=0;a<8;a++){
                double x=2*cell.fnew[a]+cell.fold[a];
                for(b=0;b<8;b++)x+=(me[a*8+b]-cell.hold[a*8+b])*rold[b];
                fnew[a]=x;
            }
            for(a=0;a<8;a++){
                int ii=ELEM(e,a)-1;
#ifdef _OPENMP
#pragma omp atomic
#endif
                rhs[ii]+=fnew[a];
#ifdef _OPENMP
#pragma omp atomic
#endif
                diag[ii]+=bb[e*64+a*8+a];
            }
        }
        for(e=0;e<NE;e++){
            minp=min2(minp,pelem[e]);
            maxp=max2(maxp,pelem[e]);
        }
        t1=clock_sec();
        printf("matrix/vector creation... nr of elements: %d nodes: %d time: %d sec\n",NE,NN,*time);
        printf(" P(S) range [1/s] min=%.8g max=%.8g\n",minp,maxp);
        printf(" Czas montowania macierzy/wektora = %.6f sekund\n",t1-t0);
        if(*time==1000)ascii_heatmap_ppm();
#if DIAG_QA
        {
            int dom;double fac;
            diag_dominance(&dom,&fac);
            printf(" Diagonally dominant matrix [T/F]: %c, factor=%.10g\n",
                dom?'T':'F',fac);
        }
#endif
        build_bc(bc);
        rsum=0;
        if(mass_qa)for(i=0;i<NN;i++)if(bc[i])rsum+=rhs[i];
        for(i=0;i<NN;i++){
            if(bc[i]){rhs[i]=0;diag[i]=1;u[i]=0;}
            if(!isfinite(rhs[i])||!isfinite(u[i])||!isfinite(diag[i])||fabs(diag[i])<=1e-30)
                FATAL("nonfinite or zero diagonal/RHS/solution");
        }
        iter=0;err=0;istat=0;t0=clock_sec();
#ifdef VANADIS_CPU_TEST
        kernel_cpu(&nn,rhs,u,&ttol,&ilimit,&iter,&err,bb,conn,diag,&nx,&ny,&nz,bc,&istat);
#else
        kernel_dbcg_simple_(&nn,rhs,u,&ttol,&ilimit,&iter,&err,bb,conn,diag,&nx,&ny,&nz,bc,&istat);
#endif
        t1=clock_sec();
        printf(" Czas solvera = %.6f sekund; BiCG iterations: %d residual %.8e status %d\n",
            t1-t0,iter,err,istat);
        if(istat||!isfinite(err)||err>ttol)FATAL("BiCG failed");
        nnum=nden=0;
        for(i=0;i<NN;i++){
            nnum+=(u[i]-nl[i])*(u[i]-nl[i]);nden+=u[i]*u[i];
        }
        nerr=sqrt(nden>1e-30?nnum/nden:nnum);
        printf(" nonlinear P(S) iteration: %d relative change %.6e\n",niter,nerr);
        if(nerr<=1e-8)break;
        if(niter==20)FATAL("Picard did not converge");
        memcpy(nl,u,NN*sizeof(double));
    }
    if(mass_qa){
        dirichlet_reaction(u,bc,&asum);
        dir=(DT/3.0)*(rsum-asum);
    }
    t0=clock_sec();write_solution(*time);
    printf(" Czas zapisu na dysk = %.6f sekund\n",clock_sec()-t0);
    free(prev);free(nl);free(rhs);free(diag);free(bc);
    return dir;
}
static double integrate_mass(const double *c)
{
    int e,k,a;double mass=0;
    for(e=0;e<NE;e++){
        double xn[8],yn[8],zn[8],cc[8];
        element_nodes(e,xn,yn,zn);
        for(a=0;a<8;a++)cc[a]=c[ELEM(e,a)-1];
        for(k=0;k<27;k++){
            double n[8],d[3][8],jmat[3][3],det,cval=0;
            shape8(gg[k][0],gg[k][1],gg[k][2],n,d);
            det=jacobian(d,xn,yn,zn,jmat);
            for(a=0;a<8;a++)cval+=n[a]*cc[a];
            mass+=cval*det*gg[k][3];
        }
    }
    return mass;
}
static void mass_balance_rates(int time,const double *c,Rates *rate)
{
    int e,a,k,f,ig,jg;memset(rate,0,sizeof(*rate));
    for(e=0;e<NE;e++){
        double xn[8],yn[8],zn[8],cc[8],cel=0,p;
        element_nodes(e,xn,yn,zn);
        for(a=0;a<8;a++){
            cc[a]=c[ELEM(e,a)-1];cel+=cc[a]/8;
        }
        rate->q+=source_term(time,e);p=licz_p(cel);
        for(k=0;k<27;k++){
            double n[8],d[3][8],jm[3][3],det,cval=0;
            double x=0,y=0,z=0;
            shape8(gg[k][0],gg[k][1],gg[k][2],n,d);
            det=jacobian(d,xn,yn,zn,jm);
            for(a=0;a<8;a++){
                cval+=n[a]*cc[a];x+=n[a]*xn[a];
                y+=n[a]*yn[a];z+=n[a]*zn[a];
            }
            rate->p+=p*cval*det*gg[k][3];
            rate->div+=cval*velocity_divergence(time,x,y,z)*det*gg[k][3];
        }
        for(f=0;f<6;f++)if(FACE(e,f)==f+1){
            for(ig=0;ig<3;ig++)for(jg=0;jg<3;jg++){
                double r=g3[ig],s=g3[jg],xi,eta,zeta,n[8],d[3][8];
                double jm[3][3],det,cval=0,x=0,y=0,z=0,v[3],sx,sy,sz;
                double flux,area,al,qs,wgt=gw3[ig]*gw3[jg];
                switch(f){
                    case 0:xi=r;eta=s;zeta=-1;break;
                    case 1:xi=r;eta=s;zeta=1;break;
                    case 2:xi=-1;eta=r;zeta=s;break;
                    case 3:xi=1;eta=r;zeta=s;break;
                    case 4:xi=r;eta=1;zeta=s;break;
                    default:xi=r;eta=-1;zeta=s;break;
                }
                shape8(xi,eta,zeta,n,d);
                det=jacobian(d,xn,yn,zn,jm);(void)det;
                for(a=0;a<8;a++){
                    cval+=n[a]*cc[a];x+=n[a]*xn[a];
                    y+=n[a]*yn[a];z+=n[a]*zn[a];
                }
                velocity_field(time,x,y,z,v);
                if(f==0||f==1){
                    sx=jm[1][0]*jm[2][1]-jm[2][0]*jm[1][1];
                    sy=jm[2][0]*jm[0][1]-jm[0][0]*jm[2][1];
                    sz=jm[0][0]*jm[1][1]-jm[1][0]*jm[0][1];
                    if(f==0){sx=-sx;sy=-sy;sz=-sz;}
                }else if(f==2||f==3){
                    sx=jm[1][1]*jm[2][2]-jm[2][1]*jm[1][2];
                    sy=jm[2][1]*jm[0][2]-jm[0][1]*jm[2][2];
                    sz=jm[0][1]*jm[1][2]-jm[1][1]*jm[0][2];
                    if(f==2){sx=-sx;sy=-sy;sz=-sz;}
                }else{
                    sx=jm[1][2]*jm[2][0]-jm[2][2]*jm[1][0];
                    sy=jm[2][2]*jm[0][0]-jm[0][2]*jm[2][0];
                    sz=jm[0][2]*jm[1][0]-jm[1][2]*jm[0][0];
                    if(f==5){sx=-sx;sy=-sy;sz=-sz;}
                }
                flux=cval*(v[0]*sx+v[1]*sy+v[2]*sz)*wgt;
                if(flux>=0)rate->out+=flux;else rate->in-=flux;
                if(f==2){
                    area=sqrt(sx*sx+sy*sy+sz*sz);
                    alpha_field(time,x,y,z,&al,&qs);
                    rate->alpha+=(al*cval-qs)*area*wgt;
                }
            }
        }
    }
}
static void split_results(void)
{
    int time,plane,i,j,k,n;double x,y,z,c;
    char path[80];FILE *f,*o;
    for(time=DT;time<=NT;time+=DT){
        sprintf(path,"output/T_%05d.TXT",time);
        f=fopen(path,"r");if(!f)FATAL("missing T output for splitting");
        {
            double *data=(double*)xmalloc(4*NN*sizeof(double));
            for(n=0;n<NN;n++){
                if(fscanf(f,"%lf %lf %lf %lf",&x,&y,&z,&c)!=4)
                    FATAL("malformed T output");
                data[n*4+0]=x;data[n*4+1]=y;
                data[n*4+2]=z;data[n*4+3]=c;
            }
            fclose(f);
            for(plane=0;plane<3;plane++){
                int limit=plane==0?NX:(plane==1?NY:NZ);
                char a[32],b[32],d[32];
                char label=plane==0?'X':(plane==1?'Y':'Z');
                for(i=0;i<limit;i++){
                    sprintf(path,"output/%c_%05d_%03d.TXT",label,time,i+1);
                    o=fopen(path,"w");if(!o)FATAL("split output");
                    if(plane==0){
                        for(k=0;k<NZ;k++)for(j=0;j<NY;j++){
                            n=i+NX*j+NX*NY*k;
                            e12_5(data[n*4+1],a);e12_5(data[n*4+2],b);
                            e12_5(data[n*4+3],d);
                            fprintf(o,"%s  %s  %s\n",a,b,d);
                        }
                    }else if(plane==1){
                        for(k=0;k<NZ;k++)for(j=0;j<NX;j++){
                            n=j+NX*i+NX*NY*k;
                            e12_5(data[n*4+2],a);e12_5(data[n*4+0],b);
                            e12_5(data[n*4+3],d);
                            fprintf(o,"%s  %s  %s\n",a,b,d);
                        }
                    }else{
                        for(k=0;k<NY;k++)for(j=0;j<NX;j++){
                            n=j+NX*k+NX*NY*i;
                            e12_5(data[n*4+1],a);e12_5(data[n*4+0],b);
                            e12_5(data[n*4+3],d);
                            fprintf(o,"%s  %s  %s\n",a,b,d);
                        }
                    }
                    fclose(o);
                }
            }
            free(data);
        }
    }
}
static void report_line(FILE *f,int time,double mo,double mn,double dm,
    const Totals *t,const Totals *cum)
{
    if(!f)return;
    fprintf(f,"%8d %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E %18.10E\n",
        time,mo,mn,dm,t->q,t->out,t->in,t->div,t->p,t->alpha,t->dir,
        t->eps,cum->q,cum->out,cum->in,cum->div,cum->p,cum->alpha,
        cum->dir,cum->eps);
}
int main(void)
{
    double tall1,tall2,t0,mass,mass_old,dir,dm;
    Rates r0,r1;Totals ts,cum;FILE *f=NULL;int time=0;
    puts("******************************************************");
    puts(" Vanadis 3D v3.1 DR theta=2/3 - direct C translation");
    puts(" Copyright (c) 1995-2026 Marek Chodorski");
    puts("******************************************************");
    read_cfg();make_output_dir();init_gauss();grid_init();
    memset(u,0,sizeof(u));memset(u_prev,0,sizeof(u_prev));
    memset(&cum,0,sizeof(cum));
#if MASS_QA
    f=fopen("output/MASS_BALANCE.TXT","w");if(!f)FATAL("mass balance output");
    fprintf(f,"# t M_n M_np1 dM M_Q M_out M_in M_div M_P M_alpha M_dir eps_num Cum_Q Cum_out Cum_in Cum_div Cum_P Cum_alpha Cum_dir Cum_eps\n");
#endif
    tall1=clock_sec();
    while(time<NT){
        dir=advance_step(&time,MASS_QA);
#if MASS_QA
        mass_old=integrate_mass(u_prev);mass=integrate_mass(u);
        mass_balance_rates(time-DT,u_prev,&r0);
        mass_balance_rates(time,u,&r1);
        ts.q=DT/3.0*(r0.q+2*r1.q);
        ts.out=DT/3.0*(r0.out+2*r1.out);
        ts.in=DT/3.0*(r0.in+2*r1.in);
        ts.div=DT/3.0*(r0.div+2*r1.div);
        ts.p=DT/3.0*(r0.p+2*r1.p);
        ts.alpha=DT/3.0*(r0.alpha+2*r1.alpha);
        ts.dir=dir;dm=mass-mass_old;
        ts.eps=dm-(ts.q-ts.out+ts.in+ts.div-ts.p-ts.alpha-ts.dir);
        cum.q+=ts.q;cum.out+=ts.out;cum.in+=ts.in;
        cum.div+=ts.div;cum.p+=ts.p;cum.alpha+=ts.alpha;
        cum.dir+=ts.dir;cum.eps+=ts.eps;
        report_line(f,time,mass_old,mass,dm,&ts,&cum);
        printf("czas=%d masa=%.16g MASS BALANCE EPS=%.10g CUM EPS=%.10g\n",
            time,mass,ts.eps,cum.eps);
        memcpy(u_prev,u,sizeof(u_prev));
#else
        mass=integrate_mass(u);
        printf("czas=%d masa=%.16g\n",time,mass);
#endif
    }
    if(f)fclose(f);
    tall2=clock_sec();printf("Czas calkowity = %.6f sekund\n",tall2-tall1);
    t0=clock_sec();split_results();
    printf("Czas podzialu plikow = %.6f sekund\n",clock_sec()-t0);
    return 0;
}
