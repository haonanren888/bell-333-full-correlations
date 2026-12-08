/* Independent facet-closure check for the tripartite full-correlation polytope.
   See README.md in this directory for arguments and an explanation of the rank tests. */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>

#define DIM 27
typedef __int128 i128;
static int NV; static int V[128][DIM];
static int NG; static uint8_t *GP; static int8_t *GS;
static int NR; static int RID[2000], RB[2000]; static long RSZ[2000]; static int RC[2000][DIM];

static void die(const char*m){fprintf(stderr,"FATAL %s\n",m);printf("FATAL %s\n",m);exit(3);}


static const uint64_t P1=2147483647ULL, P2=1000000007ULL;
static uint64_t pw(uint64_t a,uint64_t e,uint64_t p){uint64_t r=1;a%=p;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}

static int rank_mod(int n,const int (*rows)[DIM],const int*idx,int homog,uint64_t p,int stop){
  int W=DIM+homog; uint64_t M[128][DIM+1]; if(n>128)die("rank rows>128");
  for(int i=0;i<n;i++){const int*r=rows[idx?idx[i]:i]; int o=0; if(homog)M[i][o++]=1; for(int j=0;j<DIM;j++){long v=r[j]; M[i][o++]=(uint64_t)((v%(long)p+(long)p)%(long)p);}}
  int rk=0;
  for(int c=0;c<W&&rk<n;c++){
    int piv=-1; for(int i=rk;i<n;i++) if(M[i][c]){piv=i;break;}
    if(piv<0)continue;
    if(piv!=rk) for(int j=0;j<W;j++){uint64_t t=M[piv][j];M[piv][j]=M[rk][j];M[rk][j]=t;}
    uint64_t inv=pw(M[rk][c],p-2,p);
    for(int i=rk+1;i<n;i++) if(M[i][c]){uint64_t f=M[i][c]*inv%p; for(int j=c;j<W;j++) M[i][j]=(M[i][j]+p-f*M[rk][j]%p)%p;}
    rk++; if(rk>=stop)return rk;
  }
  return rk;
}


static void build_vertices(void){
  NV=0;
  for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++){
    int e[DIM];
    for(int x=0;x<3;x++)for(int y=0;y<3;y++)for(int z=0;z<3;z++){
      int ax=(a>>x&1)?-1:1, by=(b>>y&1)?-1:1, cz=(c>>z&1)?-1:1; e[9*x+3*y+z]=ax*by*cz;}
    int dup=0; for(int k=0;k<NV;k++) if(!memcmp(V[k],e,sizeof e)){dup=1;break;}
    if(!dup){ if(NV>=128)die(">128 vertices"); memcpy(V[NV++],e,sizeof e);} }
}
static int vkey(const int*e){int k=0;for(int i=0;i<DIM;i++) if(e[i]<0)k|=1<<i; return k;}
static const int PERM3[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
static void build_group(void){
  NG=6*48*48*48; GP=malloc((size_t)NG*DIM); GS=malloc((size_t)NG*DIM); int g=0;
  for(int pi=0;pi<6;pi++)for(int s0=0;s0<6;s0++)for(int f0=0;f0<8;f0++)for(int s1=0;s1<6;s1++)for(int f1=0;f1<8;f1++)for(int s2=0;s2<6;s2++)for(int f2=0;f2<8;f2++){
    int sp[3]={s0,s1,s2}, fl[3]={f0,f1,f2};
    for(int x=0;x<3;x++)for(int y=0;y<3;y++)for(int z=0;z<3;z++){
      int idx[3]={x,y,z}, loc[3], sg=1;
      for(int p=0;p<3;p++){ loc[p]=PERM3[sp[p]][idx[p]]; if(fl[p]>>idx[p]&1) sg=-sg; }
      int nw[3]; for(int p=0;p<3;p++) nw[PERM3[pi][p]]=loc[p];
      int i=9*x+3*y+z; GP[(size_t)g*DIM+i]=(uint8_t)(9*nw[0]+3*nw[1]+nw[2]); GS[(size_t)g*DIM+i]=(int8_t)sg; }
    g++; }
  if(g!=NG)die("group count");
  
  uint8_t *bm=calloc((1u<<DIM)/8,1);
  for(int k=0;k<NV;k++){int key=vkey(V[k]); bm[key>>3]|=1<<(key&7);}
  for(g=0;g<NG;g++){
    int seen[DIM]={0}; for(int i=0;i<DIM;i++){int t=GP[(size_t)g*DIM+i]; if(seen[t])die("not a permutation"); seen[t]=1;}
    for(int k=0;k<NV;k++){int e[DIM]; for(int i=0;i<DIM;i++) e[GP[(size_t)g*DIM+i]]=GS[(size_t)g*DIM+i]*V[k][i];
      int key=vkey(e); for(int i=0;i<DIM;i++) if(e[i]!=1&&e[i]!=-1)die("entry"); if(!(bm[key>>3]>>(key&7)&1))die("group does not preserve vertices"); }
  }
  free(bm);
}


static int8_t *FS; static uint16_t *FO; static uint32_t *HT; static uint64_t HMASK; static uint32_t NF=0;
static uint64_t hsh(const int8_t*k){uint64_t a,b,c;uint32_t d;memcpy(&a,k,8);memcpy(&b,k+8,8);memcpy(&c,k+16,8);memcpy(&d,k+24,4);
  uint64_t h=a*0x9E3779B97F4A7C15ULL; h^=(b+0x632BE59BD9B4E019ULL)*0xC2B2AE3D27D4EB4FULL; h=(h<<31|h>>33); h^=(c+0x165667B19E3779F9ULL)*0x9E3779B97F4A7C15ULL; h^=((uint64_t)d+0x27D4EB2F165667C5ULL)*0xC2B2AE3D27D4EB4FULL; h^=h>>29; h*=0xBF58476D1CE4E5B9ULL; h^=h>>32; return h;}

static uint32_t insert_or_find(const int8_t*k,int*isnew){
  uint64_t h=hsh(k)&HMASK;
  for(;;){uint32_t e=HT[h]; if(e==0){ if(NF>=200000000u)die("set full"); memcpy(FS+(size_t)NF*28,k,28); HT[h]=++NF; *isnew=1; return NF-1;}
    if(!memcmp(FS+(size_t)(e-1)*28,k,28)){*isnew=0;return e-1;} h=(h+1)&HMASK;}
}
static int sample_output;
static long find_face(const int8_t*k){uint64_t h=hsh(k)&HMASK; for(;;){uint32_t e=HT[h]; if(e==0)return -1; if(!memcmp(FS+(size_t)(e-1)*28,k,28))return e-1; h=(h+1)&HMASK;}}


static int64_t g64(int64_t a,int64_t b){if(a<0)a=-a;if(b<0)b=-b;while(b){int64_t t=a%b;a=b;b=t;}return a;}
static i128 g128(i128 a,i128 b){if(a<0)a=-a;if(b<0)b=-b;while(b){i128 t=a%b;a=b;b=t;}return a;}
static void norm_vec(int64_t*r){int64_t g=0;for(int i=0;i<DIM;i++)g=g64(g,r[i]); if(g>1)for(int i=0;i<DIM;i++)r[i]/=g;}


static int kernel26(int rows[26][DIM],int64_t*out){
  i128 M[26][DIM]; for(int i=0;i<26;i++)for(int j=0;j<DIM;j++)M[i][j]=rows[i][j];
  int pc[26], rk=0;
  for(int c=0;c<DIM&&rk<26;c++){
    int piv=-1; for(int i=rk;i<26;i++) if(M[i][c]!=0){piv=i;break;}
    if(piv<0)continue;
    if(piv!=rk) for(int j=0;j<DIM;j++){i128 t=M[piv][j];M[piv][j]=M[rk][j];M[rk][j]=t;}
    for(int i=0;i<26;i++) if(i!=rk && M[i][c]!=0){
      i128 a=M[rk][c], b=M[i][c]; i128 g=0;
      for(int j=0;j<DIM;j++){ M[i][j]=a*M[i][j]-b*M[rk][j]; g=g128(g,M[i][j]); if(M[i][j]>((i128)1<<100)||M[i][j]<-((i128)1<<100))die("kernel growth"); }
      if(g>1) for(int j=0;j<DIM;j++) M[i][j]/=g;
    }
    pc[rk++]=c;
  }
  if(rk!=26) return 0;
  int f=-1; for(int c=0;c<DIM;c++){int isp=0;for(int i=0;i<26;i++) if(pc[i]==c)isp=1; if(!isp){f=c;break;}}
  i128 L=1; for(int i=0;i<26;i++){i128 p=M[i][pc[i]]; if(p<0)p=-p; L=L/g128(L,p)*p; if(L>((i128)1<<100))die("lcm growth");}
  i128 x[DIM]; for(int c=0;c<DIM;c++)x[c]=0; x[f]=L;
  for(int i=0;i<26;i++){ i128 num=-M[i][f]*L; if(num%M[i][pc[i]]!=0)die("inexact back-substitution"); x[pc[i]]=num/M[i][pc[i]]; }
  i128 g=0; for(int c=0;c<DIM;c++)g=g128(g,x[c]); for(int c=0;c<DIM;c++){ i128 v=x[c]/g; if(v>INT64_MAX/4||v<-INT64_MAX/4)die("kernel overflow"); out[c]=(int64_t)v;}
  
  for(int i=0;i<26;i++){i128 s=0;for(int c=0;c<DIM;c++)s+=(i128)rows[i][c]*out[c]; if(s!=0)die("kernel check");}
  return 1;
}


typedef struct { int64_t r[DIM]; uint64_t z[2]; } Ray;
typedef struct { long ridges, found, missing, bad, maxrays; double sec; int m; } Res;
static Res RES[2000];
static int adjacent(const uint64_t*z,int m,const int (*A)[DIM]){
  int cnt=__builtin_popcountll(z[0])+__builtin_popcountll(z[1]); if(cnt<DIM-2)return 0;
  int idx[128],n=0; for(int i=0;i<m;i++) if(z[i>>6]>>(i&63)&1) idx[n++]=i;
  if(rank_mod(n,A,idx,0,P1,DIM-2)>=DIM-2) return 1;
  if(rank_mod(n,A,idx,0,P2,DIM-2)>=DIM-2) return 1;
  return 0;
}
static int64_t dot64(const int*a,const int64_t*r){i128 s=0;for(int i=0;i<DIM;i++)s+=(i128)a[i]*r[i]; if(s>INT64_MAX/4||s<-INT64_MAX/4)die("dot overflow"); return (int64_t)s;}

static void do_rep(int t){
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  const int*c=RC[t]; int beta=RB[t];
  int S[128],m=0; for(int k=0;k<NV;k++){long s=0;for(int i=0;i<DIM;i++)s+=(long)c[i]*V[k][i]; if(s>beta)die("rep invalid"); if(s==beta)S[m++]=k;}
  int A[128][DIM]; for(int i=0;i<m;i++) memcpy(A[i],V[S[i]],sizeof A[i]);
  Res R={0}; R.m=m;
  
  int basis[DIM],nb=0, inb[128]={0};
  for(int i=0;i<m&&nb<DIM;i++){ basis[nb]=i; if(rank_mod(nb+1,A,basis,0,P1,DIM)==nb+1){inb[i]=1;nb++;} }
  if(nb!=DIM) die("facet span < 27");
  
  int cap=1024; Ray*ray=malloc(sizeof(Ray)*cap); int nr=0;
  for(int j=0;j<DIM;j++){ int rows[26][DIM],q=0; for(int i=0;i<DIM;i++) if(i!=j) memcpy(rows[q++],A[basis[i]],sizeof rows[0]);
    Ray x; memset(&x,0,sizeof x); if(!kernel26(rows,x.r))die("basis kernel");
    int64_t v=dot64(A[basis[j]],x.r); if(v==0)die("basis dependent"); if(v<0) for(int i=0;i<DIM;i++)x.r[i]=-x.r[i];
    for(int i=0;i<DIM;i++) if(i!=j){int k=basis[i]; x.z[k>>6]|=1ULL<<(k&63);}
    ray[nr++]=x; }
  
  uint64_t done[2]={0,0}; for(int i=0;i<DIM;i++){int k=basis[i]; done[k>>6]|=1ULL<<(k&63);}
  int64_t *val=NULL; int valcap=0;
  for(int k=0;k<m;k++){ if(inb[k])continue;
    if(valcap<nr){valcap=nr*2;val=realloc(val,sizeof(int64_t)*valcap);}
    int np=0,nn=0; for(int a=0;a<nr;a++){val[a]=dot64(A[k],ray[a].r); if(val[a]>0)np++; else if(val[a]<0)nn++;}
    int *pos=malloc(sizeof(int)*(np+1)),*neg=malloc(sizeof(int)*(nn+1)); np=nn=0;
    for(int a=0;a<nr;a++){ if(val[a]>0)pos[np++]=a; else if(val[a]<0)neg[nn++]=a; }
    int ncap=nr+16; Ray*nw=malloc(sizeof(Ray)*ncap); int nn2=0;
    for(int a=0;a<nr;a++) if(val[a]>=0){ Ray x=ray[a]; if(val[a]==0) x.z[k>>6]|=1ULL<<(k&63); if(nn2>=ncap){ncap*=2;nw=realloc(nw,sizeof(Ray)*ncap);} nw[nn2++]=x; }
    for(int ip=0;ip<np;ip++){ const Ray*p=&ray[pos[ip]];
      for(int in=0;in<nn;in++){ const Ray*q=&ray[neg[in]];
        uint64_t z[2]={p->z[0]&q->z[0], p->z[1]&q->z[1]};
        if(!adjacent(z,m,A)) continue;
        Ray x; int64_t vp=val[pos[ip]], vn=val[neg[in]];
        for(int i=0;i<DIM;i++){ i128 s=(i128)vp*q->r[i]-(i128)vn*p->r[i]; if(s>INT64_MAX/4||s<-INT64_MAX/4)die("combine overflow"); x.r[i]=(int64_t)s; }
        norm_vec(x.r); x.z[0]=z[0]; x.z[1]=z[1]; x.z[k>>6]|=1ULL<<(k&63);
        if(nn2>=ncap){ncap*=2;nw=realloc(nw,sizeof(Ray)*ncap);} nw[nn2++]=x; } }
    free(pos);free(neg); free(ray); ray=nw; nr=nn2; if(nr>R.maxrays)R.maxrays=nr;
    done[k>>6]|=1ULL<<(k&63);
  }
  free(val);
  
  for(int a=0;a<nr;a++){
    const Ray*x=&ray[a]; int idx[128],n=0; for(int i=0;i<m;i++) if(x->z[i>>6]>>(i&63)&1) idx[n++]=i;
    for(int i=0;i<m;i++){ int64_t v=dot64(A[i],x->r); int inz=(x->z[i>>6]>>(i&63))&1; if(v<0||(v==0)!=inz) die("ray sign/zero set mismatch"); }
    if(rank_mod(n,A,idx,0,P1,DIM)!=DIM-1 && rank_mod(n,A,idx,0,P2,DIM)!=DIM-1){R.bad++;continue;}
    R.ridges++;
    
    i128 bn=-1,bd=1; int found=0;
    for(int k=0;k<NV;k++){ long cv=0; for(int i=0;i<DIM;i++)cv+=(long)c[i]*V[k][i]; if(cv==beta)continue;
      i128 hv=0; for(int i=0;i<DIM;i++) hv+=(i128)x->r[i]*V[k][i];
      if(hv>=0)continue; i128 num=-hv, den=beta-cv; 
      if(!found || num*bd>bn*den){bn=num;bd=den;found=1;} }
    if(!found){R.bad++;continue;}
    
    i128 cc[DIM], bb=bn*beta, g=bb; for(int i=0;i<DIM;i++){cc[i]=bn*c[i]-bd*x->r[i]; g=g128(g,cc[i]);}
    int8_t key[28]; int ok=1; for(int i=0;i<DIM;i++){ i128 v=cc[i]/g; if(v>127||v<-127)ok=0; key[i]=(int8_t)v; } i128 vb=bb/g; if(vb>127||vb<1)ok=0; key[27]=(int8_t)vb;
    if(!ok){R.missing++; continue;}
    
    int T[128],nt=0; for(int k=0;k<NV;k++){long s=0;for(int i=0;i<DIM;i++)s+=(long)key[i]*V[k][i]; if(s>key[27]){R.bad++;ok=0;break;} if(s==key[27])T[nt++]=k;}
    if(!ok)continue;
    if(rank_mod(nt,V,T,1,P1,DIM+1)!=DIM && rank_mod(nt,V,T,1,P2,DIM+1)!=DIM){R.bad++;continue;}
    if(sample_output){
      printf("NEIGHBOUR %d", (int)key[27]);
      for(int i=0;i<DIM;i++) printf(" %d",(int)key[i]);
      printf("\n");
    } else if(find_face(key)>=0) R.found++; else R.missing++;
  }
  free(ray);
  clock_gettime(CLOCK_MONOTONIC,&t1); R.sec=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec); RES[t]=R;
}
static int ORDER[2000]; static atomic_int NEXT; static int NDD;
static void*worker(void*arg){(void)arg; for(;;){int i=atomic_fetch_add(&NEXT,1); if(i>=NDD)break; do_rep(ORDER[i]); Res*r=&RES[ORDER[i]]; fprintf(stderr,"done orbit %d m=%d ridges=%ld found=%ld missing=%ld bad=%ld peak=%ld %.1fs\n",RID[ORDER[i]],r->m,r->ridges,r->found,r->missing,r->bad,r->maxrays,r->sec);} return NULL;}

int main(int argc,char**argv){
  if(argc<3 || argc>5){fprintf(stderr,"usage: verify reps.txt threads [omit_orbit max_sat] OR verify reps.txt --sample orbit\n");return 2;}
  int TH=atoi(argv[2]); int OMIT=argc>3?atoi(argv[3]):-1; int MAXSAT=argc>4?atoi(argv[4]):1000;
  sample_output=!strcmp(argv[2],"--sample");
  if((sample_output && argc!=4) || (!sample_output && (TH<1 || TH>64)))die("bad arguments");
  build_vertices(); printf("vertices %d\n",NV); if(NV!=128)die("NV");
  if(!sample_output){build_group(); printf("relabeling parameter tuples %d (all preserve vertex set)\n",NG); fflush(stdout);}
  FILE*f=fopen(argv[1],"r"); if(!f)die("open reps");
  while(NR<2000 && fscanf(f,"%d %d %ld",&RID[NR],&RB[NR],&RSZ[NR])==3){for(int i=0;i<DIM;i++) if(fscanf(f,"%d",&RC[NR][i])!=1)die("parse"); NR++;}
  if(!feof(f) || NR!=1191)die("expected exactly 1191 input rows");
  fclose(f); printf("reps %d\n",NR);
  for(int t=0;t<NR;t++){
    if(RID[t]!=t+1 || RB[t]<1 || RB[t]>127 || RSZ[t]<1)die("unexpected ID, bound or size");
    int64_t g=RB[t]; for(int j=0;j<DIM;j++){
      if(RC[t][j]<-127 || RC[t][j]>127)die("coefficient outside key range");
      g=g64(g,RC[t][j]);
    }
    if(g!=1)die("nonprimitive representative");
  }
  
  for(int t=0;t<NR;t++){ int S[128],m=0,mx=-1000000; for(int k=0;k<NV;k++){long s=0;for(int i=0;i<DIM;i++)s+=(long)RC[t][i]*V[k][i]; if(s>mx)mx=s; if(s==RB[t])S[m++]=k;}
    if(mx!=RB[t])die("rep not valid/tight"); if(rank_mod(m,V,S,1,P1,DIM+1)!=DIM && rank_mod(m,V,S,1,P2,DIM+1)!=DIM) die("rep not a facet"); }
  printf("all reps are facets (valid, tight, homog rank 27)\n"); fflush(stdout);
  
  if(sample_output){
    int t=atoi(argv[3])-1; if(t<0 || t>=NR)die("sample orbit range");
    do_rep(t);
    printf("SAMPLE %d %ld %ld\n",RID[t],RES[t].ridges,RES[t].bad);
    return RES[t].bad || !RES[t].ridges ? 1 : 0;
  }
  HMASK=(1ULL<<29)-1; HT=calloc(HMASK+1,sizeof(uint32_t)); FS=malloc((size_t)200000000*28); FO=malloc(sizeof(uint16_t)*200000000ULL);
  if(!HT||!FS||!FO)die("alloc");
  long total=0; int bad_orbit=0;
  for(int t=0;t<NR;t++){ long cnt=0; int8_t key[28];
    if(RID[t]==OMIT){printf("NEGATIVE CONTROL: orbit %d omitted from facet set\n",OMIT); continue;}
    for(int g=0;g<NG;g++){ for(int i=0;i<DIM;i++) key[GP[(size_t)g*DIM+i]]=(int8_t)(GS[(size_t)g*DIM+i]*RC[t][i]); key[27]=(int8_t)RB[t];
      int isnew; uint32_t id=insert_or_find(key,&isnew); if(isnew){FO[id]=(uint16_t)t; cnt++;} else if(FO[id]!=t){printf("ORBIT CLASH rep %d with rep %d\n",RID[t],RID[FO[id]]); bad_orbit++; break;} }
    if(cnt==0 || NG%cnt!=0){printf("orbit %d size %ld does not divide group\n",RID[t],cnt);bad_orbit++;}
    if(cnt!=RSZ[t]){printf("ORBIT SIZE MISMATCH rep %d: computed %ld claimed %ld\n",RID[t],cnt,RSZ[t]);bad_orbit++;}
    total+=cnt; }
  printf("orbits: total facets %ld (distinct=%u), size mismatches/clashes %d\n",total,NF,bad_orbit); fflush(stdout);
  int sat[2000]; for(int t=0;t<NR;t++){int m=0;for(int k=0;k<NV;k++){long s=0;for(int i=0;i<DIM;i++)s+=(long)RC[t][i]*V[k][i]; if(s==RB[t])m++;} sat[t]=m; ORDER[t]=t;}
  for(int i=0;i<NR;i++)for(int j=i+1;j<NR;j++) if(sat[ORDER[j]]>sat[ORDER[i]]){int x=ORDER[i];ORDER[i]=ORDER[j];ORDER[j]=x;}
  { int q=0; for(int i=0;i<NR;i++) if(sat[ORDER[i]]<=MAXSAT) ORDER[q++]=ORDER[i]; NDD=q; }
  atomic_store(&NEXT,0); pthread_t th[64]; if(TH>64)TH=64;
  pthread_attr_t at; pthread_attr_init(&at); pthread_attr_setstacksize(&at,16<<20);
  for(int i=0;i<TH;i++) if(pthread_create(&th[i],&at,worker,NULL))die("cannot create worker");
  for(int i=0;i<TH;i++) if(pthread_join(th[i],NULL))die("cannot join worker");
  long RR=0,FF=0,MM=0,BB=0,MX=0;
  FILE*o=fopen("orbit_results.csv","w"); if(!o)die("open output"); fprintf(o,"orbit,saturated_vertices,ridges,adjacent_found,adjacent_missing,anomalies,peak_dd_rays,seconds\n");
  for(int t=0;t<NR;t++){Res*r=&RES[t]; RR+=r->ridges;FF+=r->found;MM+=r->missing;BB+=r->bad; if(r->maxrays>MX)MX=r->maxrays;
    fprintf(o,"%d,%d,%ld,%ld,%ld,%ld,%ld,%.3f\n",RID[t],r->m,r->ridges,r->found,r->missing,r->bad,r->maxrays,r->sec);}
  fclose(o);
  printf("ridges total %ld; neighbours in known orbits %ld; NOT found %ld; anomalies %ld; DD peak rays %ld\n",RR,FF,MM,BB,MX);
  printf("DD processed %d of %d reps (max_sat=%d)\n",NDD,NR,MAXSAT);
  int ok = (NV==128 && bad_orbit==0 && MM==0 && BB==0 && FF==RR && NDD==NR && OMIT<0 && NF==166693086 && RR==1002796);
  printf("%s\n", ok? "INDEPENDENT VERIFIER: CLOSED (complete facet list)" : "INDEPENDENT VERIFIER: NOT CLOSED / ERRORS");
  return ok?0:1;
}
