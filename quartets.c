/* Closed-shell spin-summed RHF.  Work on orbits of symmetry-equivalent shell quartets.
   All arrays are supplied by the host.  No I/O, threads, allocation or fitted integrals. */
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif
typedef long long Count;
typedef int (*CInt)(double *, int *, int *, int *, int, int *, int, double *, void *, double *);

static inline int packed(int i, int j) {
    int h=i>j?i:j, l=i>j?j:i;
    return h*(h+1)/2+l;
}
/* Code 0 means that entry is forbidden by a sign-changing stabilizer.
   Initially store half the total coefficient, and double the diagonal once. */
static inline void scatter(double *restrict M, int x, int y, double v) {
    if (!x || !y) return;
    const int i=(x>0?x:-x)-1, j=(y>0?y:-y)-1;
    M[packed(i,j)]+=((x^y)<0)? -v : v;
}

static void contract(double *restrict A,const double *restrict I,
              const int *restrict code,int n,int i0,int j0,int k0,int l0,
              int ni,int nj,int nk,int nl,int orbit,int same_pair) {
    for(int l=l0;l<l0+nl;l++) {
        for(int k=k0;k<k0+nk;k++) {
            if(k<l) continue;
            int kl=code[k*n+l];
            int mul=orbit*(1+(k!=l));
            for(int j=j0;j<j0+nj;j++) {
                if(same_pair && j<l)continue; /* (j,i) >= (l,k) in the same shell pair */
                int b=code[j*n+l], c=code[j*n+k];
                int begin=(i0>j)?i0:j;
                if(same_pair && j==l && k>begin)begin=k;
                const double *q=I+ni*((j-j0)+nj*((k-k0)+nk*(l-l0)));
                for(int i=begin;i<i0+ni;i++) {
                    double eri=q[i-i0];
                    if(eri==0.)continue;
                    int copies=mul*(1+(i!=j))*(1+(i!=k || j!=l));
                    double v=eri*(0.5*copies);
                    const int *ii=code+i*n;
                    scatter(A,ii[j],kl,v);
                    scatter(A,ii[k],b,-0.25*v);
                    scatter(A,ii[l],c,-0.25*v);
                }
            }
        }
    }
}

/* CINT buffer ordering is i-fastest. Shell pair numbers are triangular.
   Enumerate the lexicographically greatest unordered pair-of-pairs per orbit. */
EXPORT int build_closed(CInt eval, void *opt, int *atm, int natm, int *bas, int ns,
                     double *env,const int *loc, int ng, const int *perm,
                     int n, int r, const int *code, int *scratch, double *buf,
                     double *cache, double *A, Count *stats) {
    if(!eval || ng<1 || ng>48 || ns<1 || ns>512 || n<1 || n>2000 ||
       r<1 || r>30000 || loc[ns]!=n) return 1;
    const int nsp=ns*(ns+1)/2;
    int *si=scratch, *sj=si+nsp, *images=sj+nsp;
    for(int u=0;u<ng;u++) {
        for(int i=0;i<ns;i++) {
            int h=perm[u*ns+i];
            if(h<0 || h>=ns || loc[h+1]-loc[h]!=loc[i+1]-loc[i])return 2;
        }
    }
    for(int i=0;i<ns;i++) {
        for(int j=0;j<=i;j++) {
            int a=packed(i,j);
            si[a]=i;sj[a]=j;
            for(int u=0;u<ng;u++)
                images[a*ng+u]=packed(perm[u*ns+i],perm[u*ns+j]);
        }
    }
    Count ncall=0, expanded=0, useful=0, entries=0;
    for(int a=0;a<nsp;a++) {
        const int *pi=images+a*ng;
        int skip=0;
        for(int u=1;u<ng;u++)if(pi[u]>a){skip=1;break;}
        if(skip)continue;
        int sh[4]={si[a],sj[a],0,0};
        int i0=loc[sh[0]], j0=loc[sh[1]];
        int ni=loc[sh[0]+1]-i0, nj=loc[sh[1]+1]-j0;
        for(int b=0;b<=a;b++) {
            const int *pj=images+b*ng;
            int stab=1;
            for(int u=1;u<ng;u++) {
                int x=pi[u],y=pj[u];
                if(y>a || (x==a && y>b) || (y==a && x>b)){stab=0;break;}
                if((x==a && y==b) || (y==a && x==b))stab++;
            }
            if(!stab)continue;
            if(ng%stab)return 3;
            int orbit=ng/stab;
            ncall++;expanded+=orbit;
            sh[2]=si[b];sh[3]=sj[b];
            int k0=loc[sh[2]], l0=loc[sh[3]];
            int nk=loc[sh[2]+1]-k0, nl=loc[sh[3]+1]-l0;
            entries+=((Count)ni)*nj*nk*nl;
            if(!eval(buf,0,sh,atm,natm,bas,ns,env,opt,cache))continue;
            useful++;
            contract(A,buf,code,n,i0,j0,k0,l0,ni,nj,nk,nl,orbit,a==b);
        }
    }
    for(int i=0;i<r;i++) A[packed(i,i)]*=2.;
    stats[0]=ncall;stats[1]=expanded;stats[2]=useful;stats[3]=entries;
    return expanded==((Count)nsp)*(nsp+1)/2 ? 0:4;
}
