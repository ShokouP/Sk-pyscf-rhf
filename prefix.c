/* One invariant prefix of the symmetric electronic data, updated in place.
   kind=0 stores the ordinary eightfold integrals for PySCF.
   kind=1 stores the symmetric RHF map. Fixed atoms and shells come first. */
#include "quartets.c"

static void raw_s8(double *A,const double *v,const int *code,int n,
           int i0,int j0,int k0,int l0,int ni,int nj,int nk,int nl,int same) {
    for(int l=l0;l<l0+nl;l++)for(int k=k0;k<k0+nk;k++) {
        if(k<l)continue;
        int kl=code[k*n+l]-1;
        for(int j=j0;j<j0+nj;j++){
            if(same && j<l)continue;
            int begin=i0>j?i0:j;
            if(same && j==l && k>begin)begin=k;
            const double *row=v+ni*((j-j0)+nj*((k-k0)+nk*(l-l0)));
            for(int i=begin;i<i0+ni;i++)
                A[packed(code[i*n+j]-1,kl)]=row[i-i0];
        }
    }
}

/* A suffix of shell pairs is exactly a suffix of unordered pairs of pairs. */
EXPORT int refresh(CInt eval,void *opt,int *atm,int natm,int *bas,int ns,
           double *env,const int *loc,int ns0,int keep,int kind,int n,
           const int *code,int *scratch,double *buf,double *cache,
           double *A,Count *stats,double *traces) {
    if(!eval || ns<1 || ns>512 || ns0<0 || ns0>ns || n<1 || n>244 ||
       loc[ns]!=n || (kind!=0 && kind!=1) || (keep!=0 && keep!=1))return 1;
    int r=n*(n+1)/2, n0=loc[ns0],r0=n0*(n0+1)/2;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)
        if(code[i*n+j]!=packed(i,j)+1)return 2;
    int np=ns*(ns+1)/2, np0=ns0*(ns0+1)/2;
    int *si=scratch,*sj=si+np;
    for(int i=0;i<ns;i++)for(int j=0;j<=i;j++){
        int a=packed(i,j);si[a]=i;sj[a]=j;
    }
    double prefix=keep?traces[0]:0., tail=0.;
    Count calls=0,nonzero=0,entries=0;
    for(int a=keep?np0:0;a<np;a++){
        int sh[4]={si[a],sj[a],0,0};
        int i0=loc[sh[0]],j0=loc[sh[1]];
        int ni=loc[sh[0]+1]-i0,nj=loc[sh[1]+1]-j0;
        for(int b=0;b<=a;b++){
            sh[2]=si[b];sh[3]=sj[b];
            int k0=loc[sh[2]],l0=loc[sh[3]];
            int nk=loc[sh[2]+1]-k0,nl=loc[sh[3]+1]-l0;
            calls++;entries+=(Count)ni*nj*nk*nl;
            if(!eval(buf,0,sh,atm,natm,bas,ns,env,opt,cache))continue;
            nonzero++;
            if(a==b){
                double z=0.;
                for(int u=0;u<ni*nj;u++)z+=buf[u*(1+ni*nj)];
                z*=1+(sh[0]!=sh[1]);
                if(a<np0)prefix+=z;else tail+=z;
            }
            if(kind)contract(A,buf,code,n,i0,j0,k0,l0,ni,nj,nk,nl,1,a==b);
            else raw_s8(A,buf,code,n,i0,j0,k0,l0,ni,nj,nk,nl,a==b);
        }
    }
    if(kind)for(int i=keep?r0:0;i<r;i++)A[packed(i,i)]*=2.;
    Count count=(Count)np*(np+1)/2;
    stats[0]=calls;stats[1]=count;stats[2]=nonzero;stats[3]=entries;
    traces[0]=prefix;traces[1]=tail;
    return calls+(keep?(Count)np0*(np0+1)/2:0)==count?0:3;
}
