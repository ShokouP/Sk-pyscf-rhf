/* Assemble T^t M T while emitting Coulomb and exchange terms.
   T is sparse by row. No packed H matrix or four-index array is allocated. */
#include "quartets.c"

typedef struct {
    const int *start;
    const int *column;
    const double *coeff;
    double *output;
} Transfer;

static inline void push(const Transfer *v,int a,int b,double z) {
    if(!a || !b)return;
    if((a^b)<0)z=-z;
    int x=(a<0?-a:a)-1, y=(b<0?-b:b)-1;
    int p0=v->start[x],p1=v->start[x+1];
    int q0=v->start[y],q1=v->start[y+1];
    if(p0==p1 || q0==q1)return;
    if(p1-p0==1 && q1-q0==1){
        v->output[packed(v->column[p0],v->column[q0])]+=z*v->coeff[p0]*v->coeff[q0];
        return;
    }
    for(int p=p0;p<p1;p++){
        int i=v->column[p];
        double m=v->coeff[p]*z;
        for(int q=q0;q<q1;q++)
            v->output[packed(i,v->column[q])]+=m*v->coeff[q];
    }
}

static inline void emit(const Transfer *v,const double *I,const int *code,
              int n,const int *loc,const int *sh,int orbit,int same){
    const int i0=loc[sh[0]], j0=loc[sh[1]], k0=loc[sh[2]], l0=loc[sh[3]];
    const int ni=loc[sh[0]+1]-i0, nj=loc[sh[1]+1]-j0;
    const int nk=loc[sh[2]+1]-k0, nl=loc[sh[3]+1]-l0;
    for(int l=l0;l<l0+nl;l++)for(int k=k0;k<k0+nk;k++){
        if(k<l)continue;
        int kl=code[k*n+l], mult=orbit*(1+(k!=l));
        for(int j=j0;j<j0+nj;j++){
            if(same && j<l)continue;
            int b=code[j*n+l], c=code[j*n+k];
            if(!kl && !b && !c)continue;
            int start=i0>j?i0:j;
            if(same && j==l && k>start)start=k;
            const double *row=I+ni*((j-j0)+nj*((k-k0)+nk*(l-l0)));
            for(int i=start;i<i0+ni;i++){
                double eri=row[i-i0];
                if(eri==0.)continue;
                double z=eri*(0.5*mult*(1+(i!=j))*(1+(i!=k || j!=l)));
                const int *q=code+i*n;
                push(v,q[j],kl,z);
                push(v,q[k],b,-.25*z);
                push(v,q[l],c,-.25*z);
            }
        }
    }
}

EXPORT int build_fused(CInt eval,void *opt,int *atm,int natm,int *bas,int ns,
                 double *env,const int *loc,int ng,const int *perm,int n,int h,
                 const int *code,int *scratch,double *buf,double *cache,
                 double *A,Count *stats,double *trace_out,int r,int nnz,
                 const int *start,const int *column,const double *coeff) {
    if(!eval || ng<1 || ng>48 || ns<1 || ns>512 || n<1 || n>2000 ||
       r<1 || r>30000 || h<r || h>n*(n+1)/2 || loc[ns]!=n || nnz<1)return 1;
    if(start[0] || start[h]!=nnz)return 2;
    for(int x=0;x<h;x++)if(start[x]>start[x+1])return 2;
    for(int j=0;j<nnz;j++)if(column[j]<0 || column[j]>=r)return 2;
    for(int j=0;j<n*n;j++)if(code[j]<-h || code[j]>h)return 2;
    Transfer v={start,column,coeff,A};
    int np=ns*(ns+1)/2;
    int *si=scratch,*sj=si+np,*images=sj+np;
    for(int u=0;u<ng;u++)for(int i=0;i<ns;i++){
        int z=perm[u*ns+i];
        if(z<0 || z>=ns || (u==0 && z!=i) || loc[i+1]-loc[i]!=loc[z+1]-loc[z])return 3;
    }
    for(int i=0;i<ns;i++)for(int j=0;j<=i;j++){
        int a=packed(i,j);
        si[a]=i;sj[a]=j;
        for(int u=0;u<ng;u++)images[a*ng+u]=packed(perm[u*ns+i],perm[u*ns+j]);
    }
    Count calls=0,expanded=0,nonzero=0,elements=0;
    double trace=0.;
    for(int a=0;a<np;a++){
        const int *pa=images+a*ng;
        int skip=0;
        for(int u=1;u<ng;u++)if(pa[u]>a){skip=1;break;}
        if(skip)continue;
        int sh[4]={si[a],sj[a],0,0};
        const int stride=(loc[sh[0]+1]-loc[sh[0]])*(loc[sh[1]+1]-loc[sh[1]]);
        for(int b=0;b<=a;b++){
            const int *pb=images+b*ng;
            int stab=1;
            for(int u=1;u<ng;u++){
                int x=pa[u],y=pb[u];
                if(y>a || (x==a && y>b) || (y==a && x>b)){stab=0;break;}
                if((x==a && y==b) || (y==a && x==b))stab++;
            }
            if(!stab)continue;
            if(ng%stab)return 4;
            int orbit=ng/stab;
            calls++;expanded+=orbit;
            sh[2]=si[b];sh[3]=sj[b];
            elements+=(Count)stride*(loc[sh[2]+1]-loc[sh[2]])*(loc[sh[3]+1]-loc[sh[3]]);
            if(!eval(buf,0,sh,atm,natm,bas,ns,env,opt,cache))continue;
            nonzero++;
            if(a==b){
                double block=0.;
                for(int u=0;u<stride;u++)block+=buf[u*(1+stride)];
                trace+=orbit*(1+(sh[0]!=sh[1]))*block;
            }
            emit(&v,buf,code,n,loc,sh,orbit,a==b);
        }
    }
    for(int i=0;i<r;i++)A[packed(i,i)]*=2.;
    stats[0]=calls;stats[1]=expanded;stats[2]=nonzero;stats[3]=elements;
    *trace_out=trace;
    return expanded==(Count)np*(np+1)/2?0:5;
}
