/* Partial signed isometries of an atom list. Same integral ordering as quartets.c.
   Neither the density nor the full molecular Hamiltonian must be invariant. */
#include "quartets.c"

EXPORT int build_partial(CInt eval,void *opt,int *atm,int natm,int *bas,int ns,
                     double *env,const int *loc,int ng,const int *perm,int n,int r,
                     const int *codes,int *scratch,double *buf,double *cache,
                     double *A,Count *stats,double *trace_out){
    if(!eval || ng<1 || ng>8 || ns<1 || ns>512 || n<1 || n>2000 ||
       r<1 || r>30000 || loc[ns]!=n || r!=n*(n+1)/2)return 1;
    int np=ns*(ns+1)/2;
    int *si=scratch,*sj=si+np,*images=sj+np;
    for(int u=0;u<ng;u++){
        for(int i=0;i<ns;i++){
            int j=perm[u*ns+i];
            if((u==0 && j!=i) || j < -1 || j>=ns ||
               (j>=0 && loc[i+1]-loc[i]!=loc[j+1]-loc[j]))return 2;
        }
    }
    for(int i=0;i<ns;i++)for(int j=0;j<=i;j++){
        const int a=packed(i,j);
        si[a]=i;sj[a]=j;
        for(int u=0;u<ng;u++){
            int x=perm[u*ns+i],y=perm[u*ns+j];
            images[a*ng+u]=(x<0 || y<0)? -1 : packed(x,y);
        }
    }
    Count calls=0,expanded=0,nonzero=0,entries=0;
    double trace=0;
    for(int a=0;a<np;a++){
        const int *pa=images+a*ng;
        int sh[4]={si[a],sj[a],0,0};
        const int i0=loc[sh[0]],j0=loc[sh[1]];
        const int ni=loc[sh[0]+1]-i0,nj=loc[sh[1]+1]-j0;
        for(int b=0;b<=a;b++){
            const int *pb=images+b*ng;
            int hi[8]={a},lo[8]={b},ops[8]={0};
            int num=1;
            for(int u=1;u<ng;u++){
                int x=pa[u],y=pb[u];
                if(x<0 || y<0)continue;
                if(x<y){int z=x;x=y;y=z;}
                if(x>a || (x==a && y>b)){num=0;break;}
                int seen=0;
                for(int v=0;v<num;v++){
                    if(hi[v]==x && lo[v]==y){seen=1;break;}
                }
                if(!seen){hi[num]=x;lo[num]=y;ops[num++]=u;}
            }
            if(num==0)continue;
            calls++;expanded+=num;
            sh[2]=si[b];sh[3]=sj[b];
            const int k0=loc[sh[2]],l0=loc[sh[3]];
            const int nk=loc[sh[2]+1]-k0,nl=loc[sh[3]+1]-l0;
            entries+=(Count)ni*nj*nk*nl;
            if(!eval(buf,0,sh,atm,natm,bas,ns,env,opt,cache))continue;
            nonzero++;
            if(a==b){
                double block=0.;
                for(int u=0;u<ni*nj;u++)block+=buf[u*(1+ni*nj)];
                trace+=num*(1+(sh[0]!=sh[1]))*block;
            }
            for(int t=0;t<num;t++){
                const int *code=codes+ops[t]*n*n;
                contract(A,buf,code,n,i0,j0,k0,l0,ni,nj,nk,nl,1,a==b);
            }
        }
    }
    for(int i=0;i<r;i++)A[packed(i,i)]*=2.;
    *trace_out=trace;
    stats[0]=calls;stats[1]=expanded;stats[2]=nonzero;stats[3]=entries;
    return expanded==((Count)np)*(np+1)/2?0:4;
}
