/* Energy-only DF-MP2 over packed symmetry sectors. Binary64, no fast math.
   Each contracted Gram block is square and stored row-major. For row i,a
   the opposite triangle is redundant. Its exchange partner has labels i,b
   and j,a, possibly in a different sector. All offsets are in doubles.
   This code expects dimensions checked by packed.py. */
#if defined(_WIN32)
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif
typedef long long I;
EXPORT void reduce_mp2(int ng, int nv, const int *sz, const int *ia,
                       const I *offset, const int *within,
                       const double *gap, const double *const *G, double *out) {
    double os = 0., ss = 0.;
    int origin = 0;
    for (int g=0;g<ng;g++) {
        const int n=sz[g];
        const int *ix=ia+origin;
        for(int p=0;p<n;p++) {
            int u=ix[p], i=u/nv, a=u%nv;
            const double *row=G[g]+(I)p*n;
            double dp=gap[u];
            double e=0., f=0.;
            for (int q=0;q<p;q++) {
                int v=ix[q], j=v/nv, b=v%nv;
                int ib=i*nv+b, ja=j*nv+a;
                double x=row[q], t=x/(dp+gap[v]);
                double y=G[within[ib*2]][offset[ib]+within[ja*2+1]];
                e+=t*x;
                f+=t*(x-y);
            }
            os+=2.*e+row[p]*row[p]/(2.*dp);
            ss+=2.*f;
        }
        origin+=n;
    }
    out[0]=os;
    out[1]=ss;
}
