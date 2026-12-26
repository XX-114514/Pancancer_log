#include <algorithm>
#include <random>
#include <vector>
#include <numeric>

// Each draw shuffles entire mark vectors within their own spatial stratum.
// Only target column 0 is evaluated after the 199th control permutation.
extern "C" void proximity(int n, int m, int k, int groups, int permutations,
                           int ctrl, unsigned seed, int *ptr, int *indices,
                           int *order, int *bounds, double *a, double *q, double *out) {
    std::mt19937 rng(seed);
    std::vector<int> dest(m), seq(order,order+m);
    std::iota(dest.begin(),dest.end(),0);
    std::vector<double> none(k);
    for(int p=0;p<=permutations;p++) {
        if(p) {
            for(int g=0;g<groups;g++)
                std::shuffle(seq.begin()+bounds[g],seq.begin()+bounds[g+1],rng);
            for(int j=0;j<m;j++) dest[order[j]]=seq[j];
        }
        int width=p<=ctrl?k:1;
        double *o=out+p*k;
        for(int i=0;i<n;i++) {
            if(ptr[i]==ptr[i+1]) continue;
            if(width==1) {
                double t=1;
                for(int e=ptr[i];e<ptr[i+1];e++) t*=1-q[dest[indices[e]]*k];
                o[0]+=a[i]*(1-t);
            } else {
                std::fill(none.begin(),none.end(),1.);
                for(int e=ptr[i];e<ptr[i+1];e++) {
                    double *v=q+dest[indices[e]]*k;
                    for(int l=0;l<k;l++) none[l]*=1-v[l];
                }
                for(int l=0;l<k;l++) o[l]+=a[i]*(1-none[l]);
            }
        }
    }
}
