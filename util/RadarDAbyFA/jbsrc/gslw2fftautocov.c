#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_fft_real.h>
#include <gsl/gsl_fft_halfcomplex.h>

void gslw2fftautocov_ ( double d[], const int *n, const int *itd, int *retcode ) 

{
int i, nl;
double *data;

nl=*n * 2 + 1;

if ( ! (data=(double *)malloc(sizeof(double)*nl)) ) {
printf("Allocation error for data in gslw2fft1D\n");
*retcode=-1;
return;
}

gsl_fft_real_workspace *work;
gsl_fft_halfcomplex_wavetable *hc;

work = gsl_fft_real_workspace_alloc(nl);
hc =   gsl_fft_halfcomplex_wavetable_alloc(nl);

*(data+0)=d[0];
for (i=1; i< *n; i++)  { *(data+2*i-1)=d[i]; *(data+2*i)=0.0;  }

if ( *itd == 1 ) {

gsl_fft_halfcomplex_transform(data,1,nl,hc,work);

} else if ( *itd == -1 ) {

gsl_fft_halfcomplex_inverse(data,1,nl,hc,work);

}

d[0]= *(data+0);
for (i=1; i< *n; i++)  { d[i]= *(data+2*i-1); }

gsl_fft_halfcomplex_wavetable_free(hc);
gsl_fft_real_workspace_free(work);

free(data);

return;

}
