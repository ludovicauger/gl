#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_fft_complex.h>

#define REAL(z,i) ((z)[2*(i)])
#define IMAG(z,i) ((z)[2*(i)+1])

void gslw2fft_ ( double _Complex gfld[], double _Complex kfld[],  const int *nx, \
                const int *ny, const int *itd, int *iretcode )

{
int i, j, nnx, nny, ndbl, n, nhalf;
double *data;
gsl_fft_complex_wavetable * wavetable;
gsl_fft_complex_workspace * workspace;

*iretcode=0;

nnx=*nx;
nny=*ny;

if ( nnx != nny ) { printf("gslw2fft: nnx != nny %d %d\n",nnx,nny); *iretcode=-1; return; } 
ndbl=2*nnx;
n=nnx;

if ( ! (data=(double *)malloc(sizeof(double)*ndbl)) ) {
printf("Allocation error for data in gslw2fft\n");
*iretcode=-1;
return;
}

wavetable = gsl_fft_complex_wavetable_alloc(n);
workspace = gsl_fft_complex_workspace_alloc(n);

/* for (i=0; i<wavetable->nf; i++) { printf("gslw2fft: factor %d %d\n",i,wavetable->factor[i]); } */

/* backward, forward swapped to do them consistent with NR */

if ( *itd == 1 ) {

for ( j=0; j<n; j++ ) {
for ( i=0; i<n; i++ ) { *(data+2*i)=creal(gfld[i+j*n]); *(data+2*i+1)=cimag(gfld[i+j*n]); } 

gsl_fft_complex_backward (data, 1, n, wavetable, workspace);

for (i=0; i<n; i++) { *(kfld+i+j*n)= REAL(data,i) + IMAG(data,i)*I; } 
                      }

for ( i=0; i<n; i++ ) {
for ( j=0; j<n; j++ ) { *(data+2*j)=creal(kfld[i+j*n]); *(data+2*j+1)=cimag(kfld[i+j*n]); } 

gsl_fft_complex_backward (data, 1, n, wavetable, workspace);

for (j=0; j<n; j++) { *(kfld+i+j*n)= REAL(data,j) + IMAG(data,j)*I; }
                      }

} else if ( *itd == -1 ) {

for ( j=0; j<n; j++ ) {
for ( i=0; i<n; i++ ) { *(data+2*i)=creal(kfld[i+j*n]); *(data+2*i+1)=cimag(kfld[i+j*n]); }

gsl_fft_complex_forward (data, 1, n, wavetable, workspace);

for (i=0; i<n; i++) { *(gfld+i+j*n)= REAL(data,i) + IMAG(data,i)*I; }
                      }

for ( i=0; i<n; i++ ) {
for ( j=0; j<n; j++ ) { *(data+2*j)=creal(gfld[i+j*n]); *(data+2*j+1)=cimag(gfld[i+j*n]); }

gsl_fft_complex_forward (data, 1, n, wavetable, workspace);

for (j=0; j<n; j++) { *(gfld+i+j*n)= (REAL(data,j)/(n*n)) + (IMAG(data,j)/(n*n))*I; }
                      }

}

gsl_fft_complex_wavetable_free(wavetable);
gsl_fft_complex_workspace_free(workspace);
free(data);

return;

}
