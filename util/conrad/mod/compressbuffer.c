#ifdef USE_ODIM
#include <stdio.h>
#include <assert.h>


int compressbuffer_(int *lenbuf, double buf[], double vals[], int *packs, int *rest)
{
   int i, ncomp, n = 163680; // n=nrays
   unsigned char * my_result;
   int len=*lenbuf;
//   printf("CompressBuffer: zlib version = %s\n", zlibVersion());
   printf("CompressBuffer: size of input buffer = %d\n", len);
   assert(my_result = my_compress(buf, len, &ncomp));
   *packs=ncomp/65534 + 1;
   *rest=ncomp%65534;
   printf("CompressBuffer: size of output buffer = %d (%d 65534 packet, mod %d)\n", ncomp, ncomp/65534, ncomp%65534);
   vals[0]=ncomp/65534 + 1;
   for (i = 0; i < ncomp/65534; ++i) {
     vals[i*65334+1]=65534;
     for (n = 0; n < 65534; ++n) {
       vals[n + i*65534 + 2 ]=my_result[n + i*65534 ];
     }
   }
   vals[(ncomp/65534)*(65534+1) + 1 ]=ncomp%65534 ;
   for (n = 0; n < ncomp%65534; ++n) {
     vals[(ncomp/65534)*(65534+1) + n + 2 ]=(my_result[n + (ncomp/65534)*(65534+1)]);
   }
   fflush(stdout);
   free(my_result);
   return(1);
}
#endif
