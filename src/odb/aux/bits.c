/* bits.c */

#include "bits.h"

/* direct bit stream manipulation with word sizes of 
   {8,16,32,64} bits per word */

/* under development as of 2-Jan-2006 */

/* Fortran callables */

void 
codb_getbit_(const int *rowid, 
	     const void *data, const int *nrows, const int *nbw,
	     int *rc)
{
  *rc = -1;
  if (*rowid >= 0 && *rowid <= *nrows - 1) {
    int wordno = ((*rowid) + (*nbw))/(*nbw);
    int bitno  = (*rowid)%(*nbw);
    int rshft  = (*nbw) - bitno - 1;
    switch (*nbw) {
    case  8: /* unsigned char */
      {
	const unsigned char *w = data;
	*rc = (w[wordno] >> rshft) & 0x1;
	break;
      }
    case 16: /* unsigned short int */
      {
	const unsigned short int *w = data;
	*rc = (w[wordno] >> rshft) & 0x1;
	break;
      }
    case 32: /* unsigned int */
      {
	const unsigned int *w = data;
	*rc = (w[wordno] >> rshft) & 0x1;
	break;
      }
    case 64: /* unsigned long long int */
      {
	const unsigned long long int *w = data;
	*rc = (w[wordno] >> rshft) & 0x1;
	break;
      }
    } /* switch (*nbw) */
  } /* if (*rowid >= 0 && *rowid <= *nrows - 1) */
}


void 
codb_get_rowids_(const void *data, const int *nrows, const int *nbw,
		 int rowid[], /* At least *nrows -elements */
		 int *rc)
{
  int cnt = 0;
  int j, nw = *nrows;
  const unsigned char *w = data;
  int rownum = 0;

  for (j=0; j<nw; j++) {
    int wordno = (j + 8)/8;
    int rshft  = 7 - rownum%8;
    if ((w[wordno] >> rshft) & 0x1) rowid[cnt++] = rownum;
    rownum++;
  } /* for (j=0; j<nw; j++) */

  *rc = cnt;
}


void 
codb_setbit_(const int *rowid, 
	     void *data, const int *nrows, const int *nbw)
{
  if (*rowid >= 0 && *rowid <= *nrows - 1) {
    int wordno = ((*rowid) + (*nbw))/(*nbw);
    int bitno  = (*rowid)%(*nbw);
    int rshft  = (*nbw) - bitno - 1;
    switch (*nbw) {
    case  8: /* unsigned char */
      {
	unsigned char value = (1U << rshft);
	unsigned char *w = data;
	w[wordno] |= value;
	break;
      }
    case 16: /* unsigned short int */
      {
	unsigned short int value = (1U << rshft);
	unsigned short int *w = data;
	w[wordno] |= value;
	break;
      }
    case 32: /* unsigned int */
      {
	unsigned int value = (1U << rshft);
	unsigned int *w = data;
	w[wordno] |= value;
	break;
      }
    case 64: /* unsigned long long int */
      {
	unsigned long long int value = (1ull << rshft);
	unsigned long long int *w = data;
	w[wordno] |= value;
	break;
      }
    } /* switch (*nbw) */
  } /* if (*rowid >= 0 && *rowid <= *nrows - 1) */
}


void 
codb_unsetbit_(const int *rowid, 
	       void *data, const int *nrows, const int *nbw)
{
  if (*rowid >= 0 && *rowid <= *nrows - 1) {
    int wordno = ((*rowid) + (*nbw))/(*nbw);
    int bitno  = (*rowid)%(*nbw);
    int rshft  = (*nbw) - bitno - 1;
    switch (*nbw) {
    case  8: /* unsigned char */
      {
	unsigned char value = (1U << rshft) ^ 0xFF;
	unsigned char *w = data;
	w[wordno] &= value;
	break;
      }
    case 16: /* unsigned short int */
      {
	unsigned short int value = (1U << rshft) ^ 0xFFFF;
	unsigned short int *w = data;
	w[wordno] &= value;
	break;
      }
    case 32: /* unsigned int */
      {
	unsigned int value = (1U << rshft) ^ 0xFFFFFFFF;
	unsigned int *w = data;
	w[wordno] &= value;
	break;
      }
    case 64: /* unsigned long long int */
      {
	unsigned long long int value = (1ull << rshft) ^ 0xFFFFFFFFFFFFFFFFull;
	unsigned long long int *w = data;
	w[wordno] &= value;
	break;
      }
    } /* switch (*nbw) */
  } /* if (*rowid >= 0 && *rowid <= *nrows - 1) */
}


void 
codb_and_bits_(void *out_data, const void *in_data,
	       const int *nrows, const int *nbw)
{
  int j, nw = ((*nrows) + (*nbw) - 1)/(*nbw);
  switch (*nbw) {
  case  8: /* unsigned char */
    {
      unsigned char *wout = out_data;
      const unsigned char *win = in_data;
      for (j=0; j<nw; j++) wout[j] &= win[j];
      break;
    }
  case 16: /* unsigned short int */
    {
      unsigned short int *wout = out_data;
      const unsigned short int *win = in_data;
      for (j=0; j<nw; j++) wout[j] &= win[j];
      break;
    }
  case 32: /* unsigned int */
    {
      unsigned int *wout = out_data;
      const unsigned int *win = in_data;
      for (j=0; j<nw; j++) wout[j] &= win[j];
      break;
    }
  case 64: /* unsigned long long int */
    {
      unsigned long long int *wout = out_data;
      const unsigned long long int *win = in_data;
      for (j=0; j<nw; j++) wout[j] &= win[j];
      break;
    }
  } /* switch (*nbw) */
}


void 
codb_or_bits_(void *out_data, const void *in_data,
	      const int *nrows, const int *nbw)
{
  int j, nw = ((*nrows) + (*nbw) - 1)/(*nbw);
  switch (*nbw) {
  case  8: /* unsigned char */
    {
      unsigned char *wout = out_data;
      const unsigned char *win = in_data;
      for (j=0; j<nw; j++) wout[j] |= win[j];
      break;
    }
  case 16: /* unsigned short int */
    {
      unsigned short int *wout = out_data;
      const unsigned short int *win = in_data;
      for (j=0; j<nw; j++) wout[j] |= win[j];
      break;
    }
  case 32: /* unsigned int */
    {
      unsigned int *wout = out_data;
      const unsigned int *win = in_data;
      for (j=0; j<nw; j++) wout[j] |= win[j];
      break;
    }
  case 64: /* unsigned long long int */
    {
      unsigned long long int *wout = out_data;
      const unsigned long long int *win = in_data;
      for (j=0; j<nw; j++) wout[j] |= win[j];
      break;
    }
  } /* switch (*nbw) */
}

/* The following array contains the number of bits set for each number between 0 and 255
   For reference, the following piece of code was used to generated this table :

   program bitcnt
   implicit none
   integer j
   integer numbits
   do j=0,255
     if (mod(j,16) == 0) print *,' '
     write(*,'(i2,",")',advance='no') numbits(j)
   enddo
   end program bitcnt
   
   function numbits(j)
   implicit none
   integer i,j,tmp,numbits
   numbits = 0
   tmp = j
   do i=1,8
     if (iand(tmp,1) == 1) numbits = numbits + 1
     tmp = tmp/2
   enddo
   end function numbits

*/

static const int 
bitcnt[256] = {
  0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4,
  1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5,
  1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5,
  2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
  1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5,
  2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
  2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
  3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7,
  1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5,
  2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
  2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
  3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7,
  2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
  3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7,
  3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7,
  4, 5, 5, 6, 5, 6, 6, 7, 5, 6, 6, 7, 6, 7, 7, 8
};


void 
codb_count_setbits_(const void *data,
		    const int *nrows, const int *nbw,
		    int *rc)
{ /* Count the number of bits set */
  int cnt = 0;
  int j, nw = ((*nrows) + (*nbw) - 1)/(*nbw);
  const unsigned char *win = data;
  switch (*nbw) {
  case  8: /* unsigned char */
    break;
  case 16: /* unsigned short int */
    nw *= 2;
    break;
  case 32: /* unsigned int */
    nw *= 4;
    break;
  case 64: /* unsigned long long int */
    nw *= 8;
    break;
  } /* switch (*nbw) */
  for (j=0; j<nw; j++) cnt += bitcnt[win[j]];
  *rc = cnt;
}
