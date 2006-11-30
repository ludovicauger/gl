#ifndef _BITS_H_
#define _BITS_H_

/* bits.h */

extern void
codb_getbit_(const int *rowid, 
	     const void *data, const int *nrows, const int *nbw,
	     int *rc);

extern void
codb_get_rowids_(const void *data, const int *nrows, const int *nbw,
		 int rowid[], /* At least *nrows -elements */
		 int *rc);

extern void
codb_setbit_(const int *rowid, 
	     void *data, const int *nrows, const int *nbw);

extern void 
codb_unsetbit_(const int *rowid, 
	       void *data, const int *nrows, const int *nbw);

extern void 
codb_and_bits_(void *out_data, const void *in_data,
	       const int *nrows, const int *nbw);

extern void 
codb_or_bits_(void *out_data, const void *in_data,
	      const int *nrows, const int *nbw);

void 
codb_count_setbits_(const void *data,
		    const int *nrows, const int *nbw,
		    int *rc);

#endif
