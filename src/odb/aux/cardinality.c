/* cardinality.c */

#include "odb.h"
#include "idx.h"

static void
call_func(void (*func)(void))
{
  if (func) {
    union {
      unsigned int *i;
      unsigned long long int *lli;
      void (*f)(void);
    } u;
    u.f = func;
    if ((sizeof(void *) == 8 && *u.lli)  ||
	(sizeof(void *) == 4 && *u.i  )) func();
  }
}

void
codb_cardinality_(const int *ncols, const int *nrows, const int *lda,
		  const double a[], /* A Fortran matrix A(LDA,1:NCOLS), LDA >= NROWS */
		  int *rc,          /* cardinality i.e. number of distinct values <= NROWS */
		  int unique_idx[], /* if not NULL, then Fortran-indices to unique rows of A */
		  void (*hash_setlock)(void),
		  void (*hash_unsetlock)(void)
		  )
{
  /* 
     Calculates no. of distinct values on a column or set of columns;
     Essentially the number of rows for 'SELECT DISTINCT col1,col2,..,colN' 

     The (bad) coding "technique" adopted from the ancient routine lib/uniquenumdb.F90 ;-(

     Please note that this routine is NOT thread safe, unless OpenMP-locked via:

     codb_cardinality_(<params>,codb_hash_set_lock_,codb_hash_unset_lock_);

     We have to do this to avoid linking problems with C-executable tools/dcagen.c ;-(

  */

  const int UI_RATIO = sizeof(double)/sizeof(uint);
  int klen, kldim, kvals;
  int i, j, k, keff;
  double *pd;

  klen = nrows ? *nrows : 0;
  kldim = lda ? *lda : klen;
  kvals = ncols ? *ncols : 1;

  ALLOC(pd, kvals);

  call_func(hash_setlock);
  codb_hash_init_();

  keff = 0;
  for (i=0; i<klen; i++) {
    int is_unique = 0;
    k = 0;
    for (j=0; j<kvals; j++) pd[k++] = a[kldim*j + i];
    codb_d_unique_(&kvals, pd, NULL, &is_unique, NULL, NULL);
    if (is_unique) {
      if (unique_idx) unique_idx[keff] = i+1; /* "+1" due to Fortran-indexing */
      keff++;
    }
  }
  if (rc) *rc = keff;

  codb_hash_init_();
  call_func(hash_unsetlock);

  FREE(pd);
}
