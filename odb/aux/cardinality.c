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
		  int unique_idx[], /* if not NULL, then Fortran-indices to unique rows of A upon output */
		  const int *nunique_idx, /* Number of elements allocated for unique_idx[] */
		  const int *bailout, /* Bailout from cardinality study after this many distinct entries found */
		  void (*hash_setlock)(void),
		  void (*hash_unsetlock)(void)
		  )
{
  /* 
     Calculates no. of distinct values on a column or set of columns;
     Essentially the number of rows for 'SELECT DISTINCT col1,col2,..,colN' 

     The (bad) coding "technique" adopted from the ancient routine lib/uniquenumdb.F90 ;-(

     Please note that this routine is NOT thread safe, unless OpenMP-locked via:

     codb_cardinality_(<params>,
                       codb_hash_set_lock_,
                       codb_hash_unset_lock_);

     We have to do this to avoid linking problems with C-executable tools/dcagen.c ;-(

  */

  const int UI_RATIO = sizeof(double)/sizeof(uint);
  int nunique = nunique_idx ? *nunique_idx : 0;
  int sign = 1;
  int klen, kldim, kvals;
  int i, j, k, keff;
  double *pd;
  int Bailout = bailout ? *bailout : 0;
  int Bailout_reached = 0;

  klen = nrows ? *nrows : 0;
  kldim = lda ? *lda : klen;
  kvals = ncols ? *ncols : 1;

  if (Bailout <= 0) Bailout = klen + 1;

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
      if (nunique > 0 && unique_idx && keff < nunique) unique_idx[keff] = i+1; /* "+1" due to Fortran-indexing */
      if (sign == 1 && nunique > 0 && unique_idx && keff >= nunique) sign = -1; /* Not enough space in unique_idx */
      keff++;
      if (keff >= Bailout) {
	/* Too many distinct values ... bailing out */
	Bailout_reached = 1;
	keff = 0; /* bailed out from (failed) cardinality study */
	break;
      }
    }
  }
  if (rc) *rc = sign * keff; /* ABS(*rc) is the space required for unique_idx[] */

  codb_hash_init_();
  call_func(hash_unsetlock);

  FREE(pd);
}
