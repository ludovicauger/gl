/* idx.c */

/* under development as of 1-Jan-2006 */

#include "odb.h"
#include "idx.h"
#include "alloc.h"
#include "cmaio.h"
#include "magicwords.h"
#include "swapbytes.h"
#include "pcma_extern.h"

/* CREATE [UNIQUE|BITMAP] INDEX idxname ON tblname (colname(s)) PARTITION poolno ; */

void
codbidx_create_(const int *handle, 
		const int *poolno, const int *idxtype,
		const char *idxname, const char *tblname, const char *colnames,
		const int *ncols, const int *nrows, const int *lda,
		const double a[], /* A Fortran matrix A(LDA,1:NCOLS), LDA >= NROWS */
		int *rc
		/* Hidden arguments */
		, int idxname_len
		, int tblname_len
		, int colnames_len)
{
}
