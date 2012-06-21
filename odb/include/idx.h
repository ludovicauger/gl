#ifndef _IDX_H_
#define _IDX_H_

/* idx.h */

/* Structures for ODB (row-)indices */

typedef struct {
  double *val; /* ncols (see below) data value(s) for this index */
  int ndata;
  /*
    when idxtype (see below) = 1,
    idxdata[] contains ndata rowid's with all values >= 0 i.e. between [0..nrows-1]

    when idxtype = 2,
    idxdata[] contains a bitmap of ndata unsigned int's, where
    ndata is now determined from (nrows + 32 - 1)/32 [32 = no. of bits in uint]

    if ndata is < 0, then idxdata[] denotes PCMA-packed stream of ndata-words
  */
  unsigned int *idxdata; 
} odbidx_set_t;

typedef struct { /* per pool (=pp) entries */
  int poolno; /* pool number in concern */
  int idxtype;  /* type of index : 1=unique, 2=bitmap, -1/-2=unique/bitmap, but not active */
  int nrows; /* no. of rows in this table (redundant, but good for cross-checking and all */
  int ncols; /* how many columns in this index */
  int nsets; /* cardinality i.e. no. of distinct value-sets */
  odbidx_set_t *idxset;
} odbidx_pp_t;

typedef struct {
  char *tblname; /* table name the index belongs to */
  char *idxname; /* name of the index */
  char *colnames; /* comma separated column names (note: without @tblname) */
  int npools;
  odbidx_pp_t *pp;
} odbidx_t;

typedef struct {
  int handle;
  char *dbname;
  int nidx;
  odbidx_t *idx;
} odbidx_main_t;

/* 
   ODB rows index binary file format :

   One index file per table covering *ALL* the pools
   (need some message passing to read/write this file ; not a big problem)

   Start of IDXF-block:

   "IDXF"       - 4-bytes magic word : used also to detect the need for byte-swapping of the block

   "tblname"    - table name (length up to the next white space, usually \n)
   "idxname"    - index name (length up to the next white space, usually \n)
   "colnames"   - comma separated column names ((length up to the next white space, usually \f)

   POOL_LOOP: Repeat until poolno below is -1 (or end of file is reached)

   The following 5 entries are 4-byte ints all:

   poolno       - pool number in concern
   idxtype      - index type : 1=unique, 2=bitmap, -1 or -2 the same, but not active
   nrows        - number of data rows in the table (of this poolno)
   ncols        - number of columns forming the index
   nsets        - cardinality (no. of distinct value-sets)

   SET_LOOP: Repeat for each set :

   value(s)     - ncols values : all 8-byte long (64-bit flps [b/swap] or 8H'string' [no b/swap])
   ndata        - length of index data vector (4-byte int)
   if < 0, indicates that idxdata[] below is PCMA-packed of up to ABS(ndata) words !!
   idxdata[]    - index data vector, unsigned int
   
   End SET_LOOP

   End POOL_LOOP

   End of IDXF-block

   After this you can (optionally) concatenate (cat) any additional IDXF-block(s) [or reach end of file]

*/

extern void
codb_cardinality_(const int *ncols, const int *nrows, const int *lda,
		  const double a[], /* A Fortran matrix A(LDA,1:NCOLS), LDA >= NROWS */
		  int *rc,          /* cardinality i.e. number of distinct values <= NROWS */
		  int unique_idx[], /* if not NULL, then Fortran-indices to unique rows of A upon output */
		  const int *nunique_idx, /* Number of elements allocated for unique_idx[] */
		  const int *bailout, /* Bailout from cardinality study after this many distinct entries found */
		  void (*hash_setlock)(void),
		  void (*hash_unsetlock)(void)
		  );
   
#endif
