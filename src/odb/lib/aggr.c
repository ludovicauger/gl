
/* aggr.c */

#include "odb.h"
#include "idx.h"
#include "cdrhook.h"
#include "pcma_extern.h"

#define NAME_FLAG(x) #x, x

typedef struct {
  const char *name;
  uint aggr_func_flag;
} name_flag_t;

PRIVATE name_flag_t 
name_flag[] = {
  NAME_FLAG(ODB_AGGR_NONE           ),
  NAME_FLAG(ODB_AGGR_COUNT          ),
  NAME_FLAG(ODB_AGGR_COUNT_DISTINCT ),
  NAME_FLAG(ODB_AGGR_BCOUNT         ),
  NAME_FLAG(ODB_AGGR_BCOUNT_DISTINCT),
  NAME_FLAG(ODB_AGGR_MIN            ),
  NAME_FLAG(ODB_AGGR_MAX            ),
  NAME_FLAG(ODB_AGGR_SUM            ),
  NAME_FLAG(ODB_AGGR_SUM_DISTINCT   ),
  NAME_FLAG(ODB_AGGR_AVG            ),
  NAME_FLAG(ODB_AGGR_AVG_DISTINCT   ),
  NAME_FLAG(ODB_AGGR_STDEV          ),
  NAME_FLAG(ODB_AGGR_STDEV_DISTINCT ),
  NAME_FLAG(ODB_AGGR_RMS            ),
  NAME_FLAG(ODB_AGGR_RMS_DISTINCT   ),
  NAME_FLAG(ODB_AGGR_DOTP           ),
  NAME_FLAG(ODB_AGGR_DOTP_DISTINCT  ),
  NAME_FLAG(ODB_AGGR_NORM           ),
  NAME_FLAG(ODB_AGGR_NORM_DISTINCT  ),
  NAME_FLAG(ODB_AGGR_VAR            ),
  NAME_FLAG(ODB_AGGR_VAR_DISTINCT   ),
  NAME_FLAG(ODB_AGGR_COVAR          ),
  NAME_FLAG(ODB_AGGR_CORR           ),
  NAME_FLAG(ODB_AGGR_LINREGR_A      ),
  NAME_FLAG(ODB_AGGR_LINREGR_B      ),
  NAME_FLAG(ODB_AGGR_AUTOCOVAR      ),
  NAME_FLAG(ODB_AGGR_AUTOCORR       ),
  NAME_FLAG(ODB_AGGR_MINLOC         ),
  NAME_FLAG(ODB_AGGR_MAXLOC         ),
  NULL,
};

PRIVATE const char *get_name_flag(uint aggr_func_flag)
{
  static const char *not_found = "<Unrecognized aggregate function>";
  name_flag_t *p = name_flag;
  while (p && p->name) {
    if (p->aggr_func_flag == aggr_func_flag) return p->name;
    p++;
  }
  return not_found;
}

#define N_AUX 5

typedef struct {
  /* Auxiliary info for more economic aggregate funcs implementation */
  uint aggr_func_flag;
  int num; /* No. of d[N_AUX] entries that will be filled : 0 or 1 or 2 or ... */
  int nd; /* Number of values accumulated in d[]'s */
  double d[N_AUX]; /* partial sums and/or sum-squares so far */
  double *uniq; /* A copy of "nd" unique values so far (for xxx_DISTINCT) */
} Aggr_aux;


typedef union {
  double daddr; /* 8 bytes */
  Aggr_aux *addr; /* 4 or 8 bytes address */
} Aggr_address_fudge;



PRIVATE void
CalcAggr0(const int    *aggr_func_flag,
	  const double  d[],
	  const double  daux[],
	  const int    *nd, 
	  double        rc[])
{
  DRHOOK_START(CalcAggr0);
  if (aggr_func_flag && d && nd && rc) {
    int Nd = *nd;
    uint flag = (uint) *aggr_func_flag;
    double value = RMDI; /* Initialized to missing data indicator */
    if (Nd >= 0 && flag != ODB_AGGR_NONE) {
      Aggr_aux *aux = NULL;
      int j;
      CALLOC(aux,1);
      aux->aggr_func_flag = flag;
      if ((flag & ODB_AGGRMASK_DISTINCT) == ODB_AGGRMASK_DISTINCT) {
	/* {COUNT|SUM|AVG|STDEV|RMS|DOTP|NORM|VAR}(DISTINCT arg) */
	int ncard = 0;
	int *unique_idx = NULL;

	if (Nd > 0) {
	  int bailout = -1; /* bailing out turned off; can be slow */
	  const int ncols = 1;
	  int lda, nrows;
	  lda = nrows = Nd;
	  /* if (flag != ODB_AGGR_COUNT_DISTINCT) */ ALLOC(unique_idx, nrows);
	  codb_cardinality_(&ncols, &nrows, &lda,
			    d, &ncard,
			    unique_idx,
			    &nrows,
			    &bailout,
			    codb_hash_set_lock_,
			    codb_hash_unset_lock_);
	}
	else
	  ncard = 0;

	aux->num = 0;
	if (ncard > 0) {
	  aux->nd = ncard;
	  ALLOC(aux->uniq, ncard);
	  for (j=0; j<ncard; j++) aux->uniq[j] = d[unique_idx[j]-1];
	}

	FREE(unique_idx);
      }
      else {
	/* Just {COUNT|SUM|AVG|STDEV|RMS|MIN|MAX|DOTP|NORM|VAR}(arg) */
	switch (flag) {
	case ODB_AGGR_COUNT:
	  aux->num = 0;
	  aux->nd = Nd;
	  value = Nd;
	  break;
	case ODB_AGGR_BCOUNT:
	  {
	    int ntrue = 0;
	    for (j=0; j<Nd; j++) if (d[j] != 0) ntrue++;
	    aux->num = 0;
	    aux->nd = ntrue;
	    value = ntrue;
	  }
	  break;
	case ODB_AGGR_RMS:
	  value = 0;
	  for (j=0; j<Nd; j++) value += d[j] * d[j];
	  aux->num = 1;
	  aux->nd = Nd;
	  aux->d[0] = value;
	  break;
	case ODB_AGGR_AVG:
	case ODB_AGGR_SUM:
	case ODB_AGGR_DOTP:
	case ODB_AGGR_NORM:
	  value = 0;
	  for (j=0; j<Nd; j++) value += d[j];
	  aux->num = 1;
	  aux->nd = Nd;
	  aux->d[0] = value;
	  break;
	case ODB_AGGR_STDEV:
	case ODB_AGGR_VAR:
	  {
	    double sum = 0;
	    for (j=0; j<Nd; j++) sum += d[j];
	    value = 0;
	    for (j=0; j<Nd; j++) value += d[j] * d[j];
	    aux->num = 2;
	    aux->nd = Nd;
	    aux->d[0] = sum;
	    aux->d[1] = value;
	  }
	  break;
	case ODB_AGGR_MINLOC:
	case ODB_AGGR_MAXLOC:
	  {
	    double loc;
	    if (daux && Nd > 0) {
	      loc = daux[0];
	      value = d[0];
	      if (flag == ODB_AGGR_MINLOC) {
		for (j=1; j<Nd; j++) {
		  if (value > d[j]) {
		    value = d[j];
		    loc = daux[j];
		  }
		}
	      }
	      else { /* ODB_AGGR_MAXLOC */
		for (j=1; j<Nd; j++) {
		  if (value < d[j]) {
		    value = d[j];
		    loc = daux[j];
		  }
		}
	      }
	    }
	    else {
	      value = RMDI;
	      loc = RMDI;
	      Nd = 0;
	    }
	    aux->num = 2;
	    aux->nd = Nd;
	    aux->d[0] = value;
	    aux->d[1] = loc;
	  }
	  break;
	case ODB_AGGR_MIN:
	case ODB_AGGR_MAX:
	  if (Nd > 0) {
	    value = d[0];
	    if (flag == ODB_AGGR_MIN) {
	      for (j=1; j<Nd; j++) if (value > d[j]) value = d[j];
	    }
	    else { /* ODB_AGGR_MAX */
	      for (j=1; j<Nd; j++) if (value < d[j]) value = d[j];
	    }
	  }
	  else {
	    value = RMDI;
	    Nd = 0;
	  }
	  aux->num = 1;
	  aux->nd = Nd;
	  aux->d[0] = value;
	  break;
	case ODB_AGGR_LINREGR_A:
	case ODB_AGGR_LINREGR_B:
	case ODB_AGGR_CORR:
	case ODB_AGGR_COVAR:
	  /* y = A + B * x */
	  aux->num = 5;
	  aux->nd = Nd;
	  if (daux && Nd > 0) {
	    value = 0;
	    for (j=0; j<Nd; j++) value += d[j]; /* x := d[] , sum(x) */
	    aux->d[0] = value;
	    value = 0;
	    for (j=0; j<Nd; j++) value += daux[j]; /* y := daux[] , sum(y)*/
	    aux->d[1] = value;
	    value = 0;
	    for (j=0; j<Nd; j++) value += d[j] * d[j]; /* sum(x^2) */
	    aux->d[2] = value;
	    value = 0;
	    for (j=0; j<Nd; j++) value += daux[j] * daux[j]; /* sum(y^2) */
	    aux->d[3] = value;
	    value = 0;
	    for (j=0; j<Nd; j++) value += d[j] * daux[j]; /* sum(x * y) */
	    aux->d[4] = value;
	  }
	  break;
	}
      }
      if (aux) {
	Aggr_address_fudge afu;
	afu.daddr = 0;
	afu.addr = aux;
#if 0
	fprintf(stderr,"CalcAggr0(%s): aux=0x%x, value=%g\n",get_name_flag(flag),aux,value);
#endif
	value = afu.daddr;
      }
    }
    else if (Nd == 1 && flag == ODB_AGGR_NONE) {
      value = d[0];
    }
    *rc = value;
  }
  DRHOOK_END(0);
}


PRIVATE void
CalcAggr1(const int    *aggr_func_flag,
	  const double  daddr[],
	  const int    *ndaddr, 
	  double       *rc)
{
  DRHOOK_START(CalcAggr1);
  if (aggr_func_flag && daddr && ndaddr && rc) {
    int Ndaddr = *ndaddr;
    uint flag = (uint) *aggr_func_flag;
    double value = RMDI; /* Initialized to missing data indicator */
    if (Ndaddr >= 0 && flag != ODB_AGGR_NONE) {
      int j, jf;

      if ((flag & ODB_AGGRMASK_DISTINCT) == ODB_AGGRMASK_DISTINCT) {
	/* {COUNT|SUM|AVG|STDEV|RMS|DOTP|NORM|VAR}(DISTINCT arg) */
	int ncard = 0;
	int *unique_idx = NULL;
	double *d = NULL;
	int Nd = 0;

	/* Re-construct d[] */
	{
	  for (jf=0; jf<Ndaddr; jf++) {
	    Aggr_aux *aux;
	    Aggr_address_fudge afu;
	    afu.daddr = daddr[jf];
	    aux = afu.addr;
	    if (aux && aux->uniq && aux->nd > 0) {
	      Nd += aux->nd;
	    } /* if (aux) */
	  } /* for (jf=0; jf<Ndaddr; jf++) */

	  if (Nd > 0) {
	    int jd = 0;
	    ALLOC(d, Nd);
	    for (jf=0; jf<Ndaddr; jf++) {
	      Aggr_aux *aux;
	      Aggr_address_fudge afu;
	      afu.daddr = daddr[jf];
	      aux = afu.addr;
	      if (aux && aux->uniq && aux->nd > 0) {
		int nnd = aux->nd;
		for (j=0; j<nnd; j++) d[jd+j] = aux->uniq[j];
		jd += nnd;
	      } /* if (aux) */
	    } /* for (jf=0; jf<Ndaddr; jf++) */
	  }

	  /* Release aux-space */
	  for (jf=0; jf<Ndaddr; jf++) {
	    Aggr_aux *aux;
	    Aggr_address_fudge afu;
	    afu.daddr = daddr[jf];
	    aux = afu.addr;
	    if (aux) {
	      FREE(aux->uniq);
	      FREE(aux);
	    } /* if (aux) */
	  } /* for (jf=0; jf<Ndaddr; jf++) */
	}


	if (Nd > 0) {
	  int bailout = -1; /* bailing out turned off; can be slow */
	  const int ncols = 1;
	  int lda, nrows;
	  lda = nrows = Nd;
	  if (flag != ODB_AGGR_COUNT_DISTINCT) ALLOC(unique_idx, nrows);
	  codb_cardinality_(&ncols, &nrows, &lda,
			    d, &ncard,
			    unique_idx,
			    &nrows,
			    &bailout,
			    codb_hash_set_lock_,
			    codb_hash_unset_lock_);
	}
	else
	  ncard = 0;

	switch (flag) {
	case ODB_AGGR_COUNT_DISTINCT:
	  value = ncard;
	  break;
	case ODB_AGGR_BCOUNT_DISTINCT:
	  {
	    int ntrue = 0;
	    for (j=0; j<ncard; j++) if (d[unique_idx[j]-1] != 0) ntrue++;
	    value = ntrue;
	  }
	  break;
	case ODB_AGGR_RMS_DISTINCT:
	  value = 0;
	  for (j=0; j<ncard; j++) {
	    double dd = d[unique_idx[j]-1];
	    value += dd * dd;
	  }
	  if (ncard > 0) value = (value > 0) ? sqrt(value/ncard) : (double)0;
	  break;
	case ODB_AGGR_AVG_DISTINCT:
	case ODB_AGGR_SUM_DISTINCT:
	case ODB_AGGR_NORM_DISTINCT:
	case ODB_AGGR_DOTP_DISTINCT:
	  value = 0;
	  for (j=0; j<ncard; j++) value += d[unique_idx[j]-1]; /* -1 since unique_idx[] is Fortran-index >= 1 */
	  if (flag == ODB_AGGR_AVG_DISTINCT && ncard > 0) value /= ncard;
	  if (flag == ODB_AGGR_NORM_DISTINCT) value = (value > 0) ? sqrt(value) : (double)0;
	  break;
	case ODB_AGGR_STDEV_DISTINCT:
	case ODB_AGGR_VAR_DISTINCT:
	  {
	    double avg = 0;
	    for (j=0; j<ncard; j++) avg += d[unique_idx[j]-1];
	    if (ncard > 0) avg /= ncard;
	    value = 0;
	    for (j=0; j<ncard; j++) {
	      double dd = d[unique_idx[j]-1] - avg;
	      value += dd * dd;
	    }
	    value = (ncard > 1) ? (value/(ncard-1)) : (double)0;
	    if (flag == ODB_AGGR_STDEV_DISTINCT) value = sqrt(value);
	  }
	  break;
	}
	FREE(unique_idx);
	FREE(d);
      }
      else {
	/* Just {COUNT|SUM|AVG|STDEV|RMS|MIN|MAX|DOTP|NORM|VAR}(arg) */
	int Nd = 0;
	int N[N_AUX];
	double **d;
	double *tmp;

	ALLOCX(d, N_AUX);
	for (j=0; j<N_AUX; j++) {
	  N[j] = 0;
	  d[j] = NULL;
	}

	for (jf=0; jf<Ndaddr; jf++) {
	  Aggr_aux *aux;
	  Aggr_address_fudge afu;
	  afu.daddr = daddr[jf];
	  aux = afu.addr;
	  if (aux) {
	    Nd += aux->nd;
	    for (j=0; j<aux->num; j++) {
	      N[j]++;
	    }
	  } /* if (aux) */
	} /* for (jf=0; jf<Ndaddr; jf++) */

	for (j=0; j<N_AUX; j++) {
	  if (N[j] > 0) {
	    int jd = 0;
	    ALLOC(d[j], N[j]);
	    tmp = d[j];
	    for (jf=0; jf<Ndaddr; jf++) {
	      Aggr_aux *aux;
	      Aggr_address_fudge afu;
	      afu.daddr = daddr[jf];
	      aux = afu.addr;
	      if (aux && aux->num > 0) {
		tmp[jd++] = aux->d[j];
	      }
	    }
	  } /* if (N[j] > 0) */
	} /* for (j=0; j<N_AUX; j++) */

	/* Release aux-space */
	for (jf=0; jf<Ndaddr; jf++) {
	  Aggr_aux *aux;
	  Aggr_address_fudge afu;
	  afu.daddr = daddr[jf];
	  aux = afu.addr;
	  if (aux) {
	    FREE(aux->uniq);
	    FREE(aux);
	  } /* if (aux) */
	} /* for (jf=0; jf<Ndaddr; jf++) */

	switch (flag) {
	case ODB_AGGR_COUNT:
	case ODB_AGGR_BCOUNT:
	  value = Nd;
	  break;
	case ODB_AGGR_RMS:
	case ODB_AGGR_AVG:
	case ODB_AGGR_SUM:
	case ODB_AGGR_DOTP:
	case ODB_AGGR_NORM:
	  value = 0;
	  tmp = d[0];
	  if (N[0] > 0) for (j=0; j<N[0]; j++) value += tmp[j];
	  if (flag == ODB_AGGR_RMS && Nd > 0) value = (value > 0) ? sqrt(value/Nd) : (double)0;
	  if (flag == ODB_AGGR_AVG && Nd > 0) value /= Nd;
	  if (flag == ODB_AGGR_NORM) value = (value > 0) ? sqrt(value) : (double)0;
	  break;
	case ODB_AGGR_STDEV:
	case ODB_AGGR_VAR:
	  if (Nd > 1) {
	    /* Now STDEV = sqrt((sumsqr - sum*sum/Nd)/(Nd-1)) */
	    double sum = 0;    /* i.e. aux->d[0] */
	    double sumsqr = 0; /* i.e. aux->d[1] */
	    tmp = d[0];
	    for (j=0; j<N[0]; j++) sum += tmp[j];
	    tmp = d[1];
	    for (j=0; j<N[1]; j++) sumsqr += tmp[j];
	    value = sumsqr - (sum * (sum/Nd));
	    value = (value > 0) ? (value/(Nd-1)) : (double)0;
	    if (flag == ODB_AGGR_STDEV) value = sqrt(value);
	  }
	  else
	    value = 0;
	  break;
	case ODB_AGGR_MINLOC:
	case ODB_AGGR_MAXLOC:
	  if (Nd > 0) {
	    double loc = d[1][0];
	    tmp = d[0];
	    value = tmp[0];
	    if (flag == ODB_AGGR_MINLOC) {
	      for (j=1; j<N[0]; j++) {
		if (value > tmp[j]) {
		  value = tmp[j];
		  loc = d[1][j];
		}
	      }
	    }
	    else { /* ODB_AGGR_MAXLOC */
	      for (j=1; j<N[0]; j++) {
		if (value < tmp[j]) {
		  value = tmp[j];
		  loc = d[1][j];
		}
	      }
	    }
	    value = loc;
	  }
	  break;
	case ODB_AGGR_MIN:
	case ODB_AGGR_MAX:
	  if (Nd > 0) {
	    tmp = d[0];
	    value = tmp[0];
	    if (flag == ODB_AGGR_MIN) {
	      for (j=1; j<N[0]; j++) if (value > tmp[j]) value = tmp[j];
	    }
	    else { /* ODB_AGGR_MAX */
	      for (j=1; j<N[0]; j++) if (value < tmp[j]) value = tmp[j];
	    }
	  }
	  break;
	case ODB_AGGR_LINREGR_A:
	case ODB_AGGR_LINREGR_B:
	case ODB_AGGR_CORR:
	case ODB_AGGR_COVAR:
	  /* y = A + B * x */
	  if (Nd > 0) {
	    double sxy, sxx, syy;
	    double sumx = 0, sumy = 0, sumx2 = 0, sumy2 = 0, sumxy = 0;
	    double xavg, yavg;
	    tmp = d[0];
	    for (j=0; j<N[0]; j++) sumx += tmp[j];
	    xavg = sumx/Nd;
	    tmp = d[1];
	    for (j=0; j<N[1]; j++) sumy += tmp[j];
	    yavg = sumy/Nd;
	    tmp = d[2];
	    for (j=0; j<N[2]; j++) sumx2 += tmp[j];
	    tmp = d[3];
	    for (j=0; j<N[3]; j++) sumy2 += tmp[j];
	    tmp = d[4];
	    for (j=0; j<N[4]; j++) sumxy += tmp[j];
	    sxy = sumxy - Nd * xavg * yavg; 
	    sxx = sumx2 - Nd * xavg * xavg;
	    syy = sumy2 - Nd * yavg * yavg;
	    if (flag == ODB_AGGR_CORR) {
	      value = (sxy * sxy)/(sxx * syy);
	      value = (value > 0) ? sqrt(value) : 0;
	    }
	    else if (flag == ODB_AGGR_COVAR) {
	      value = sxy/Nd;
	    }
	    else { /* ODB_AGGR_LINREGR_A or ODB_AGGR_LINREGR_B */
	      double b = (sxx != 0) ? sxy/sxx : 1e-30;
	      double a = yavg - b * xavg;
	      value = (flag == ODB_AGGR_LINREGR_B) ? b : a;
	    }
	  }
	  break;
	}

	for (j=0; j<N_AUX; j++) {
	  FREE(d[j]);
	}
	FREEX(d);
      }
    }
    else if (Ndaddr == 1 && flag == ODB_AGGR_NONE) {
      value = daddr[0];
    }
    *rc = value;
  }
  DRHOOK_END(0);
}


PRIVATE void
CalcAggrAll(const int    *aggr_func_flag,
	    const double  d[],
	    const double  daux[],
	    const int    *nd, 
	    double        rc[])
{
  DRHOOK_START(CalcAggrAll);
  if (aggr_func_flag && d && nd && rc) {
    int Nd = *nd;
    uint flag = (uint) *aggr_func_flag;
    double value = RMDI; /* Initialized to missing data indicator */
    double value_aux =  RMDI;
    if (Nd >= 0 && flag != ODB_AGGR_NONE) {
      int j;
      if ((flag & ODB_AGGRMASK_DISTINCT) == ODB_AGGRMASK_DISTINCT) {
	/* {COUNT|SUM|AVG|STDEV|RMS|DOTP|NORM|VAR}(DISTINCT arg) */
	int ncard = 0;
	int *unique_idx = NULL;

	if (Nd > 0) {
	  int bailout = -1; /* bailing out turned off; can be slow */
	  const int ncols = 1;
	  int lda, nrows;
	  lda = nrows = Nd;
	  if (flag != ODB_AGGR_COUNT_DISTINCT) ALLOC(unique_idx, nrows);
	  codb_cardinality_(&ncols, &nrows, &lda,
			    d, &ncard,
			    unique_idx,
			    &nrows,
			    &bailout,
			    codb_hash_set_lock_,
			    codb_hash_unset_lock_);
	}
	else
	  ncard = 0;

	switch (flag) {
	case ODB_AGGR_COUNT_DISTINCT:
	  value = ncard;
	  break;
	case ODB_AGGR_BCOUNT_DISTINCT:
	  {
	    int ntrue = 0;
	    for (j=0; j<ncard; j++) if (d[unique_idx[j]-1] != 0) ntrue++;
	    value = ntrue;
	  }
	  break;
	case ODB_AGGR_RMS_DISTINCT:
	  value = 0;
	  for (j=0; j<ncard; j++) {
	    double dd = d[unique_idx[j]-1];
	    value += dd * dd;
	  }
	  if (ncard > 0) value = (value > 0) ? sqrt(value/ncard) : (double)0;
	  break;
	case ODB_AGGR_AVG_DISTINCT:
	case ODB_AGGR_SUM_DISTINCT:
	case ODB_AGGR_NORM_DISTINCT:
	case ODB_AGGR_DOTP_DISTINCT:
	  value = 0;
	  for (j=0; j<ncard; j++) value += d[unique_idx[j]-1]; /* -1 since unique_idx[] is Fortran-index >= 1 */
	  if (flag == ODB_AGGR_AVG_DISTINCT && ncard > 0) value /= ncard;
	  if (flag == ODB_AGGR_NORM_DISTINCT) value = (value > 0) ? sqrt(value) : (double)0;
	  break;
	case ODB_AGGR_STDEV_DISTINCT:
	case ODB_AGGR_VAR_DISTINCT:
	  {
	    double avg = 0;
	    for (j=0; j<ncard; j++) avg += d[unique_idx[j]-1];
	    if (ncard > 0) avg /= ncard;
	    value = 0;
	    for (j=0; j<ncard; j++) {
	      double dd = d[unique_idx[j]-1] - avg;
	      value += dd * dd;
	    }
	    value = (ncard > 1) ? (value/(ncard-1)) : (double)0;
	    if (flag == ODB_AGGR_STDEV_DISTINCT) value = sqrt(value);
	  }
	  break;
	}
	FREE(unique_idx);
      }
      else {
	/* Just {COUNT|SUM|AVG|STDEV|RMS|MIN|MAX|DOTP|NORM|VAR}(arg) */
	switch (flag) {
	case ODB_AGGR_COUNT:
	  value = Nd;
	  break;
	case ODB_AGGR_BCOUNT:
	  {
	    int ntrue = 0;
	    for (j=0; j<Nd; j++) if (d[j] != 0) ntrue++;
	    value = ntrue;
	  }
	  break;
	case ODB_AGGR_RMS:
	  value = 0;
	  for (j=0; j<Nd; j++) value += d[j] * d[j];
	  if (Nd > 0) value = (value > 0) ? sqrt(value/Nd) : (double)0;
	  break;
	case ODB_AGGR_AVG:
	case ODB_AGGR_SUM:
	case ODB_AGGR_DOTP:
	case ODB_AGGR_NORM:
	  value = 0;
	  for (j=0; j<Nd; j++) value += d[j];
	  if (flag == ODB_AGGR_AVG && Nd > 0) value /= Nd;
	  if (flag == ODB_AGGR_NORM) value = (value > 0) ? sqrt(value) : (double)0;
	  break;
	case ODB_AGGR_STDEV:
	case ODB_AGGR_VAR:
	  {
	    double avg = 0;
	    for (j=0; j<Nd; j++) avg += d[j];
	    if (Nd > 0) avg /= Nd;
	    value = 0;
	    for (j=0; j<Nd; j++) {
	      double dd = d[j] - avg;
	      value += dd * dd;
	    }
	    value = (Nd > 1) ? (value/(Nd-1)) : (double)0;
	    if (flag == ODB_AGGR_STDEV) value = sqrt(value);
	  }
	  break;
	case ODB_AGGR_MINLOC:
	  if (daux && Nd > 0) {
	    value_aux = d[0];
	    value = daux[0];
	    for (j=1; j<Nd; j++) {
	      if (value_aux > d[j]) {
		value_aux = d[j];
		value = daux[j];
	      }
	    }
	  }
	  break;
	case ODB_AGGR_MAXLOC:
	  if (daux && Nd > 0) {
	    value_aux = d[0];
	    value = daux[0];
	    for (j=1; j<Nd; j++) {
	      if (value_aux < d[j]) {
		value_aux = d[j];
		value = daux[j];
	      }
	    }
	  }
	  break;
	case ODB_AGGR_MIN:
	  if (Nd > 0) {
	    value = d[0];
	    for (j=1; j<Nd; j++) if (value > d[j]) value = d[j];
	  }
	  break;
	case ODB_AGGR_MAX:
	  if (Nd > 0) {
	    value = d[0];
	    for (j=1; j<Nd; j++) if (value < d[j]) value = d[j];
	  }
	  break;
	case ODB_AGGR_LINREGR_A:
	case ODB_AGGR_LINREGR_B:
	case ODB_AGGR_CORR:
	case ODB_AGGR_COVAR:
	  /* y = A + B * x */
	  if (daux && Nd > 0) {
	    double xavg = 0, yavg = 0; /* x := d[], y := daux[] */
	    double top = 0, bot = 0;
	    for (j=0; j<Nd; j++) {
	      xavg += d[j];
	      yavg += daux[j];
	    }
	    xavg /= Nd;
	    yavg /= Nd;
	    for (j=0; j<Nd; j++) {
	      double dd = d[j] - xavg;
	      top += (dd - xavg) * (daux[j] - yavg);
	      bot += dd * dd;
	    }
	    if (bot == 0) bot = 1e-30;
	    switch (flag) {
	    case ODB_AGGR_LINREGR_A:
	      value_aux = top/bot; /* B */
	      value = yavg - value_aux * xavg; /* A */
	      break;
	    case ODB_AGGR_LINREGR_B:
	      value = top/bot; /* B */
	      value_aux = yavg - value * xavg; /* A */
	      break;
	    case ODB_AGGR_CORR:
	      {
		double sumx2 = 0, sumy2 = 0;
		double sumxy = 0;
		double sxy, sxx, syy;
		for (j=0; j<Nd; j++) {
		  sumxy += d[j] * daux[j];
		  sumx2 += d[j] * d[j];
		  sumy2 += daux[j] * daux[j];
		}
		sxy = sumxy - Nd * xavg * yavg;
		sxx = sumx2 - Nd * xavg * xavg;
		syy = sumy2 - Nd * yavg * yavg;
		value = (sxy * sxy)/(sxx * syy);
		value_aux = value;
		value = (value > 0) ? sqrt(value) : 0;
	      }
	      break;
	    case ODB_AGGR_COVAR:
	      {
		double sumxy = 0;
		double sxy;
		for (j=0; j<Nd; j++) {
		  sumxy += d[j] * daux[j];
		}
		sxy = sumxy - Nd * xavg * yavg;
		value_aux = sxy;
		value = sxy / Nd;
	      }
	      break;
	    }
	  }
	  break;
	}
      }
    }
    else if (Nd == 1 && flag == ODB_AGGR_NONE) {
      value = d[0];
    }
    rc[0] = value;
    if (daux) rc[1] = value_aux;
  }
  DRHOOK_END(0);
}


PUBLIC void
codb_calc_aggr_(const int    *phase_id,
		const int    *aggr_func_flag,
		int          *nrc,
		double        rc[],
		const int    *nd, 
		const double  d[],
		const double  daux[])
{
  DRHOOK_START(codb_calc_aggr_);
  if (phase_id && aggr_func_flag && d && nd && nrc && rc) {
    int Phase_id = *phase_id;
    int Nrc = *nrc;
    /* Note: Aggregate functions 
       "covar", "corr", "linregr_a", "linregr_b", "autocovar", "autocorr"
       are expected to have Nrc == 2 && daux[] specified */

    if (Phase_id == 0) {
      /* This means: pf->tmp has NOT yet been created i.e. using values from database */
      CalcAggr0(aggr_func_flag, d, (Nrc==2 && daux) ? daux : NULL, nd, rc);
    }
    else if (Phase_id == 1) {
      /* This means: pf->tmp is available; accumulate results */
      /* daux[] is irrelevant */
      CalcAggr1(aggr_func_flag, d, nd, rc);
    }
    else { /* Process all in one go: Supposed to be called at least, when ODBMP_nproc > 1 */
      CalcAggrAll(aggr_func_flag, d, (Nrc==2 && daux) ? daux : NULL, nd, rc);
    }
  }
  DRHOOK_END(0);
}
