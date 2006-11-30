
/* ds.c */

#include "odb.h"

DefineDS(void);

PUBLIC int
Read_DS(void *Pvar,
	int Handle, int PoolNo, int Nrows, int Byteswap, int IO_method,
	const char *Dbase, int fp_idx, const char *filename,
	uint datatype)
{
  int Nbytes = 0;
  uint N[2];
  DeclareDS(void, *Var);
  int packing_method;
  int savelist;

  Var = Pvar;
  packing_method = Var->pmethod_from_datatype; /* Remember the preset value */
  Var->pmethod = (ODB_packing(NULL) == 0) ? 0 : ODB_packing(&packing_method);
  savelist = Var->savelist; /* Remember the preset value */
  FREE_alldata(*Var);
  Var->savelist = savelist; /* Restore the preset value */

  if (Nrows > 0) { /* Read nothing unless Nrows > 0 */
    uint dt;
    const int two = 2;
    Nbytes += newio_Read32(&fp_idx, filename, "No of bytes & Pmethod",
                           Var->name, Handle, PoolNo,
			   N, sizeof(*N), two);
    if (Byteswap) swap4bytes_(N, &two);
    dt = EXTRACT_DATATYPE(N[1]);
    /* if (dt > 0) datatype = dt; */
    N[1] = EXTRACT_PMETHOD(N[1]);
  }
  else { /* No data */
    N[0] = 0; 
    N[1] = Var->pmethod_from_datatype;
  }

  Var->datatype = datatype;

  if (Var->savelist == 0) {
    Var->saved_data_N[0] = N[0];
    Var->saved_data_N[1] = N[1];
  }

  if (N[0] > 0 && N[1] > 0) { /* Packed data, that is greater than zero-length */
    int nw = N[0]/sizeof(*Var->pd);
    ALLOC(Var->pd, nw);
    Var->pdlen = nw;
    Nbytes += newio_Read32(&fp_idx, filename, "Packed data",
                           Var->name, Handle, PoolNo,
			   Var->pd, sizeof(*Var->pd), Var->pdlen);
    if (Var->savelist == 0) {
      /* Create a backup for ODB_SAVELIST-purposes (keep packed; retain byte swapping in packed data) */
      char *bck;
      int bcklen = sizeof(*Var->pd) * Var->pdlen;
      ALLOC(bck,bcklen);
      memcpy(bck, Var->pd, bcklen);
      if (Var->saved_data) FREE(Var->saved_data);
      Var->saved_data = bck;
      Var->saved_data_nbytes = bcklen;
    }
    Var->is_packed = 1;
  }
  else { /* Data is in unpacked form */
    int nw = N[0]/Var->elemsize;
    ALLOC3(Var->d, nw, Var->elemsize);
    Var->nalloc = Var->dlen = nw;
    Nbytes += newio_Read32(&fp_idx, filename, "Unpacked data",
                           Var->name, Handle, PoolNo,
			   Var->d, Var->elemsize, Var->dlen);
    if (Byteswap) {
      swapANYbytes(Var->d, Var->elemsize, Var->dlen,
                   Var->datatype, Var->type, Var->name);
    }
    if (Var->savelist == 0) {
      /* Create a backup for ODB_SAVELIST-purposes (keep unpacked & *with* byte swapping)*/
      char *bck;
      int bcklen = Var->elemsize * Var->dlen;
      ALLOC(bck,bcklen);
      memcpy(bck, Var->d, bcklen); /* now byte swapped (if applicable) */
      if (Var->saved_data) FREE(Var->saved_data);
      Var->saved_data = bck;
      Var->saved_data_nbytes = bcklen;
    }
    Var->is_packed = 0;
  }

  return Nbytes;
}

PUBLIC int
Write_DS(void *Pvar,
	 int Handle, int PoolNo, int Nrows, int Byteswap, int IO_method,
	 const char *Dbase, int fp_idx, const char *filename,
	 uint datatype,
	 Packed_DS *(*DoPackDS)(void *))
{
  int Nbytes = 0;

  if (Nrows > 0) { /* Write nothing unless Nrows > 0 */
    Packed_DS *Packed = NULL;
    int pmethod = 0;
    uint N[2];
    DeclareDS(void, *Var);
    int packing_method;
    
    Var = Pvar;
    packing_method = Var->pmethod_from_datatype; /* Remember the preset value */
    
    Var->pmethod = (ODB_packing(NULL) == 0) ? 0 : ODB_packing(&packing_method);
    /* Packed = PackDS(P, Dbase, Type, Var); */
    Packed = ( (IO_method == 5 && !Var->d && !Var->pd) ?
	       Var->d = DCA_fetch(Handle, Dbase, Var->table, Var->name, PoolNo, 1,
				  NULL, 0, &Var->dlen, NULL) : 0,
	       DoPackDS(Var) );
    FREE(Packed);

    if (Var->savelist == 0) {
      N[0] = Var->saved_data_N[0];
      N[1] = Var->saved_data_N[1];
    }
    else {
      N[0] = (Var->is_packed) ? BYTESIZE(Var->pd) : BYTESIZE2(Var->d,Var->elemsize);
      N[1] = (Var->is_packed) ? Var->pmethod : 0;
      pmethod = N[1];
      Var->datatype = datatype;
      N[1] |= (datatype << 8);
    }

    /*
    fprintf(stderr,
	    "Write_DS(%s@%s): PoolNo=%d, savelist=%d, N[0:1]=(%d:%d)\n",
	    Var->name, Var->table, PoolNo, Var->savelist, N[0], N[1]);
    */
    
    Nbytes += newio_Write32(&fp_idx, filename, "No of bytes & Pmethod",
			    Var->name, Handle, PoolNo,
			    N, sizeof(*N), 2);

    if (Var->savelist == 0) {
      Nbytes += newio_Write32(&fp_idx, filename, "Data from savelist-backup",
			      Var->name, Handle, PoolNo,
			      Var->saved_data, 1, Var->saved_data_nbytes);
    }
    else {
      if (pmethod > 0) {
	Nbytes += newio_Write32(&fp_idx, filename, "Packed data",
				Var->name, Handle, PoolNo,
				Var->pd, sizeof(*Var->pd), Var->pdlen);
      }
      else {
	Nbytes += newio_Write32(&fp_idx, filename, "Unpacked data",
				Var->name, Handle, PoolNo,
				Var->d, Var->elemsize, Var->dlen);
      }
    }
  }

  return Nbytes;
}
