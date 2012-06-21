#include "odb.h"
#include "pcma_extern.h"

const uint Magic = ODB_;

typedef struct {
  void (*open_func)(int *unit,
		    const char *filename,
		    const char *mode,
		    int *retcode,
		    /* Hidden arguments to Fortran-program */
		    int len_filename,
		    int len_mode);

  void (*close_func)(int *unit,
		     int *retcode);

  void (*read_func)(int *unit,
		    unsigned char pbuf[],
		    const int *kbufsize,
		    int *retcode);

  void (*write_func)(int *unit,
		     const unsigned char pbuf[],
		     const int *kbufsize,
		     int *retcode);
} YesH;

int
ctable_chop_(char *filename,
	     int len_file)
{
  uint Ninfo[INFOLEN];
  int Ncols;
  int fp_in;
  int j, rc;
  int Nbytes_in  = 0;
  YesH *P;

  ALLOC(P,1);
  P->open_func  = cma_open_;
  P->close_func = cma_close_;
  P->read_func  = cma_readb_;
  P->write_func = cma_writeb_;

  cma_open_(&fp_in, filename, "r", &rc, strlen(filename), 1);

  Call_Read_Raw(fp_in, filename, Nbytes_in, Ninfo, INFOLEN);

  Ncols = Ninfo[2];

  for (j=1; j<=Ncols; j++) {
    int Nbytes_out = 0;
    int fp_out;
    int N[2];
    int *nbytes = &N[0];
    int *pmethod = &N[1];
    char chopfile[256];
    unsigned char *data = NULL;

    Call_Read_Raw(fp_in, filename, Nbytes_in, N, 2);

    sprintf(chopfile,"%d.chop%s", j, (*pmethod) ? ".pk" : "\0");
    fprintf(stderr, "%s: nbytes = %d, pmethod = %d\n",
	    chopfile,*nbytes,*pmethod);

    ALLOC(data, *nbytes);
    Call_Read_Raw(fp_in, filename, Nbytes_in, data, *nbytes);

    cma_open_(&fp_out, chopfile, "w", &rc, strlen(chopfile), 1);
    Call_Write_Raw(fp_out, chopfile, Nbytes_out, data, *nbytes);
    cma_close_(&fp_out, &rc);

    FREE(data);
  }

  cma_close_(&fp_in, &rc);

  return 0;
}
