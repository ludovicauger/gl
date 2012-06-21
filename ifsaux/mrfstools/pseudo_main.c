/*

   mrfscopy: mrfs2disk or disk2mrfs

   Copies a file from the memory resident file system of a PE
   to the disk (mrfs2disk), or vice versa (disk2mrfs)

   Author:   Sami Saarinen, ECMWF, 12/12/1997

   Revised:  Sami Saarinen, ECMWF,  5/ 4/1998 : -D and -n flags added.
             Sami Saarinen, ECMWF, 13/ 8/1998 : MBOX_DIV via getenv()

 */

#define MAINPROG   
#include "hdr.h"

#define USAGE \
  "Usage: %s\n" ## \
  "       [-v for verbose output]\n" ## \
  "       [-r readsize] [-w writesize]\n" ## \
  "       [-p prealloc] [-e extent]\n" ## \
  "       [-L for I/O in lock steps]\n" ## \
  "       [-D directive_file] [-n virtual_no_of_PEs]\n" ## \
  "        -i input_file -o output_file\n"

static char *program = NULL;
static char *input_file = NULL;
static char *output_file = NULL;

/* Distribute arguments (originated either from the cmdline or directive file) */

#define NUMARGS 10

static void
dist_args(int *argc) 
{
  int rc;
  int params[NUMARGS];
  int len, type, tag;
  int root = 1;
  int comm = 0, sync = 0, block = 0;

  if (myproc == 1) {
    params[0] = *argc;
    params[1] = strlen(input_file);
    params[2] = strlen(output_file);
    params[3] = readsize;
    params[4] = writesize;
    params[5] = prealloc;
    params[6] = extent;
    params[7] = MAX(vnproc, nproc);
    params[8] = lockstep;
    params[9] = verbose;
  }

  len = NUMARGS;
  type = 1;
  tag = 10;

  MPE_BROADCAST(params, &len, &type, &root, &tag,
		&comm, &sync, &block,
		&rc);

  if (myproc > 1) {
    *argc = params[0];
    ALLOC(input_file, params[1] + 1);
    ALLOC(output_file, params[2] + 1);
    readsize = params[3];
    writesize = params[4];
    prealloc = params[5];
    extent = params[6];
    vnproc = params[7];
    lockstep = params[8];
    verbose = params[9];
  }

  if (*argc == -1) return;

  len = params[1] + 1;
  type = 0;
  tag = 11;

  MPE_BROADCAST(input_file,
		&len, &type, &root, &tag,
		&comm, &sync, &block,
		&rc);

  len = params[2] + 1;
  type = 0;
  tag = 12;

  MPE_BROADCAST(output_file,
		&len, &type, &root, &tag,
		&comm, &sync, &block,
		&rc);

}


/* Initialize virtual PE handling */

static void
virtual_PEs()
{
  int pe, k;

  if (myrrpe) FREE(myrrpe);

  nrrpes = 0;
  for (pe=1; pe<=vnproc; pe++) {
    if (PHYSPROC(pe) == myproc) nrrpes++;
  }

  ALLOC(myrrpe, nrrpes);

  k = 0;
  for (pe=1; pe<=vnproc; pe++) {
    if (PHYSPROC(pe) == myproc) myrrpe[k++] = pe;
  }
}


void
pseudo_main_(int *argc, 
	     char *argv0, char *argv1, char *argv2,
	     int *Readsize, int *Writesize,
	     int *Prealloc, int *Extent, int *Vnproc,
	     int *Lockstep,
	     int *Verbose,
	     /* Hidden arguments */
	     int len_argv0, int len_argv1, int len_argv2)
{
  char *p;
  int debug = 0;
  unsigned char mr2dsk = 0;
  int rc = 0;
  int msg = 0;
  int msglen = 1;
  int msgtype = 1;
  int root = 1;

  nproc = MPE_NPROC();
  myproc = MPE_MYRANK();

  /* MPE_BARRIER(&rc); */
  {
    int msg = 0;
    int msglen = 1;
    int msgtype = 1;
    int root = 1;
    int comm = 0;
    int sync = 0;
    int block = 0;
    int tag = 1998;
    int recv_len, recv_from, recv_tag;

    if (myproc == 1) {
      BCAST(&msg, msglen, msgtype, root);
    }
    else {
      RECV(&msg, msglen, msgtype, root);
    }
  }

  program = argv0;
  p = strrchr(program,'/');
  if (p) program = p + 1;

  if (myproc == 1 && *argc != 3 && *argc != -1) {
    fprintf(stderr, USAGE, program);
    MPEI_ABORT(NULL,0);
  }

  input_file = argv1;
  output_file = argv2;

  if (myproc == 1) {
    readsize  = *Readsize;
    writesize = *Writesize;
    prealloc  = *Prealloc;
    extent    = *Extent;
    vnproc    = *Vnproc;
    lockstep  = *Lockstep;
    verbose   = *Verbose;
  }

  dist_args(argc);

  if (*argc == -1) return;

  virtual_PEs();

  p = getenv("MBOX_DIV");
  if (p) MBOX_DIV = atoi(p);
  if (MBOX_DIV < 2) MBOX_DIV = 2;

  p = getenv("VPP_MBX_SIZE");
  if (p) mailbox_size = atoi(p)/MBOX_DIV;

  if (myproc == 1 && verbose) {
    printf("%d: program='%s'\n",myproc,program);
    printf("%d: input_file='%s'\n",myproc,input_file);
    printf("%d: output_file='%s'\n",myproc,output_file);
    printf("%d: readsize=%d, writesize=%d\n",myproc,readsize,writesize);
    printf("%d: prealloc=%d, extent=%d, vnproc=%d\n",myproc,prealloc,extent,vnproc);
    printf("%d: lockstep=%d\n",myproc,lockstep);
    printf("%d: mailbox_size to be used=%d, MBOX_DIV=%d\n",myproc,mailbox_size,MBOX_DIV);
  }

  mr2dsk = (strcmp(program,"mrfs2disk") == 0) ? 1 : 0;

  if (mr2dsk) {
    /* Memory resident to disk with possible concatenation */
    rc = mrfs2disk(input_file, output_file);
  }
  else {
    /* Memory resident to disk with possible file scatter */
    rc = disk2mrfs(input_file, output_file);
  }
}


