#include "odb.h"

typedef struct List {
  int vhandle;
  int replicate_PE;
  int npes;
  int selected;
  struct List *next;
} List_t;

XPRIVATE List_t *start = NULL;
XPRIVATE List_t *current = NULL;

PRIVATE List_t *
NewList() 
{
  List_t *p;
  ALLOC(p,1);
  p->vhandle = -1;
  p->replicate_PE = INT_MAX;
  p->npes = -1;
  p->selected = 0;
  p->next = NULL;
  if (!start) {
    start = p;
  }
  else {
    current->next = p;
  }
  current = p;
  return p;
}


void 
codb_save_peinfo_(const int *vhandle,
		  const int *replicate_PE, 
		  const int *npes)
{
  FILE *do_trace = ODB_trace_fp();
  List_t *found = NULL;

  if (!start) {
    start = NewList();
    found = start;
  }
  else {
    List_t *p;
    for (p = start; p != NULL; p = p->next) {
      if (p->vhandle == *vhandle) {
	found = p;
	break;
      }
    } /* for ... */
    if (!found) found = NewList();
  }
  
  if (found) {
    found->vhandle = *vhandle;
    found->replicate_PE = *replicate_PE;
    found->npes = *npes;
    found->selected = 1;
  }

  if (do_trace) {
    ODB_Trace TracE;
    TracE.handle = -1;
    TracE.msglen = 256;
    TracE.msg = NULL;
    ALLOC(TracE.msg, TracE.msglen);
    TracE.numargs = 0; 
    TracE.mode = -1;
    sprintf(TracE.msg,
	    "save_peinfo: vhandle=%d, found=0x%x, repl_PE=%d, npes=%d",
	    *vhandle, found, *replicate_PE, *npes);
    codb_trace_(&TracE.handle, &TracE.mode,
		TracE.msg, TracE.args, 
		&TracE.numargs, TracE.msglen);
    FREE(TracE.msg);
  } /* if (do_trace) */
}


void 
codb_restore_peinfo_(const int *vhandle,
		     int *replicate_PE, 
		     int *npes)
{
  FILE *do_trace = ODB_trace_fp();
  List_t *found = NULL;
  List_t *p;
  for (p = start; p != NULL; p = p->next) {
    if (p->selected && p->vhandle == *vhandle) {
      found = p;
      break;
    }
  } /* for ... */
  if (found) {
    *replicate_PE = found->replicate_PE;
    *npes = found->npes;
    found->selected = 0;
  }
  else {
    *replicate_PE = 0;
    *npes = 0;
  }

  if (do_trace) {
    ODB_Trace TracE;
    TracE.handle = -1;
    TracE.msglen = 256;
    TracE.msg = NULL;
    ALLOC(TracE.msg, TracE.msglen);
    TracE.numargs = 0; 
    TracE.mode = -1;
    sprintf(TracE.msg,
	    "restore_peinfo: vhandle=%d, found=0x%x, repl_PE=%d, npes=%d",
	    *vhandle, found, *replicate_PE, *npes);
    codb_trace_(&TracE.handle, &TracE.mode,
		TracE.msg, TracE.args, 
		&TracE.numargs, TracE.msglen);
    FREE(TracE.msg);
  } /* if (do_trace) */
}
