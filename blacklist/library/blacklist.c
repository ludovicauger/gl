
/* blacklist.c */

#include <stdio.h>
#include <string.h>

#ifdef NO_UNDERSCORE
#define blacklist_ blacklist
#endif

#ifdef CRAY
#define blacklist_ BLACKLIST
#endif

#define FORTRAN_CALL

#define FEEDBACK_TEST(s) strstr(BL_feedback_vars,(s)) ? 1 : 0;

void 
BL_feedback_func(int KFEEDBACK[], int KFEEDBACK_SIZE,
		 int BL_last_reason, int BL_last_lineno,
		 const int NAME_INDEX[], int NAME_INDEX_LEN,
		 const char BL_feedback_vars[])
{
  if (BL_last_reason > 0 && KFEEDBACK_SIZE >= 0) {
    int i;

    KFEEDBACK[0] = BL_last_lineno;
    for (i=0; i<NAME_INDEX_LEN; i++) {
      if (NAME_INDEX[i]+1 < KFEEDBACK_SIZE) { /* Avoid the array bound overflow */
	extern const char *get_symbol_name2(int i);
	const char *p = get_symbol_name2(i);  /* A "/symbol_name/" */
	KFEEDBACK[NAME_INDEX[i]+1] = FEEDBACK_TEST(p);
      }
    }
  }
}


FORTRAN_CALL void 
blacklist_(
           int *KATEGORY, int *KPRINT,
	   int *KTEST_MDI,
           int *KCMBLI, double *ZCMCCC,
           int KFEEDBACK[], int *KFEEDBACK_SIZE,
           int NAME_INDEX[], int *NAME_INDEX_LEN,
           double ZDATA[], int *KDATA)
{
  int  BL_retcode;
  int BL_last_lineno;
  char BL_feedback_vars[512];
  int  i, nf;
  unsigned char ENABLE_printing   = (*KPRINT    > 0) ? 1 : 0;
  unsigned char ENABLE_mditesting = (*KTEST_MDI > 0) ? 1 : 0;

  void (*func)(int   *LR          /* last_reason */,
	       double *LS          /* last_seriousness */,
	       char    FBV[]       /* BL_feedback_vars[] */,
	       int   *LL          /* last_lineno */,
	       unsigned char ENABLE_printing,
	       unsigned char ENABLE_mditesting,
	       const int NAME_INDEX[], int NAME_INDEX_LEN,
	       const double ZDATA[], int KDATA,
	       int *retcode) = NULL;

  extern void (*ptr_C_blacklist_header)(int   *LR          /* last_reason */,
					double *LS          /* last_seriousness */,
					char    FBV[]       /* BL_feedback_vars[] */,
					int   *LL          /* last_lineno */,
					unsigned char ENABLE_printing,
					unsigned char ENABLE_mditesting,
					const int NAME_INDEX[], int NAME_INDEX_LEN,
					const double ZDATA[], int KDATA,
					int *retcode);
  
  extern void (*ptr_C_blacklist_body_entry)(int   *LR          /* last_reason */,
					    double *LS          /* last_seriousness */,
					    char    FBV[]       /* BL_feedback_vars[] */,
					    int   *LL          /* last_lineno */,
					    unsigned char ENABLE_printing,
					    unsigned char ENABLE_mditesting,
					    const int NAME_INDEX[], int NAME_INDEX_LEN,
					    const double ZDATA[], int KDATA,
					    int *retcode);

  nf = *KFEEDBACK_SIZE; 
  for (i=0; i<nf; i++) KFEEDBACK[i] = 0;

  *KCMBLI = 0; /* Reason */
  *ZCMCCC = 0; /* Seriousness */

  func = (*KATEGORY == 1) ?  ptr_C_blacklist_header : ptr_C_blacklist_body_entry;

  func(KCMBLI,
       ZCMCCC,
       BL_feedback_vars,
       &BL_last_lineno,
       ENABLE_printing,
       ENABLE_mditesting,
       NAME_INDEX, *NAME_INDEX_LEN,
       ZDATA, *KDATA,
       &BL_retcode);

  if (BL_retcode != 0) {
    BL_feedback_func(KFEEDBACK, *KFEEDBACK_SIZE,
		     *KCMBLI, BL_last_lineno,
		     NAME_INDEX, *NAME_INDEX_LEN,
		     BL_feedback_vars);
  }
}



