/* Calling Sequence:
 
      call mpe_probe(ksource,ktag,kcomm,ldwait,
     s ldflag,kerror)
 
 
c        Explicit arguments :
c        --------------------
c
c        Input arguments:
c        ksource - originator of message (negative if any source)
c        ktag    - message tag (negative if any tag)
c        kcomm   - communicator (mpi only)
c        ldwait  - .true. -> wait for message to arrive
c        Output arguments:
c        ldflag   - .true. -> message has arrived
C        kerror   - error status
 
*/
 
#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#ifdef TRACE
#include "./include/mpetrace.h"
#endif
 
PUBLIC void mpe_probe_(
                      PROC *ksource,
                      int *ktag,
                      int *kcomm,
                      int *ldwait,
                      int *ldflag,
                      int *kerror
                     )
    BEGIN
 
        int handle;
        int size;
        int source,tag;
        int msource,mtag;
 
        source = *ksource;

        if(source > 0) source = *ksource - 1;
 
        tag = *ktag;

        if(tag < 0) tag = -1;
 
        handle = VPP_Probe (*ldwait,source,tag);

        switch(handle)

           BEGIN
  
           case TRUE  : *ldflag = TRUE  ; *kerror = 0           ; break;
           case FALSE : *ldflag = FALSE ; *kerror = 0           ; break;
           default    : *ldflag = FALSE ; *kerror = CALL_FAILED ; break; 
           
           END

        return;
 
    END
