
/* Calling Sequence:

       call mpe_send(kbuf,kcount,ktype,kdest,ktag,kcomm,
     s ksync,kblock,
     s kerror)

c        Explicit arguments :
c        --------------------
c
c        kbuf    - message buffer
c        input arguments:
c        kcount  - length of message buffer (in items)
c        ktype   - type of data
c        kdest   - process id of receiver
c        ktag    - message tag
c        kcomm   - communicator (mpi only)
c        ksync   - ksync=0->asynchronous,ksync=1->synchronous
c        kblock  - kblock=0->blocking,kblock=1->non-blocking
c        output arguments:
c        kerror  - error code
c

*/

#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#ifdef TRACE
#include "./include/mpetrace.h"
#endif

PUBLIC void mpe_send_(
                      ADDRP kbuf,
                      int *kcount,
                      int *ktype,
                      PROC *kdest,
                      int *ktag,
                      int *comm,
                      int *ksync,
                      int *kblock,
                      int *kerror
                     ) 
    BEGIN

        int handle;
        int size;
#ifdef TRACE
        double starttime;
        if(_MPE_trace) gettod_(&starttime);
#endif

        size = _MPE_sizeof[*ktype] * (*kcount) ;

        handle = (int)VPP_Send(*kdest-1,*ktag,kbuf,size);
        if(handle != CALL_FAILED)
            *kerror = VPP_SendDone ((TMSG *)handle);
        else
            *kerror=CALL_FAILED;

#ifdef TRACE
        if(_MPE_trace) mpe_writelog(MPESEND,starttime,*kdest-1,*ktag,size);
#endif

        return;

    END
