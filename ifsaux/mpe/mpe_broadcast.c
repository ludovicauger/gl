
/* Calling Sequence:

     subroutine mpe_broadcast(kbuf,kcount,ktype,kroot,ktag,kcomm,
     s ksync,kblock,
     s kerror)

c        Explicit arguments :
c        --------------------
c
c        kbuf    - message buffer
c        input arguments:
c        kcount  - length of message buffer (in items)
c        ktype   - type of data
c        kroot   - process id of the broadcaster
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

PUBLIC void mpe_broadcast_(
                      ADDRP kbuf,
                      int *kcount,
                      int *ktype,
                      PROC *kroot,
                      int *ktag,
                      int *comm,
                      int *ksync,
                      int *kblock,
                      int *kerror
                     ) 
        BEGIN

        int handle;
        int size;
        PROC from;
        int tag;
        int i;
        size_t rsize;

#ifdef TRACE
        if(_MPE_trace) mpe_writelog(MPEBCASTSTART,0,0,0,0);
#endif

        size = _MPE_sizeof[*ktype] * (*kcount) ;
        if((int) *kroot == _MPE_me)
          BEGIN
          for(i=0;i < _MPE_nbr;i++)
            BEGIN
            if(i != (int) *kroot -1)
              BEGIN
              handle = (int)VPP_Send( (PROC) i,*ktag,kbuf,size);
              if(handle != CALL_FAILED)
                BEGIN
                *kerror = VPP_SendDone ((TMSG *)handle);
#ifdef TRACE
                if(_MPE_trace) mpe_writelog(MPEBCASTSEND,0,i,*ktag,size);
#endif
                END
              else
                *kerror=CALL_FAILED;
              END
            END
          END
        else
          BEGIN
             handle = (int)VPP_Recv(*kroot-1,*ktag,kbuf,(size_t) size);
             if(handle != CALL_FAILED)
               BEGIN
               *kerror = VPP_RecvDone ((TMSG *)handle,&from,&tag,
                                      &rsize);
#ifdef TRACE
               if(_MPE_trace) mpe_writelog(MPEBCASTSEND,0,&from,&tag,&rsize);
#endif
               END
             else
               *kerror=CALL_FAILED;
           END
#ifdef TRACE
       if(_MPE_trace) mpe_writelog(MPEBCASTEND,0,0,0,0);
#endif
       return;
       END
