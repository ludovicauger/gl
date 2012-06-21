
/* Calling Sequence:

      call mpe_recv(kbuf,kcount,ktype,ksource,ktag,kcomm,
     s ksync,kblock,
     s krcount,krfrom,krtag,kerror)


c        Explicit arguments :
c        --------------------
c
c        kbuf    - message buffer
c        Input arguments:
c        kcount  - length of message buffer (in items)
c        ktype   - type of data
c        ksource - process id of sender (negative if any sender)
c        ktag    - message tag (negative if any tag)
c        kcomm   - communicator (mpi only)
c        ksync   - ksync=0->asynchronous,ksync=1->synchronous
c        kblock  - kblock=0->blocking,kblock=1->non-blocking
c        Output arguments:
c        krcount - length of message recieved (in items)
c        krfrom  - process id of sender
c        krtag   - message tag
c        kerror  - error code
c

*/

#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#ifdef TRACE
#include "./include/mpetrace.h"
#endif

PUBLIC void mpe_recv_(
                      ADDRP kbuf,
                      int *kcount,
                      int *ktype,
                      PROC *ksource,
                      int *ktag,
                      int *kcomm,
                      int *ksync,
                      int *kblock,
                      int *krcount,
                      PROC *krfrom,
                      int *krtag,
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
        if(*ksource != -1) 
            handle = (int)VPP_Recv(*ksource-1,*ktag,kbuf,(size_t) size);
        else
            handle = (int)VPP_Recv(*ksource,*ktag,kbuf,(size_t) size);

        if(handle != CALL_FAILED)
          BEGIN
          *kerror = VPP_RecvDone ((TMSG *)handle,krfrom,krtag,
                                    (size_t * ) krcount);

          *krfrom = *krfrom + 1;

          *krcount = *krcount / _MPE_sizeof[*ktype];
          END
        else
          *kerror=CALL_FAILED;
#ifdef TRACE
        if(_MPE_trace) mpe_writelog(MPERECV,starttime,(*krfrom-1),*krtag,
                                    *krcount*(_MPE_sizeof[*ktype]));
#endif
        return;

    END
