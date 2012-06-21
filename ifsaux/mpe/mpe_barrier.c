
/* Calling Sequence:

      call mpe_barrier(kerror)

*/

#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#ifdef TRACE
#include "./include/mpetrace.h"
#endif

PUBLIC void mpe_barrier_(
                         int *kerror
                        ) 
    BEGIN
        int sendword;
        int recvword;
        int tag;
        int size ;
        int status;
        int from;
        int i;

#ifdef TRACE
        double starttime;
        if(_MPE_trace) gettod_(&starttime);
#endif


        i = 0;
        while(1)
          BEGIN
          if(_MPE_barrier[i] == 0 ) break;

          if(_MPE_barrier[i] > 0)
 
            BEGIN
            (void) VPP_Send( (_MPE_barrier[i]-1),887654,(ADDRP)&sendword,4);
            END
          else
            BEGIN
            (void)VPP_RecvDone(VPP_Recv((-(_MPE_barrier[i]+1)),887654,
                            (ADDRP)&recvword,4),&from,&tag,(size_t *)&size);
            END
          i=i+1;
          END

        *kerror = OK;
#ifdef TRACE
        if(_MPE_trace) mpe_writelog(MPEBARRIER,starttime,0,0,0);
#endif 
        return;

    END
