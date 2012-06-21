/* Calling Sequence:

        call mpe_end(kerror)

*/

#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#ifdef TRACE
#include "./include/mpetrace.h"
#endif

PUBLIC void mpe_end_(
                       int *kerror
                     ) 
    BEGIN

        int status;
        int me;

#ifdef TRACE
        if(_MPE_trace) mpe_closelog();
#endif


        if( _MPE_me  == 1 )
          BEGIN

            status = VPP_Wait( -1 );
            
            if( status != NULL ) 
              BEGIN
                 fprintf(stderr,
                         "mpe_end: Bad status from VPP_Wait for MASTER\n");
                 *kerror = status;
                 return;
              END

            status = VPP_Release();

            if( status != NULL )
              BEGIN
                 fprintf(stderr,
                        "mpe_end: Bad status from VPP_Release for MASTER\n");
                 *kerror = status;
                 return;
              END

          END

        else

          BEGIN

            status = VPP_Release();

            if( status != NULL )
              BEGIN
                 fprintf(stderr,
                        "mpe_end: Bad status from VPP_Release for NODE %d\n",
                         _MPE_me );
                 exit(-1);
              END

            exit(0);
          END

        *kerror = OK;
        return;

    END
