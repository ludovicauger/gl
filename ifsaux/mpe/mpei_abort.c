/* Calling Sequence:

        call mpe_end(kerror)

*/

#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#ifdef TRACE
#include "./include/mpetrace.h"
#endif

PUBLIC void mpei_abort_(
                       int *kerror
                     ) 
    BEGIN

        exit(35);
        *kerror = OK;
        return;

    END
