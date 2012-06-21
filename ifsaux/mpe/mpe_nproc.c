
/* Calling Sequence:

        nproc = mpe_nproc()

*/

#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"

PUBLIC int mpe_nproc_(
                     ) 
    BEGIN

        return ( _MPE_nbr );

    END
