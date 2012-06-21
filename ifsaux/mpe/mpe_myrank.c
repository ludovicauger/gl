
/* Calling Sequence:

        irank = mpe_myrank()

*/

#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"

PUBLIC int mpe_myrank_(
                     ) 
    BEGIN

        return ( _MPE_me );

    END
