MODULE YOMWFPDS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     DESCRIPTION OF WORKING FIELDS FOR HORIZONTAL POST-PROCESSING

! NWFPOS : total number of fields in WFPBUF

! MBOX   : field pointer for the size of the box
! MILA   : field pointer for the nearest northern latitude
! MILON  : field pointer for the nearest north-western longitude
! MILOS  : field pointer for the nearest south-western longitude
! MILONN : field pointer for the nearest northern longitude from ILON
! MILOSS : field pointer for the nearest southern longitude from ILOS
! quadratic interpolations :
! MWSTD  : field pointer for the first weight without land-sea mask
! MWLSM  : field pointer for the first weight with land-sea mask for scalars
! bilinear  interpolations :
! MWSTD4 : field pointer for the first weight without land-sea mask
! MWLSM4 : field pointer for the first weight with land-sea mask for scalars
! MWIC   : field pointer for the nature of the point (lake, island, or else)


INTEGER_M :: NWFPOS
INTEGER_M :: MBOX
INTEGER_M :: MILA
INTEGER_M :: MILON
INTEGER_M :: MILOS
INTEGER_M :: MILONN
INTEGER_M :: MILOSS
INTEGER_M :: MWSTD
INTEGER_M :: MWLSM
INTEGER_M :: MWSTD4
INTEGER_M :: MWLSM4
INTEGER_M :: MWIC

!     ------------------------------------------------------------------
END MODULE YOMWFPDS
