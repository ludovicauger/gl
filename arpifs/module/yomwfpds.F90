MODULE YOMWFPDS

USE PARKIND1  ,ONLY : JPIM     ,JPRB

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

INTEGER(KIND=JPIM) :: NWFPOS
INTEGER(KIND=JPIM) :: MBOX
INTEGER(KIND=JPIM) :: MILA
INTEGER(KIND=JPIM) :: MILON
INTEGER(KIND=JPIM) :: MILOS
INTEGER(KIND=JPIM) :: MILONN
INTEGER(KIND=JPIM) :: MILOSS
INTEGER(KIND=JPIM) :: MWSTD
INTEGER(KIND=JPIM) :: MWLSM
INTEGER(KIND=JPIM) :: MWSTD4
INTEGER(KIND=JPIM) :: MWLSM4
INTEGER(KIND=JPIM) :: MWIC

!     ------------------------------------------------------------------
END MODULE YOMWFPDS
