      MODULE YOMWFPDS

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
! MWSTD  : field pointer for the first weight without land-sea mask
! MWLSM  : field pointer for the first weight with land-sea mask for scalars


      INTEGER NWFPOS 
      INTEGER MBOX 
      INTEGER MILA 
      INTEGER MILON 
      INTEGER MILOS 
      INTEGER MILONN 
      INTEGER MILOSS 
      INTEGER MWSTD 
      INTEGER MWLSM 

!     ------------------------------------------------------------------
      END MODULE YOMWFPDS
