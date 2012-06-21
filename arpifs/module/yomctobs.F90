MODULE YOMCTOBS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!**** /YOMCTOBS/  P. MOLL     91/01
!****                   J. PAILLEUX 91/08 Adds VEGETATION
!****                   P. MOLL     94/08 Adds RAIN and SNOW
!****                   B. Urban    97/02 Adds 5 SURFACE CLIMATOLOGY
!****                                       fields in ECCLI*
!****                   F.Taillefer 97/06 Adds DL and DM
!****                   P.Viterbo   99/09/01 Adds surface tiles fields
!****-------------------------------------------------------------------
!**  ECxxx : SINGLE-LEVEL CONSTANT FIELDS AT OBS POINTS
!**    albedo, coriolis, emissivity, ?, orography, vegetation,
!**    rain and snow fall,low vegetation cover, high vegetation cover,
!**    low vegetation type, high vegetation type, sea-ice concentration
!****-------------------------------------------------------------------

REAL_B,ALLOCATABLE:: ECALBE(:)
REAL_B,ALLOCATABLE:: ECCORI(:)
REAL_B,ALLOCATABLE:: ECEMIS(:)
REAL_B,ALLOCATABLE:: ECLSMA(:)
REAL_B,ALLOCATABLE:: ECOROG(:)
REAL_B,ALLOCATABLE:: ECVEGE(:)
REAL_B,ALLOCATABLE:: ECPRWA(:)
REAL_B,ALLOCATABLE:: ECPRSN(:)
REAL_B,ALLOCATABLE:: ECARG(:)
REAL_B,ALLOCATABLE:: ECSAB(:)
REAL_B,ALLOCATABLE:: ECHV(:)
REAL_B,ALLOCATABLE:: ECZ0H(:)
REAL_B,ALLOCATABLE:: ECDL(:)
REAL_B,ALLOCATABLE:: ECDM(:)
REAL_B,ALLOCATABLE:: ECCLITS(:)
REAL_B,ALLOCATABLE:: ECCLITP(:)
REAL_B,ALLOCATABLE:: ECCLIWS(:)
REAL_B,ALLOCATABLE:: ECCLIWP(:)
REAL_B,ALLOCATABLE:: ECCLISN(:)
REAL_B,ALLOCATABLE:: ECCVH(:)
REAL_B,ALLOCATABLE:: ECCVL(:)
REAL_B,ALLOCATABLE:: ECTVH(:)
REAL_B,ALLOCATABLE:: ECTVL(:)
REAL_B,ALLOCATABLE:: ECCI(:)


!****-------------------------------------------------------------------
END MODULE YOMCTOBS
