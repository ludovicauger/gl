MODULE YOMCTOBS

USE PARKIND1  ,ONLY : JPIM     ,JPRB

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

REAL(KIND=JPRB),ALLOCATABLE:: ECALBE(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCORI(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECEMIS(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECLSMA(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECOROG(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECVEGE(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECPRWA(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECPRSN(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECARG(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECSAB(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECHV(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECZ0H(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECDL(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECDM(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCLITS(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCLITP(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCLIWS(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCLIWP(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCLISN(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCVH(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCVL(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECTVH(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECTVL(:)
REAL(KIND=JPRB),ALLOCATABLE:: ECCI(:)

!****-------------------------------------------------------------------
END MODULE YOMCTOBS
