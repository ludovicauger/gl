SUBROUTINE LAIDLIC(KPROMA,KFIELDS,PDLAT,PDLO,KL0,PRE,POST)  

!**** *LAIDLIC  -  Observation interpolator:
!                 Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable:
!        simply takes the value of the nearest grid point.

!     Author.
!     -------
!      K. YESSAD, after the subroutines LAGINL3
!      written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!      METEO-FRANCE, CNRM/GMAP.
!      Original : FEBRUARY 1992.

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Sep 2008): update comments + cleanings.
!      A. Geer (Mar 2012): GOM simplification
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

! arp/ifs dependencies to be solved later.
USE YOMANCS  , ONLY : RMDI

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA    ! Number of grid (model) points
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS   ! Number fields to be interpolated
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT     ! Latitude weights
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(1:2) ! Longitude weights
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(2,2)  ! Index of four surrounding grid points

REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE(KPROMA,KFIELDS) ! Fields on grid points
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POST(KFIELDS)       ! Fields in osbervation space

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPOINT, IPNT1, IPNT2, JLEV

REAL(KIND=JPRB) :: ZW11, ZW12, ZW21, ZW22, ZWMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDLIC',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF(PDLAT/=0.0_JPRB .OR. ANY(PDLO/=0.0_JPRB)) THEN

  !        1.1   Computation of coordinates and distances.
  ZW11 = (1.0_JPRB-PDLO(1))*(1.0_JPRB-PDLAT)
  ZW12 =           PDLO(1) *(1.0_JPRB-PDLAT)
  ZW21 = (1.0_JPRB-PDLO(2))*    PDLAT
  ZW22 =           PDLO(2) *    PDLAT
  ZWMAX = MAX(ZW11,ZW12,ZW21,ZW22)

  !        1.2   Pick nearest point
  IF(ZWMAX == ZW11)THEN
    IPNT1 = 1
    IPNT2 = 1
  ELSEIF(ZWMAX == ZW12)THEN
    IPNT1 = 1
    IPNT2 = 2
  ELSEIF(ZWMAX == ZW21)THEN
    IPNT1 = 2
    IPNT2 = 1
  ELSE
    IPNT1 = 2
    IPNT2 = 2
  ENDIF
  IPOINT=KL0(IPNT1,IPNT2)

  ! Yes, there is a stride in this copy, but that needs to happen somewhere
  ! Here's as good as anywhere.
  POST(:) = PRE(IPOINT,:)

ELSE
  ! Weights set to all zeros are used by Canari to  signify an invalid
  ! interpolation (e.g. ocean surfaces for a land observation, etc.)
  POST(:) = RMDI
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAIDLIC',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDLIC

