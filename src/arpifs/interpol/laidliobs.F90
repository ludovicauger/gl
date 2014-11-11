SUBROUTINE LAIDLIOBS(KPROMA,KFIELDS,PDLAT,PDLO,KL0,PRE,POST)

!**** *LAIDLIOBS- Observation interpolator: 
!                 Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.
!       Version designed for observation interpolator.
!       Differences with LAIDLI are the following ones:
!        - the position of the interpolation point and the weights
!          are considered as constants.

!     Author.
!     -------
!        K. YESSAD, after the subroutines LAGINL3
!        written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad (Sept 2008): correct false comments + cleanings.
!        A.Geer (Mar 2012) GOM simplification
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

INTEGER(KIND=JPIM) :: IP11, IP12, IP21, IP22

REAL(KIND=JPRB) :: ZDLAT, ZDLO1, ZDLO2, ZVALLO1(KFIELDS), ZVALLO2(KFIELDS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDLIOBS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF(PDLAT/=0.0_JPRB .OR. ANY(PDLO/=0.0_JPRB)) THEN

  !     Computation of coordinates and distances.

  ZDLAT =PDLAT

  ZDLO1 =PDLO(1)
  ZDLO2 =PDLO(2)

  IP11 = KL0(1,1)
  IP12 = KL0(1,2)
  IP21 = KL0(2,1)
  IP22 = KL0(2,2)

  !     Interpolation.
  ! Yes, there is a stride in this copy, but that needs to happen somewhere
  ! Here's as good as any.
  ZVALLO1=PRE(IP11,:) + ZDLO1*( PRE(IP12,:)-PRE(IP11,:) )
  ZVALLO2=PRE(IP21,:) + ZDLO2*( PRE(IP22,:)-PRE(IP21,:) )

  POST(:) = ZVALLO1 + ZDLAT*(ZVALLO2-ZVALLO1)

ELSE
  ! Weights set to all zeros are used by Canari to signify an invalid
  ! interpolation (e.g. ocean surfaces for a land observation, etc.)
  POST(:) = RMDI
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAIDLIOBS',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDLIOBS
