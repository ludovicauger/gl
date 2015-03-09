SUBROUTINE LAIDLIOBSAD(KPROMA,KFIELDS,PDLAT,PDLO,KL0,PRE,POST)

!**** *LAIDLIOBSAD-  Observation interpolator:
!                    AD of Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs AD of bilinear horizontal interpolations for one variable.
!       The position of the interpolation point and the weights
!        are considered as constants (they are not differentiated).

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
!        A. Geer    09-Jan-2012 Make dimensions of PXF consistent dith direct/TL
!                               and move OMP loop up to slintad, like in slintl
!        J. Hague / A. Geer  30-May-2012  GOM rewrite
!        K. Yessad (July 2014): Move some variables, cleaning.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KPROMA    ! Number of grid (model) points
INTEGER(KIND=JPIM),INTENT(IN)  :: KFIELDS   ! Number fields to be interpolated
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDLAT     ! Latitude weights
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDLO(1:2) ! Longitude weights
INTEGER(KIND=JPIM),INTENT(IN)  :: KL0(2,2)  ! Index of four surrounding grid points
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRE(KPROMA,KFIELDS) ! Fields on grid points
REAL(KIND=JPRB)   ,INTENT(IN)  :: POST(KFIELDS)       ! Fields in osbervation space

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IP11, IP12, IP21, IP22
REAL(KIND=JPRB) :: ZDLAT, ZDLO1, ZDLO2
REAL(KIND=JPRB) :: ZVALL01(KFIELDS) 
REAL(KIND=JPRB) :: ZVALL02(KFIELDS) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDLIOBSAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

! Computation of coordinates and distances.
ZDLAT = PDLAT

ZDLO1 = PDLO(1)
ZDLO2 = PDLO(2)

! Interpolation.
ZVALL01(:)  = (1.0_JPRB-ZDLAT)*POST(:)
ZVALL02(:)  = ZDLAT*POST(:)

IP11 = KL0(1,1)
IP12 = KL0(1,2)
IP21 = KL0(2,1)
IP22 = KL0(2,2)

PRE(IP11,:) = PRE(IP11,:)+(1.0_JPRB-ZDLO1)*ZVALL01(:)
PRE(IP12,:) = PRE(IP12,:)+ZDLO1     *ZVALL01(:)
PRE(IP21,:) = PRE(IP21,:)+(1.0_JPRB-ZDLO2)*ZVALL02(:)
PRE(IP22,:) = PRE(IP22,:)+ZDLO2     *ZVALL02(:)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAIDLIOBSAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDLIOBSAD
