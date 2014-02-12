SUBROUTINE LAIDLICAD(KPROMA,KFIELDS,&
  & PDLAT,PDLO,KL0,PRE,POST)

!**** *LAIDLICAD  -  Observation interpolator:
!                 Bilinear horizontal interpolations for one variable.
!                 Adjoint code of LAIDLIC.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable:
!        simply takes the value of the nearest grid point.


!        INPUT/OUTPUT:
!          PXSL    - quantity to be interpolated.

!        INPUT:
!          PXF     - interpolated variable.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by SLINTAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutines LAGINL3
!        written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!        METEO-FRANCE, CNRM/GMAP.
!      Original : FEBRUARY 1992.

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Sep 2008): update comments + cleanings.
!      A. Geer    10-Jan-2012   Didn't actually work; updated as LAIDLIC 
!      J. Hague / A. Geer 30-May-2012  GOM rewrite
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KPROMA  ! horizontal dimension for grid-point quantities.
INTEGER(KIND=JPIM),INTENT(IN)  :: KFIELDS ! number of fields
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDLAT   ! weight (distance) for horizontal linear interpolation on latitude
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDLO(1:2) ! weights (distances) for horizontal linear interpolation on longitude
INTEGER(KIND=JPIM),INTENT(IN)  :: KL0(2,2) ! indices of the four western points of the 16 points interpolation grid.
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRE(KPROMA,KFIELDS) ! adjoints on the model grid
REAL(KIND=JPRB)   ,INTENT(IN)  :: POST(KFIELDS) ! adjoints at osbervation points

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZW(2,2)
REAL(KIND=JPRB) :: ZWMAX

INTEGER(KIND=JPIM) :: IPNT1, IPNT2

REAL(KIND=JPRB) :: ZDLAT, ZDLO1, ZDLO2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDLICAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

!        1.1   Computation of coordinates and distances.
!              Lat and Lon are not allowed to vary with jlev!

  ZDLAT =PDLAT

  ZDLO1 =PDLO(1)
  ZDLO2 =PDLO(2)

  ZW(1,1) = (1.0_JPRB-ZDLO1)*(1.0_JPRB-ZDLAT)
  ZW(1,2) =     ZDLO1 *(1.0_JPRB-ZDLAT)
  ZW(2,1) = (1.0_JPRB-ZDLO2)*    ZDLAT
  ZW(2,2) =     ZDLO2 *    ZDLAT
  ZWMAX = MAX(ZW(1,1),ZW(1,2),ZW(2,1),ZW(2,2))

!        1.2   Pick nearest point

  IF(ZWMAX == ZW(1,1) )THEN
    IPNT1 = 1
    IPNT2 = 1
  ELSEIF(ZWMAX == ZW(1,2) )THEN
    IPNT1 = 1
    IPNT2 = 2
  ELSEIF(ZWMAX == ZW(2,1) )THEN
    IPNT1 = 2
    IPNT2 = 1
  ELSEIF(ZWMAX == ZW(2,2) )THEN
    IPNT1 = 2
    IPNT2 = 2
  ENDIF

  PRE(KL0(IPNT1,IPNT2),:)=&
   & PRE(KL0(IPNT1,IPNT2),:)+POST(:)  

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAIDLICAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDLICAD

