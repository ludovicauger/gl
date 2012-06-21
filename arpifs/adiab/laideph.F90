SUBROUTINE LAIDEPH( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
 & KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KHVI,KSTABUF,&
 & LDADJO,LDPLANE,&
 & PVETAF,PVETAH,&
 & KRLEVX,KVAUTH,PVCUICOH,PVRLEVX,&
 ! --- INPUT/OUTPUT --------------------------------------------------
 & PCOSCO,PSINCO,PLEV,&
 ! --- OUTPUT --------------------------------------------------------
 & KL0H,PDLOH,&
 & PDLATH,PCLAH,PDVERH,PVINTWH,PVINTDSH,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LAIDEPH - semi-LAgrangian scheme:(Trajectory)
!                Interpolations corresponding to the DEParture (O).

!     Purpose.
!     --------

!      Version of LAIDEP used for interlayer variables.

!**   Interface.
!     ----------
!        *CALL* *LAIDEPH(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
!          KSTART  - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KHVI    - 1/0: Cubic Hermite vertical interpolations are needed/not
!                         needed.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          LDADJO  - .T.: called from LAPINEAD: only U and V to be interpolated.
!                    .F.: called from LAPINEA, normal set of interpolations.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          KRLEVX  - Dimension of KVAUTH
!          KVAUTH  - Help table for vertical box search: gives the number
!                    of the interlayer immediately above eta.
!          PVCUICOH- Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVRLEVX - REAL(KRLEVX).

!        INPUT AND OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PLEV    - vertical coordinate of the interpolation point.

!        OUTPUT:
!          KL0H    - index of the four western points
!                    of the 16 points interpolation grid.
!          PDLOH   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLATH  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLAH   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVERH  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTWH - Vertical cubic interpolation weights.
!          PVINTDSH- Vertical distances for 4-point spline interpolation.

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCINHA.
!        Is called by LAPINEA (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. SMITH, after subroutine LAIDEPH.

!     Modifications.
!     --------------
!        Original : AUGUST 2002
!        Modifications:
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana  2004-Nov : New argument PVINTDSH
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
LOGICAL           ,INTENT(IN)    :: LDADJO 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTH(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICOH(4,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0H(KPROMA,0:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLOH(KPROMA,0:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLATH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLAH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVERH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTDSH(KPROMA,0:KFLEV,2:4) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IROT, ITIP, JLEV, JROF

REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZSINCOH(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZCOSCOH(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZLEVH(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinha.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDEPH',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAIDEPH') CALL ABOR1('LAIDEPH: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

ZVETAON=PVETAH(0)
ZVETAOX=PVETAH(KFLEV)

! Obtain the departure points for half-level grid-points from the coordinates
! of full-level departure points.
! Notes:
! a) On the upper and lower boundaries there is no vertical displacement:
!    that is, a particle initially on the upper or lower boundary remains
!    within that boundary for all time.
!    The horizontal displacement within these boundary surfaces is 
!    obtained by vertical extrapolation of displacements at full-levels.
!    The safest extrapolation is used: constant extrapolation.

! b) For interior half-levels, the departure point coordinates are
!    obtained by averaging of the departure point coordinates on the
!    two neighbouring full-levels. This averaging could be done using
!    linear interpolation in eta or any other valid vertical coordinate.
!    Logarithmic pressure thickness may offer desirable conservation
!    properties if used for this purpose.

IF(LDPLANE) THEN

  DO JROF=KSTART,KPROF
    ! Horizontal coordinates of departure points for grid-points on upper
    ! and lower boundaries.
    ZSINCOH(JROF,0) = PSINCO(JROF,1)
    ZCOSCOH(JROF,0) = PCOSCO(JROF,1)
    ZSINCOH(JROF,KFLEV) = PSINCO(JROF,KFLEV)
    ZCOSCOH(JROF,KFLEV) = PCOSCO(JROF,KFLEV)
    ! Vertical coordinates reflecting zero normal displacement at boundaries
    ZLEVH(JROF,0) = 0.0_JPRB
    ZLEVH(JROF,KFLEV) = 1.0_JPRB
  ENDDO

  DO JLEV=1,KFLEV-1
    DO JROF=KSTART,KPROF

      ! * computations on horizontal plans.
      ZSINCOH(JROF,JLEV) = 0.5_JPRB * ( PSINCO(JROF,JLEV) +    &
       & PSINCO(JROF,JLEV+1) )  
      ZCOSCOH(JROF,JLEV) = 0.5_JPRB * ( PCOSCO(JROF,JLEV) +    &
       & PCOSCO(JROF,JLEV+1) )  

      ! * computations on a vertical.
      ZLEVH(JROF,JLEV) = 0.5_JPRB * ( PLEV(JROF,JLEV) + PLEV(JROF,JLEV+1) )
      ZLEVH(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,ZLEVH(JROF,JLEV)))

    ENDDO
  ENDDO

ELSE
 
  CALL ABOR1('LAIDEPH: only plane geometry coded.')

ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCINA TO COMPUTE INTERPOLATION GRID AND WEIGHTS.
!              ----------------------------------------------------------

IROT=0
IF (LDADJO) THEN
  ITIP=3
ELSE
  ITIP=2
ENDIF

CALL LARCINHA(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KHVI,KSTABUF,&
 & ITIP,IROT,LDPLANE,&
 & ZCOSCOH,ZSINCOH,ZLEVH,&
 & PVETAF,PVETAH,KRLEVX,KVAUTH,PVCUICOH,PVRLEVX,&
 & KL0H,PDLOH,&
 & PDLATH,PCLAH,PDVERH,PVINTWH,PVINTDSH,&
 & 'LARCINHA')  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDEPH',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDEPH
