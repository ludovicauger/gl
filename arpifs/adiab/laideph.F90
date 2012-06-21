SUBROUTINE LAIDEPH( &
          ! --- INPUT ---------------------------------------------------------
          & KASLB1,KPROMA,KSTART,KPROF,KFLEV &
          &,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KHVI,KSTABUF &
          &,LDADJO,LDPLANE &
          &,PVETAF,PVETAH &
          &,KRLEVX,KVAUTH,PVCUICOH,PVRLEVX &
          ! --- INPUT/OUTPUT --------------------------------------------------
          &,PCOSCO,PSINCO,PLEV &
          ! --- OUTPUT --------------------------------------------------------
          &,KL0H,PDLOH &
          &,PDLATH,PCLAH,PDVERH,PVINTWH &
          ! --- INPUT-TEST ----------------------------------------------------
          &,CDLOCK)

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
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

!     ------------------------------------------------------------------

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KHVI
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
LOGICAL,INTENT(IN) ::  LDADJO
LOGICAL,INTENT(IN) ::  LDPLANE
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTH(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICOH(4,0:KFLEV)
REAL_B,INTENT(IN) ::  PVRLEVX
REAL_B,INTENT(IN) :: PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PLEV(KPROMA,KFLEV)


! * OUTPUT (declaration INOUT for some output data to avoid some problems):
INTEGER_M,INTENT(INOUT) :: KL0H(KPROMA,0:KFLEV,0:3)
REAL_B,INTENT(INOUT)    :: PDLOH(KPROMA,0:KFLEV,0:3)
REAL_B,INTENT(INOUT)    :: PDLATH(KPROMA,0:KFLEV)
REAL_B,INTENT(INOUT)    :: PCLAH(KPROMA,0:KFLEV,2:4)
REAL_B,INTENT(INOUT)    :: PDVERH(KPROMA,0:KFLEV)
REAL_B,INTENT(INOUT)    :: PVINTWH(KPROMA,0:KFLEV,2:4)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN)  :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IROT, ITIP, JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZVETAON, ZVETAOX

! * LOCAL REAL ARRAYS:
REAL_B :: ZSINCOH(KPROMA,0:KFLEV)
REAL_B :: ZCOSCOH(KPROMA,0:KFLEV)
REAL_B :: ZLEVH(KPROMA,0:KFLEV)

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
!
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
    ZLEVH(JROF,0) = _ZERO_
    ZLEVH(JROF,KFLEV) = _ONE_
  ENDDO

  DO JLEV=1,KFLEV-1
    DO JROF=KSTART,KPROF

      ! * computations on horizontal plans.
      ZSINCOH(JROF,JLEV) = _HALF_ * ( PSINCO(JROF,JLEV) +    &
       &                              PSINCO(JROF,JLEV+1) )
      ZCOSCOH(JROF,JLEV) = _HALF_ * ( PCOSCO(JROF,JLEV) +    &
       &                              PCOSCO(JROF,JLEV+1) )

      ! * computations on a vertical.
      ZLEVH(JROF,JLEV) = _HALF_ * ( PLEV(JROF,JLEV) + PLEV(JROF,JLEV+1) )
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

CALL LARCINHA(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
           &,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
           &,KHVI,KSTABUF &
           &,ITIP,IROT,LDPLANE &
           &,ZCOSCOH,ZSINCOH,ZLEVH &
           &,PVETAF,PVETAH,KRLEVX,KVAUTH,PVCUICOH,PVRLEVX &
           &,KL0H,PDLOH &
           &,PDLATH,PCLAH,PDVERH,PVINTWH &
           &,'LARCINHA')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAIDEPH
