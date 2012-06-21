SUBROUTINE LAINOR2AD(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KBUF,KSTABUF,KBUFP &
          &,KVLAG,KWLAG,LDPLANE &
          &,KFLDSLB1,KSLB1,PSLBUF1 &
          &,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0 &
          &,PUL95,PVL95,PCL95,PUL05,PVL05,PCL05 &
          &,PINDX,PINDY &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
          &,PLON,PLAT &
          &,PO,PQ &
          &,PU9,PV9,PC9 &
          &,PLON5,PLAT5 &
          &,PO5,PQ5 &
          &,PU95,PV95,PC95 &
          &,PZUZ9,PZVZ9)

#ifdef DOC
!**** *LAINOR2AD- semi-LAgrangian scheme:   (adjoint version)
!                 INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.


!**   Interface.
!     ----------
!        *CALL* *LAINOR2AD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVLAG   - Switch for different discretizations of continuity
!                    equation.
!          KWLAG  -  Switch for different discretizations of momentum
!                    equations.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          KFLDSLB1- second dimension of PSLBUF1
!          KSLB1   - third dimension of PSLBUF1
! -------------------------- trajectory variables ---------------------------
!          PUL95   - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL95   - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PCL95   - Quantity to interpolate at the origin point in the
!                    continuity equation.
!          PUL05   - Second quantity to interpolate at the origin point
!                    in the U-component of the wind equation (if NWLAG=3).
!          PVL05   - Second quantity to interpolate at the origin point
!                    in the V-component of the wind equation (if NWLAG=3).
!          PCL05   - Second quantity to interpolate at the origin point
!                    in the continuity equation (if NVLAG=3).
! ---------------------------------------------------------------------------
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the
!                    pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PU9     - Interpolated quantity at the origin point for the
!                    U-component of the wind equation.
!          PV9     - Interpolated quantity at the origin point for the
!                    V-component of the wind equation.
!          PC9     - Interpolated quantity at the origin point for the
!                    continuity equation.
!        INPUT AND OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          PSLBUF1 - semi-Lagrangian buffers for interpolation.
!          PUL9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PCL9    - Quantity to interpolate at the origin point in the
!                    continuity equation.
!          PUL0    - Second quantity to interpolate at the origin point
!                    in the U-component of the wind equation (if NWLAG=3).
!          PVL0    - Second quantity to interpolate at the origin point
!                    in the V-component of the wind equation (if NWLAG=3).
!          PCL0    - Second quantity to interpolate at the origin point
!                    in the continuity equation (if NVLAG=3).
! -------------------------- trajectory variables ---------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA5 - sinus of the interpolation point geographic latitude.
!          PCOPHI5 - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!        OUTPUT:
! -------------------------- trajectory variables ---------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PU95    - Interpolated quantity at the origin point for the
!                    U-component of the wind equation.
!          PV95    - Interpolated quantity at the origin point for the
!                    V-component of the wind equation.
!          PC95    - Interpolated quantity at the origin point for the
!                    continuity equation.
! ---------------------------------------------------------------------------
!          PZUZ9   - Interpolated quantity at the origin point for the
! (not used          U-component of the wind equation (additional).
! for now) PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation (additional).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls LARCIN2AD.
!        Is called by LADINEAD (2D shallow water model).

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/06/15
!        Modified 98-12-15 by C.Temperton: Cleaning, following LAINOR2.
!        Modified 99-07-14 by C.Temperton: [correction to LAINOR2TL]
!        Modified 00-03-06 by C.Temperton: Repairs following optimization
!                                          of 3-D semi-Lagrangian adjoint.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSTTYP
INTEGER_M :: KVLAG
INTEGER_M :: KWLAG

!     DUMMY REAL SCALARS
REAL_B :: P4JP
REAL_B :: PC2M1
REAL_B :: PC2P1
REAL_B :: PDEPI
REAL_B :: PDSTRET
REAL_B :: PI
REAL_B :: PIS2
REAL_B :: PLOCEN
REAL_B :: PMUCEN



!     INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
LOGICAL,INTENT(IN) ::  LDPLANE
INTEGER_M,INTENT(IN) ::  KFLDSLB1
INTEGER_M,INTENT(IN) ::  KSLB1
REAL_B,INTENT(IN) :: PLON(KPROMA)
REAL_B,INTENT(IN) :: PLAT(KPROMA)
REAL_B,INTENT(IN) :: PO(KPROMA)
REAL_B,INTENT(IN) :: PQ(KPROMA)
REAL_B,INTENT(IN) :: PU9 (KPROMA)
REAL_B,INTENT(IN) :: PV9 (KPROMA)
REAL_B,INTENT(IN) :: PC9 (KPROMA)
REAL_B,INTENT(IN) :: PUL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PVL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PCL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PUL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PVL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PCL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PINDX(KPROMA)
REAL_B,INTENT(IN) :: PINDY(KPROMA)
REAL_B,INTENT(IN) :: PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) :: PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) :: PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) :: PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) :: PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) :: PCOLON(KPROMA)
REAL_B,INTENT(IN) :: PSILON(KPROMA)
REAL_B,INTENT(IN) :: PGEMU (KPROMA)
REAL_B,INTENT(IN) :: PGSQM2(KPROMA)
REAL_B,INTENT(IN) :: PGECLO(KPROMA)
REAL_B,INTENT(IN) :: PGESLO(KPROMA)

!     INPUT AND OUTPUT:
REAL_B,INTENT(INOUT) :: PSLBUF1(KASLB1,KFLDSLB1,KSLB1)
REAL_B,INTENT(INOUT) :: PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PCOSCO(KPROMA)
REAL_B,INTENT(INOUT) :: PSINCO(KPROMA)
REAL_B,INTENT(INOUT) :: PSINLA(KPROMA)
REAL_B,INTENT(INOUT) :: PCOPHI(KPROMA)
REAL_B,INTENT(INOUT) :: PCOSCO5(KPROMA)
REAL_B,INTENT(INOUT) :: PSINCO5(KPROMA)
REAL_B,INTENT(INOUT) :: PSINLA5(KPROMA)
REAL_B,INTENT(INOUT) :: PCOPHI5(KPROMA)

!     OUTPUT:
REAL_B,INTENT(OUT) :: PLON5(KPROMA)
REAL_B,INTENT(OUT) :: PLAT5(KPROMA)
REAL_B,INTENT(OUT) :: PO5(KPROMA)
REAL_B,INTENT(OUT) :: PQ5(KPROMA)
REAL_B,INTENT(OUT) :: PU95 (KPROMA)
REAL_B,INTENT(OUT) :: PV95 (KPROMA)
REAL_B,INTENT(OUT) :: PC95 (KPROMA)
REAL_B,INTENT(OUT) :: PZUZ9 (KPROMA)
REAL_B,INTENT(OUT) :: PZVZ9 (KPROMA)

!     LOCAL:
INTEGER_M :: IWISA(4)
INTEGER_M :: IXLAG(6)
REAL_B :: ZCOSCO5(KPROMA)
REAL_B :: ZSINCO5(KPROMA)
REAL_B :: ZSINLA5(KPROMA)
REAL_B :: ZCOPHI5(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IINC, IROT, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZUF0, ZUF05, ZURL0, ZURL05, ZVF0, ZVF05, ZVRL0, ZVRL05


!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IWISA(1)=3
IWISA(2)=2
IWISA(3)=0
IWISA(4)=0

IXLAG(1)=KVLAG
IXLAG(4)=KWLAG

IF(LDPLANE) THEN    !! AD not done !!

  DO JROF=KSTART,KPROF

!           computations on horizontal plans.

    PSINCO(JROF)=_TWO_*PSINCO(JROF)-PINDY(JROF)
    PCOSCO(JROF)=_TWO_*PCOSCO(JROF)-PINDX(JROF)
  ENDDO

ELSE

  DO JROF=KSTART,KPROF

!           computations on horizontal plans (TRAJECTORY).

    ZSINLA5(JROF)=PSINLA5(JROF)
    ZSINCO5(JROF)=PSINCO5(JROF)
    ZCOSCO5(JROF)=PCOSCO5(JROF)
    PSINLA5(JROF)=_TWO_*PCOPHI5(JROF)*PSINLA5(JROF)-PGEMU (JROF)
    PSINCO5(JROF)=_TWO_*PCOPHI5(JROF)*PSINCO5(JROF)
    PCOSCO5(JROF)=_TWO_*PCOPHI5(JROF)*PCOSCO5(JROF)-PGSQM2(JROF)

!           Computation of the angle <0,G> before calling LARCIN:

    ZCOPHI5(JROF)=PCOPHI5(JROF)
    PCOPHI5(JROF)=_TWO_*PCOPHI5(JROF)*PCOPHI5(JROF)-_ONE_

  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

!  Warning: ZURL0,ZVRL0,ZUF0,ZVF0,ZURL05,ZVRL05,ZUF05,ZVF05 are not
!              used in this call to LARCIN2AD.

! Compute number of updates for LARCIN2AD:
! 2D-cubic interpolations, 12 each (3 basic ones to start with):
IINC=36 
! 2D-linear interpolations, 4 each :
IF (KWLAG == 3) IINC=IINC+8
IF (KVLAG == 3) IINC=IINC+4

CALL LARCIN2AD(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN,KFLDX &
           &,KDLUN,KDLUX,KDGUN,KDGUX &
           &,KBUF,KSTABUF,KBUFP,IWISA,IXLAG,IROT &
           &,LDPLANE,IINC,KFLDSLB1,KSLB1,PSLBUF1 &
           &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
           &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI &
           &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
           &,ZURL0,ZVRL0 &
           &,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0 &
           &,ZURL05,ZVRL05 &
           &,PUL95,PVL95,PCL95,PUL05,PVL05,PCL05 &
           &,PLON,PLAT &
           &,PO,PQ &
           &,ZUF0,ZVF0 &
           &,PU9,PV9,PC9 &
           &,PLON5,PLAT5 &
           &,PO5,PQ5 &
           &,ZUF05,ZVF05 &
           &,PU95,PV95,PC95 &
           &,PZUZ9,PZVZ9)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF(LDPLANE) THEN    !! AD not done !!

  DO JROF=KSTART,KPROF

!           computations on horizontal plans.

    PSINCO(JROF)=_TWO_*PSINCO(JROF)-PINDY(JROF)
    PCOSCO(JROF)=_TWO_*PCOSCO(JROF)-PINDX(JROF)
  ENDDO

ELSE

  DO JROF=KSTART,KPROF   !!  (ADJOINT loop)

!           Computation of the angle <0,G> after calling LARCIN2AD:

    PCOPHI(JROF)=4._JPRB*PCOPHI(JROF)*ZCOPHI5(JROF)

!           computations on horizontal plans.

    PCOPHI(JROF)=PCOPHI(JROF)+_TWO_*ZCOSCO5(JROF)*PCOSCO(JROF)
    PCOSCO(JROF)=_TWO_*ZCOPHI5(JROF)*PCOSCO(JROF)
    PCOPHI(JROF)=PCOPHI(JROF)+_TWO_*ZSINCO5(JROF)*PSINCO(JROF)
    PSINCO(JROF)=_TWO_*ZCOPHI5(JROF)*PSINCO(JROF)
    PCOPHI(JROF)=PCOPHI(JROF)+_TWO_*ZSINLA5(JROF)*PSINLA(JROF)
    PSINLA(JROF)=_TWO_*ZCOPHI5(JROF)*PSINLA(JROF)

  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAINOR2AD



