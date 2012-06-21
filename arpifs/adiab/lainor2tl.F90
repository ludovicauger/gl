SUBROUTINE LAINOR2TL(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KBUF,KSTABUF,KBUFP &
          &,KVLAG,KWLAG,LDPLANE &
          &,LDQMHW,LDQMHP &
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
          &,PZUZ9,PZVZ9,PZUZ95,PZVZ95)

#ifdef DOC
!**** *LAINOR2TL- semi-LAgrangian scheme:   (tangent-linear version)
!                 INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.


!**   Interface.
!     ----------
!        *CALL* *LAINOR2TL(...)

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
!          LDQMHX  - Use quasi-monotone interpolation in the horizontal
!                    for field X.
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
! ---------------------------------------------------------------------------
!        OUTPUT:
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
!                    U-component of the wind equation (additional).
!          PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation (additional).
! -------------------------- trajectory variables ---------------------------
!          PZUZ95  - Interpolated quantity at the origin point for the
!                    U-component of the wind equation (additional).
!          PZVZ95  - Interpolated quantity at the origin point for the
!                    V-component of the wind equation (additional).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls LARCIN2TL.
!        Is called by LADINETL (2D shallow water model).

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/06/15
!        Modified 98-12-15 by C.Temperton: Cleaning, following LAINOR2.
!        Modified 99-06-16 by C.Temperton: include L2TLFF option.
!        Modified 99-07-14 by C.Temperton: corrected mistake!
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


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
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDQMHW
LOGICAL,INTENT(IN) ::  LDQMHP
REAL_B,INTENT(IN) ::  PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL95(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL95(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL95(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PINDX(KPROMA)
REAL_B,INTENT(IN) ::  PINDY(KPROMA)
INTEGER_M,INTENT(IN) ::  KSTTYP
REAL_B,INTENT(IN) ::  PDSTRET
REAL_B,INTENT(IN) ::  PC2M1
REAL_B,INTENT(IN) ::  PC2P1
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PI
REAL_B,INTENT(IN) ::  PDEPI
REAL_B,INTENT(IN) ::  PIS2
REAL_B,INTENT(IN) ::  PLOCEN
REAL_B,INTENT(IN) ::  PMUCEN
REAL_B,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PCOLON(KPROMA)
REAL_B,INTENT(IN) ::  PSILON(KPROMA)
REAL_B,INTENT(IN) ::  PGEMU (KPROMA)
REAL_B,INTENT(IN) ::  PGSQM2(KPROMA)
REAL_B,INTENT(IN) ::  PGECLO(KPROMA)
REAL_B,INTENT(IN) ::  PGESLO(KPROMA)

!     INPUT AND OUTPUT:
REAL_B,INTENT(INOUT) ::  PCOSCO(KPROMA)
REAL_B,INTENT(INOUT) ::  PSINCO(KPROMA)
REAL_B,INTENT(INOUT) ::  PSINLA(KPROMA)
REAL_B,INTENT(INOUT) ::  PCOPHI(KPROMA)
REAL_B,INTENT(INOUT) ::  PCOSCO5(KPROMA)
REAL_B,INTENT(INOUT) ::  PSINCO5(KPROMA)
REAL_B,INTENT(INOUT) ::  PSINLA5(KPROMA)
REAL_B,INTENT(INOUT) ::  PCOPHI5(KPROMA)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA)
REAL_B,INTENT(OUT) ::  PO(KPROMA)
REAL_B,INTENT(OUT) ::  PQ(KPROMA)
REAL_B,INTENT(OUT) ::  PU9 (KPROMA)
REAL_B,INTENT(OUT) ::  PV9 (KPROMA)
REAL_B,INTENT(OUT) ::  PC9 (KPROMA)
REAL_B,INTENT(OUT) ::  PLON5(KPROMA)
REAL_B,INTENT(OUT) ::  PLAT5(KPROMA)
REAL_B,INTENT(OUT) ::  PO5(KPROMA)
REAL_B,INTENT(OUT) ::  PQ5(KPROMA)
REAL_B,INTENT(OUT) ::  PU95(KPROMA)
REAL_B,INTENT(OUT) ::  PV95(KPROMA)
REAL_B,INTENT(OUT) ::  PC95(KPROMA)
REAL_B,INTENT(OUT) ::  PZUZ9 (KPROMA)
REAL_B,INTENT(OUT) ::  PZVZ9 (KPROMA)
REAL_B,INTENT(OUT) ::  PZUZ95(KPROMA)
REAL_B,INTENT(OUT) ::  PZVZ95(KPROMA)

!     LOCAL:
INTEGER_M :: IWISA(4)
INTEGER_M :: IXLAG(6)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IROT, JROF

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

IF(LDPLANE) THEN    !! TL not done !!

  DO JROF=KSTART,KPROF

!           computations on horizontal plans.

    PSINCO(JROF)=_TWO_*PSINCO(JROF)-PINDY(JROF)
    PCOSCO(JROF)=_TWO_*PCOSCO(JROF)-PINDX(JROF)
  ENDDO

ELSE

  DO JROF=KSTART,KPROF

!           computations on horizontal plans.

    PSINLA(JROF)=_TWO_*(PCOPHI(JROF)*PSINLA5(JROF)&
     &+PCOPHI5(JROF)*PSINLA(JROF))
    PSINCO(JROF)=_TWO_*(PCOPHI(JROF)*PSINCO5(JROF)&
     &+PCOPHI5(JROF)*PSINCO(JROF))
    PCOSCO(JROF)=_TWO_*(PCOPHI(JROF)*PCOSCO5(JROF)&
     &+PCOPHI5(JROF)*PCOSCO(JROF))
    PSINLA5(JROF)=_TWO_*PCOPHI5(JROF)*PSINLA5(JROF)-PGEMU (JROF)
    PSINCO5(JROF)=_TWO_*PCOPHI5(JROF)*PSINCO5(JROF)
    PCOSCO5(JROF)=_TWO_*PCOPHI5(JROF)*PCOSCO5(JROF)-PGSQM2(JROF)

!           Computation of the angle <0,G> before calling LARCIN:

    PCOPHI(JROF)=4._JPRB*PCOPHI(JROF)*PCOPHI5(JROF)
    PCOPHI5(JROF)=_TWO_*PCOPHI5(JROF)*PCOPHI5(JROF)-_ONE_

  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

!  Warning: ZURL0,ZVRL0,ZUF0,ZVF0,ZURL05,ZVRL05,ZUF05,ZVF05 are not
!              used in this call to LARCINTL.

CALL LARCIN2TL(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN,KFLDX &
           &,KDLUN,KDLUX,KDGUN,KDGUX &
           &,KBUF,KSTABUF,KBUFP,IWISA,IXLAG,IROT &
           &,LDPLANE,LDQMHW,LDQMHP &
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
           &,PZUZ9,PZVZ9,PZUZ95,PZVZ95)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAINOR2TL



