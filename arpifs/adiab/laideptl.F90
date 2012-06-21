SUBROUTINE LAIDEPTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KBUF,KSTABUF,LDPLANE &
          &,PINDX,PINDY,PVETAF,PVETAH,PVETAON,PVETAOX &
          &,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
          &,PLON,PLAT &
          &,PO,PQ &
          &,PLON5,PLAT5 &
          &,PO5,PQ5 &
          &,KL0,KLH0,PDLO &
          &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
          &,PDLO5 &
          &,PDLAT5,PCLA5,PDVER5,PVINTW5 &
          &,CDLOCK)



#ifdef DOC
!**** *LAIDEPTL - semi-LAgrangian scheme:(Trajectory)
!                                           (tangent-linear version)
!                INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that prepares for interpolations at the origin point
!      of the SL trajectory.


!**   Interface.
!     ----------
!        *CALL* *LAIDEPTL(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
!          KSTART  - first element of arrays where
!                    computations are performed.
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
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
!          PVRLEVX - REAL(KRLEVX).
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.

!        INPUT/OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
! ------------------------- trajectory variables -----------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
! ----------------------------------------------------------------------

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
! ------------------------- trajectory variables -----------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
! ----------------------------------------------------------------------

!        ADDITIONAL INPUT/OUTPUT:
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
! ------------------------- trajectory variables -----------------------
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights.
! ----------------------------------------------------------------------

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
!        Calls LARCINATL.
!        Is called by LAPINEATL (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 99/07/13 
!      Modified 00-06-12 by C. Temperton: Bugfixes related to vertical
!                                         bounding of departure point.
!      Modified August 2000 by Deborah Salmond to split into _traj and _int
!      Modified 00-11-09 by C. Temperton: streamlining.
!      Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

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
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
LOGICAL,INTENT(IN) ::  LDPLANE
REAL_B,INTENT(IN) ::  PINDX(KPROMA)
REAL_B,INTENT(IN) ::  PINDY(KPROMA)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
REAL_B,INTENT(IN) ::  PVETAON
REAL_B,INTENT(IN) ::  PVETAOX
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX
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

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PLEV  (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOSCO5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PLEV5  (KPROMA,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLON5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ5(KPROMA,KFLEV)

! * ADDITIONAL INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT) :: KL0 (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(INOUT) :: KLH0 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLO (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,2:4)
INTEGER_M,INTENT(INOUT) :: KLEV(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDLO5 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA5(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDVER5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW5(KPROMA,KFLEV,2:4)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IWISA(3)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IROT, JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZUF0, ZVETAON, ZVETAOX, ZVF0, ZWF0, ZWRL0, &
          &ZUF05, ZVF05, ZWF05, ZWRL05, &
          &ZURL,ZURL5,ZVRL,ZVRL5

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAIDEPTL') CALL ABOR1('LAIDEPTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IWISA(1)=3
IWISA(3)=0
IWISA(2)=3

ZVETAON=(_ONE_-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
ZVETAOX=(_ONE_-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

IF(LDPLANE) THEN    !!! T/L not done !!!

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!     * computations on horizontal plans.

      PSINLA(JROF,JLEV)=_TWO_*(PCOPHI(JROF,JLEV)*PSINLA5(JROF,JLEV)&
       &+PCOPHI5(JROF,JLEV)*PSINLA(JROF,JLEV))
      PSINCO(JROF,JLEV)=_TWO_*(PCOPHI(JROF,JLEV)*PSINCO5(JROF,JLEV)&
       &+PCOPHI5(JROF,JLEV)*PSINCO(JROF,JLEV))
      PCOSCO(JROF,JLEV)=_TWO_*(PCOPHI(JROF,JLEV)*PCOSCO5(JROF,JLEV)&
       &+PCOPHI5(JROF,JLEV)*PCOSCO(JROF,JLEV))

      PSINLA5(JROF,JLEV)=_TWO_*PCOPHI5(JROF,JLEV)*PSINLA5(JROF,JLEV)&
       &-PGEMU (JROF)
      PSINCO5(JROF,JLEV)=_TWO_*PCOPHI5(JROF,JLEV)*PSINCO5(JROF,JLEV)
      PCOSCO5(JROF,JLEV)=_TWO_*PCOPHI5(JROF,JLEV)*PCOSCO5(JROF,JLEV)&
       &-PGSQM2(JROF)

!     * computations on a vertical.

      PLEV(JROF,JLEV)=_TWO_*PLEV(JROF,JLEV)
      PLEV5(JROF,JLEV)=_TWO_*PLEV5(JROF,JLEV)-PVETAF(JLEV)
      IF (PLEV5(JROF,JLEV) <= ZVETAON) THEN
        PLEV5(JROF,JLEV)=ZVETAON
        PLEV(JROF,JLEV)=_ZERO_
      ELSEIF (PLEV5(JROF,JLEV) >= ZVETAOX) THEN
        PLEV5(JROF,JLEV)=ZVETAOX
        PLEV(JROF,JLEV)=_ZERO_
      ENDIF

!     * Computation of the angle <0,G> before calling LARCINATL:

      PCOPHI(JROF,JLEV)=4._JPRB*PCOPHI(JROF,JLEV)*PCOPHI5(JROF,JLEV)
      PCOPHI5(JROF,JLEV)=  &
       & _TWO_*PCOPHI5(JROF,JLEV)*PCOPHI5(JROF,JLEV)-_ONE_

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCINATL FOR INTERPOLATIONS.
!              -------------------------------------

IROT=1

CALL LARCINATL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,KFLDX &
           &,KDLUN,KDLUX,KDGUN,KDGUX &
           &,KBUF,KSTABUF,IWISA,IROT &
           &,LDPLANE &
           &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
           &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
           &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
           &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
           &,ZURL,ZVRL,ZWRL0 &
           &,ZURL5,ZVRL5,ZWRL05 &
           &,PLON,PLAT &
           &,PO,PQ &
           &,ZUF0,ZVF0,ZWF0 &
           &,PLON5,PLAT5 &
           &,PO5,PQ5 &
           &,ZUF05,ZVF05,ZWF05 &
           &,KL0,KLH0,PDLO &
           &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
           &,PDLO5 &
           &,PDLAT5,PCLA5,PDVER5,PVINTW5 &
           &,'LARCINATL')


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAIDEPTL



