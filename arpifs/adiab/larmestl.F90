SUBROUTINE LARMESTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN &
          &,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KULOUT,KBUF,KSTABUF &
          &,KITER,LDPLANE,LDSETTLS,LDCUTRA,LDELTRA &
          &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
          &,PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5 &
          &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PDTSA,PDTS62,PDTS22,PDT &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PNORDL,PNORDM &
          &,PLON,PLAT &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
          &,PR,PS &
          &,PLON5,PLAT5 &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
          &,PR5,PS5 &
          &,KL0,KLH0,PDLO &
          &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
          &,PDLO5 &
          &,PDLAT5,PCLA5,PDVER5,PVINTW5)



#include "tsmbkind.h"

USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *LARMESTL - semi-LAgrangian scheme:  (tangent-linear version)
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.

!**   Interface.
!     ----------
!        *CALL* *LARMESTL(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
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
!          KULOUT  - output logical unit.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KITER   - Number of iterations for computing the medium point.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDCUTRA - .T./.F.: Cobic/Trilinear interpolation for wind used in
!                    the algorithm of trajectory research.
!                    (currently only LDCUTRA=.F. is coded in the 3D model).
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - W-component of the wind, to be interpolated.
!          PURL    - U-component of the wind.
!          PVRL    - V-component of the wind.
!          PWRL    - W-component of the wind.
! --------------------  trajectory variables  --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - W-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind.
!          PVRL5   - V-component of the wind.
!          PWRL5   - W-component of the wind.
! ----------------------------------------------------------------------
!          PVETAF  - Values of ETA at full-levels.
!          PVETAH  - Values of ETA at half levels.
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
!          PDTSA   - (0.5 PDT /a)
!          PDTS62  - (0.5 PDT /a)*(0.5 PDT /a)/6 
!          PDTS22  - (0.5 PDT /a)*(0.5 PDT /a)/2
!          PDT     - For leap-frog scheme (EU or 3TLSL):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!                    For a 2TLSL scheme, PDT is always the timestep Delta t.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sinus of the geographical latitude of the stratching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sinus of the grid-point geographical latitude.
!          PGSQM2  - cosinus of the grid-point geographical latitude.
!          PGECLO  - cosinus of the grid-point geographical longitude.
!          PGESLO  - sinus of the grid-point geographical longitude.
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographical latitude.
!          PCOPHI  - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
!          PDP0    - Interpolated 2D quantity at the medium point
!                    in the continuity equation.
!          PU0     - Interpolated quantity at the medium point for the
!                    U-component of the wind equation.
!          PV0     - Interpolated quantity at the medium point for the
!                    V-component of the wind equation.
!          PT0     - Interpolated quantity at the medium point for the
!                    temperature equation.
!          PQ0     - Interpolated quantity at the medium point for the
!                    humidity equation.
!          PSV0    - Interpolated quantity at the medium point for the
!                    passive scalars equations.
!          PC0     - Interpolated 3D quantity at the medium point for the
!                    continuity equation.
! --------------------  trajectory variables  --------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA5 - sinus of the interpolation point geographical latitude.
!          PCOPHI5 - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
!          PR5     - first element of the wind displacement matrix.
!          PS5     - second element of the wind displacement matrix.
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
!       TRAJECTORY VARIABLES :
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

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCINATL.
!        Is called by LAPINEATL (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 99/07/12
!      Modified 00-06-12 by C. Temperton: Bugfixes related to vertical
!                                         bounding of medium point.
!      Renamed August 2000 by Deborah Salmond for split into _traj and _int
!      Modified 00-11-09 by C. Temperton: streamlining.
!      Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     INPUT:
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
INTEGER_M,INTENT(IN) ::  KULOUT
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KITER
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDCUTRA
LOGICAL,INTENT(IN) ::  LDELTRA
REAL_B,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVRL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PWRL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVRL5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PWRL5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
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
REAL_B,INTENT(IN) ::  PDTSA
REAL_B,INTENT(IN) ::  PDTS62
REAL_B,INTENT(IN) ::  PDTS22
REAL_B,INTENT(IN) ::  PDT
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
REAL_B,INTENT(IN) ::  PNORDL(KPROMA)
REAL_B,INTENT(IN) ::  PNORDM(KPROMA)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLEV  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PR (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PS (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLON5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOSCO5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINCO5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINLA5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOPHI5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLEV5  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PR5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PS5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PDLO (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(OUT) :: KL0 (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(OUT) :: KLH0 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(OUT) :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PCLA(KPROMA,KFLEV,2:4)
INTEGER_M,INTENT(OUT) :: KLEV(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PVINTW(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDLO5 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA5(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDVER5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW5(KPROMA,KFLEV,2:4)



!     LOCAL:
REAL_B :: ZUF(KPROMA,KFLEV)
REAL_B :: ZVF(KPROMA,KFLEV)
REAL_B :: ZWF(KPROMA,KFLEV)
REAL_B :: ZUF5(KPROMA,KFLEV)
REAL_B :: ZVF5(KPROMA,KFLEV)
REAL_B :: ZWF5(KPROMA,KFLEV)
INTEGER_M :: IWISA(4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, ILEVEXP, ILEVM1, ILEVP1, IPTX, IROFEXP,&
             &IROT, ISTESB, ISTEST, JITER, JLEV, &
             &JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDTS22, ZDTS62, ZDTSA, &
          &ZFAC, ZINT, &
          &ZLEVB, ZLEVO, ZLEVT, ZNOR2, &
          &ZPU, ZPV, ZSPHSV, &
          &ZUF0, ZURL0, &
          &ZVF0, ZVRL0, ZWF0, ZWRL0, &
          &ZURL05, ZVRL05, ZWRL05, &
          &ZUF05, ZVF05, ZWF05, ZNOR25, ZSPHSV5, ZINT5, ZLEVO5, &
          &ZPU5, ZPV5


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

IWISA(3)=0      ! => LVENIN=.FALSE.

IF (LDCUTRA) THEN
  IWISA(4)=1
ELSE
  IWISA(4)=0
ENDIF

IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
  ZDTS22=PDTS22*4
  ZDTSA=PDTSA*2
  ZDTS62=PDTS62*4
ELSE
  ZDTS22=PDTS22
  ZDTSA=PDTSA
  ZDTS62=PDTS62
ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

!       Computation of the norm of the real wind vector.
!       Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
!       then computation of the coordinates of the medium point "M".
!       If (LDSETTLS=T or LDELTRA=T)
!       and JITER < KITER the origin point "O" is computed
!       instead of the medium point "M", and "M" is computed only at
!       the last iteration (JITER = KITER).

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)
  ZFAC=REAL(KRLEVX,JPRB)/(PVETAF(KFLEV+1)-PVETAF(0))

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!               computations on horizontal plans.

        ZNOR25=( PURL5(JROF,JLEV)*PURL5(JROF,JLEV)&
         &+PVRL5(JROF,JLEV)*PVRL5(JROF,JLEV) )
        ZNOR2=_TWO_*(PURL(JROF,JLEV)*PURL5(JROF,JLEV)+&
         & PVRL(JROF,JLEV)*PVRL5(JROF,JLEV))
        PCOPHI5(JROF,JLEV)=_ONE_-ZDTS22*ZNOR25
        PCOPHI(JROF,JLEV)=-ZDTS22*ZNOR2
        ZSPHSV5=ZDTSA*(_ONE_-ZDTS62*ZNOR25)
        ZSPHSV=-ZDTSA*ZDTS62*ZNOR2
        ZINT5=( PURL5(JROF,JLEV)*PNORDL(JROF)&
         &+PVRL5(JROF,JLEV)*PNORDM(JROF))*ZSPHSV5
        ZINT=( PURL(JROF,JLEV)*PNORDL(JROF)&
         &+PVRL(JROF,JLEV)*PNORDM(JROF))*ZSPHSV5 + &
         &( PURL5(JROF,JLEV)*PNORDL(JROF)&
         &+PVRL5(JROF,JLEV)*PNORDM(JROF))*ZSPHSV
        PSINLA5(JROF,JLEV)= PGEMU(JROF)*PCOPHI5(JROF,JLEV)- &
         & ZINT5*PGSQM2(JROF)
        PSINLA(JROF,JLEV)= PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO5(JROF,JLEV)= PGSQM2(JROF)*PCOPHI5(JROF,JLEV)+ &
         & ZINT5* PGEMU(JROF)
        PCOSCO(JROF,JLEV)= PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT* PGEMU(JROF)
        PSINCO5(JROF,JLEV)=-( PURL5(JROF,JLEV)*PNORDM(JROF)&
         &-PVRL5(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV5
        PSINCO(JROF,JLEV)=-( PURL(JROF,JLEV)*PNORDM(JROF)&
         &-PVRL(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV5 - &
         & ( PURL5(JROF,JLEV)*PNORDM(JROF)&
         &-PVRL5(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV

!               computations on a vertical.

        ZWF5(JROF,JLEV)=PWRL5(JROF,JLEV)
        ZWF(JROF,JLEV)=PWRL(JROF,JLEV)
        ZLEVO5=PVETAF(JLEV)-PDT*PWRL5(JROF,JLEV)
        ZLEVO=-PDT*PWRL(JROF,JLEV)
        IF (ZLEVO5 <= ZLEVT) THEN
          ZLEVO5=ZLEVT
          ZLEVO=_ZERO_
        ELSEIF (ZLEVO5 >= ZLEVB) THEN
          ZLEVO5=ZLEVB
          ZLEVO=_ZERO_
        ENDIF
        IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
          PLEV5(JROF,JLEV)=ZLEVO5
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV5(JROF,JLEV)=_HALF_*(ZLEVO5+PVETAF(JLEV))
          PLEV(JROF,JLEV)=_HALF_*ZLEVO
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!               ZPU,ZPV are the coordinates of VM in the local repere
!               related to G.

        IF(LDSETTLS) THEN
          ZPU5= _HALF_*(PR5(JROF,JLEV)*ZUF5(JROF,JLEV)&
           &+PS5(JROF,JLEV)*ZVF5(JROF,JLEV)&
           &+PURL5(JROF,JLEV)*PNORDM(JROF)&
           &-PVRL5(JROF,JLEV)*PNORDL(JROF))
          ZPU= _HALF_*(PR(JROF,JLEV)*ZUF5(JROF,JLEV)&
           &+PR5(JROF,JLEV)*ZUF(JROF,JLEV)&
           &+PS(JROF,JLEV)*ZVF5(JROF,JLEV)&
           &+PS5(JROF,JLEV)*ZVF(JROF,JLEV)&
           &+PURL(JROF,JLEV)*PNORDM(JROF)&
           &-PVRL(JROF,JLEV)*PNORDL(JROF))
          ZPV5=_HALF_*(-PS5(JROF,JLEV)*ZUF5(JROF,JLEV)&
           &+PR5(JROF,JLEV)*ZVF5(JROF,JLEV)&
           &+PURL5(JROF,JLEV)*PNORDL(JROF)&
           &+PVRL5(JROF,JLEV)*PNORDM(JROF))
          ZPV=_HALF_*(-PS(JROF,JLEV)*ZUF5(JROF,JLEV)&
           &-PS5(JROF,JLEV)*ZUF(JROF,JLEV)&
           &+PR(JROF,JLEV)*ZVF5(JROF,JLEV)&
           &+PR5(JROF,JLEV)*ZVF(JROF,JLEV)&
           &+PURL(JROF,JLEV)*PNORDL(JROF)&
           &+PVRL(JROF,JLEV)*PNORDM(JROF))
          ZWF5(JROF,JLEV)=_HALF_*(ZWF5(JROF,JLEV)+PWRL5(JROF,JLEV))
          ZWF(JROF,JLEV)=_HALF_*(ZWF(JROF,JLEV)+PWRL(JROF,JLEV))
        ELSE
          ZPU5= PR5(JROF,JLEV)*ZUF5(JROF,JLEV)&
           &+PS5(JROF,JLEV)*ZVF5(JROF,JLEV)
          ZPU= PR(JROF,JLEV)*ZUF5(JROF,JLEV)&
           &+PR5(JROF,JLEV)*ZUF(JROF,JLEV)&
           &+PS(JROF,JLEV)*ZVF5(JROF,JLEV)&
           &+PS5(JROF,JLEV)*ZVF(JROF,JLEV)
          ZPV5=-PS5(JROF,JLEV)*ZUF5(JROF,JLEV)&
           &+PR5(JROF,JLEV)*ZVF5(JROF,JLEV)
          ZPV=-PS(JROF,JLEV)*ZUF5(JROF,JLEV)&
           &-PS5(JROF,JLEV)*ZUF(JROF,JLEV)&
           &+PR(JROF,JLEV)*ZVF5(JROF,JLEV)&
           &+PR5(JROF,JLEV)*ZVF(JROF,JLEV)
        ENDIF
        ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
        ZNOR2             =_TWO_*(ZPU*ZPU5+ZPV*ZPV5)
        IF(JITER == KITER) THEN
          PCOPHI5(JROF,JLEV) =_ONE_-PDTS22*ZNOR25
          PCOPHI(JROF,JLEV) =-PDTS22*ZNOR2
          ZSPHSV5           =PDTSA*(_ONE_-PDTS62*ZNOR25)
          ZSPHSV            =-PDTSA*PDTS62*ZNOR2
        ELSE
          PCOPHI5(JROF,JLEV) =_ONE_-ZDTS22*ZNOR25
          PCOPHI(JROF,JLEV) =-ZDTS22*ZNOR2
          ZSPHSV5           =ZDTSA*(_ONE_-ZDTS62*ZNOR25)
          ZSPHSV            =-ZDTSA*ZDTS62*ZNOR2
        ENDIF
        ZINT5             =ZPV5*ZSPHSV5
        ZINT              =ZPV*ZSPHSV5+ZPV5*ZSPHSV
        PSINLA5(JROF,JLEV) = PGEMU(JROF)*PCOPHI5(JROF,JLEV)&
         &-ZINT5*PGSQM2(JROF)
        PSINLA(JROF,JLEV) = PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO5(JROF,JLEV) = PGSQM2(JROF)*PCOPHI5(JROF,JLEV)&
         &+ZINT5* PGEMU(JROF)
        PCOSCO(JROF,JLEV) = PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT*PGEMU(JROF)
        PSINCO5(JROF,JLEV) =-ZPU5*ZSPHSV5
        PSINCO(JROF,JLEV) =-ZPU*ZSPHSV5-ZPU5*ZSPHSV

!               computations on a vertical.

        ZLEVO5=PVETAF(JLEV)-PDT*ZWF5(JROF,JLEV)
        ZLEVO=-PDT*ZWF(JROF,JLEV)
        IF (ZLEVO5 <= ZLEVT) THEN
          ZLEVO5=ZLEVT
          ZLEVO=_ZERO_
        ELSEIF (ZLEVO5 >= ZLEVB) THEN
          ZLEVO5=ZLEVB
          ZLEVO=_ZERO_
        ENDIF
        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          PLEV5(JROF,JLEV)=ZLEVO5
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV5(JROF,JLEV)=_HALF_*(ZLEVO5+PVETAF(JLEV))
          PLEV(JROF,JLEV)=_HALF_*ZLEVO
        ENDIF

      ENDDO
    ENDDO

  ENDIF


!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

!         If (LDSETTLS=T or LDELTRA=T)
!         and JITER < KITER the wind is interpolated at
!         the origin point "O" instead of at the medium point "M".
!         In the other cases the wind is interpolated at "M".

    IWISA(1)=1
    IWISA(2)=3
    IROT=1

    CALL LARCINATL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
     &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,KBUF,KSTABUF &
     &,IWISA,IROT,LDPLANE &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
     &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,PURL0,PVRL0,PWRL0 &
     &,PURL05,PVRL05,PWRL05 &
     &,PLON,PLAT &
     &,PR,PS &
     &,ZUF,ZVF,ZWF &
     &,PLON5,PLAT5 &
     &,PR5,PS5 &
     &,ZUF5,ZVF5,ZWF5 &
     &,KL0,KLH0,PDLO &
     &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
     &,PDLO5 &
     &,PDLAT5,PCLA5,PDVER5,PVINTW5)

  ENDIF

ENDDO

RETURN
END SUBROUTINE LARMESTL
