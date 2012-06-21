SUBROUTINE LARMESAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN &
          &,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP,KVSEPC,KVSEPL &
          &,KVLAG,KWLAG,KTLAG &
          &,KITER,LDPLANE,LDSETTLS &
          &,LDELTRA,LDADVO3 &
          &,KFLDSLB1,KSLB1,PSLBUF1 &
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
          &,PWF &
          &,PLON5,PLAT5 &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
          &,PR5,PS5 &
          &,PUF5,PVF5,PWF5 &
          &,KLOCK,CDLOCK)

#include "tsmbkind.h"

USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *LARMESAD - semi-LAgrangian scheme:  (adjoint version)
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.

!     Remark: AD code matches with an old version of the direct + TL
!     code where "LAPINE" had not yen been splitted into LAPINEA+LAPINEB.
!     Rewriting (using LAPINEAAD+LAPINEBAD) and cleaning (especially
!     comments and declaration of dummy arguments) has to be done
!     in the future.

!**   Interface.
!     ----------
!        *CALL* *LARMESAD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTGLO  - global offset into nproma buffer.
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
!          KFPASS  - number of passive scalars.
!          KULOUT  - output logical unit.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVSEPC  - vertical separation for use in LARCINAD (cubic interp.)
!          KVSEPL  - vertical separation for use in LARCINAD (linear interp.)
!          KVLAG   - Switch for discretization of continuity equation.
!          KWLAG   - Switch for discretization of momentum equation.
!          KTLAG   - Switch for discretization of temperature equation.
!          KITER   - Number of iterations for computing the medium point.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDADVO3 - .T. if advection of thermodynamic ozone.
!          KFLDSLB1- second dimension of PSLBUF1
!          KSLB1   - third dimension of PSLBUF1
! --------------------  trajectory variables  --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot"-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind.
!          PVRL5   - V-component of the wind.
!          PWRL5   - "etadot"-component of the wind.
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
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
!          PR5     - first element of the wind displacement matrix.
!          PS5     - second element of the wind displacement matrix.
!          PUF5    - Zonal velocity at the medium point necessary to
!                    find the positions of the medium and origin points.
!          PVF5    - Meridional velocity at the medium point necessary to
!                    find the positions of the medium and origin points.
!          PWF5    - Vertical velocity at the medium point necessary to
!                    find the positions of the medium and origin points.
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
!          PMUCEN  - sine of the geographical latitude of the stratching pole.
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
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.

!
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
!          PSLBUF1 - semi-Lagrangian buffers for interpolations.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - "etadot"-component of the wind, to be interpolated.
!          PURL    - U-component of the wind.
!          PVRL    - V-component of the wind.
!          PWRL    - "etadot"-component of the wind.
!          PWF     - Vertical velocity at the medium point necessary to
!                    find the positions of the medium and origin points.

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
!        Calls  LARCINAD.
!        Is called by LAPINEAD (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 99/10/11
!      Modified 00-02-09 by C. Temperton: changed call to LARCINAD
!      Modified 00-06-12 by C. Temperton: Bugfixes related to vertical
!                                         bounding of medium point.
!      Modified 00-06-15 by C. Temperton: KVSEP -> KVSEPC,KVSEPL.
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTGLO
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
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KULOUT
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KVSEPC
INTEGER_M,INTENT(IN) ::  KVSEPL
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
INTEGER_M,INTENT(IN) ::  KITER
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDELTRA
LOGICAL,INTENT(IN) ::  LDADVO3
INTEGER_M,INTENT(IN) ::  KFLDSLB1
INTEGER_M,INTENT(IN) ::  KSLB1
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
REAL_B,INTENT(IN) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PR (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PS (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLON5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOSCO5(KPROMA,KFLEV,KITER)
REAL_B,INTENT(IN) ::  PSINCO5(KPROMA,KFLEV,KITER)
REAL_B,INTENT(IN) ::  PSINLA5(KPROMA,KFLEV,KITER)
REAL_B,INTENT(IN) ::  PCOPHI5(KPROMA,KFLEV,KITER)
REAL_B,INTENT(IN) ::  PLEV5  (KPROMA,KFLEV,KITER)
REAL_B,INTENT(IN) ::  PR5 (KPROMA,KFLEV,KITER-1)
REAL_B,INTENT(IN) ::  PS5 (KPROMA,KFLEV,KITER-1)
REAL_B,INTENT(IN) ::  PUF5(KPROMA,KFLEV,KITER-1)
REAL_B,INTENT(IN) ::  PVF5(KPROMA,KFLEV,KITER-1)
REAL_B,INTENT(IN) ::  PWF5(KPROMA,KFLEV,KITER-1)

!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PLEV  (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSLBUF1(KASLB1,KFLDSLB1,KSLB1)
REAL_B,INTENT(INOUT) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PURL(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVRL(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PWRL(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PWF(KPROMA,KFLEV)
INTEGER_M :: KLOCK(7)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     LOCAL:
REAL_B :: ZUF(KPROMA,KFLEV)
REAL_B :: ZVF(KPROMA,KFLEV)
REAL_B :: ZR(KPROMA,KFLEV)
REAL_B :: ZS(KPROMA,KFLEV)
INTEGER_M :: IWISA(4)
INTEGER_M :: IXLAG(6)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IROT, JITER, JLEV, JROF, IINC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2TLFFM

!     LOCAL REAL SCALARS
REAL_B :: ZC0, ZCL0,&
          &ZDP, ZDP0, ZDTS22, ZDTS62, ZDTSA, &
          &ZINT, &
          &ZLEVB, ZLEVO, ZLEVT,  &
          &ZNOR2, ZO30, &
          &ZO3L0, ZO3LP9, ZO3P9, ZPU, ZPV, ZQ0, &
          &ZQL0, ZQLP9, ZQP9, &
          &ZSPHSV, ZSV0, &
          &ZSVL0, ZT0, ZTL0, ZTLP9, ZTP9, &
          &ZU0, ZUL0, ZULP9, ZUP9, &
          &ZV0, ZVL0, ZVLP9, &
          &ZVP9, &
          &ZZUZ0, ZZVZ0, &
          &ZUL05, ZVL05, ZTL05, ZQL05, ZO3L05, ZCL05, &
          &ZDP5, ZDP05, ZU05, ZV05, ZT05, ZQ05, ZO305, ZC05, &
          &ZZUZ05, ZZVZ05, &
          &ZNOR25, ZSPHSV5, &
          &ZPU5, ZPV5

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARMESAD') CALL ABOR1('LARMESAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

IWISA(3)=0
IWISA(4)=0

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG

IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
  ZDTS22=PDTS22*4
  ZDTSA=PDTSA*2
  ZDTS62=PDTS62*4
ELSE
  ZDTS22=PDTS22
  ZDTSA=PDTSA
  ZDTS62=PDTS62
ENDIF

LL2TLFFM=.FALSE.

ZLEVT=PVETAF(0)
ZLEVB=PVETAF(KFLEV+1)

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.       (Adjoint)
!              -----------

DO JITER=KITER,1,-1


!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

!         If (LDSETTLS=T or LDELTRA=T)
!         and JITER < KITER the wind is interpolated at
!         the origin point "O" instead of at the medium point "M".
!         In the other cases the wind is interpolated at "M".

    IWISA(1)=1
    IWISA(2)=3
    IROT=1
! Compute number of updates for LARCINAD:
! 3D-linear interpolations, 8 each :
    IINC=24

!          Warning: ZUL0,ZVL0,ZTL0,ZQL0,
!                   ZO3L0,ZLL0,ZIL0,ZAL0,ZSVL0,ZCL0,
!                   ZDP,ZDP0,
!                   ZU0,ZV0,ZT0,ZQ0,
!                   ZO30,ZL0,ZI0,ZA0,ZSV0,ZC0,
!                   ZZUZ0,ZZVZ0,
!                   ZULP9,ZVLP9,ZTLP9,ZQLP9,ZLLP9,ZILP9,ZALP9,ZO3LP9
!                   ZUP9,ZVP9,ZTP9,ZQP9,ZLP9,ZIP9,ZAP9,ZO3P9,
!                   ZUL05,ZVL05,ZTL05,ZQL05,ZO3L05,ZCL05,
!                   ZDP5,ZDP05,ZU05,ZV05,ZT05,ZQ05,ZO305,ZC05,
!                   ZZUZ05,ZZVZ05

!                   are not used in this call of LARCINAD.

    CALL LARCINAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
     &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,KFPASS,KBUF,KSTABUF,KBUFP &
     &,IWISA,IXLAG,IROT,KVSEPC,KVSEPL,LDPLANE &
     &,.FALSE.,LDADVO3,LL2TLFFM &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
     &,PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER) &
     &,PSINLA5(1,1,JITER),PCOPHI5(1,1,JITER),PLEV5(1,1,JITER) &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,IINC,KFLDSLB1,KSLB1,PSLBUF1 &
     &,PURL0,PVRL0,PWRL0 &
     &,ZUL0,ZVL0,ZUL0,ZVL0,ZTL0,ZTL0,ZQL0 &
     &,ZO3L0,ZSVL0,ZCL0,ZCL0 &
     &,PURL05,PVRL05,PWRL05 &
     &,ZUL05,ZVL05,ZUL05,ZVL05,ZTL05,ZTL05,ZQL05 &
     &,ZO3L05,ZCL05,ZCL05 &
     &,PLON,PLAT &
     &,ZR,ZS &
     &,ZUF,ZVF,PWF,ZDP,ZDP0 &
     &,ZU0,ZV0,ZT0,ZQ0 &
     &,ZO30,ZSV0,ZC0 &
     &,ZZUZ0,ZZVZ0 &
     &,PLON5,PLAT5 &
     &,PR5(1,1,JITER),PS5(1,1,JITER) &
     &,PUF5(1,1,JITER),PVF5(1,1,JITER),PWF5(1,1,JITER),ZDP5,ZDP05 &
     &,ZU05,ZV05,ZT05,ZQ05 &
     &,ZO305,ZC05 &
     &,ZZUZ05,ZZVZ05 &
     &,ZULP9,ZVLP9,ZTLP9,ZQLP9,ZO3LP9 &
     &,ZUP9,ZVP9,ZTP9,ZQP9,ZO3P9 &
     &,KLOCK,'LARCINAD')

  ENDIF

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

!       Computation of the norm of the real wind vector.
!       Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
!       then computation of the coordinates of the medium point "M".
!       If (LDSETTLS=T or LDELTRA=T)
!       and JITER < KITER the origin point "O" is computed
!       instead of the medium point "M", and "M" is computed only at
!       the last iteration (JITER = KITER).

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!               computations on horizontal plans.

        ZNOR25=( PURL5(JROF,JLEV)*PURL5(JROF,JLEV)&
         &+PVRL5(JROF,JLEV)*PVRL5(JROF,JLEV) )
        ZSPHSV5=ZDTSA*(_ONE_-ZDTS62*ZNOR25)

        ZSPHSV=-( PURL5(JROF,JLEV)*PNORDM(JROF)&
         &-PVRL5(JROF,JLEV)*PNORDL(JROF) )*PSINCO(JROF,JLEV)
        PURL(JROF,JLEV)=PURL(JROF,JLEV)&
         &-ZSPHSV5*PNORDM(JROF)*PSINCO(JROF,JLEV)
        PVRL(JROF,JLEV)=PVRL(JROF,JLEV)&
         &+ZSPHSV5*PNORDL(JROF)*PSINCO(JROF,JLEV)
        ZINT=PGEMU(JROF)*PCOSCO(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)&
         &+PGSQM2(JROF)*PCOSCO(JROF,JLEV)
        ZINT=ZINT-PGSQM2(JROF)*PSINLA(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)&
         &+PGEMU(JROF)* PSINLA(JROF,JLEV)
        ZSPHSV=ZSPHSV+( PURL5(JROF,JLEV)*PNORDL(JROF)&
         &+PVRL5(JROF,JLEV)*PNORDM(JROF) )*ZINT
        PURL(JROF,JLEV)=PURL(JROF,JLEV)+ZSPHSV5*PNORDL(JROF)*ZINT
        PVRL(JROF,JLEV)=PVRL(JROF,JLEV)+ZSPHSV5*PNORDM(JROF)*ZINT
        ZNOR2=-ZDTSA*ZDTS62*ZSPHSV
        ZNOR2=ZNOR2-ZDTS22*PCOPHI(JROF,JLEV)
        PURL(JROF,JLEV)=PURL(JROF,JLEV)+_TWO_*PURL5(JROF,JLEV)*ZNOR2
        PVRL(JROF,JLEV)=PVRL(JROF,JLEV)+_TWO_*PVRL5(JROF,JLEV)*ZNOR2
        PSINCO(JROF,JLEV)=_ZERO_
        PCOSCO(JROF,JLEV)=_ZERO_
        PSINLA(JROF,JLEV)=_ZERO_
        PCOPHI(JROF,JLEV)=_ZERO_

!               computations on a vertical.

        IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
          ZLEVO=PLEV(JROF,JLEV)
        ELSE
          ZLEVO=_HALF_*PLEV(JROF,JLEV)
        ENDIF
! Use of <=, >= is necessary here because PLEV5 has already been
! bounded!
        IF (PLEV5(JROF,JLEV,JITER) <= ZLEVT) THEN
          ZLEVO=_ZERO_
        ELSEIF (PLEV5(JROF,JLEV,JITER) >= ZLEVB) THEN
          ZLEVO=_ZERO_
        ENDIF
        PWRL(JROF,JLEV)=PWRL(JROF,JLEV)-PDT*ZLEVO
        PLEV(JROF,JLEV)=_ZERO_

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!               ZPU,ZPV are the coordinates of VM in the local repere
!               related to G.

        IF(LDSETTLS) THEN
          ZPU5= _HALF_*(PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           &+PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           &+PURL5(JROF,JLEV)*PNORDM(JROF)&
           &-PVRL5(JROF,JLEV)*PNORDL(JROF))
          ZPV5=_HALF_*(-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           &+PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           &+PURL5(JROF,JLEV)*PNORDL(JROF)&
           &+PVRL5(JROF,JLEV)*PNORDM(JROF))
        ELSE
          ZPU5= PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           &+PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)
          ZPV5=-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           &+PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)
        ENDIF
        ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
        IF(JITER == KITER) THEN
          ZSPHSV5           =PDTSA*(_ONE_-PDTS62*ZNOR25)
        ELSE
          ZSPHSV5           =ZDTSA*(_ONE_-ZDTS62*ZNOR25)
        ENDIF

        ZPU=-ZSPHSV5*PSINCO(JROF,JLEV)
        ZSPHSV=-ZPU5*PSINCO(JROF,JLEV)
        ZINT=PGEMU(JROF)*PCOSCO(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)&
         &+PGSQM2(JROF)*PCOSCO(JROF,JLEV)
        ZINT=ZINT-PGSQM2(JROF)*PSINLA(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)&
         &+PGEMU(JROF)*PSINLA(JROF,JLEV)
        ZSPHSV=ZSPHSV+ZPV5*ZINT
        ZPV=ZSPHSV5*ZINT
        IF (JITER == KITER) THEN
          ZNOR2=-PDTSA*PDTS62*ZSPHSV-PDTS22*PCOPHI(JROF,JLEV)
        ELSE
          ZNOR2=-ZDTSA*ZDTS62*ZSPHSV-ZDTS22*PCOPHI(JROF,JLEV)
        ENDIF
        ZPU=ZPU+_TWO_*ZPU5*ZNOR2
        ZPV=ZPV+_TWO_*ZPV5*ZNOR2
        IF(LDSETTLS) THEN
          ZR(JROF,JLEV)=_HALF_*(PUF5(JROF,JLEV,JITER-1)*ZPU&
           &+PVF5(JROF,JLEV,JITER-1)*ZPV)
          ZS(JROF,JLEV)=_HALF_*(PVF5(JROF,JLEV,JITER-1)*ZPU&
           &-PUF5(JROF,JLEV,JITER-1)*ZPV)
          ZUF(JROF,JLEV)=_HALF_*(PR5(JROF,JLEV,JITER-1)*ZPU&
           &-PS5(JROF,JLEV,JITER-1)*ZPV)
          ZVF(JROF,JLEV)=_HALF_*(PS5(JROF,JLEV,JITER-1)*ZPU&
           &+PR5(JROF,JLEV,JITER-1)*ZPV)
          PURL(JROF,JLEV)=PURL(JROF,JLEV)&
           &+_HALF_*(PNORDM(JROF)*ZPU+PNORDL(JROF)*ZPV)
          PVRL(JROF,JLEV)=PVRL(JROF,JLEV)&
           &+_HALF_*(PNORDM(JROF)*ZPV-PNORDL(JROF)*ZPU)
        ELSE
          ZR(JROF,JLEV)=PUF5(JROF,JLEV,JITER-1)*ZPU&
           &+PVF5(JROF,JLEV,JITER-1)*ZPV
          ZS(JROF,JLEV)=PVF5(JROF,JLEV,JITER-1)*ZPU&
           &-PUF5(JROF,JLEV,JITER-1)*ZPV
          ZUF(JROF,JLEV)=PR5(JROF,JLEV,JITER-1)*ZPU&
           &-PS5(JROF,JLEV,JITER-1)*ZPV
          ZVF(JROF,JLEV)=PS5(JROF,JLEV,JITER-1)*ZPU&
           &+PR5(JROF,JLEV,JITER-1)*ZPV
        ENDIF

        PSINCO(JROF,JLEV)=_ZERO_
        PCOSCO(JROF,JLEV)=_ZERO_
        PSINLA(JROF,JLEV)=_ZERO_
        PCOPHI(JROF,JLEV)=_ZERO_

!               computations on a vertical.

        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          ZLEVO=PLEV(JROF,JLEV)
        ELSE
          ZLEVO=_HALF_*PLEV(JROF,JLEV)
        ENDIF
! Use of <=, >= is necessary here because PLEV5 has already been
! bounded!
        IF (PLEV5(JROF,JLEV,JITER) <= ZLEVT) THEN
          ZLEVO=_ZERO_
        ELSEIF (PLEV5(JROF,JLEV,JITER) >= ZLEVB) THEN
          ZLEVO=_ZERO_
        ENDIF
        PWF(JROF,JLEV)=-PDT*ZLEVO
        IF (LDSETTLS) THEN
          PWRL(JROF,JLEV)=PWRL(JROF,JLEV)+_HALF_*PWF(JROF,JLEV)
          PWF(JROF,JLEV)=_HALF_*PWF(JROF,JLEV)
        ENDIF
        PLEV(JROF,JLEV)=_ZERO_

      ENDDO
    ENDDO

  ENDIF


ENDDO

RETURN
END SUBROUTINE LARMESAD
