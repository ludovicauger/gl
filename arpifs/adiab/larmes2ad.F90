SUBROUTINE LARMES2AD(KASLB1,KPROMA,KSTART,KPROF,KGLN &
          &,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KULOUT,KBUF,KSTABUF,KBUFP &
          &,KVLAG,KWLAG &
          &,KITER,LDPLANE,LDSETTLS &
          &,LDELTRA,KFLDSLB1,KSLB1,PSLBUF1 &
          &,PURL0,PVRL0,PURL,PVRL &
          &,PURL05,PVRL05,PURL5,PVRL5 &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PDTSA,PDTS62,PDTS22,PDT &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PNORDL,PNORDM &
          &,PLON,PLAT,PCOSCO,PSINCO &
          &,PSINLA,PCOPHI,PR,PS &
          &,PLON5,PLAT5,PCOSCO5,PSINCO5 &
          &,PSINLA5,PCOPHI5,PR5,PS5,PUF5,PVF5 &
          &,CDLOCK)


#include "tsmbkind.h"

USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *LARMES2AD - semi-LAgrangian scheme:  (adjoint version)
!                Research of the MEdium point on the Sphere (2-d model)

!     Purpose.
!     --------

!     The computation of the location of the medium point I of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.

!**   Interface.
!     ----------
!        *CALL* *LARMES2AD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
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
!          KULOUT  - Output logical unity.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVLAG   - Switch for different discretizations of continuity
!                    equation.
!          KWLAG   - Switch for different discretizations of momentum
!                    equations.
!          KITER   - Number of iterations for computing the medium
!                    point.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- switch: .T. = SETTLS two-time-level scheme
!          LDELTRA - switch: .T. = "elegant" algorithm to find origin point
!          KFLDSLB1- second dimension of PSLBUF1
!          KSLB1   - third dimension of PSLBUF1
!----------------------trajectory variables-----------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind.
!          PVRL5   - V-component of the wind.
!-----------------------------------------------------------------------
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PDTSA   - (Delta t/a)
!          PDTS62  - (Delta t/a)*(Delta t/a)/6
!          PDTS22  - (Delta t/a)*(Delta t/a)/2
!          PDT     - For leap-frog scheme (three-time level scheme):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the
!                    pole.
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

!        INPUT, INPUT/OUTPUT or OUTPUT corresponding to INPUT/OUTPUT
!        in the TL code:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
!----------------------trajectory variables-----------------------------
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
!          PR5     - first element of the wind displacement matrix.
!          PS5     - second element of the wind displacement matrix.
!          PUF5    - interpolated U-component of the wind
!          PVF5    - interpolated V-component of the wind
!----------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PSLBUF1 - semi-Lagrangian buffers for interpolations.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PURL    - U-component of the wind.
!          PVRL    - V-component of the wind.
!-----------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls  LARCIN2AD.
!        Is called by LADINEAD (2D shallow water model).

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!     Original : 98/10/21
!     Modified 98-12-23 by C.Temperton: Cleaning, following LARMES2.
!     Modified 99-01-06 by C.Temperton: NVLAG=1 option added.
!     Modified 99-01-11 by C.Temperton: KITER>1 option added.
!     Modified 00-03-06 by C.Temperton: Repairs following optimization
!                                       of 3-D semi-Lagrangian adjoint
!     Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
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
INTEGER_M,INTENT(IN) ::  KULOUT
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KITER
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDELTRA
INTEGER_M,INTENT(IN) ::  KFLDSLB1
INTEGER_M,INTENT(IN) ::  KSLB1
REAL_B,INTENT(IN) :: PURL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PURL5(KPROMA)
REAL_B,INTENT(IN) :: PVRL5(KPROMA)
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
REAL_B,INTENT(IN) :: PNORDL(KPROMA)
REAL_B,INTENT(IN) :: PNORDM(KPROMA)

! * INPUT, INPUT/OUTPUT or OUTPUT corresponding to INPUT/OUTPUT
!   in the TL code:
REAL_B,INTENT(IN) :: PLON(KPROMA)
REAL_B,INTENT(IN) :: PLAT(KPROMA)
REAL_B,INTENT(INOUT) :: PCOSCO(KPROMA)
REAL_B,INTENT(INOUT) :: PSINCO(KPROMA)
REAL_B,INTENT(INOUT) :: PSINLA(KPROMA)
REAL_B,INTENT(INOUT) :: PCOPHI(KPROMA)
REAL_B,INTENT(INOUT) :: PR (KPROMA)
REAL_B,INTENT(INOUT) :: PS (KPROMA)
REAL_B,INTENT(OUT) :: PLON5(KPROMA)
REAL_B,INTENT(OUT) :: PLAT5(KPROMA)
REAL_B,INTENT(IN) :: PCOSCO5(KPROMA,KITER)
REAL_B,INTENT(IN) :: PSINCO5(KPROMA,KITER)
REAL_B,INTENT(IN) :: PSINLA5(KPROMA,KITER)
REAL_B,INTENT(IN) :: PCOPHI5(KPROMA,KITER)
REAL_B,INTENT(IN) :: PR5(KPROMA,KITER)
REAL_B,INTENT(IN) :: PS5(KPROMA,KITER)
REAL_B,INTENT(IN) :: PUF5(KPROMA,KITER)
REAL_B,INTENT(IN) :: PVF5(KPROMA,KITER)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PSLBUF1(KASLB1,KFLDSLB1,KSLB1)
REAL_B,INTENT(INOUT) :: PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) :: PURL(KPROMA)
REAL_B,INTENT(INOUT) :: PVRL(KPROMA)

! * INPUT-TEST:
CHARACTER*9,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZUF(KPROMA)
REAL_B :: ZVF(KPROMA)
REAL_B :: ZR(KPROMA)
REAL_B :: ZS(KPROMA)

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IWISA(4)
INTEGER_M :: IXLAG(6)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IINC, IROT, JITER, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZC0, ZC05, ZCL0, ZCL05, ZDTS22, ZDTS62,&
          &ZDTSA, ZINT, ZNOR2, ZNOR25, ZPU, ZPU5, ZPV, &
          &ZPV5, ZSPHSV, ZSPHSV5, ZU0, ZU05, ZUL0, &
          &ZUL05, ZV0, ZV05, ZVL0, &
          &ZVL05, ZZUZ0, ZZVZ0

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARMES2AD') CALL ABOR1('LARMES2AD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------


IWISA(3)=0
IWISA(4)=0

IXLAG(1)=KVLAG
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

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.    (Adjoint)
!              -----------

DO JITER=KITER,1,-1

!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "I".

  IF(JITER /= KITER) THEN

    IWISA(1)=1
    IWISA(2)=2
    IROT=1

!          Warning: ZUL0,ZVL0,ZCL0,
!                   ZU0,ZV0,ZC0,
!                   ZZUZ0,ZZVZ0
!                   are not used in this call of LARCIN2.

!   * Compute number of updates for LARCIN2AD:
    IINC=8

    CALL LARCIN2AD(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN &
     &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,KBUF,KSTABUF,KBUFP &
     &,IWISA,IXLAG,IROT,LDPLANE &
     &,IINC,KFLDSLB1,KSLB1,PSLBUF1 &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI &
     &,PCOSCO5(1,JITER),PSINCO5(1,JITER)&
     &,PSINLA5(1,JITER),PCOPHI5(1,JITER)&
     &,PURL0,PVRL0 &
     &,ZUL0,ZVL0,ZCL0,ZUL0,ZVL0,ZCL0 &
     &,PURL05,PVRL05 &
     &,ZUL05,ZVL05,ZCL05,ZUL05,ZVL05,ZCL05 &
     &,PLON,PLAT &
     &,ZR,ZS &
     &,ZUF,ZVF &
     &,ZU0,ZV0,ZC0 &
     &,PLON5,PLAT5 &
     &,PR5(1,JITER),PS5(1,JITER)&
     &,PUF5(1,JITER),PVF5(1,JITER)&
     &,ZU05,ZV05,ZC05 &
     &,ZZUZ0,ZZVZ0 &
     &,'LARCIN2AD')

  ENDIF

  IF (JITER == 1) THEN

    DO JROF=KSTART,KPROF

!             computations on horizontal plans.

      ZNOR25= ( PURL5(JROF)*PURL5(JROF)+PVRL5(JROF)*PVRL5(JROF) )
      ZSPHSV5          =ZDTSA*(_ONE_-ZDTS62*ZNOR25)

      ZSPHSV=-( PURL5(JROF)*PNORDM(JROF)&
       &-PVRL5(JROF)*PNORDL(JROF) )*PSINCO(JROF)
      PURL(JROF)=PURL(JROF)-ZSPHSV5*PNORDM(JROF)*PSINCO(JROF)
      PVRL(JROF)=PVRL(JROF)+ZSPHSV5*PNORDL(JROF)*PSINCO(JROF)
      ZINT=PGEMU(JROF)*PCOSCO(JROF)
      PCOPHI(JROF)=PCOPHI(JROF)+PGSQM2(JROF)*PCOSCO(JROF)
      ZINT=ZINT-PGSQM2(JROF)*PSINLA(JROF)
      PCOPHI(JROF)=PCOPHI(JROF)+PGEMU(JROF)* PSINLA(JROF)
      ZSPHSV=ZSPHSV+( PURL5(JROF)*PNORDL(JROF)&
       &+PVRL5(JROF)*PNORDM(JROF) )*ZINT
      PURL(JROF)=PURL(JROF)+ZSPHSV5*PNORDL(JROF)*ZINT
      PVRL(JROF)=PVRL(JROF)+ZSPHSV5*PNORDM(JROF)*ZINT
      ZNOR2=-ZDTSA*ZDTS62*ZSPHSV
      ZNOR2=ZNOR2-ZDTS22*PCOPHI(JROF)
      PURL(JROF)=PURL(JROF)+_TWO_*PURL5(JROF)*ZNOR2
      PVRL(JROF)=PVRL(JROF)+_TWO_*PVRL5(JROF)*ZNOR2
      PSINCO(JROF)=_ZERO_
      PCOSCO(JROF)=_ZERO_
      PSINLA(JROF)=_ZERO_
      PCOPHI(JROF)=_ZERO_

    ENDDO

  ELSE

    DO JROF=KSTART,KPROF

!             ZPU,ZPV are the coordinates of VM in the local repere
!             related to G.

      IF(LDSETTLS) THEN
        ZPU5= _HALF_*(PR5(JROF,JITER-1)*PUF5(JROF,JITER-1)&
         &+PS5(JROF,JITER-1)*PVF5(JROF,JITER-1)&
         &+PURL5(JROF)*PNORDM(JROF)&
         &-PVRL5(JROF)*PNORDL(JROF))
        ZPV5=_HALF_*(-PS5(JROF,JITER-1)*PUF5(JROF,JITER-1)&
         &+PR5(JROF,JITER-1)*PVF5(JROF,JITER-1)&
         &+PURL5(JROF)*PNORDL(JROF)&
         &+PVRL5(JROF)*PNORDM(JROF))
      ELSE
        ZPU5= PR5(JROF,JITER-1)*PUF5(JROF,JITER-1)&
         &+PS5(JROF,JITER-1)*PVF5(JROF,JITER-1)
        ZPV5=-PS5(JROF,JITER-1)*PUF5(JROF,JITER-1)&
         &+PR5(JROF,JITER-1)*PVF5(JROF,JITER-1)
      ENDIF
      ZNOR25       =(ZPU5*ZPU5+ZPV5*ZPV5)
      IF (JITER == KITER) THEN
        ZSPHSV5      =PDTSA*(_ONE_-PDTS62*ZNOR25)
      ELSE
        ZSPHSV5      =ZDTSA*(_ONE_-ZDTS62*ZNOR25)
      ENDIF

      ZPU=-ZSPHSV5*PSINCO(JROF)
      ZSPHSV=-ZPU5*PSINCO(JROF)
      ZINT=PGEMU(JROF)*PCOSCO(JROF)
      PCOPHI(JROF)=PCOPHI(JROF)+PGSQM2(JROF)*PCOSCO(JROF)
      ZINT=ZINT-PGSQM2(JROF)*PSINLA(JROF)
      PCOPHI(JROF)=PCOPHI(JROF)+PGEMU(JROF)*PSINLA(JROF)
      ZSPHSV=ZSPHSV+ZPV5*ZINT
      ZPV=ZSPHSV5*ZINT
      IF (JITER == KITER) THEN
        ZNOR2=-PDTSA*PDTS62*ZSPHSV-PDTS22*PCOPHI(JROF)
      ELSE
        ZNOR2=-ZDTSA*ZDTS62*ZSPHSV-ZDTS22*PCOPHI(JROF)
      ENDIF
      ZPU=ZPU+_TWO_*ZPU5*ZNOR2
      ZPV=ZPV+_TWO_*ZPV5*ZNOR2
      IF(LDSETTLS) THEN
        ZR(JROF)=_HALF_*(PUF5(JROF,JITER-1)*ZPU+PVF5(JROF,JITER-1)*ZPV)
        ZS(JROF)=_HALF_*(PVF5(JROF,JITER-1)*ZPU-PUF5(JROF,JITER-1)*ZPV)
        ZUF(JROF)=_HALF_*(PR5(JROF,JITER-1)*ZPU-PS5(JROF,JITER-1)*ZPV)
        ZVF(JROF)=_HALF_*(PS5(JROF,JITER-1)*ZPU+PR5(JROF,JITER-1)*ZPV)
        PURL(JROF)=PURL(JROF)+_HALF_*(PNORDM(JROF)*ZPU+PNORDL(JROF)*ZPV)
        PVRL(JROF)=PVRL(JROF)+_HALF_*(PNORDM(JROF)*ZPV-PNORDL(JROF)*ZPU)
      ELSE
        ZR(JROF)=PUF5(JROF,JITER-1)*ZPU+PVF5(JROF,JITER-1)*ZPV
        ZS(JROF)=PVF5(JROF,JITER-1)*ZPU-PUF5(JROF,JITER-1)*ZPV
        ZUF(JROF)=PR5(JROF,JITER-1)*ZPU-PS5(JROF,JITER-1)*ZPV
        ZVF(JROF)=PS5(JROF,JITER-1)*ZPU+PR5(JROF,JITER-1)*ZPV
      ENDIF

      PSINCO(JROF)=_ZERO_
      PCOSCO(JROF)=_ZERO_
      PSINLA(JROF)=_ZERO_
      PCOPHI(JROF)=_ZERO_

    ENDDO

  ENDIF

ENDDO

RETURN
END SUBROUTINE LARMES2AD
