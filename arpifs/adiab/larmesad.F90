SUBROUTINE LARMESAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,&
 & KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KULOUT,KSTABUF,KVSEPC,KVSEPL,&
 & KVLAG,KWLAG,KTLAG,&
 & KITER,LDPLANE,LDSETTLS,&
 & LDELTRA,&
 & KFLDSLB1,PSLBUF1,&
 & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
 & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
 & PVETAF,PVETAH,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2,&
 & PDTSA,PDTS62,PDTS22,PDT,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PNORDL,PNORDM,&
 & PLON,PLAT,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PR,PS,&
 & PWF,&
 & PLON5,PLAT5,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PR5,PS5,&
 & PUF5,PVF5,PWF5,&
 & KLOCK,CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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
!          KULOUT  - output logical unit.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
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
!          KFLDSLB1- second dimension of PSLBUF1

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
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF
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
!      Modified 03-04-14 by D. Salmond FIX for event logic
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KITER 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM)               :: KSTGLO ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KDLUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KULOUT ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDELTRA 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLBUF1(KASLB1,KFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)                  :: PWRL5(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTSA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS62 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS22 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)                  :: PR(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PS(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF5(KPROMA,KFLEV,KITER-1) 
INTEGER(KIND=JPIM)               :: KLOCK(7) ! Argument NOT used
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
!     INPUT/OUTPUT:
! * INPUT-TEST:
REAL(KIND=JPRB) :: ZUF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZR(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZS(KPROMA,KFLEV)
INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IXLAG(6)

INTEGER(KIND=JPIM) :: IROT, JITER, JLEV, JROF, IINC

LOGICAL :: LL2TLFFM, LLOCK_UP

REAL(KIND=JPRB) :: ZC0(1), ZCL0(1),&
 & ZDP(1), ZDTS22, ZDTS62, ZDTSA, &
 & ZINT, &
 & ZLEVB, ZLEVO, ZLEVT,  &
 & ZNOR2, ZGFL0(1), &
 & ZGFLL0(1), ZGFLLP9(1), ZGFLP9(1), ZPU, ZPV,  &
 & ZSPHSV,  &
 & ZT0(1), ZTL0(1), ZTLP9(1), ZTP9(1), &
 & ZU0(1), ZUL0(1), ZULP9(1), ZUP9(1), &
 & ZV0(1), ZVL0(1), ZVLP9(1), &
 & ZVP9(1), &
 & ZZUZ0(1), ZZVZ0(1), &
 & ZUL05(1), ZVL05(1), ZTL05(1),  ZGFLL05(1), ZCL05(1), &
 & ZDP5(1), ZU05(1), ZV05(1), ZT05(1),  ZGFL05(1), ZC05(1), &
 & ZZUZ05(1), ZZVZ05(1), &
 & ZNOR25, ZSPHSV5, &
 & ZPU5, ZPV5  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "larcinad.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LARMESAD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LARMESAD') CALL ABOR1('LARMESAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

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
    LLOCK_UP=(JITER == 1)

!         If (LDSETTLS=T or LDELTRA=T)
!         and JITER < KITER the wind is interpolated at
!         the origin point "O" instead of at the medium point "M".
!         In the other cases the wind is interpolated at "M".

    IWISA=1
    IROT=1
! Compute number of updates for LARCINAD:
! 3D-linear interpolations, 8 each :
    IINC=24

!          Warning: ZUL0,ZVL0,ZTL0,
!                   ZGFLL0,ZCL0,
!                   ZDP,ZDP0,
!                   ZU0,ZV0,ZT0,
!                   ZGFL0,ZC0,
!                   ZZUZ0,ZZVZ0,
!                   ZULP9,ZVLP9,ZTLP9,ZGFLLP9
!                   ZUP9,ZVP9,ZTP9,ZGFLP9,
!                   ZUL05,ZVL05,ZTL05,ZGFLL05,ZCL05,
!                   ZDP5,ZDP05,ZU05,ZV05,ZT05,ZGFL05,ZC05,
!                   ZZUZ05,ZZVZ05

!                   are not used in this call of LARCINAD.

    CALL LARCINAD(KASLB1,KPROMA,KSTGLO,&
     & KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
     & KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
     & KSTABUF,&
     & IWISA,IXLAG,IROT,KVSEPC,KVSEPL,LDPLANE,&
     & .FALSE.,LL2TLFFM,&
     & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2,&
     & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
     & PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER),&
     & PSINLA5(1,1,JITER),PCOPHI5(1,1,JITER),PLEV5(1,1,JITER),&
     & PVETAF,PVETAH,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
     & IINC,KFLDSLB1,PSLBUF1,&
     & PURL0,PVRL0,PWRL0,&
     & ZUL0,ZVL0,ZUL0,ZVL0,ZTL0,ZTL0,ZGFLL0,&
     & ZCL0,ZCL0,&
     & PURL05,PVRL05,PWRL05,&
     & ZUL05,ZVL05,ZUL05,ZVL05,ZTL05,ZTL05,ZGFLL05,&
     & ZCL05,ZCL05,&
     & PLON,PLAT,&
     & ZR,ZS,&
     & ZUF,ZVF,PWF,ZDP,&
     & ZU0,ZV0,ZT0,ZGFL0,&
     & ZC0,&
     & ZZUZ0,ZZVZ0,&
     & PLON5,PLAT5,&
     & PR5(1,1,JITER),PS5(1,1,JITER),&
     & PUF5(1,1,JITER),PVF5(1,1,JITER),PWF5(1,1,JITER),ZDP5,&
     & ZU05,ZV05,ZT05,ZGFL05,&
     & ZC05,&
     & ZZUZ05,ZZVZ05,&
     & ZULP9,ZVLP9,ZTLP9,ZGFLLP9,&
     & ZUP9,ZVP9,ZTP9,ZGFLP9,&
     & KLOCK,LLOCK_UP,'LARCINAD')  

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
         & +PVRL5(JROF,JLEV)*PVRL5(JROF,JLEV) )  
        ZSPHSV5=ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)

        ZSPHSV=-( PURL5(JROF,JLEV)*PNORDM(JROF)&
         & -PVRL5(JROF,JLEV)*PNORDL(JROF) )*PSINCO(JROF,JLEV)  
        PURL(JROF,JLEV)=PURL(JROF,JLEV)&
         & -ZSPHSV5*PNORDM(JROF)*PSINCO(JROF,JLEV)  
        PVRL(JROF,JLEV)=PVRL(JROF,JLEV)&
         & +ZSPHSV5*PNORDL(JROF)*PSINCO(JROF,JLEV)  
        ZINT=PGEMU(JROF)*PCOSCO(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)&
         & +PGSQM2(JROF)*PCOSCO(JROF,JLEV)  
        ZINT=ZINT-PGSQM2(JROF)*PSINLA(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)&
         & +PGEMU(JROF)* PSINLA(JROF,JLEV)  
        ZSPHSV=ZSPHSV+( PURL5(JROF,JLEV)*PNORDL(JROF)&
         & +PVRL5(JROF,JLEV)*PNORDM(JROF) )*ZINT  
        PURL(JROF,JLEV)=PURL(JROF,JLEV)+ZSPHSV5*PNORDL(JROF)*ZINT
        PVRL(JROF,JLEV)=PVRL(JROF,JLEV)+ZSPHSV5*PNORDM(JROF)*ZINT
        ZNOR2=-ZDTSA*ZDTS62*ZSPHSV
        ZNOR2=ZNOR2-ZDTS22*PCOPHI(JROF,JLEV)
        PURL(JROF,JLEV)=PURL(JROF,JLEV)+2.0_JPRB*PURL5(JROF,JLEV)*ZNOR2
        PVRL(JROF,JLEV)=PVRL(JROF,JLEV)+2.0_JPRB*PVRL5(JROF,JLEV)*ZNOR2
        PSINCO(JROF,JLEV)=0.0_JPRB
        PCOSCO(JROF,JLEV)=0.0_JPRB
        PSINLA(JROF,JLEV)=0.0_JPRB
        PCOPHI(JROF,JLEV)=0.0_JPRB

!               computations on a vertical.

        IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
          ZLEVO=PLEV(JROF,JLEV)
        ELSE
          ZLEVO=0.5_JPRB*PLEV(JROF,JLEV)
        ENDIF
! Use of <=, >= is necessary here because PLEV5 has already been
! bounded!
        IF (PLEV5(JROF,JLEV,JITER) <= ZLEVT) THEN
          ZLEVO=0.0_JPRB
        ELSEIF (PLEV5(JROF,JLEV,JITER) >= ZLEVB) THEN
          ZLEVO=0.0_JPRB
        ENDIF
        PWRL(JROF,JLEV)=PWRL(JROF,JLEV)-PDT*ZLEVO
        PLEV(JROF,JLEV)=0.0_JPRB

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!               ZPU,ZPV are the coordinates of VM in the local repere
!               related to G.

        IF(LDSETTLS) THEN
          ZPU5= 0.5_JPRB*(PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PURL5(JROF,JLEV)*PNORDM(JROF)&
           & -PVRL5(JROF,JLEV)*PNORDL(JROF))  
          ZPV5=0.5_JPRB*(-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PURL5(JROF,JLEV)*PNORDL(JROF)&
           & +PVRL5(JROF,JLEV)*PNORDM(JROF))  
        ELSE
          ZPU5= PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
          ZPV5=-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
        ENDIF
        ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
        IF(JITER == KITER) THEN
          ZSPHSV5           =PDTSA*(1.0_JPRB-PDTS62*ZNOR25)
        ELSE
          ZSPHSV5           =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)
        ENDIF

        ZPU=-ZSPHSV5*PSINCO(JROF,JLEV)
        ZSPHSV=-ZPU5*PSINCO(JROF,JLEV)
        ZINT=PGEMU(JROF)*PCOSCO(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)&
         & +PGSQM2(JROF)*PCOSCO(JROF,JLEV)  
        ZINT=ZINT-PGSQM2(JROF)*PSINLA(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)&
         & +PGEMU(JROF)*PSINLA(JROF,JLEV)  
        ZSPHSV=ZSPHSV+ZPV5*ZINT
        ZPV=ZSPHSV5*ZINT
        IF (JITER == KITER) THEN
          ZNOR2=-PDTSA*PDTS62*ZSPHSV-PDTS22*PCOPHI(JROF,JLEV)
        ELSE
          ZNOR2=-ZDTSA*ZDTS62*ZSPHSV-ZDTS22*PCOPHI(JROF,JLEV)
        ENDIF
        ZPU=ZPU+2.0_JPRB*ZPU5*ZNOR2
        ZPV=ZPV+2.0_JPRB*ZPV5*ZNOR2
        IF(LDSETTLS) THEN
          ZR(JROF,JLEV)=0.5_JPRB*(PUF5(JROF,JLEV,JITER-1)*ZPU&
           & +PVF5(JROF,JLEV,JITER-1)*ZPV)  
          ZS(JROF,JLEV)=0.5_JPRB*(PVF5(JROF,JLEV,JITER-1)*ZPU&
           & -PUF5(JROF,JLEV,JITER-1)*ZPV)  
          ZUF(JROF,JLEV)=0.5_JPRB*(PR5(JROF,JLEV,JITER-1)*ZPU&
           & -PS5(JROF,JLEV,JITER-1)*ZPV)  
          ZVF(JROF,JLEV)=0.5_JPRB*(PS5(JROF,JLEV,JITER-1)*ZPU&
           & +PR5(JROF,JLEV,JITER-1)*ZPV)  
          PURL(JROF,JLEV)=PURL(JROF,JLEV)&
           & +0.5_JPRB*(PNORDM(JROF)*ZPU+PNORDL(JROF)*ZPV)  
          PVRL(JROF,JLEV)=PVRL(JROF,JLEV)&
           & +0.5_JPRB*(PNORDM(JROF)*ZPV-PNORDL(JROF)*ZPU)  
        ELSE
          ZR(JROF,JLEV)=PUF5(JROF,JLEV,JITER-1)*ZPU&
           & +PVF5(JROF,JLEV,JITER-1)*ZPV  
          ZS(JROF,JLEV)=PVF5(JROF,JLEV,JITER-1)*ZPU&
           & -PUF5(JROF,JLEV,JITER-1)*ZPV  
          ZUF(JROF,JLEV)=PR5(JROF,JLEV,JITER-1)*ZPU&
           & -PS5(JROF,JLEV,JITER-1)*ZPV  
          ZVF(JROF,JLEV)=PS5(JROF,JLEV,JITER-1)*ZPU&
           & +PR5(JROF,JLEV,JITER-1)*ZPV  
        ENDIF

        PSINCO(JROF,JLEV)=0.0_JPRB
        PCOSCO(JROF,JLEV)=0.0_JPRB
        PSINLA(JROF,JLEV)=0.0_JPRB
        PCOPHI(JROF,JLEV)=0.0_JPRB

!               computations on a vertical.

        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          ZLEVO=PLEV(JROF,JLEV)
        ELSE
          ZLEVO=0.5_JPRB*PLEV(JROF,JLEV)
        ENDIF
! Use of <=, >= is necessary here because PLEV5 has already been
! bounded!
        IF (PLEV5(JROF,JLEV,JITER) <= ZLEVT) THEN
          ZLEVO=0.0_JPRB
        ELSEIF (PLEV5(JROF,JLEV,JITER) >= ZLEVB) THEN
          ZLEVO=0.0_JPRB
        ENDIF
        PWF(JROF,JLEV)=-PDT*ZLEVO
        IF (LDSETTLS) THEN
          PWRL(JROF,JLEV)=PWRL(JROF,JLEV)+0.5_JPRB*PWF(JROF,JLEV)
          PWF(JROF,JLEV)=0.5_JPRB*PWF(JROF,JLEV)
        ENDIF
        PLEV(JROF,JLEV)=0.0_JPRB

      ENDDO
    ENDDO

  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK('LARMESAD',1,ZHOOK_HANDLE)
END SUBROUTINE LARMESAD
