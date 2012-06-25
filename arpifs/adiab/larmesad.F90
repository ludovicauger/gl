SUBROUTINE LARMESAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,&
 & KGLX,KFLDN,KFLDX,&
 & KULOUT,KSTABUF,KVSEPC,KVSEPL,&
 & KVLAG,KWLAG,KTLAG,&
 & KITER,LDPLANE,LDSETTLS,&
 & LDELTRA,&
 & KFLDSLB1,PSLBUF1,&
 & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
 & PURL05,PVRL05,PWRL05,PURL5,PVRL5,&
 & PVETAF,PVETAH,PVETAON,PVETAOX,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PDTSA,PDTS62,PDTS22,PDT,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PNORDL,PNORDM,&
 & PLON,PLAT,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & KL0,PDLO5,PDLAT5,PDVER5,&
 & PWF,&
 & PLON5,PLAT5,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PR5,PS5,&
 & PUF5,PVF5,PWF5,&
 & KLOCK,CDLOCK)  

!**** *LARMESAD - semi-LAgrangian scheme:  (adjoint version)
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.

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
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point.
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
!      Modified 05-01-11 by C. Temperton: streamlining.
!      Modified 05-02-02 by C. Temperton: transfer computations from
!                               end of LAIDEPAD to start of LARMESAD.
!      Modified 06-09-04 by F. Vana: Bugfix of vertical bounding when
!                                    LSETTLS=LELTRA=.F.
!      Modified 08-Jan-2007 by F. Vana: - IDEP (used only in LAM)
!                                       - moving LRPLANE code to ELARMES
!      Modified 14-Aug-2008 by F. Vana: update of arguments for LARCINAAD
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAON 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAOX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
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
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3,KITER)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,KFLEV,0:3,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,KFLEV,KITER) 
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
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(:) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZUF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZR(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZS(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDLAT(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZCLA(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZDLO(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB) :: ZDVER(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVINTW(KPROMA,KFLEV,3)
INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IXLAG(6)

INTEGER(KIND=JPIM) :: IROT, JITER, JLEV, JROF, IINC
INTEGER(KIND=JPIM) :: IUSL1, IUSL2, IUSL3, IUSL4

!  unused arguments to LARCINAAD (they can be passed to LAPINEAAD
!  but there's no reason for it, as only the linear interpolation
!  is concerned at this stage)
! a) input arrays
REAL(KIND=JPRB) :: ZUN_SLD1(1)
REAL(KIND=JPRB) :: ZUN_SLD2(1)
REAL(KIND=JPRB) :: ZUN_SLD3(1)
REAL(KIND=JPRB) :: ZUN_SLDW(1)
REAL(KIND=JPRB) :: ZUN_VSLD(1)
REAL(KIND=JPRB) :: ZUN_VSLDW(1)
REAL(KIND=JPRB) :: ZUN_KAPPA5(1)
! b) input/output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_KAPPA(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZUN_CLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLOSLD(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLASLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(KPROMA,KFLEV,3)

LOGICAL   :: LLSLHD,LLSLHDQUAD

LOGICAL :: LLOCK_UP

REAL(KIND=JPRB) :: ZDTS22, ZDTS62, ZDTSA, ZINT, &
 & ZLEVB, ZLEVO, ZLEVO5, ZLEVT, ZNOR2, ZPU, ZPV,  &
 & ZSPHSV, ZVETAON, ZVETAOX, ZNOR25, ZSPHSV5, ZPU5, ZPV5  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinaad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMESAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARMESAD') CALL ABOR1('LARMESAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG

IF(LDSETTLS.OR.LDELTRA) THEN
  ZDTS22=PDTS22*4
  ZDTSA=PDTSA*2
  ZDTS62=PDTS62*4
ELSE
  ZDTS22=PDTS22
  ZDTSA=PDTSA
  ZDTS62=PDTS62
ENDIF

ZLEVT=PVETAF(0)
ZLEVB=PVETAF(KFLEV+1)

ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)


!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------
!           (Transferred from LAINORAD, which has become LAIDEPAD)

IF (.NOT.(LDSETTLS.OR.LDELTRA)) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      ! Computation of the angle <0,G> before calling LARCINAD:

      PCOPHI(JROF,JLEV)=4._JPRB*PCOPHI(JROF,JLEV)*PCOPHI5(JROF,JLEV,KITER)

      ! computations on a vertical.

      ! Use of <=, >= is necessary here because PLEV5 has already been
      ! bounded!
      IF (PLEV5(JROF,JLEV,KITER) <= ZVETAON) THEN
        PLEV(JROF,JLEV)=0.0_JPRB
      ELSEIF (PLEV5(JROF,JLEV,KITER) >= ZVETAOX) THEN
        PLEV(JROF,JLEV)=0.0_JPRB
      ENDIF
      PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)

      ! computations on horizontal plans.

      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+     &
       & 2.0_JPRB*PCOSCO5(JROF,JLEV,KITER)*PCOSCO(JROF,JLEV)
      PCOSCO(JROF,JLEV)=2.0_JPRB*PCOPHI5(JROF,JLEV,KITER)*PCOSCO(JROF,JLEV)
      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+     &
       & 2.0_JPRB*PSINCO5(JROF,JLEV,KITER)*PSINCO(JROF,JLEV)
      PSINCO(JROF,JLEV)=2.0_JPRB*PCOPHI5(JROF,JLEV,KITER)*PSINCO(JROF,JLEV)
      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+     &
       & 2.0_JPRB*PSINLA5(JROF,JLEV,KITER)*PSINLA(JROF,JLEV)
      PSINLA(JROF,JLEV)=2.0_JPRB*PCOPHI5(JROF,JLEV,KITER)*PSINLA(JROF,JLEV)

    ENDDO
  ENDDO

ENDIF


!     ------------------------------------------------------------------

!*       2.    ITERATIONS.       (Adjoint)
!              -----------

DO JITER=KITER,1,-1

  !*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN
    LLOCK_UP=(JITER == 1)

    ! If (LDSETTLS=T or LDELTRA=T) the wind is interpolated at
    ! the origin point "O" instead of at the medium point "M".
    ! In the other cases the wind is interpolated at "M".

    IWISA=1
    IROT=1
    LLSLHD=.FALSE.
    LLSLHDQUAD=.FALSE.

    ! Compute number of updates for LARCINAD:
    ! 3D-linear interpolations, 8 each :
    IINC=24


    CALL LARCINAAD(KASLB1,KPROMA,KSTGLO,&
     & KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
     & KFLDX,IUSL1,IUSL2,IUSL3,IUSL4,KSTABUF,LLSLHD,LLSLHDQUAD,&
     & IWISA,IROT,KVSEPC,KVSEPL,LDPLANE,&
     & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
     & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
     & ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,ZUN_SLDW,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,ZUN_KAPPA,&
     & PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER),&
     & PSINLA5(1,1,JITER),PCOPHI5(1,1,JITER),PLEV5(1,1,JITER),ZUN_KAPPA5,&
     & KL0(1,1,0,JITER),&
     & PDLO5(1,1,0,JITER),PDLAT5(1,1,JITER),PDVER5(1,1,JITER),&
     & ZDLO,ZUN_CLO,ZUN_CLOSLD,ZDLAT,ZCLA,ZUN_CLASLD,ZDVER,ZVINTW,ZUN_VINTWSLD,&
     & PVETAF,PVETAH,KVAUTF,PVCUICO,ZUN_VSLD,ZUN_VSLDW,KRLEVX,PVRLEVX,&
     & IINC,KFLDSLB1,PSLBUF1,&
     & PURL0,PVRL0,PWRL0,&
     & PURL05,PVRL05,PWRL05,&
     & PLON,PLAT,ZR,ZS,&
     & ZUF,ZVF,PWF,&
     & PLON5(1,1,JITER),PLAT5(1,1,JITER),PR5(1,1,JITER),PS5(1,1,JITER),&
     & KLOCK,LLOCK_UP,'LARCINAAD')  

  ENDIF

  !*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

  !       Computation of the norm of the real wind vector.
  !       Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
  !       then computation of the coordinates of the medium point "M".
  !       If (LDSETTLS=T or LDELTRA=T) the origin point "O" is computed
  !       instead of the medium point "M".

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

        ! computations on horizontal plans.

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

        ! computations on a vertical.

        IF(LDSETTLS.OR.LDELTRA) THEN
          ZLEVO=PLEV(JROF,JLEV)
          ZLEVO5=PLEV5(JROF,JLEV,JITER)
        ELSE
          ZLEVO=0.5_JPRB*PLEV(JROF,JLEV)
          ZLEVO5=2.0_JPRB*PLEV5(JROF,JLEV,JITER)-PVETAF(JLEV)
        ENDIF

        ! Use of <=, >= is necessary here because PLEV5 has already been
        ! bounded!
        IF (ZLEVO5 <= ZVETAON) THEN
          ZLEVO=0.0_JPRB
        ELSEIF (ZLEVO5 >= ZVETAOX) THEN
          ZLEVO=0.0_JPRB
        ENDIF
        PWRL(JROF,JLEV)=PWRL(JROF,JLEV)-PDT*ZLEVO
        PLEV(JROF,JLEV)=0.0_JPRB

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

        ! ZPU,ZPV are the coordinates of VM in the local repere related to G.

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
        ZSPHSV5           =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)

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
        ZNOR2=-ZDTSA*ZDTS62*ZSPHSV-ZDTS22*PCOPHI(JROF,JLEV)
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

        ! computations on a vertical.

        IF(LDSETTLS.OR.LDELTRA) THEN
          ZLEVO=PLEV(JROF,JLEV)
          ZLEVO5=PLEV5(JROF,JLEV,JITER)
        ELSE
          ZLEVO=0.5_JPRB*PLEV(JROF,JLEV)
          ZLEVO5=2.0_JPRB*PLEV5(JROF,JLEV,JITER)-PVETAF(JLEV)
        ENDIF

        ! Use of <=, >= is necessary here because PLEV5 has already been
        ! bounded!
        IF (ZLEVO5 <= ZVETAON) THEN
          ZLEVO=0.0_JPRB
        ELSEIF (ZLEVO5 >= ZVETAOX) THEN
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

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMESAD',1,ZHOOK_HANDLE)
END SUBROUTINE LARMESAD
