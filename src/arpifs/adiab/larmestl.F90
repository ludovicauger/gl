SUBROUTINE LARMESTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,&
 & KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KULOUT,KSTABUF,&
 & KITER,LDPLANE,LDSETTLS,LDELTRA,&
 & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
 & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
 & PVETAF,PVETAH,PVETAON,PVETAOX,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PDTSA,PDTS62,PDTS22,PDT,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PNORDL,PNORDM,&
 & PLON,PLAT,PR,PS,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PLON5,PLAT5,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PR5,PS5,PUF5,PVF5,PWF5,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,&
 & PDLO5,&
 & PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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
!          KULOUT  - output logical unit.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KITER   - Number of iterations for computing the medium point.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - "etadot"-component of the wind, to be interpolated.
!          PURL    - U-component of the wind.
!          PVRL    - V-component of the wind.
!          PWRL    - "etadot"-component of the wind.
! --------------------  trajectory variables  (input) ------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot"-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind.
!          PVRL5   - V-component of the wind.
!          PWRL5   - "etadot"-component of the wind.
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
!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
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
! --------------------  trajectory variables  (output) -----------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
! ----------------------------------------------------------------------

!        INPUT (trajectory):
! --------------------  trajectory variables  (input) ------------------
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
!          PUF5    - interpolated U-wind.
!          PVF5    - interpolated V-wind.
!          PWF5    - interpolated etadot.
! ----------------------------------------------------------------------

!        OUTPUT:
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

!        INPUT-OUTPUT (trajectory):
! --------------------  trajectory variables  (input-output) -----------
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
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Modified 03-04-09 by C. Temperton: some trajectory recomputations
!                                         already done by calling SLADJTR
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 05-01-11 by C. Temperton: streamlining.
!      Modified 05-01-14 by C. Temperton: transfer computations from
!                              start of LAIDEP to end of LARMES.
!      Modified 06-09-04 by F. Vana: - bugfix of vertical bounding when
!                                      LSETTLS=LELTRA=.F.
!                                    - removing useless LDPLANE blocks
!      Modified 08-Jun-27 by F. Vana: update of arguments for LARCINATL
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
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KDLUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KULOUT ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDELTRA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)                  :: PWRL5(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)                  :: PVETAH(0:KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAON
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAOX
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)                  :: PDSTRET ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)                  :: PC2P1 ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTSA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS62 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS22 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)                  :: PLOCEN ! Argument NOT used
REAL(KIND=JPRB)                  :: PMUCEN ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)                  :: PGECLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGESLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)                  :: PWF5(KPROMA,KFLEV,KITER-1) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMA,KFLEV,0:3,KITER) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO5(KPROMA,KFLEV,0:3,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW5(KPROMA,KFLEV,3) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZUF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZWF(KPROMA,KFLEV)

! unused arguments to LARCINATL (they can be passed to LAPINEATL
!  but there's no reason for it, as the linear interpolation only
!  is concerned at this stage)
! a) input arrays
REAL(KIND=JPRB) :: ZUN_SLD1(1)
REAL(KIND=JPRB) :: ZUN_SLD2(1)
REAL(KIND=JPRB) :: ZUN_SLD3(1)
REAL(KIND=JPRB) :: ZUN_SLDW(1)
REAL(KIND=JPRB) :: ZUN_VSLD(1)
REAL(KIND=JPRB) :: ZUN_VSLDW(1)
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
REAL(KIND=JPRB) :: ZUN_KAPPA5(1)
! b) output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_CLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLOSLD(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLASLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_CLO5(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLOSLD5(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLASLD5(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD5(KPROMA,KFLEV,3)

LOGICAL   :: LLSLHD,LLSLHDQUAD

INTEGER(KIND=JPIM) :: IROT, IWISA, JITER, JLEV, JROF

REAL(KIND=JPRB) :: ZDTS22, ZDTS62, ZDTSA, ZINT, &
 & ZLEVB, ZLEVO, ZLEVT, ZNOR2, ZPU, ZPV, ZSPHSV, &
 & ZNOR25, ZSPHSV5, ZLEVO5, ZPU5, ZPV5  
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinatl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMESTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARMESTL') CALL ABOR1('LARMESTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

IF(LDSETTLS.OR.LDELTRA) THEN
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

  ! Computation of the norm of the real wind vector.
  ! Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
  ! then computation of the coordinates of the medium point "M".
  ! If (LDSETTLS=T or LDELTRA=T) the origin point "O" is computed
  ! instead of the medium point "M".

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)
  ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
  ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

        ! * computations on horizontal plans.

        ZNOR25=( PURL5(JROF,JLEV)*PURL5(JROF,JLEV)&
         & +PVRL5(JROF,JLEV)*PVRL5(JROF,JLEV) )  
        ZSPHSV5=ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)
        ZNOR2=2.0_JPRB*(PURL(JROF,JLEV)*PURL5(JROF,JLEV)+&
         & PVRL(JROF,JLEV)*PVRL5(JROF,JLEV))  
        PCOPHI(JROF,JLEV)=-ZDTS22*ZNOR2
        ZSPHSV=-ZDTSA*ZDTS62*ZNOR2
        ZINT=( PURL(JROF,JLEV)*PNORDL(JROF)&
         & +PVRL(JROF,JLEV)*PNORDM(JROF))*ZSPHSV5 + &
         & ( PURL5(JROF,JLEV)*PNORDL(JROF)&
         & +PVRL5(JROF,JLEV)*PNORDM(JROF))*ZSPHSV  
        PSINLA(JROF,JLEV)= PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO(JROF,JLEV)= PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT* PGEMU(JROF)
        PSINCO(JROF,JLEV)=-( PURL(JROF,JLEV)*PNORDM(JROF)&
         & -PVRL(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV5 - &
         & ( PURL5(JROF,JLEV)*PNORDM(JROF)&
         & -PVRL5(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV  

        ! * computations on a vertical.

        ZWF(JROF,JLEV)=PWRL(JROF,JLEV)
        ZLEVO=-PDT*PWRL(JROF,JLEV)
        IF(LDSETTLS.OR.LDELTRA) THEN
          ZLEVO5=PLEV5(JROF,JLEV,JITER)
          IF (ZLEVO5 <= ZVETAON) THEN
            ZLEVO=0.0_JPRB
          ELSEIF (ZLEVO5 >= ZVETAOX) THEN
            ZLEVO=0.0_JPRB
          ENDIF
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          ZLEVO5=2.0_JPRB*PLEV5(JROF,JLEV,JITER)-PVETAF(JLEV)
          IF (ZLEVO5 <= ZVETAON) THEN
            ZLEVO=0.0_JPRB
          ELSEIF (ZLEVO5 >= ZVETAOX) THEN
            ZLEVO=0.0_JPRB
          ENDIF
          PLEV(JROF,JLEV)=0.5_JPRB*ZLEVO
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

        ! * ZPU,ZPV are the coordinates of VM in the local repere
        !   related to F.

        IF(LDSETTLS) THEN
          ZPU5= 0.5_JPRB*(PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PURL5(JROF,JLEV)*PNORDM(JROF)&
           & -PVRL5(JROF,JLEV)*PNORDL(JROF))  
          ZPU= 0.5_JPRB*(PR(JROF,JLEV)*PUF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*ZUF(JROF,JLEV)&
           & +PS(JROF,JLEV)*PVF5(JROF,JLEV,JITER-1)&
           & +PS5(JROF,JLEV,JITER-1)*ZVF(JROF,JLEV)&
           & +PURL(JROF,JLEV)*PNORDM(JROF)&
           & -PVRL(JROF,JLEV)*PNORDL(JROF))  
          ZPV5=0.5_JPRB*(-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PURL5(JROF,JLEV)*PNORDL(JROF)&
           & +PVRL5(JROF,JLEV)*PNORDM(JROF))  
          ZPV=0.5_JPRB*(-PS(JROF,JLEV)*PUF5(JROF,JLEV,JITER-1)&
           & -PS5(JROF,JLEV,JITER-1)*ZUF(JROF,JLEV)&
           & +PR(JROF,JLEV)*PVF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*ZVF(JROF,JLEV)&
           & +PURL(JROF,JLEV)*PNORDL(JROF)&
           & +PVRL(JROF,JLEV)*PNORDM(JROF))  
          ZWF(JROF,JLEV)=0.5_JPRB*(ZWF(JROF,JLEV)+PWRL(JROF,JLEV))
        ELSE
          ZPU5= PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
          ZPU= PR(JROF,JLEV)*PUF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*ZUF(JROF,JLEV)&
           & +PS(JROF,JLEV)*PVF5(JROF,JLEV,JITER-1)&
           & +PS5(JROF,JLEV,JITER-1)*ZVF(JROF,JLEV)  
          ZPV5=-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
          ZPV=-PS(JROF,JLEV)*PUF5(JROF,JLEV,JITER-1)&
           & -PS5(JROF,JLEV,JITER-1)*ZUF(JROF,JLEV)&
           & +PR(JROF,JLEV)*PVF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*ZVF(JROF,JLEV)  
        ENDIF
        ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
        ZNOR2             =2.0_JPRB*(ZPU*ZPU5+ZPV*ZPV5)
        PCOPHI(JROF,JLEV) =-ZDTS22*ZNOR2
        ZSPHSV5           =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)
        ZSPHSV            =-ZDTSA*ZDTS62*ZNOR2
        ZINT              =ZPV*ZSPHSV5+ZPV5*ZSPHSV
        PSINLA(JROF,JLEV) = PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO(JROF,JLEV) = PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT*PGEMU(JROF)
        PSINCO(JROF,JLEV) =-ZPU*ZSPHSV5-ZPU5*ZSPHSV

        ! * computations on a vertical.

        ZLEVO=-PDT*ZWF(JROF,JLEV)
        IF(LDSETTLS.OR.LDELTRA) THEN
          ZLEVO5=PLEV5(JROF,JLEV,JITER)
          IF (ZLEVO5 <= ZVETAON) THEN
            ZLEVO=0.0_JPRB
          ELSEIF (ZLEVO5 >= ZVETAOX) THEN
            ZLEVO=0.0_JPRB
          ENDIF
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          ZLEVO5=2.0_JPRB*PLEV5(JROF,JLEV,JITER)-PVETAF(JLEV)
          IF (ZLEVO5 <= ZVETAON) THEN
            ZLEVO=0.0_JPRB
          ELSEIF (ZLEVO5 >= ZVETAOX) THEN
            ZLEVO=0.0_JPRB
          ENDIF
          PLEV(JROF,JLEV)=0.5_JPRB*ZLEVO
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  !*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

    !   If (LDSETTLS=T or LDELTRA=T) the wind is interpolated at
    !   the origin point "O" instead of at the medium point "M".
    !   In the other cases the wind is interpolated at "M".

    IWISA=1
    IROT=1
    LLSLHD=.FALSE.
    LLSLHDQUAD=.FALSE.

    CALL LARCINATL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
     & KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
     & KSTABUF,LLSLHD,LLSLHDQUAD,&
     & IWISA,IROT,LDPLANE,&
     & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
     & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
     & ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,ZUN_SLDW,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
     & PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER),PSINLA5(1,1,JITER),&
     & PCOPHI5(1,1,JITER),PLEV5(1,1,JITER),&
     & PVETAF,PVETAH,KRLEVX,KVAUTF,PVCUICO,ZUN_VSLD,ZUN_VSLDW,PVRLEVX,&
     & ZUN_KAPPA,ZUN_KAPPA5,&
     & PURL0,PVRL0,PWRL0,&
     & PURL05,PVRL05,PWRL05,&
     & PLON,PLAT,&
     & PR,PS,&
     & ZUF,ZVF,ZWF,&
     & PLON5(1,1,JITER),PLAT5(1,1,JITER),&
     & PR5(1,1,JITER),PS5(1,1,JITER),&
     & KL0(1,1,0,JITER),KLH0,PDLO,ZUN_CLO,ZUN_CLOSLD,&
     & PDLAT,PCLA,ZUN_CLASLD,KLEV,PDVER,PVINTW,ZUN_VINTWSLD,&
     & PDLO5(1,1,0,JITER),ZUN_CLO5,ZUN_CLOSLD5,&
     & PDLAT5(1,1,JITER),PCLA5,ZUN_CLASLD5,PDVER5(1,1,JITER),PVINTW5,&
     & ZUN_VINTWSLD5,&
     & 'LARCINATL')  

  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF (.NOT.(LDSETTLS.OR.LDELTRA)) THEN

  ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
  ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      ! * computations on horizontal plans.

      PSINLA(JROF,JLEV)=2.0_JPRB*(PCOPHI(JROF,JLEV)*PSINLA5(JROF,JLEV,KITER)&
       & +PCOPHI5(JROF,JLEV,KITER)*PSINLA(JROF,JLEV))
      PSINCO(JROF,JLEV)=2.0_JPRB*(PCOPHI(JROF,JLEV)*PSINCO5(JROF,JLEV,KITER)&
       & +PCOPHI5(JROF,JLEV,KITER)*PSINCO(JROF,JLEV))
      PCOSCO(JROF,JLEV)=2.0_JPRB*(PCOPHI(JROF,JLEV)*PCOSCO5(JROF,JLEV,KITER)&
       & +PCOPHI5(JROF,JLEV,KITER)*PCOSCO(JROF,JLEV))

      ! * computations on a vertical.

      PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)
      IF (PLEV5(JROF,JLEV,KITER) <= ZVETAON) THEN
        PLEV(JROF,JLEV)=0.0_JPRB
      ELSEIF (PLEV5(JROF,JLEV,KITER) >= ZVETAOX) THEN
        PLEV(JROF,JLEV)=0.0_JPRB
      ENDIF

      ! * Computation of the angle <0,G> before calling LARCINATL:

      PCOPHI(JROF,JLEV)=4._JPRB*PCOPHI(JROF,JLEV)*PCOPHI5(JROF,JLEV,KITER)

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMESTL',1,ZHOOK_HANDLE)
END SUBROUTINE LARMESTL
