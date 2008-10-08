SUBROUTINE ELARMESTL(KASLB1,KPROMA,KSTART,KPROF,&
 & KFLEV,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KULOUT,KSTABUF,&
 & KITER,&
 & LDPLANE,LDSETTLS,LDELTRA,&
 & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
 & PURL05,PVRL05,PWRL05,&
 & PINDX,PINDY,PGMDTX,PGMDTY,&
 & PVETAF,PVETAH,PVETAON,PVETAOX,KRLEVX,KVAUTF,PVCUICO,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PDT,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PLON,PLAT,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PR,PS,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,&
 & PLON5,PLAT5,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PR5,PS5,PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5,POUT5,&
 & CDLOCK)  

!**** *ELARMESTL - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles for spherical geometry.
!      In ELARMESTL the trajectories are straight lines on the plane.
!     Finally we find the departure (origin) point "O".

!**   Interface.
!     ----------
!        *CALL* *ELARMESTL(...)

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
!          PURL0   - U-component of "(a/rs)*wind", to be interpolated.
!          PVRL0   - V-component of "(a/rs)*wind", to be interpolated.
!          PWRL0   - "etadot", to be interpolated.
!          PURL    - U-component of "(a/rs)*wind".
!          PVRL    - V-component of "(a/rs)*wind".
!          PWRL    - "etadot".
! ----------------------trajectory values--------------------------------
!          PURL05  - U-component of "(a/rs)*wind", to be interpolated.
!          PVRL05  - V-component of "(a/rs)*wind", to be interpolated.
!          PWRL05  - "etadot", to be interpolated.
! -----------------------------------------------------------------------
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PGMDTX  - m * DELTA t / DELTA x.
!          PGMDTY  - m * DELTA t / DELTA y.
!          PVETAF  - Values of ETA at full-levels.
!          PVETAH  - Values of ETA at half levels.
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point.
!          KRLEVX  - Dimension of KVAUTF.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVRLEVX - REAL(KRLEVX).
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PDT     - For leap-frog scheme (EU or 3TLSL):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!                    For a 2TLSL scheme, PDT is always the timestep Delta t.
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

!        OUTPUT:
!          PLON    - x-coordinate of the "true" origin point.
!          PLAT    - y-coordinate of the "true" origin point.
!          PCOSCO  - x-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINCO  - y-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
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
! ----------------------trajectory values--------------------------------
!          PLON5   - x-coordinate of the "true" origin point.
!          PLAT5   - y-coordinate of the "true" origin point.
!          PCOSCO5 - x-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINCO5 - y-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
!          PR5     - first element of the wind displacement matrix.
!          PS5     - second element of the wind displacement matrix.
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights.
!          POUT5   -  equal to zero if O inside the computational domain,
!                     otherwise contains:
!                     +1 increment if O is out of the C+I zone in x direction,
!                     +2 increment if O is out of the C+I zone in y direction,
!                     +4 increment if O is bellow or above the model atmosphere.
!          (As derivatives of POUT are zero, its TL/AD is not coded.)
! -----------------------------------------------------------------------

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
!        Attention: some input dummies apparently relevant to the spherical
!        geometry are still present due to the call to LARCINATL, even if they
!        are not really used.

!     Reference.
!     ----------

!     Author.
!     -------
!        F. Vana

!     Modifications.
!     --------------
!        Original : MAY 2006
!        Modified 08-Jun-27 by F. Vana: update of arguments for LARCINATL
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK
USE YOMCT0    , ONLY : LPC_NESC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KITER 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMDTX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMDTY(KPROMA) 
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
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PS(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KPROMA,KFLEV,0:3,KITER) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMA,KFLEV,3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO5(KPROMA,KFLEV,0:3,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUT5(KPROMA,KFLEV,KITER) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: JITER
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF

LOGICAL :: LLO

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

REAL(KIND=JPRB) :: ZDGUN, ZDGUX, ZDLUN, ZDLUX
REAL(KIND=JPRB) :: ZINDX, ZINDY, ZINEZ, ZINEZV(KPROMA)
REAL(KIND=JPRB) :: ZLEVB, ZLEVO, ZLEVT
REAL(KIND=JPRB) :: ZPU, ZPV
REAL(KIND=JPRB) :: ZTXO, ZTYO

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZWF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZUF(KPROMA,KFLEV) 
REAL(KIND=JPRB) :: ZVF(KPROMA,KFLEV) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinatl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMESTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'ELARMESTL') CALL ABOR1('ELARMESTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*** The displacement matrix PR, PS is set here.
!    If ever, PR and PS needs to be
!    calculated by ELARCHE (analog to PP, PQ matrix).

ZDLUN=REAL(KDLUN,JPRB)
ZDLUX=REAL(KDLUX,JPRB)
ZDGUN=REAL(KDGUN,JPRB)
ZDGUX=REAL(KDGUX,JPRB)
ZEPS=1.E-6_JPRB
DO JROF=KSTART,KPROF
  ZINEZV(JROF)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDX(JROF)-ZDLUN)*&
   & (ZDLUX-PINDX(JROF))))*&
   & MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))  
ENDDO

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PR(JROF,JLEV)=0.0_JPRB
    PS(JROF,JLEV)=0.0_JPRB
  ENDDO
ENDDO

LLO=LDSETTLS.OR.LPC_NESC

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,KITER

  !*     2.1   DETERMINATION OF THE MEDIUM POINT "M".

  ! Computation of the coordinates of the medium point "M".
  ! If (LLO=T or LDELTRA=T) the origin point "O" is computed
  ! instead of the medium point "M".

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)
  ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
  ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

        ! * computations on horizontal plans.

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

        !   - Compute the relative coordinates of departure point of trajectory

        ZUF(JROF,JLEV)=PURL(JROF,JLEV)
        ZVF(JROF,JLEV)=PVRL(JROF,JLEV)
        ZTXO = -2.0_JPRB*PURL(JROF,JLEV)*PGMDTX(JROF)
        ZTYO = -2.0_JPRB*PVRL(JROF,JLEV)*PGMDTY(JROF)
        PLON(JROF,JLEV) = ZTXO*ZINEZ
        PLAT(JROF,JLEV) = ZTYO*ZINEZ

        !   - Return back the departure point if it is out of the C+I zone
        !     Note: TL of POUT is always 0. Hence not coded

        IF (MOD(POUT5(JROF,JLEV,1),2.0_JPRB) == 1.0_JPRB) THEN
          ZTXO=0.0_JPRB
        ENDIF
        IF (MOD(REAL(INT(POUT5(JROF,JLEV,1)/2.0_JPRB,JPIM),JPRB),2.0_JPRB) &
         & == 1.0_JPRB) THEN
          ZTYO=0.0_JPRB
        ENDIF

        !   - Fill the array elements by coordinates of the middle point
        !     Set the middle point to the arrival point if it is left or right
        !     out of C+I zone

        IF((LLO.OR.LDELTRA)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ
        ELSE
          PCOSCO(JROF,JLEV) = 0.5_JPRB*ZTXO*ZINEZ
          PSINCO(JROF,JLEV) = 0.5_JPRB*ZTYO*ZINEZ
        ENDIF

        ! * computations on a vertical.

        ZWF(JROF,JLEV)=PWRL(JROF,JLEV)
        ZLEVO=-PDT*ZWF(JROF,JLEV)*ZINEZ
        IF (POUT5(JROF,JLEV,1) >= 4._JPRB ) ZLEVO=0.0_JPRB
        IF((LLO.OR.LDELTRA)) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*ZLEVO
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

        ! * ZPU,ZPV are the coordinates of VM in the local repere
        !   related to F.

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

        !   - Compute the relative coordinates of departure point of trajectory

        IF(LLO) THEN
          ZPU=0.5_JPRB*(ZUF(JROF,JLEV)+PURL(JROF,JLEV))
          ZPV=0.5_JPRB*(ZVF(JROF,JLEV)+PVRL(JROF,JLEV))
          ZWF(JROF,JLEV)=0.5_JPRB*(ZWF(JROF,JLEV)+PWRL(JROF,JLEV)*ZINEZ)
        ELSE
          ZPU=ZUF(JROF,JLEV)
          ZPV=ZVF(JROF,JLEV)
        ENDIF

        ZTXO = -2.0_JPRB*ZPU*PGMDTX(JROF)
        ZTYO = -2.0_JPRB*ZPV*PGMDTY(JROF)

        PLON(JROF,JLEV) = ZTXO*ZINEZ
        PLAT(JROF,JLEV) = ZTYO*ZINEZ

        !   - Return back the departure point if it is out of the C+I zone

        IF (MOD(POUT5(JROF,JLEV,JITER),2.0_JPRB) == 1.0_JPRB) THEN
          ZTXO=0.0_JPRB
        ENDIF
        IF (MOD(REAL(INT(POUT5(JROF,JLEV,JITER)/2.0_JPRB,JPIM),JPRB), &
         & 2.0_JPRB) == 1.0_JPRB) THEN
          ZTYO=0.0_JPRB
        ENDIF

        !   - Fill the array elements by coordinates of the middle point
        !     Set the middle point to the arrival point if it is left or right
        !     out of C+I zone

        IF((LLO.OR.LDELTRA)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ
        ELSE
          PCOSCO(JROF,JLEV) = 0.5_JPRB*ZTXO*ZINEZ
          PSINCO(JROF,JLEV) = 0.5_JPRB*ZTYO*ZINEZ
        ENDIF

        ! * save (zpu,zpv) in (puf,pvf) with a rotation equal to identity
        !   in plane geometry.
        ! Note: Since not needed afterwards this is useless for TL code

        ! * computations on a vertical.

        ZLEVO=-PDT*ZWF(JROF,JLEV)*ZINEZ
        IF (POUT5(JROF,JLEV,JITER) >= 4._JPRB ) ZLEVO=0.0_JPRB
        IF(LLO.OR.LDELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*ZLEVO
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  !*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

    ! If (LLO=T or LDELTRA=T)
    ! and JITER < KITER "(a/rs)*wind" is interpolated at
    ! the origin point "O" instead of at the medium point "M".
    ! In the other cases the wind is interpolated at "M".

    IWISA=1
    IROT=0
    LLSLHD=.FALSE.
    LLSLHDQUAD=.FALSE.

    CALL LARCINATL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
     & KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
     & KSTABUF,LLSLHD,LLSLHDQUAD,IWISA,IROT,LDPLANE,&
     & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
     & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
     & ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,ZUN_SLDW,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
     & PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER),PSINLA5(1,1,JITER),&
     & PCOPHI5(1,1,JITER),PLEV5(1,1,JITER),&
     & PVETAF,PVETAH,KRLEVX,KVAUTF,PVCUICO,ZUN_VSLD,ZUN_VSLDW,PVRLEVX,&
     & ZUN_KAPPA,ZUN_KAPPA5,&
     & PURL0,PVRL0,PWRL0,PURL05,PVRL05,PWRL05,&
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
! (Transferred from the start of LAIDEP)

IF (.NOT.(LLO.OR.LDELTRA)) THEN

  ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
  ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      ! computations on horizontal plans.
      PSINCO(JROF,JLEV)=2.0_JPRB*PSINCO(JROF,JLEV)
      PCOSCO(JROF,JLEV)=2.0_JPRB*PCOSCO(JROF,JLEV)

      ! computations on a vertical.
        
      PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)

      IF ((PLEV5(JROF,JLEV,KITER) == ZVETAON) .OR. &
       &  (PLEV5(JROF,JLEV,KITER) == ZVETAOX))  &
       &  PLEV(JROF,JLEV)=0.0_JPRB

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMESTL',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMESTL
