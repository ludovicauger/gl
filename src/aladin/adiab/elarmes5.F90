SUBROUTINE ELARMES5(KASLB1,KPROMA,KSTART,KPROF,&
 & KFLEV,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KULOUT,KSTABUF,&
 & KITER,LDSLHD,LDSLHDQUAD,&
 & LDPLANE,LDSETTLS,LDELTRA,&
 & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
 & PINDX,PINDY,PGMDTX,PGMDTY,&
 & PVETAF,PVETAH,PVETAON,PVETAOX,KRLEVX,KVAUTF,PVCUICO,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PDT,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PLON5,PLAT5,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PR5,PS5,&
 & PUF5,PVF5,&
 & KL0,KLH0,PDLO5,&
 & PDLAT5,KLEV,PDVER5,POUT5,&
 & CDLOCK)  


!**** *ELARMES5 - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.
!                Trajectory computation for TL/AD models.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles for spherical geometry.
!      In ELARMES5 the trajectories are straight lines on the plane.
!     Finally we find the departure (origin) point "O".

!**   Interface.
!     ----------
!        *CALL* *ELARMES5(...)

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
!          LDSLHD  - key activating SLHD weights
!          LDSLHDQUAD - key activating SLHD quadratice weights
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PURL05  - U-component of "(a/rs)*wind", to be interpolated.
!          PVRL05  - V-component of "(a/rs)*wind", to be interpolated.
!          PWRL05  - "etadot", to be interpolated.
!          PURL5   - U-component of "(a/rs)*wind".
!          PVRL5   - V-component of "(a/rs)*wind".
!          PWRL5   - "etadot".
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
!          PUF5    - U-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PVF5    - V-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          POUT5   - equal zero if O inside the computational domain,
!                    otherwise contains:
!                    +1 increment if O is out of the C+I zone in x direction,
!                    +2 increment if O is out of the C+I zone in y direction,
!                    +4 increment if O is above or bellow atmosphere.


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
!       Called by LAPINEA5 

!     Reference.
!     ----------

!     Author.
!     -------
!        F. Vana after ELARMES and TL/AD code of IFS/ARPEGE

!     Modifications.
!     --------------
!        Original : MAY 2006
!        Modifications:
!        F. Vana  08-Jan-2007  new array KDEP to be used in adjoint
!        F. Vana  28-Aug-2007  one less dummy array to LARCINA
!        07-Nov-2007 J. Masek    Updated arguments of LARCINA.
!        F. Vana  14-Aug-2008  optimization of KDEP (not usefull
!                              for trajectory research)
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK    ,DR_HOOK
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
LOGICAL           ,INTENT(IN)    :: LDSLHD 
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDELTRA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL5(KPROMA,KFLEV) 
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
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLA5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOPHI5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF5(KPROMA,KFLEV,KITER-1) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KPROMA,KFLEV,0:3,KITER) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO5(KPROMA,KFLEV,0:3,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT5(KPROMA,KFLEV,KITER) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT5(KPROMA,KFLEV,KITER) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: IHVI
INTEGER(KIND=JPIM) :: JITER
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF

INTEGER(KIND=JPIM) :: IDEP(KPROMA,KFLEV) 

LOGICAL :: LLINTV,LLFINDVSEP
LOGICAL :: LLO

REAL(KIND=JPRB) :: ZDGUN, ZDGUX, ZDLUN, ZDLUX
REAL(KIND=JPRB) :: ZINDX, ZINDY, ZINEZ, ZINEZV(KPROMA)
REAL(KIND=JPRB) :: ZLEVB, ZLEVO5, ZLEVT
REAL(KIND=JPRB) :: ZPU5, ZPV5
REAL(KIND=JPRB) :: ZTXO5, ZTYO5
REAL(KIND=JPRB) :: ZXPM, ZYPM, ZWPM

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZWF5(KPROMA,KFLEV), ZWFSM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! unused arguments in call to LARCINA:
! a) input arrays - will not be used since LSLHD was set to .FALSE.
!    in LAPINEA before call to LARMES/ELARMES => dimensions can be
!    contracted
REAL(KIND=JPRB) :: ZUN_SLD1(1)
REAL(KIND=JPRB) :: ZUN_SLD2(1)
REAL(KIND=JPRB) :: ZUN_SLD3(1)
REAL(KIND=JPRB) :: ZUN_SLDW(1)
REAL(KIND=JPRB) :: ZUN_VSLD(1)
REAL(KIND=JPRB) :: ZUN_VSLDW(1)
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
! b) input/output
INTEGER(KIND=JPIM) :: IUN_VSEPC
INTEGER(KIND=JPIM) :: IUN_VSEPL
! c) output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_CLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLOSLD(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLA(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_CLASLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_VINTW(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_VINTWS(KPROMA,KFLEV,1:4)
REAL(KIND=JPRB) :: ZUN_VDERW(KPROMA,KFLEV,0,0)  ! case KHVI=0
REAL(KIND=JPRB) :: ZUN_HVW(KPROMA,KFLEV,0)      ! case KHVI=0

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcina.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMES5',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.
IF(CDLOCK /= 'ELARMES5') CALL ABOR1('ELARMES5: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

POUT5(:,:,:)=0.0_JPRB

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

LLO=LDSETTLS.OR.LPC_NESC 

! To prevent warning, initialize arrays PSINLA5, PCOPHI5 with zeroes.
! These arrays are useless in LAM case, but cannot be removed since
! in calling sequence LAPINEA -> (E)LARMES -> LARCINA first and last
! subroutine is common with global model.
!DO JITER=1,KITER
!  DO JLEV=1,KFLEV
!    DO JROF=KSTART,KPROF
!      PSINLA5(JROF,JLEV,JITER)=0.0_JPRB
!      PCOPHI5(JROF,JLEV,JITER)=0.0_JPRB
!    ENDDO
!  ENDDO
!ENDDO

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,KITER

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PR5(JROF,JLEV,JITER)=1.0_JPRB
      PS5(JROF,JLEV,JITER)=0.0_JPRB
    ENDDO
  ENDDO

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

        PUF5(JROF,JLEV,1)=PURL5(JROF,JLEV)
        PVF5(JROF,JLEV,1)=PVRL5(JROF,JLEV)
        ZTXO5 = ZINDX-2.0_JPRB*PURL5(JROF,JLEV)*PGMDTX(JROF)
        ZTYO5 = ZINDY-2.0_JPRB*PVRL5(JROF,JLEV)*PGMDTY(JROF)
        PLON5(JROF,JLEV,1) = ZTXO5*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PLAT5(JROF,JLEV,1) = ZTYO5*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

        !   - Return back the departure point if it is out of the C+I zone

        ZXPM = ZTXO5
        ZYPM = ZTYO5
        ZTXO5= MIN(MAX(ZTXO5,ZDLUN),ZDLUX)
        ZTYO5= MIN(MAX(ZTYO5,ZDGUN),ZDGUX)
        IF(ZXPM /= ZTXO5) THEN
          POUT5(JROF,JLEV,1)=1.0_JPRB + POUT5(JROF,JLEV,1)
        ENDIF
        IF(ZYPM /= ZTYO5) THEN
          POUT5(JROF,JLEV,1)=2.0_JPRB + POUT5(JROF,JLEV,1)
        ENDIF

        !   - Fill the array elements by coordinates of the middle point
        !     Set the middle point to the arrival point if it is left or right
        !     out of C+I zone

        IF((LLO.OR.LDELTRA)) THEN
          PCOSCO5(JROF,JLEV,1) = ZTXO5*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO5(JROF,JLEV,1) = ZTYO5*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PCOSCO5(JROF,JLEV,1) = 0.5_JPRB*(ZTXO5+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO5(JROF,JLEV,1) = 0.5_JPRB*(ZTYO5+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF

        ! * computations on a vertical.

        ZWF5(JROF,JLEV)=PWRL5(JROF,JLEV)
        ZLEVO5=PVETAF(JLEV)-PDT*ZWF5(JROF,JLEV)*ZINEZ
        ZWPM=ZLEVO5
        ZLEVO5=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
        IF(ZWPM /= ZLEVO5) POUT5(JROF,JLEV,1)=POUT5(JROF,JLEV,1)+4._JPRB
        IF((LLO.OR.LDELTRA)) THEN
          PLEV5(JROF,JLEV,1)=ZLEVO5
        ELSE
          PLEV5(JROF,JLEV,1)=0.5_JPRB*(ZLEVO5+PVETAF(JLEV))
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
          ZPU5=0.5_JPRB*(PUF5(JROF,JLEV,JITER-1)+PURL5(JROF,JLEV))
          ZPV5=0.5_JPRB*(PVF5(JROF,JLEV,JITER-1)+PVRL5(JROF,JLEV))
          ZWF5(JROF,JLEV)=0.5_JPRB*(ZWF5(JROF,JLEV)+PWRL5(JROF,JLEV)*ZINEZ)
        ELSE
          ZPU5=PUF5(JROF,JLEV,JITER-1)
          ZPV5=PVF5(JROF,JLEV,JITER-1)
        ENDIF

        ZTXO5 = ZINDX-2.0_JPRB*ZPU5*PGMDTX(JROF)
        ZTYO5 = ZINDY-2.0_JPRB*ZPV5*PGMDTY(JROF)

        PLON5(JROF,JLEV,JITER) = ZTXO5*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PLAT5(JROF,JLEV,JITER) = ZTYO5*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

        !   - Return back the departure point if it is out of the C+I zone

        ZXPM = ZTXO5
        ZYPM = ZTYO5
        ZTXO5 = MIN(MAX(ZTXO5,ZDLUN),ZDLUX)
        ZTYO5 = MIN(MAX(ZTYO5,ZDGUN),ZDGUX)
        IF(ZXPM /= ZTXO5) THEN
          POUT5(JROF,JLEV,JITER)=1.0_JPRB + POUT5(JROF,JLEV,JITER)
        ENDIF
        IF(ZYPM /= ZTYO5) THEN
          POUT5(JROF,JLEV,JITER)=2.0_JPRB + POUT5(JROF,JLEV,JITER)
        ENDIF

        !   - Fill the array elements by coordinates of the middle point
        !     Set the middle point to the arrival point if it is left or right
        !     out of C+I zone

        IF((LLO.OR.LDELTRA)) THEN
          PCOSCO5(JROF,JLEV,JITER) = ZTXO5*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO5(JROF,JLEV,JITER) = ZTYO5*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PCOSCO5(JROF,JLEV,JITER) = 0.5_JPRB*(ZTXO5+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO5(JROF,JLEV,JITER) = 0.5_JPRB*(ZTYO5+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF

        ! * computations on a vertical.

        ZLEVO5=PVETAF(JLEV)-PDT*ZWF5(JROF,JLEV)*ZINEZ
        ZWPM=ZLEVO5
        ZLEVO5=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
        IF(ZWPM /= ZLEVO5) POUT5(JROF,JLEV,JITER)=POUT5(JROF,JLEV,JITER)+4._JPRB
        IF((LLO.OR.LDELTRA)) THEN
          PLEV5(JROF,JLEV,JITER)=ZLEVO5
        ELSE
          PLEV5(JROF,JLEV,JITER)=0.5_JPRB*(ZLEVO5+PVETAF(JLEV))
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
    IHVI=0
    LLFINDVSEP=.FALSE.
    LLINTV=.TRUE.

    CALL LARCINA(&
     ! --- INPUT ---------------------------------------------------------
     & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
     & KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
     & IHVI,KSTABUF,LLFINDVSEP,LDSLHD,LDSLHDQUAD,LLINTV,&
     & IWISA,IROT,LDPLANE,&
     & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
     & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
     & ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,ZUN_SLDW,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER),&
     & PSINLA5(1,1,JITER),PCOPHI5(1,1,JITER),&
     & PLEV5(1,1,JITER),&
     & PVETAF,PVETAH,KRLEVX,KVAUTF,PVCUICO,ZUN_VSLD,ZUN_VSLDW,&
     & PVRLEVX,ZUN_KAPPA,PURL05,PVRL05,PWRL05,&
     ! --- INPUT/OUTPUT --------------------------------------------------
     & IUN_VSEPC,IUN_VSEPL,&
     ! --- OUTPUT --------------------------------------------------------
     & PLON5(1,1,JITER),PLAT5(1,1,JITER),PR5(1,1,JITER),PS5(1,1,JITER),&
     & PUF5(1,1,JITER),PVF5(1,1,JITER),ZWF5,ZWFSM,&
     & KL0(1,1,0,JITER),KLH0(1,1,0),PDLO5(1,1,0,JITER),ZUN_CLO,ZUN_CLOSLD,&
     & PDLAT5(1,1,JITER),ZUN_CLA,ZUN_CLASLD,&
     & KLEV,PDVER5(1,1,JITER),ZUN_VINTW,ZUN_VINTWSLD,ZUN_VINTWS,&
     & ZUN_VDERW,ZUN_HVW,IDEP,&
     & 'LARCINA')  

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
      PSINCO5(JROF,JLEV,KITER)=2.0_JPRB*PSINCO5(JROF,JLEV,KITER)-PINDY(JROF)
      PCOSCO5(JROF,JLEV,KITER)=2.0_JPRB*PCOSCO5(JROF,JLEV,KITER)-PINDX(JROF)

      ! computations on a vertical.

      PLEV5(JROF,JLEV,KITER)=2.0_JPRB*PLEV5(JROF,JLEV,KITER)-PVETAF(JLEV)
      PLEV5(JROF,JLEV,KITER)=MAX(ZVETAON,MIN(ZVETAOX,PLEV5(JROF,JLEV,KITER)))
         
      ENDDO
    ENDDO

ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMES5',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMES5
