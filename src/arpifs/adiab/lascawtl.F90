SUBROUTINE LASCAWTL(KPROMA,KPROMB,KST,KPROF,KFLEV,KGLN,KGLX,&
 & KFLDN,KSTABUF,KWIS,KHOR,&
 & LDSLHD,LDSLHDQUAD,&
 & P4JP,PIS2,PLSDEPI,PLATI,&
 & PIPI0,PIPI1,PIPI2,PSLD1,PSLD2,PSLD3,PSLDW,PLON,PLAT,PLEV,&
 & PLON5,PLAT5,PLEV5,&
 & PVETAF,KVAUTF,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,PKAPPA,PKAPPA5,&
 & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,KL0,KLH0,KLEV,&
 & PDVER,PVINTW,PVINTWSLD,&
 & PDLAT5,PCLA5,PCLASLD5,PDLO5,PCLO5,PCLOSLD5,&
 & PDVER5,PVINTW5,PVINTWSLD5 )  

!     ------------------------------------------------------------------

!**** *LASCAWTL - semi-LAgrangian scheme:   (tangent-linear version)
!                 Storage of Coordinates And Weights.

!     Purpose.
!     --------
!       Determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - computation of weights.
!       Storage of coordinates and weights.

!**   Interface.
!     ----------
!        *CALL* *LASCAWTL(.........)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point quantities.
!          KST     - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMB arrays.
!          KWIS    - kind of interpolation.
!          KHOR    - 0: Horizontal interpolation for each level
!                       of a 3D variable.
!                    1: Interpolation for all origin points corresponding
!                       to a final point of a 2D variable.
!          LDSLHD  - key activating SLHD weights precomputation.
!          LDSLHDQUAD - key activating quadratic weights precomputation.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PIS2    - PI / 2
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   - coefficients for the bicubic interpolations.
!          PIPI2   - coefficients for the bicubic interpolations.
!          PSLD1   - auxiliary quantity for SLHD interpolation in latitude.
!          PSLD2   - auxiliary quantity for SLHD interpolation in latitude.
!          PSLD3   - auxiliary quantity for SLHD interpolation in latitude.
!          PSLDW   - weights for SLHD Laplacian smoother in latitude.
!          PLON    - Interpolation point longitude on the work sphere.
!          PLAT    - Interpolation point latitude on the work sphere.
!          PLEV    - vertical coordinate of the interpolation point.
! ---------------------- trajectory variables ------------------------
!          PLON5   - Interpolation point longitude on the work sphere.
!          PLAT5   - Interpolation point latitude on the work sphere.
!          PLEV5   - vertical coordinate of the interpolation point.
! --------------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Denominators of the vertical cubic interpolation
!                    coefficients
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          KRLEVX  - Dimension of KVAUTF
!          PVRLEVX - FLOAT(KRLEVX).
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! ---------------------- trajectory variable -------------------------
!          PKAPPA5 - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! --------------------------------------------------------------------

!        OUTPUT:
!          PDLAT     - distance for horizontal linear interpolations
!                      in latitude.
!          PCLA      - weights for horizontal cubic interpolations
!                      in latitude.
!          PCLASLD   - weights for horizontal cubic interpolations
!                      in latitude, SLHD case
!          PDLO      - distances for horizontal linear interpolations
!                      in longitude (latitude rows 0, 1, 2, 3)
!          PCLO      - weights for horizontal cubic interpolations in
!                      longitude (latitude rows 1, 2)
!          PCLOSLD   - weights for horizontal cubic interpolations in
!                      longitude, SLHD case (latitude rows 1, 2)
!          KL0       - index of the four western points
!                      of the 16 points interpolation grid.
!          KLH0      - second value of index of the four western points
!                      of the 16 points interpolation grid if needed.
!                      Hermite interpolations or 12 points interpolations.
!          KLEV      - lower level of the vertical interpolation
!                      grid needed for vertical interpolations.
!          PDVER     - distance for vertical linear interpolation
!          PVINTW    - vertical cubic interpolation weights
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case

!  ------------------- Trajectory variables ------------------------
!          PDLAT5    - distance for horizontal linear interpolations
!                      in latitude.
!          PCLA5     - weights for horizontal cubic interpolations
!                      in latitude.
!          PCLASLD5  - weights for horizontal cubic interpolations
!                      in latitude, SLHD case
!          PDLO5     - distances for horizontal linear interpolations
!                      in longitude (latitude rows 0, 1, 2, 3)
!          PCLO5     - weights for horizontal cubic interpolations in
!                      longitude (latitude rows 1, 2)
!          PCLOSLD5  - weights for horizontal cubic interpolations in
!                      longitude, SLHD case (latitude rows 1, 2)
!          PDVER5    - distance for vertical linear interpolation
!          PVINTW5   - vertical cubic interpolation weights
!          PVINTWSLD5- vertical cubic interpolation weights, SLHD case
! --------------------------------------------------------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton, ECMWF

!     Modifications.
!     --------------
!        Original : 98/06/12.
!        Modified 98-12-16 by C.Temperton: Cleaning, following LASCAW.
!        Modified 99-07-08 by C.Temperton: 3D options added.          
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 28-07-2006 R. El Khatib + NEC support team : optimization
!        for vector platforms (translation of VPP list_copy directives)
!        Modified 26-May-2008 : F. Vana - weights driven interpolation fully
!                                projected to TL (still excluding P/C and half
!                                level interpolation) + vectorization support
!        K. Yessad (Dec 2008): remove useless dummy arguments
!        K. Yessad (Feb 2009): split loops, rewrite in a shorter way.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMDYNA  , ONLY : LSLHD_OLD
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF
USE YOMMASK  , ONLY : MASK_SL2, LSLONDEM_ACTIVE, MASK_SL2A, LNEW_MASK_SL
USE YOMLASCAW,ONLY  : KPDUP
USE YOMPLDSW , ONLY : LOPT_SCALAR

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD3(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLDW(3,3,KGLN:KGLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLD(3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLDW(3,3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLASLD(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO(KPROMB,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLOSLD(KPROMB,KFLEV,3,2)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWSLD(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA5(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLASLD5(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO5(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO5(KPROMB,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLOSLD5(KPROMB,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW5(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWSLD5(KPROMB,KFLEV,3) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZVETA(0:KFLEV+1)

INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IFLVM2, ILA, ILEV, ILEVV,&
 & ILO, ILO1, ILO2, ILO3, IZLAT, JLAT, JLEV, JROF, IJ_, J_
INTEGER(KIND=JPIM) :: IILA(KPROMB)

REAL(KIND=JPRB) :: ZDA, ZDB, ZDC, ZDD, ZFAC, ZLO, ZLO1, ZLO2, ZLO3

LOGICAL :: LLT_SLHD(3),LLSLHD,LLSLHDQUAD,LLSLHD_OLD

! Duplicata of some dummy or local arrays for optimisation on NEC platform.
INTEGER(KIND=JPIM) :: IADDR_(KPDUP,KGLN:KGLX)
! REAL(KIND=JPRB) :: ZVETAF_(KPDUP,0:KFLEV+1)
REAL(KIND=JPRB) :: ZVCUICO_(KPDUP,4,0:KFLEV-1)
REAL(KIND=JPRB) :: ZVSLD_(KPDUP,3,0:KFLEV-1)
REAL(KIND=JPRB) :: ZVSLDW_(KPDUP,3,3,0:KFLEV-1)
REAL(KIND=JPRB) :: ZLSDEPI_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRLATI_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI0_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI1_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI2_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZSLD1_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZSLD2_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZSLD3_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZSLDW_(KPDUP,3,3,KGLN:KGLX)

REAL(KIND=JPRB) :: ZZWH(KPROMB,3)
REAL(KIND=JPRB) :: ZZWH5(KPROMB,3)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------

#include "abor1.intfb.h"
#include "lascaw_cla_tl.intfb.h"
#include "lascaw_clo_tl.intfb.h"
#include "lascaw_vintw_tl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAWTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! cases relevant for SLHD scheme (switches LDSLHD, LDSLHDQUAD are
! deactivated during computation of medium points in LAPINEA)
LLSLHD=LDSLHD.AND. &
 & (KWIS==103.OR.KWIS==203)
LLSLHDQUAD=LDSLHDQUAD.AND. &
 & (KWIS==103.OR.KWIS==203)

! switch for old SLHD scheme
LLSLHD_OLD=LLSLHD.AND.LSLHD_OLD

LLT_SLHD(1)=LLSLHD
LLT_SLHD(2)=LLSLHDQUAD
LLT_SLHD(3)=LLSLHD_OLD

DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)
ENDDO

IFLVM2=KFLEV-2

! * matches with the case kslev=1 of lascaw (AD of kslev=0 not yet coded).
ZVETA(0:KFLEV+1)=PVETAF(0:KFLEV+1)

DO J_ = 1, KPDUP
  IADDR_(J_,KGLN:KGLX)=IADDR(KGLN:KGLX)
ENDDO
DO J_ = 1, KPDUP
! ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZLSDEPI_(J_,KGLN:KGLX)=PLSDEPI(KGLN:KGLX)
  ZRLATI_(J_,KGLN:KGLX)=PLATI(KGLN:KGLX)
  ZRIPI0_(J_,KGLN:KGLX)=PIPI0(KGLN:KGLX)
  ZRIPI1_(J_,KGLN:KGLX)=PIPI1(KGLN:KGLX)
  ZRIPI2_(J_,KGLN:KGLX)=PIPI2(KGLN:KGLX)
  IF (LOPT_SCALAR) THEN
    ZVCUICO_(J_,1:4,0:KFLEV-1)=PVCUICO(1:4,0:KFLEV-1)
  ELSE
!CDIR NOUNROLL
    DO JLEV=1,4*KFLEV
      ZVCUICO_(J_,JLEV,0)=PVCUICO(JLEV,0)
    ENDDO
  ENDIF
ENDDO
IF (LLSLHDQUAD) THEN
  DO J_ = 1, KPDUP
    ZSLD1_(J_,KGLN:KGLX)=PSLD1(KGLN:KGLX)
    ZSLD2_(J_,KGLN:KGLX)=PSLD2(KGLN:KGLX)
    ZSLD3_(J_,KGLN:KGLX)=PSLD3(KGLN:KGLX)
    IF (LOPT_SCALAR) THEN
      ZVSLD_(J_,1:3,0:KFLEV-1)=PVSLD(1:3,0:KFLEV-1)
    ELSE
!CDIR NOUNROLL
      DO JLEV=1,3*KFLEV
        ZVSLD_(J_,JLEV,0)=PVSLD(JLEV,0)
      ENDDO
    ENDIF
  ENDDO
ENDIF
IF ( LLSLHD ) THEN
  DO J_ = 1, KPDUP
    ZSLDW_(J_,1:3,1:3,KGLN:KGLX)=PSLDW(1:3,1:3,KGLN:KGLX)
    IF (LOPT_SCALAR) THEN
      ZVSLDW_(J_,1:3,1:3,0:KFLEV-1)=PVSLDW(1:3,1:3,0:KFLEV-1)
    ELSE
!CDIR NOUNROLL
      DO JLEV=1,9*KFLEV
        ZVSLDW_(J_,JLEV,1,0)=PVSLDW(JLEV,1,0)
      ENDDO
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV

    ! * Calculation of linear weights, KL0.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(IJ_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+1))&
       & /(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)/(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))

      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)

      ILEV  =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETA(ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      KLEV(JROF,JLEV)=ILEV

      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETA(ILEV+1))/&
       & (ZVETA(ILEV+2)-ZVETA(ILEV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETA(ILEV+2)-ZVETA(ILEV+1))

      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA+1)+NSLEXT(ILO1,ILA+1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA+2)+NSLEXT(ILO2,ILA+2)
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
      IF(LNEW_MASK_SL)THEN
!CDIR NODEP
        DO JROF=KST,KPROF
          MASK_SL2A(KL0(JROF,JLEV,1)  )=2
          MASK_SL2A(KL0(JROF,JLEV,2)  )=2
        ENDDO
      ELSE
!CDIR NODEP
        DO JROF=KST,KPROF
          MASK_SL2(KL0(JROF,JLEV,1)  )=4
          MASK_SL2(KL0(JROF,JLEV,2)  )=4
        ENDDO
      ENDIF
    ENDIF

    DO JROF=KST,KPROF
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*KLEV(JROF,JLEV)
    ENDDO

  ENDDO

ENDIF

!        1.02  Coordinates and weights for trilinear interpolations
!              + 4 points interpolations.

IF (KWIS == 102) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0, KLH0.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(IJ_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+1))&
       & /(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)/(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))

      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)

      ILEVV =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV

      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETA(ILEVV+2)-ZVETA(ILEVV+1))

      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA+1)+NSLEXT(ILO1,ILA+1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA+2)+NSLEXT(ILO2,ILA+2)

      KLH0(JROF,JLEV,1)=IADDR_(IJ_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(IJ_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
!CDIR NODEP
      DO JROF=KST,KPROF
        MASK_SL2(KL0(JROF,JLEV,1)  )=4
        MASK_SL2(KL0(JROF,JLEV,2)  )=4
      ENDDO
    ENDIF

    DO JROF=KST,KPROF
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*KLEV(JROF,JLEV)
    ENDDO

  ENDDO

ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations only 4 points cubic
!              interpolations are used.

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0, KLH0.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(IJ_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+1))&
       & /(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)/(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA)
      ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+3)

      ! for input to LASCAW_CLA_TL.
      IILA(JROF)=ILA
      ZZWH5(JROF,1)=(ZDA*ZDC)*ZDD*ZRIPI0_(IJ_,ILA+1)
      ZZWH5(JROF,2)=(ZDA*ZDB)*ZDD*ZRIPI1_(IJ_,ILA+1)
      ZZWH5(JROF,3)=(ZDA*ZDB)*ZDC*ZRIPI2_(IJ_,ILA+1)
      ZZWH(JROF,1)=(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)*ZRIPI0_(IJ_,ILA+1)
      ZZWH(JROF,2)=(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)*ZRIPI1_(IJ_,ILA+1)
      ZZWH(JROF,3)=(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)*ZRIPI2_(IJ_,ILA+1)

      ZLO   =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA  )
      ILO   =INT(ZLO )
      PDLO5(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA  )
      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)
      ZLO3  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO5(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDLO(JROF,JLEV,3)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+3)

      ILEVV=KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETA(ILEVV+2)-ZVETA(ILEVV+1))

      KL0(JROF,JLEV,0)=IADDR_(IJ_,ILA  )+NSLEXT(ILO ,ILA  )
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA+1)+NSLEXT(ILO1,ILA+1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA+2)+NSLEXT(ILO2,ILA+2)
      KL0(JROF,JLEV,3)=IADDR_(IJ_,ILA+3)+NSLEXT(ILO3,ILA+3)

      KLH0(JROF,JLEV,0)=IADDR_(IJ_,ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(IJ_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(IJ_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(IJ_,ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
      IF(LNEW_MASK_SL)THEN
!CDIR NODEP
        DO JROF=KST,KPROF
          MASK_SL2A(KL0(JROF,JLEV,0)  )=2
          MASK_SL2(KL0(JROF,JLEV,1)  )=4
          MASK_SL2(KL0(JROF,JLEV,2)  )=4
          MASK_SL2A(KL0(JROF,JLEV,3)  )=2
        ENDDO
      ELSE
!CDIR NODEP
        DO JROF=KST,KPROF
          MASK_SL2(KL0(JROF,JLEV,0)  )=4
          MASK_SL2(KL0(JROF,JLEV,1)  )=4
          MASK_SL2(KL0(JROF,JLEV,2)  )=4
          MASK_SL2(KL0(JROF,JLEV,3)  )=4
        ENDDO
      ENDIF
    ENDIF

    DO JROF=KST,KPROF
      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*KLEV(JROF,JLEV)
    ENDDO

    ! * Calculation of PCLA and PCLASLD
    !   + calculation of PCLA5 and PCLASLD5:
    CALL LASCAW_CLA_TL(KPROMB,KGLN,KGLX,KST,KPROF,LLT_SLHD,&
     & IILA,ZZWH,PDLAT(1,JLEV),PKAPPA(1,JLEV),ZSLD1_,ZSLD2_,ZSLD3_,ZSLDW_,&
     & ZZWH5,PDLAT5(1,JLEV),PKAPPA5(1,JLEV),&
     & PCLA(1:KPROMB,JLEV:JLEV,1:3),PCLASLD(1:KPROMB,JLEV:JLEV,1:3),&
     & PCLA5(1:KPROMB,JLEV:JLEV,1:3),PCLASLD5(1:KPROMB,JLEV:JLEV,1:3))

    ! * Calculation of PCLO and PCLOSLD
    !   + calculation of PCLO5 and PCLOSLD5:
    CALL LASCAW_CLO_TL(KPROMB,KST,KPROF,LLT_SLHD,PDLO(1,JLEV,1),PKAPPA(1,JLEV),&
     & PDLO5(1,JLEV,1),PKAPPA5(1,JLEV),&
     & PCLO(1:KPROMB,JLEV:JLEV,1:3,1:1),PCLOSLD(1:KPROMB,JLEV:JLEV,1:3,1:1),&
     & PCLO5(1:KPROMB,JLEV:JLEV,1:3,1:1),PCLOSLD5(1:KPROMB,JLEV:JLEV,1:3,1:1))
    CALL LASCAW_CLO_TL(KPROMB,KST,KPROF,LLT_SLHD,PDLO(1,JLEV,2),PKAPPA(1,JLEV),&
     & PDLO5(1,JLEV,2),PKAPPA5(1,JLEV),&
     & PCLO(1:KPROMB,JLEV:JLEV,1:3,2:2),PCLOSLD(1:KPROMB,JLEV:JLEV,1:3,2:2),&
     & PCLO5(1:KPROMB,JLEV:JLEV,1:3,2:2),PCLOSLD5(1:KPROMB,JLEV:JLEV,1:3,2:2))

    ! * Calculation of PVINTW and PVINTWSLD
    !   + calculation of PVINTW5 and PVINTWSLD5:
    CALL LASCAW_VINTW_TL(KPROMB,KFLEV,1,KST,KPROF,LLT_SLHD,KLEV(1,JLEV),&
    & PLEV(1,JLEV),PDVER(1,JLEV),PKAPPA(1,JLEV),PVETAF,ZVCUICO_,ZVSLD_,ZVSLDW_,&
    & PLEV5(1,JLEV),PDVER5(1,JLEV),PKAPPA5(1,JLEV),&
    & PVINTW(1:KPROMB,JLEV:JLEV,1:3),PVINTWSLD(1:KPROMB,JLEV:JLEV,1:3),&
    & PVINTW5(1:KPROMB,JLEV:JLEV,1:3),PVINTWSLD5(1:KPROMB,JLEV:JLEV,1:3))

  ENDDO

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations 4 points cubic
!              interpolations and Hermite cubic interpolations are used.

IF (KWIS == 104) THEN      !!! TL not supported !!!
  CALL ABOR1('LASCAWTL: The option KWIS=104 is not supported by TL code')
ENDIF

!        1.05  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.
!              For vertical interpolation cubic B-spline
!              interpolation are used.

IF (KWIS == 105) THEN !!! TL not supported !!!
  CALL ABOR1('LASCAWTL: The option KWIS=105 is not supported by TL code')
ENDIF

!     ----------------------------------------------------------------

!*       2.    2D MODEL AND CASES IN THE 3D MODEL WHERE ONLY
!              2D INTERPOLATIONS ARE NEEDED.
!              ---------------------------------------------

!        2.01  Coordinates and weights for bilinear interpolations.

IF (KWIS == 201) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(IJ_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+1))&
       & /(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)  /(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))

      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)

      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
!CDIR NODEP
      DO JROF=KST,KPROF
        MASK_SL2(KL0(JROF,JLEV,1)  )=4
        MASK_SL2(KL0(JROF,JLEV,2)  )=4
      ENDDO
    ENDIF

  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(IJ_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+1))&
       & /(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV) /(ZRLATI_(IJ_,ILA+2)-ZRLATI_(IJ_,ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA)
      ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(IJ_,ILA+3)

      ! for input to LASCAW_CLA_TL.
      IILA(JROF)=ILA
      ZZWH5(JROF,1)=(ZDA*ZDC)*ZDD*ZRIPI0_(IJ_,ILA+1)
      ZZWH5(JROF,2)=(ZDA*ZDB)*ZDD*ZRIPI1_(IJ_,ILA+1)
      ZZWH5(JROF,3)=(ZDA*ZDB)*ZDC*ZRIPI2_(IJ_,ILA+1)
      ZZWH(JROF,1)=(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)*ZRIPI0_(IJ_,ILA+1)
      ZZWH(JROF,2)=(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)*ZRIPI1_(IJ_,ILA+1)
      ZZWH(JROF,3)=(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)*ZRIPI2_(IJ_,ILA+1)

      ZLO   =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA  )
      ILO   =INT(ZLO )
      PDLO5(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA  )
      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+2)
      ZLO3  =PLON5(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO5(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDLO(JROF,JLEV,3)=PLON(JROF,JLEV)*ZLSDEPI_(IJ_,ILA+3)

      KL0(JROF,JLEV,0)=IADDR_(IJ_,ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=IADDR_(IJ_,ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
!CDIR NODEP
      DO JROF=KST,KPROF
        MASK_SL2(KL0(JROF,JLEV,0)  )=4
        MASK_SL2(KL0(JROF,JLEV,1)  )=4
        MASK_SL2(KL0(JROF,JLEV,2)  )=4
        MASK_SL2(KL0(JROF,JLEV,3)  )=4
      ENDDO
    ENDIF

    ! * Calculation of PCLA and PCLASLD
    !   + calculation of PCLA5 and PCLASLD5:
    CALL LASCAW_CLA_TL(KPROMB,KGLN,KGLX,KST,KPROF,LLT_SLHD,&
     & IILA,ZZWH,PDLAT(1,JLEV),PKAPPA(1,JLEV),ZSLD1_,ZSLD2_,ZSLD3_,ZSLDW_,&
     & ZZWH5,PDLAT5(1,JLEV),PKAPPA5(1,JLEV),&
     & PCLA(1:KPROMB,JLEV:JLEV,1:3),PCLASLD(1:KPROMB,JLEV:JLEV,1:3),&
     & PCLA5(1:KPROMB,JLEV:JLEV,1:3),PCLASLD5(1:KPROMB,JLEV:JLEV,1:3))

    ! * Calculation of PCLO and PCLOSLD
    !   + calculation of PCLO5 and PCLOSLD5:
    CALL LASCAW_CLO_TL(KPROMB,KST,KPROF,LLT_SLHD,PDLO(1,JLEV,1),PKAPPA(1,JLEV),&
     & PDLO5(1,JLEV,1),PKAPPA5(1,JLEV),&
     & PCLO(1:KPROMB,JLEV:JLEV,1:3,1:1),PCLOSLD(1:KPROMB,JLEV:JLEV,1:3,1:1),&
     & PCLO5(1:KPROMB,JLEV:JLEV,1:3,1:1),PCLOSLD5(1:KPROMB,JLEV:JLEV,1:3,1:1))
    CALL LASCAW_CLO_TL(KPROMB,KST,KPROF,LLT_SLHD,PDLO(1,JLEV,2),PKAPPA(1,JLEV),&
     & PDLO5(1,JLEV,2),PKAPPA5(1,JLEV),&
     & PCLO(1:KPROMB,JLEV:JLEV,1:3,2:2),PCLOSLD(1:KPROMB,JLEV:JLEV,1:3,2:2),&
     & PCLO5(1:KPROMB,JLEV:JLEV,1:3,2:2),PCLOSLD5(1:KPROMB,JLEV:JLEV,1:3,2:2))

  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAWTL',1,ZHOOK_HANDLE)
END SUBROUTINE LASCAWTL
