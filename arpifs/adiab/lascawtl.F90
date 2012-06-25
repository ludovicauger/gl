!ocl list_copy(32,IADDR)
!ocl list_copy(32,PLSDEPI)
!ocl list_copy(32,PLATI)
!ocl list_copy(32,PIPI0)
!ocl list_copy(32,PIPI1)
!ocl list_copy(32,PIPI2)
!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVETAH)
!ocl list_copy(32,PVCUICO)
!!!ocl list_copy(32,NSLEXT)
SUBROUTINE LASCAWTL(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KFLDN,KFLDX,KSTABUF,KWIS,KHOR,&
 & LDSLHD,LDSLHDQUAD,&
 & P4JP,PIS2,PLSDEPI,PLATI,&
 & PIPI0,PIPI1,PIPI2,PSLD1,PSLD2,PSLD3,PSLDW,PLON,PLAT,PLEV,&
 & PLON5,PLAT5,PLEV5,&
 & PVETAF,PVETAH,KVAUTF,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,PKAPPA,PKAPPA5,&
 & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,KL0,KLH0,KLEV,&
 & PDVER,PVINTW,PVINTWSLD,&
 & PDLAT5,PCLA5,PCLASLD5,PDLO5,PCLO5,PCLOSLD5,&
 & PDVER5,PVINTW5,PVINTWSLD5 )  

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMDYNA  , ONLY : LSLHD_OLD,SLHDKMIN ,SLHDKMAX , &
 &                    SLHDEPSH
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF
USE YOMMASK  , ONLY : MASK_SL2, LSLONDEM_ACTIVE, MASK_SL2A, LNEW_MASK_SL
USE YOMLASCAW,ONLY  : KPDUP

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
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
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
!          PVETAH  - Values of ETA at half levels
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

!        No external.
!        Called by LARCINTL.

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
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM)               :: KFLDX ! Argument NOT used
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
REAL(KIND=JPRB)                  :: PVETAH(0:KFLEV) ! Argument NOT used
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
 & ILO, ILO1, ILO2, ILO3, IZLAT, JLAT, JLEV, &
 & JROF  

REAL(KIND=JPRB) :: PD, Z1M2EPSH, ZD0, ZD1, ZD2, ZD3, ZDA, ZDB, ZDC, ZDD,&
 & ZFAC, ZLO, ZLO1, ZLO2, ZLO3, &
 & ZWA1, ZWA2, ZWA3, ZWD1, ZWD2, ZWD3, ZWDS1, ZWDS2, ZWDS3, &
 & ZWH1, ZWH2, ZWH3, ZWL1, ZWL2, ZWL3, &
 & ZWA15, ZWA25, ZWA35, ZWD15, ZWD25, ZWD35, ZWDS15, ZWDS25, ZWDS35, &
 & ZWH15, ZWH25, ZWH35, ZWL15, ZWL25, ZWL35

LOGICAL :: LLSLHD, LLSLHDQUAD, LLSLHD_OLD

! Duplicata of some dummy or local arrays for optimisation on NEC platform.
INTEGER(KIND=JPIM) :: J_, JK_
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

REAL(KIND=JPRB),PARAMETER :: Z6_R=1.0_JPRB/6.0_JPRB
REAL(KIND=JPRB) :: FLAG1, FLAG2, FLAG3
REAL(KIND=JPRB) :: FDLAG1, FDLAG2, FDLAG3
REAL(KIND=JPRB) :: FQUAD1, FQUAD2, FQUAD3
REAL(KIND=JPRB) :: FDQUAD1, FDQUAD2, FDQUAD3

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

! functions
! weights for cubic Lagrange interpolation (regular nodes)
FLAG1(PD)= 0.5_JPRB*(PD+1.0_JPRB)   *(PD-1.0_JPRB)*(PD-2.0_JPRB)
FLAG2(PD)=-0.5_JPRB*(PD+1.0_JPRB)*PD              *(PD-2.0_JPRB)
FLAG3(PD)= Z6_R    *(PD+1.0_JPRB)*PD*(PD-1.0_JPRB)
FDLAG1(PD)= 0.5_JPRB*(3.0_JPRB*PD*PD-4.0_JPRB*PD-1.0_JPRB)
FDLAG2(PD)=-0.5_JPRB*(3.0_JPRB*PD*PD-2.0_JPRB*PD-2.0_JPRB)
FDLAG3(PD)= Z6_R    *(3.0_JPRB*PD*PD-1.0_JPRB)

! weights for quadratic SLHD interpolation (regular nodes)
FQUAD1(PD)=(1.0_JPRB-PD)*(1.0_JPRB+0.25_JPRB*PD)
FQUAD2(PD)=PD*(1.25_JPRB-0.25_JPRB*PD)
FQUAD3(PD)=0.25_JPRB*PD*(PD-1.0_JPRB)
FDQUAD1(PD)=-0.5_JPRB*PD - 0.75_JPRB
FDQUAD2(PD)=-0.5_JPRB*PD + 1.25_JPRB
FDQUAD3(PD)= 0.5_JPRB*PD - 0.25_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAWTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! cases relevant for SLHD scheme (switches LDSLHD, LDSLHDQUAD are
! deactivated during computation of medium points in LAPINEA)
LLSLHD=LDSLHD.AND. &
 & (KWIS==103.OR. &
 &  KWIS==203)
LLSLHDQUAD=LDSLHDQUAD.AND. &
 & (KWIS==103.OR. &
 &  KWIS==203)

! switch for old SLHD scheme
LLSLHD_OLD=LLSLHD.AND.LSLHD_OLD

! auxiliary quantity for Laplacian smoother
Z1M2EPSH=1.0_JPRB-2.0_JPRB*SLHDEPSH

DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)
ENDDO

IFLVM2=KFLEV-2

! * matches with the case kslev=1 of lascaw (AD of kslev=0 not yet coded).
ZVETA(0:KFLEV+1)=PVETAF(0:KFLEV+1)

DO J_ = 1, KPDUP
  DO JK_ = KGLN, KGLX
    IADDR_(J_,JK_)=IADDR(JK_)
  ENDDO
ENDDO
!CDIR SHORTLOOP
DO J_ = 1, KPDUP
! ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZLSDEPI_(J_,KGLN:KGLX)=PLSDEPI(KGLN:KGLX)
  ZRLATI_(J_,KGLN:KGLX)=PLATI(KGLN:KGLX)
  ZRIPI0_(J_,KGLN:KGLX)=PIPI0(KGLN:KGLX)
  ZRIPI1_(J_,KGLN:KGLX)=PIPI1(KGLN:KGLX)
  ZRIPI2_(J_,KGLN:KGLX)=PIPI2(KGLN:KGLX)
  !CDIR COLLAPSE
  ZVCUICO_(J_,1:4,0:KFLEV-1)=PVCUICO(1:4,0:KFLEV-1)
ENDDO
IF (LLSLHDQUAD) THEN
!CDIR SHORTLOOP
  DO J_ = 1, KPDUP
    ZSLD1_(J_,KGLN:KGLX)=PSLD1(KGLN:KGLX)
    ZSLD2_(J_,KGLN:KGLX)=PSLD2(KGLN:KGLX)
    ZSLD3_(J_,KGLN:KGLX)=PSLD3(KGLN:KGLX)
    !CDIR COLLAPSE
    ZVSLD_(J_,1:3,0:KFLEV-1)=PVSLD(1:3,0:KFLEV-1)
  ENDDO
ENDIF
IF ( LLSLHD ) THEN
!CDIR SHORTLOOP
  DO J_ = 1, KPDUP
    !CDIR COLLAPSE
    ZSLDW_(J_,1:3,1:3,KGLN:KGLX)=PSLDW(1:3,1:3,KGLN:KGLX)
    !CDIR COLLAPSE
    ZVSLDW_(J_,1:3,1:3,0:KFLEV-1)=PVSLDW(1:3,1:3,0:KFLEV-1)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
!CDIR NODEP
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)/(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)

      ILEV  =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETA(ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETA(ILEV+1))/&
       & (ZVETA(ILEV+2)-ZVETA(ILEV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETA(ILEV+2)-ZVETA(ILEV+1))

      KL0(JROF,JLEV,1)=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(KL0(JROF,JLEV,1)  )=2
          MASK_SL2A(KL0(JROF,JLEV,2)  )=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,1)  )=4
          MASK_SL2(KL0(JROF,JLEV,2)  )=4
        ENDIF
      ENDIF

      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEV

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
!CDIR NODEP
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)/(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)

      ILEVV =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETA(ILEVV+2)-ZVETA(ILEVV+1))

      KL0(JROF,JLEV,1)=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1)  )=4
        MASK_SL2(KL0(JROF,JLEV,2)  )=4
      ENDIF

      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV

      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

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

!CDIR NODEP
    DO JROF=KSTART,KPROF

#if defined(NECSX)
      ! scalar variable initialization (to meet vectorization condition)
      ZWA1=0._JPRB
      ZWA2=0._JPRB
      ZWA3=0._JPRB
      ZWD1=0._JPRB
      ZWD2=0._JPRB
      ZWD3=0._JPRB
      ZWDS1=0._JPRB
      ZWDS2=0._JPRB
      ZWDS3=0._JPRB
      ZWL1=0._JPRB
      ZWL2=0._JPRB
      ZWL3=0._JPRB

      ZWA15=0._JPRB
      ZWA25=0._JPRB
      ZWA35=0._JPRB
      ZWD15=0._JPRB
      ZWD25=0._JPRB
      ZWD35=0._JPRB
      ZWDS15=0._JPRB
      ZWDS25=0._JPRB
      ZWDS35=0._JPRB
      ZWL15=0._JPRB
      ZWL25=0._JPRB
      ZWL35=0._JPRB
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)/(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA)
      ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+3)

      ZWH15=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
      ZWH25=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
      ZWH35=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)
      ZWH1=(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)*ZRIPI0_(J_,ILA+1)
      ZWH2=(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)*ZRIPI1_(J_,ILA+1)
      ZWH3=(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)*ZRIPI2_(J_,ILA+1)
      
      IF (LLSLHDQUAD) THEN
        ZWL25=PDLAT5(JROF,JLEV)
        ZWL15=1.0_JPRB-ZWL25
        ZWL35=ZSLD3_(J_,ILA+1)*ZWL15*ZWL25
        ZWL15=ZWL15+ZSLD1_(J_,ILA+1)*ZWL35
        ZWL25=ZWL25+ZSLD2_(J_,ILA+1)*ZWL35

        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=-ZWL2
        ZWL3=ZSLD3_(J_,ILA+1)*((ZWL1-ZWL2)*PDLAT5(JROF,JLEV) + ZWL2)
        ZWL1=ZWL1+ZSLD1_(J_,ILA+1)*ZWL3
        ZWL2=ZWL2+ZSLD2_(J_,ILA+1)*ZWL3
      ELSEIF (LLSLHD_OLD) THEN
        ZWL25=PDLAT5(JROF,JLEV)
        ZWL15=1.0_JPRB-ZWL25
        ZWL35=0.0_JPRB
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=ZSLDW_(J_,1,1,ILA+1)*ZWD15+ZSLDW_(J_,1,2,ILA+1)*ZWD25+ &
         &     ZSLDW_(J_,1,3,ILA+1)*ZWD35
        ZWDS25=ZSLDW_(J_,2,1,ILA+1)*ZWD15+ZSLDW_(J_,2,2,ILA+1)*ZWD25+ &
         &     ZSLDW_(J_,2,3,ILA+1)*ZWD35
        ZWDS35=ZSLDW_(J_,3,1,ILA+1)*ZWD15+ZSLDW_(J_,3,2,ILA+1)*ZWD25+ &
         &     ZSLDW_(J_,3,3,ILA+1)*ZWD35
        PCLA5(JROF,JLEV,1)=ZWA15
        PCLA5(JROF,JLEV,2)=ZWA25
        PCLA5(JROF,JLEV,3)=ZWA35
        PCLASLD5(JROF,JLEV,1)=ZWA15+PKAPPA5(JROF,JLEV)*(ZWDS15-ZWA15)
        PCLASLD5(JROF,JLEV,2)=ZWA25+PKAPPA5(JROF,JLEV)*(ZWDS25-ZWA25)
        PCLASLD5(JROF,JLEV,3)=ZWA35+PKAPPA5(JROF,JLEV)*(ZWDS35-ZWA35)

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        ZWD1=ZWH1+SLHDKMAX*(ZWL1-ZWH1)
        ZWD2=ZWH2+SLHDKMAX*(ZWL2-ZWH2)
        ZWD3=ZWH3+SLHDKMAX*(ZWL3-ZWH3)
        ZWDS1=ZSLDW_(J_,1,1,ILA+1)*ZWD1+ZSLDW_(J_,1,2,ILA+1)*ZWD2+ &
         &    ZSLDW_(J_,1,3,ILA+1)*ZWD3
        ZWDS2=ZSLDW_(J_,2,1,ILA+1)*ZWD1+ZSLDW_(J_,2,2,ILA+1)*ZWD2+ &
         &    ZSLDW_(J_,2,3,ILA+1)*ZWD3
        ZWDS3=ZSLDW_(J_,3,1,ILA+1)*ZWD1+ZSLDW_(J_,3,2,ILA+1)*ZWD2+ &
         &    ZSLDW_(J_,3,3,ILA+1)*ZWD3
        PCLA(JROF,JLEV,1)=ZWA1
        PCLA(JROF,JLEV,2)=ZWA2
        PCLA(JROF,JLEV,3)=ZWA3
        PCLASLD(JROF,JLEV,1)=ZWA1+PKAPPA5(JROF,JLEV)*(ZWDS1-ZWA1) &
         &                       +PKAPPA(JROF,JLEV)*(ZWDS15-ZWA15)
        PCLASLD(JROF,JLEV,2)=ZWA2+PKAPPA5(JROF,JLEV)*(ZWDS2-ZWA2) &
         &                       +PKAPPA(JROF,JLEV)*(ZWDS25-ZWA25)
        PCLASLD(JROF,JLEV,3)=ZWA3+PKAPPA5(JROF,JLEV)*(ZWDS3-ZWA3) &
         &                       +PKAPPA(JROF,JLEV)*(ZWDS35-ZWA35)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        PCLA5(JROF,JLEV,1)=ZWA15
        PCLA5(JROF,JLEV,2)=ZWA25
        PCLA5(JROF,JLEV,3)=ZWA35

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLA(JROF,JLEV,1)=ZWA1
        PCLA(JROF,JLEV,2)=ZWA2
        PCLA(JROF,JLEV,3)=ZWA3
      ELSE
        PCLA5(JROF,JLEV,1)=ZWH15
        PCLA5(JROF,JLEV,2)=ZWH25
        PCLA5(JROF,JLEV,3)=ZWH35

        PCLA(JROF,JLEV,1)=ZWH1
        PCLA(JROF,JLEV,2)=ZWH2
        PCLA(JROF,JLEV,3)=ZWH3
      ENDIF

      ZLO   =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ILO   =INT(ZLO )
      PDLO5(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ZLO3  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO5(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDLO(JROF,JLEV,3)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)

      ILEVV=KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETA(ILEVV+2)-ZVETA(ILEVV+1))

      KL0(JROF,JLEV,0)=IADDR_(J_,ILA  )+NSLEXT(ILO ,ILA  )
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA+3)+NSLEXT(ILO3,ILA+3)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(KL0(JROF,JLEV,0)  )=2
          MASK_SL2(KL0(JROF,JLEV,1)  )=4
          MASK_SL2(KL0(JROF,JLEV,2)  )=4
          MASK_SL2A(KL0(JROF,JLEV,3)  )=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,0)  )=4
          MASK_SL2(KL0(JROF,JLEV,1)  )=4
          MASK_SL2(KL0(JROF,JLEV,2)  )=4
          MASK_SL2(KL0(JROF,JLEV,3)  )=4
        ENDIF
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR_(J_,ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(J_,ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

    ENDDO

    DO JLAT=1,2 ! to unroll the loop in more automatic way, it
                ! is moved with respect to NL code
!CDIR NOLSTVAL
!CDIR NODEP
    DO JROF=KSTART,KPROF

#if defined(NECSX)
      ! scalar variable initialization (to meet vectorization condition)
      ZWA1=0._JPRB
      ZWA2=0._JPRB
      ZWA3=0._JPRB
      ZWD1=0._JPRB
      ZWD2=0._JPRB
      ZWD3=0._JPRB
      ZWDS1=0._JPRB
      ZWDS2=0._JPRB
      ZWDS3=0._JPRB
      ZWL1=0._JPRB
      ZWL2=0._JPRB
      ZWL3=0._JPRB

      ZWA15=0._JPRB
      ZWA25=0._JPRB
      ZWA35=0._JPRB
      ZWD15=0._JPRB
      ZWD25=0._JPRB
      ZWD35=0._JPRB
      ZWDS15=0._JPRB
      ZWDS25=0._JPRB
      ZWDS35=0._JPRB
      ZWL15=0._JPRB
      ZWL25=0._JPRB
      ZWL35=0._JPRB
#endif


      ZWH15=FLAG1(PDLO5(JROF,JLEV,JLAT))
      ZWH25=FLAG2(PDLO5(JROF,JLEV,JLAT))
      ZWH35=FLAG3(PDLO5(JROF,JLEV,JLAT))
      ZWH1=FDLAG1(PDLO5(JROF,JLEV,JLAT))*PDLO(JROF,JLEV,JLAT)
      ZWH2=FDLAG2(PDLO5(JROF,JLEV,JLAT))*PDLO(JROF,JLEV,JLAT)
      ZWH3=FDLAG3(PDLO5(JROF,JLEV,JLAT))*PDLO(JROF,JLEV,JLAT)
      IF (LLSLHDQUAD) THEN
        ZWL15=FQUAD1(PDLO5(JROF,JLEV,JLAT))
        ZWL25=FQUAD2(PDLO5(JROF,JLEV,JLAT))
        ZWL35=FQUAD3(PDLO5(JROF,JLEV,JLAT))
        ZWL1=FDQUAD1(PDLO5(JROF,JLEV,JLAT))*PDLO(JROF,JLEV,JLAT)
        ZWL2=FDQUAD2(PDLO5(JROF,JLEV,JLAT))*PDLO(JROF,JLEV,JLAT)
        ZWL3=FDQUAD3(PDLO5(JROF,JLEV,JLAT))*PDLO(JROF,JLEV,JLAT)
      ELSEIF (LLSLHD_OLD) THEN
        ZWL25=PDLO5(JROF,JLEV,JLAT)
        ZWL15=1.0_JPRB-ZWL25
        ZWL35=0.0_JPRB
        ZWL2=PDLO(JROF,JLEV,JLAT)
        ZWL1=-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=Z1M2EPSH*ZWD15+SLHDEPSH*ZWD25
        ZWDS25=SLHDEPSH*ZWD15+Z1M2EPSH*ZWD25
        ZWDS35=SLHDEPSH*ZWD25+ZWD35
        PCLO5(JROF,JLEV,1,JLAT)=ZWA15
        PCLO5(JROF,JLEV,2,JLAT)=ZWA25
        PCLO5(JROF,JLEV,3,JLAT)=ZWA35
        PCLOSLD5(JROF,JLEV,1,JLAT)=ZWA15+PKAPPA5(JROF,JLEV)*(ZWDS15-ZWA15)
        PCLOSLD5(JROF,JLEV,2,JLAT)=ZWA25+PKAPPA5(JROF,JLEV)*(ZWDS25-ZWA25)
        PCLOSLD5(JROF,JLEV,3,JLAT)=ZWA35+PKAPPA5(JROF,JLEV)*(ZWDS35-ZWA35)

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        ZWD1=ZWH1+SLHDKMAX*(ZWL1-ZWH1)
        ZWD2=ZWH2+SLHDKMAX*(ZWL2-ZWH2)
        ZWD3=ZWH3+SLHDKMAX*(ZWL3-ZWH3)
        ZWDS1=Z1M2EPSH*ZWD1+SLHDEPSH*ZWD2
        ZWDS2=SLHDEPSH*ZWD1+Z1M2EPSH*ZWD2
        ZWDS3=SLHDEPSH*ZWD2+ZWD3
        PCLO(JROF,JLEV,1,JLAT)=ZWA1
        PCLO(JROF,JLEV,2,JLAT)=ZWA2
        PCLO(JROF,JLEV,3,JLAT)=ZWA3
        PCLOSLD(JROF,JLEV,1,JLAT)=ZWA1+PKAPPA(JROF,JLEV)*(ZWDS15-ZWA15) &
          &                           +PKAPPA5(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,JLAT)=ZWA2+PKAPPA(JROF,JLEV)*(ZWDS25-ZWA25) &
          &                           +PKAPPA5(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,JLAT)=ZWA3+PKAPPA(JROF,JLEV)*(ZWDS35-ZWA35) &
          &                           +PKAPPA5(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        PCLO5(JROF,JLEV,1,JLAT)=ZWA15
        PCLO5(JROF,JLEV,2,JLAT)=ZWA25
        PCLO5(JROF,JLEV,3,JLAT)=ZWA35

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,JLAT)=ZWA1
        PCLO(JROF,JLEV,2,JLAT)=ZWA2
        PCLO(JROF,JLEV,3,JLAT)=ZWA3
      ELSE
        PCLO5(JROF,JLEV,1,JLAT)=ZWH15
        PCLO5(JROF,JLEV,2,JLAT)=ZWH25
        PCLO5(JROF,JLEV,3,JLAT)=ZWH35

        PCLO(JROF,JLEV,1,JLAT)=ZWH1
        PCLO(JROF,JLEV,2,JLAT)=ZWH2
        PCLO(JROF,JLEV,3,JLAT)=ZWH3
      ENDIF

    ENDDO
    ENDDO ! JLAT

    DO JROF=KSTART,KPROF

#if defined(NECSX)
      ! scalar variable initialization (to meet vectorization condition)
      ZWA1=0._JPRB
      ZWA2=0._JPRB
      ZWA3=0._JPRB
      ZWD1=0._JPRB
      ZWD2=0._JPRB
      ZWD3=0._JPRB
      ZWDS1=0._JPRB
      ZWDS2=0._JPRB
      ZWDS3=0._JPRB
      ZWL1=0._JPRB
      ZWL2=0._JPRB
      ZWL3=0._JPRB

      ZWA15=0._JPRB
      ZWA25=0._JPRB
      ZWA35=0._JPRB
      ZWD15=0._JPRB
      ZWD25=0._JPRB
      ZWD35=0._JPRB
      ZWDS15=0._JPRB
      ZWDS25=0._JPRB
      ZWDS35=0._JPRB
      ZWL15=0._JPRB
      ZWL25=0._JPRB
      ZWL35=0._JPRB
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD0=PLEV5(JROF,JLEV)-ZVETA(ILEVV  )
        ZD1=PLEV5(JROF,JLEV)-ZVETA(ILEVV+1)
        ZD2=PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)
        ZD3=PLEV5(JROF,JLEV)-ZVETA(ILEVV+3)
        ZWH15=ZD0    *ZD2*ZD3*ZVCUICO_(J_,2,ILEVV)
        ZWH25=ZD0*ZD1    *ZD3*ZVCUICO_(J_,3,ILEVV)
        ZWH35=ZD0*ZD1*ZD2    *ZVCUICO_(J_,4,ILEVV)
        ZWH1=(ZD0*(ZD2+ZD3)+ZD2*ZD3)&
         & *PLEV(JROF,JLEV)*ZVCUICO_(J_,2,ILEVV)  
        ZWH2=(ZD0*(ZD1+ZD3)+ZD1*ZD3)&
         & *PLEV(JROF,JLEV)*ZVCUICO_(J_,3,ILEVV)  
        ZWH3=(ZD0*(ZD1+ZD2)+ZD1*ZD2)&
         & *PLEV(JROF,JLEV)*ZVCUICO_(J_,4,ILEVV)  
        IF (LLSLHDQUAD) THEN
          ZWL25=PDVER5(JROF,JLEV)
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=ZVSLD_(J_,3,ILEVV)*ZWL15*ZWL25
          ZWL15=ZWL15+ZVSLD_(J_,1,ILEVV)*ZWL35
          ZWL25=ZWL25+ZVSLD_(J_,2,ILEVV)*ZWL35
          ZWL2=PDVER(JROF,JLEV)
          ZWL1=-ZWL2
          ZWL3=ZVSLD_(J_,3,ILEVV)*((ZWL1-ZWL2)*PDVER5(JROF,JLEV)+ZWL2)
          ZWL1=ZWL1+ZVSLD_(J_,1,ILEVV)*ZWL3
          ZWL2=ZWL2+ZVSLD_(J_,2,ILEVV)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          ZWL25=PDVER5(JROF,JLEV)
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=0.0_JPRB
          ZWL2=PDVER(JROF,JLEV)
          ZWL1=-ZWL2
          ZWL3=0.0_JPRB
        ENDIF
        IF (LLSLHD) THEN
          ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
          ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
          ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
          ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
          ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
          ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
          ZWDS15=ZVSLDW_(J_,1,1,ILEVV)*ZWD15+ZVSLDW_(J_,1,2,ILEVV)*ZWD25+ &
           &    ZVSLDW_(J_,1,3,ILEVV)*ZWD35
          ZWDS25=ZVSLDW_(J_,2,1,ILEVV)*ZWD15+ZVSLDW_(J_,2,2,ILEVV)*ZWD25+ &
           &    ZVSLDW_(J_,2,3,ILEVV)*ZWD35
          ZWDS35=ZVSLDW_(J_,3,1,ILEVV)*ZWD15+ZVSLDW_(J_,3,2,ILEVV)*ZWD25+ &
           &    ZVSLDW_(J_,3,3,ILEVV)*ZWD35
          PVINTW5(JROF,JLEV,1)=ZWA15
          PVINTW5(JROF,JLEV,2)=ZWA25
          PVINTW5(JROF,JLEV,3)=ZWA35
          PVINTWSLD5(JROF,JLEV,1)=ZWA15+PKAPPA5(JROF,JLEV)*(ZWDS15-ZWA15)
          PVINTWSLD5(JROF,JLEV,2)=ZWA25+PKAPPA5(JROF,JLEV)*(ZWDS25-ZWA25)
          PVINTWSLD5(JROF,JLEV,3)=ZWA35+PKAPPA5(JROF,JLEV)*(ZWDS35-ZWA35)

          ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
          ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
          ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
          ZWD1=ZWH1+SLHDKMAX*(ZWL1-ZWH1)
          ZWD2=ZWH2+SLHDKMAX*(ZWL2-ZWH2)
          ZWD3=ZWH3+SLHDKMAX*(ZWL3-ZWH3)
          ZWDS1=ZVSLDW_(J_,1,1,ILEVV)*ZWD1+ZVSLDW_(J_,1,2,ILEVV)*ZWD2+ &
           &    ZVSLDW_(J_,1,3,ILEVV)*ZWD3
          ZWDS2=ZVSLDW_(J_,2,1,ILEVV)*ZWD1+ZVSLDW_(J_,2,2,ILEVV)*ZWD2+ &
           &    ZVSLDW_(J_,2,3,ILEVV)*ZWD3
          ZWDS3=ZVSLDW_(J_,3,1,ILEVV)*ZWD1+ZVSLDW_(J_,3,2,ILEVV)*ZWD2+ &
           &    ZVSLDW_(J_,3,3,ILEVV)*ZWD3
          PVINTW(JROF,JLEV,1)=ZWA1
          PVINTW(JROF,JLEV,2)=ZWA2
          PVINTW(JROF,JLEV,3)=ZWA3
          PVINTWSLD(JROF,JLEV,1)=ZWA1+PKAPPA(JROF,JLEV)*(ZWDS15-ZWA15) &
           &                         +PKAPPA5(JROF,JLEV)*(ZWDS1-ZWA1)
          PVINTWSLD(JROF,JLEV,2)=ZWA2+PKAPPA(JROF,JLEV)*(ZWDS25-ZWA25) &
           &                         +PKAPPA5(JROF,JLEV)*(ZWDS2-ZWA2)
          PVINTWSLD(JROF,JLEV,3)=ZWA3+PKAPPA(JROF,JLEV)*(ZWDS35-ZWA35) &
           &                         +PKAPPA5(JROF,JLEV)*(ZWDS3-ZWA3)
        ELSEIF (LLSLHDQUAD) THEN
          ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
          ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
          ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
          PVINTW5(JROF,JLEV,1)=ZWA15
          PVINTW5(JROF,JLEV,2)=ZWA25
          PVINTW5(JROF,JLEV,3)=ZWA35

          ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
          ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
          ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
          PVINTW(JROF,JLEV,1)=ZWA1
          PVINTW(JROF,JLEV,2)=ZWA2
          PVINTW(JROF,JLEV,3)=ZWA3
        ELSE
          PVINTW5(JROF,JLEV,1)=ZWH15
          PVINTW5(JROF,JLEV,2)=ZWH25
          PVINTW5(JROF,JLEV,3)=ZWH35

          PVINTW(JROF,JLEV,1)=ZWH1
          PVINTW(JROF,JLEV,2)=ZWH2
          PVINTW(JROF,JLEV,3)=ZWH3
        ENDIF
      ELSE
        PVINTW5(JROF,JLEV,1)=1.0_JPRB-PDVER5(JROF,JLEV)
        PVINTW5(JROF,JLEV,2)=PDVER5(JROF,JLEV)
        PVINTW5(JROF,JLEV,3)=0.0_JPRB

        PVINTW(JROF,JLEV,1)=-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,2)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=0.0_JPRB
        IF (LLSLHD) THEN
          PVINTWSLD5(JROF,JLEV,1)=PVINTW5(JROF,JLEV,1)
          PVINTWSLD5(JROF,JLEV,2)=PVINTW5(JROF,JLEV,2)
          PVINTWSLD5(JROF,JLEV,3)=PVINTW5(JROF,JLEV,3)
          PVINTWSLD(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)
          PVINTWSLD(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)
          PVINTWSLD(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)
        ENDIF
      ENDIF

    ENDDO
  ENDDO

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations 4 points cubic
!              interpolations and Hermite cubic interpolations are used.

IF (KWIS == 104) THEN      !!! TL not supported !!!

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
!CDIR NODEP
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)  /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)

      KL0(JROF,JLEV,1)=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1)  )=4
        MASK_SL2(KL0(JROF,JLEV,2)  )=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!CDIR NODEP
    DO JROF=KSTART,KPROF

#if defined(NECSX)
      ! scalar variable initialization (to meet vectorization condition)
      ZWA1=0._JPRB
      ZWA2=0._JPRB
      ZWA3=0._JPRB
      ZWD1=0._JPRB
      ZWD2=0._JPRB
      ZWD3=0._JPRB
      ZWDS1=0._JPRB
      ZWDS2=0._JPRB
      ZWDS3=0._JPRB
      ZWL1=0._JPRB
      ZWL2=0._JPRB
      ZWL3=0._JPRB

      ZWA15=0._JPRB
      ZWA25=0._JPRB
      ZWA35=0._JPRB
      ZWD15=0._JPRB
      ZWD25=0._JPRB
      ZWD35=0._JPRB
      ZWDS15=0._JPRB
      ZWDS25=0._JPRB
      ZWDS35=0._JPRB
      ZWL15=0._JPRB
      ZWL25=0._JPRB
      ZWL35=0._JPRB
#endif


      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV) /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA)
      ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+3)

      ZWH15=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
      ZWH25=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
      ZWH35=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)
      ZWH1=(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)*ZRIPI0_(J_,ILA+1)
      ZWH2=(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)*ZRIPI1_(J_,ILA+1)
      ZWH3=(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)*ZRIPI2_(J_,ILA+1)
      IF (LLSLHDQUAD) THEN
        ZWL25=PDLAT5(JROF,JLEV)
        ZWL15=1.0_JPRB-ZWL25
        ZWL35=ZSLD3_(J_,ILA+1)*ZWL15*ZWL25
        ZWL15=ZWL15+ZSLD1_(J_,ILA+1)*ZWL35
        ZWL25=ZWL25+ZSLD2_(J_,ILA+1)*ZWL35
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=-ZWL2
        ZWL3=ZSLD3_(J_,ILA+1)*((ZWL1-ZWL2)*PDLAT5(JROF,JLEV)+ZWL2)
        ZWL1=ZWL1+ZSLD1_(J_,ILA+1)*ZWL3
        ZWL2=ZWL2+ZSLD2_(J_,ILA+1)*ZWL3
      ELSEIF (LLSLHD_OLD) THEN
        ZWL25=PDLAT5(JROF,JLEV)
        ZWL15=1.0_JPRB-ZWL25
        ZWL35=0.0_JPRB
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=ZSLDW_(J_,1,1,ILA+1)*ZWD15+ZSLDW_(J_,1,2,ILA+1)*ZWD25+ &
         &    ZSLDW_(J_,1,3,ILA+1)*ZWD35
        ZWDS25=ZSLDW_(J_,2,1,ILA+1)*ZWD15+ZSLDW_(J_,2,2,ILA+1)*ZWD25+ &
         &    ZSLDW_(J_,2,3,ILA+1)*ZWD35
        ZWDS35=ZSLDW_(J_,3,1,ILA+1)*ZWD15+ZSLDW_(J_,3,2,ILA+1)*ZWD25+ &
         &    ZSLDW_(J_,3,3,ILA+1)*ZWD35
        PCLA5(JROF,JLEV,1)=ZWA15
        PCLA5(JROF,JLEV,2)=ZWA25
        PCLA5(JROF,JLEV,3)=ZWA35
        PCLASLD5(JROF,JLEV,1)=ZWA15+PKAPPA5(JROF,JLEV)*(ZWDS15-ZWA15)
        PCLASLD5(JROF,JLEV,2)=ZWA25+PKAPPA5(JROF,JLEV)*(ZWDS25-ZWA25)
        PCLASLD5(JROF,JLEV,3)=ZWA35+PKAPPA5(JROF,JLEV)*(ZWDS35-ZWA35)

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        ZWD1=ZWH1+SLHDKMAX*(ZWL1-ZWH1)
        ZWD2=ZWH2+SLHDKMAX*(ZWL2-ZWH2)
        ZWD3=ZWH3+SLHDKMAX*(ZWL3-ZWH3)
        ZWDS1=ZSLDW_(J_,1,1,ILA+1)*ZWD1+ZSLDW_(J_,1,2,ILA+1)*ZWD2+ &
         &    ZSLDW_(J_,1,3,ILA+1)*ZWD3
        ZWDS2=ZSLDW_(J_,2,1,ILA+1)*ZWD1+ZSLDW_(J_,2,2,ILA+1)*ZWD2+ &
         &    ZSLDW_(J_,2,3,ILA+1)*ZWD3
        ZWDS3=ZSLDW_(J_,3,1,ILA+1)*ZWD1+ZSLDW_(J_,3,2,ILA+1)*ZWD2+ &
         &    ZSLDW_(J_,3,3,ILA+1)*ZWD3
        PCLA(JROF,JLEV,1)=ZWA1
        PCLA(JROF,JLEV,2)=ZWA2
        PCLA(JROF,JLEV,3)=ZWA3
        PCLASLD(JROF,JLEV,1)=ZWA1+PKAPPA(JROF,JLEV)*(ZWDS15-ZWA15) &
         &                       +PKAPPA5(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLASLD(JROF,JLEV,2)=ZWA2+PKAPPA(JROF,JLEV)*(ZWDS25-ZWA25) &
         &                       +PKAPPA5(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLASLD(JROF,JLEV,3)=ZWA3+PKAPPA(JROF,JLEV)*(ZWDS35-ZWA35) &
         &                       +PKAPPA5(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        PCLA5(JROF,JLEV,1)=ZWA15
        PCLA5(JROF,JLEV,2)=ZWA25
        PCLA5(JROF,JLEV,3)=ZWA35

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLA(JROF,JLEV,1)=ZWA1
        PCLA(JROF,JLEV,2)=ZWA2
        PCLA(JROF,JLEV,3)=ZWA3
      ELSE
        PCLA5(JROF,JLEV,1)=ZWH15
        PCLA5(JROF,JLEV,2)=ZWH25
        PCLA5(JROF,JLEV,3)=ZWH35
        PCLA(JROF,JLEV,1)=ZWH1
        PCLA(JROF,JLEV,2)=ZWH2
        PCLA(JROF,JLEV,3)=ZWH3
      ENDIF

      ZLO   =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ILO   =INT(ZLO )
      PDLO5(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ZLO1  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ZLO3  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO5(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDLO(JROF,JLEV,3)=PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)

      ! following block is manually unrolled to ensure vectorization
      !  first for latitude 1
      ZWH15=FLAG1(PDLO5(JROF,JLEV,1))
      ZWH25=FLAG2(PDLO5(JROF,JLEV,1))
      ZWH35=FLAG3(PDLO5(JROF,JLEV,1))
      ZWH1=FDLAG1(PDLO5(JROF,JLEV,1))*PDLO(JROF,JLEV,1)
      ZWH2=FDLAG2(PDLO5(JROF,JLEV,1))*PDLO(JROF,JLEV,1)
      ZWH3=FDLAG3(PDLO5(JROF,JLEV,1))*PDLO(JROF,JLEV,1)
      IF (LLSLHDQUAD) THEN
        ZWL15=FQUAD1(PDLO5(JROF,JLEV,1))
        ZWL25=FQUAD2(PDLO5(JROF,JLEV,1))
        ZWL35=FQUAD3(PDLO5(JROF,JLEV,1))
        ZWL1=FDQUAD1(PDLO5(JROF,JLEV,1))*PDLO(JROF,JLEV,1)
        ZWL2=FDQUAD2(PDLO5(JROF,JLEV,1))*PDLO(JROF,JLEV,1)
        ZWL3=FDQUAD3(PDLO5(JROF,JLEV,1))*PDLO(JROF,JLEV,1)
      ELSEIF (LLSLHD_OLD) THEN
        ZWL25=PDLO5(JROF,JLEV,1)
        ZWL15=1.0_JPRB-ZWL25
        ZWL35=0.0_JPRB
        ZWL2=PDLO(JROF,JLEV,1)
        ZWL1=-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=Z1M2EPSH*ZWD15+SLHDEPSH*ZWD25
        ZWDS25=SLHDEPSH*ZWD15+Z1M2EPSH*ZWD25
        ZWDS35=SLHDEPSH*ZWD25+ZWD35
        PCLO5(JROF,JLEV,1,1)=ZWA15
        PCLO5(JROF,JLEV,2,1)=ZWA25
        PCLO5(JROF,JLEV,3,1)=ZWA35
        PCLOSLD5(JROF,JLEV,1,1)=ZWA15+PKAPPA5(JROF,JLEV)*(ZWDS15-ZWA15)
        PCLOSLD5(JROF,JLEV,2,1)=ZWA25+PKAPPA5(JROF,JLEV)*(ZWDS25-ZWA25)
        PCLOSLD5(JROF,JLEV,3,1)=ZWA35+PKAPPA5(JROF,JLEV)*(ZWDS35-ZWA35)

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        ZWD1=ZWH1+SLHDKMAX*(ZWL1-ZWH1)
        ZWD2=ZWH2+SLHDKMAX*(ZWL2-ZWH2)
        ZWD3=ZWH3+SLHDKMAX*(ZWL3-ZWH3)
        ZWDS1=Z1M2EPSH*ZWD1+SLHDEPSH*ZWD2
        ZWDS2=SLHDEPSH*ZWD1+Z1M2EPSH*ZWD2
        ZWDS3=SLHDEPSH*ZWD2+ZWD3
        PCLO(JROF,JLEV,1,1)=ZWA1
        PCLO(JROF,JLEV,2,1)=ZWA2
        PCLO(JROF,JLEV,3,1)=ZWA3
        PCLOSLD(JROF,JLEV,1,1)=ZWA1+PKAPPA(JROF,JLEV)*(ZWDS15-ZWA15) &
         &                            +PKAPPA5(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,1)=ZWA2+PKAPPA(JROF,JLEV)*(ZWDS25-ZWA25) &
         &                            +PKAPPA5(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,1)=ZWA3+PKAPPA(JROF,JLEV)*(ZWDS35-ZWA35) &
         &                            +PKAPPA5(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        PCLO5(JROF,JLEV,1,1)=ZWA15
        PCLO5(JROF,JLEV,2,1)=ZWA25
        PCLO5(JROF,JLEV,3,1)=ZWA35

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,1)=ZWA1
        PCLO(JROF,JLEV,2,1)=ZWA2
        PCLO(JROF,JLEV,3,1)=ZWA3
      ELSE
        PCLO5(JROF,JLEV,1,1)=ZWH15
        PCLO5(JROF,JLEV,2,1)=ZWH25
        PCLO5(JROF,JLEV,3,1)=ZWH35

        PCLO(JROF,JLEV,1,1)=ZWH1
        PCLO(JROF,JLEV,2,1)=ZWH2
        PCLO(JROF,JLEV,3,1)=ZWH3
      ENDIF

      ! and once again for latitude 2
      ZWH15=FLAG1(PDLO5(JROF,JLEV,2))
      ZWH25=FLAG2(PDLO5(JROF,JLEV,2))
      ZWH35=FLAG3(PDLO5(JROF,JLEV,2))
      ZWH1=FDLAG1(PDLO5(JROF,JLEV,2))*PDLO(JROF,JLEV,2)
      ZWH2=FDLAG2(PDLO5(JROF,JLEV,2))*PDLO(JROF,JLEV,2)
      ZWH3=FDLAG3(PDLO5(JROF,JLEV,2))*PDLO(JROF,JLEV,2)
      IF (LLSLHDQUAD) THEN
        ZWL15=FQUAD1(PDLO5(JROF,JLEV,2))
        ZWL25=FQUAD2(PDLO5(JROF,JLEV,2))
        ZWL35=FQUAD3(PDLO5(JROF,JLEV,2))
        ZWL1=FDQUAD1(PDLO5(JROF,JLEV,2))*PDLO(JROF,JLEV,2)
        ZWL2=FDQUAD2(PDLO5(JROF,JLEV,2))*PDLO(JROF,JLEV,2)
        ZWL3=FDQUAD3(PDLO5(JROF,JLEV,2))*PDLO(JROF,JLEV,2)
      ELSEIF (LLSLHD_OLD) THEN
        ZWL25=PDLO5(JROF,JLEV,2)
        ZWL15=1.0_JPRB-ZWL25
        ZWL35=0.0_JPRB
        ZWL2=PDLO(JROF,JLEV,2)
        ZWL1=-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=Z1M2EPSH*ZWD15+SLHDEPSH*ZWD25
        ZWDS25=SLHDEPSH*ZWD15+Z1M2EPSH*ZWD25
        ZWDS35=SLHDEPSH*ZWD25+ZWD35
        PCLO5(JROF,JLEV,1,2)=ZWA15
        PCLO5(JROF,JLEV,2,2)=ZWA25
        PCLO5(JROF,JLEV,3,2)=ZWA35
        PCLOSLD5(JROF,JLEV,1,2)=ZWA15+PKAPPA5(JROF,JLEV)*(ZWDS15-ZWA15)
        PCLOSLD5(JROF,JLEV,2,2)=ZWA25+PKAPPA5(JROF,JLEV)*(ZWDS25-ZWA25)
        PCLOSLD5(JROF,JLEV,3,2)=ZWA35+PKAPPA5(JROF,JLEV)*(ZWDS35-ZWA35)

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        ZWD1=ZWH1+SLHDKMAX*(ZWL1-ZWH1)
        ZWD2=ZWH2+SLHDKMAX*(ZWL2-ZWH2)
        ZWD3=ZWH3+SLHDKMAX*(ZWL3-ZWH3)
        ZWDS1=Z1M2EPSH*ZWD1+SLHDEPSH*ZWD2
        ZWDS2=SLHDEPSH*ZWD1+Z1M2EPSH*ZWD2
        ZWDS3=SLHDEPSH*ZWD2+ZWD3
        PCLO(JROF,JLEV,1,2)=ZWA1
        PCLO(JROF,JLEV,2,2)=ZWA2
        PCLO(JROF,JLEV,3,2)=ZWA3
        PCLOSLD(JROF,JLEV,1,2)=ZWA1+PKAPPA(JROF,JLEV)*(ZWDS15-ZWA15) &
         &                            +PKAPPA5(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,2)=ZWA2+PKAPPA(JROF,JLEV)*(ZWDS25-ZWA25) &
         &                            +PKAPPA5(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,2)=ZWA3+PKAPPA(JROF,JLEV)*(ZWDS35-ZWA35) &
         &                            +PKAPPA5(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        PCLO5(JROF,JLEV,1,2)=ZWA15
        PCLO5(JROF,JLEV,2,2)=ZWA25
        PCLO5(JROF,JLEV,3,2)=ZWA35

        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,2)=ZWA1
        PCLO(JROF,JLEV,2,2)=ZWA2
        PCLO(JROF,JLEV,3,2)=ZWA3
      ELSE
        PCLO5(JROF,JLEV,1,2)=ZWH15
        PCLO5(JROF,JLEV,2,2)=ZWH25
        PCLO5(JROF,JLEV,3,2)=ZWH35

        PCLO(JROF,JLEV,1,2)=ZWH1
        PCLO(JROF,JLEV,2,2)=ZWH2
        PCLO(JROF,JLEV,3,2)=ZWH3
      ENDIF
      ! end of unrolled block

      KL0(JROF,JLEV,0)=IADDR_(J_,ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)  )=4
        MASK_SL2(KL0(JROF,JLEV,1)  )=4
        MASK_SL2(KL0(JROF,JLEV,2)  )=4
        MASK_SL2(KL0(JROF,JLEV,3)  )=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAWTL',1,ZHOOK_HANDLE)
END SUBROUTINE LASCAWTL
