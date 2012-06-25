!ocl list_copy(32,PLSDEPI)
!ocl list_copy(32,PLATI)
!ocl list_copy(32,PIPI0)
!ocl list_copy(32,PIPI1)
!ocl list_copy(32,PIPI2)
!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVETAH)
!ocl list_copy(32,PVCUICO)
SUBROUTINE LASCAWAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KFLDN,KFLDX,KSTABUF,KWIS,KHOR,&
 & LDSLHD,LDSLHDQUAD,&
 & P4JP,PIS2,PLSDEPI,PLATI,&
 & PIPI0,PIPI1,PIPI2,PSLD1,PSLD2,PSLD3,PSLDW,&
 & PLON,PLAT,PLEV,PKAPPA,&
 & PLON5,PLAT5,PLEV5,PKAPPA5,&
 & PVETAF,PVETAH,KVAUTF,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,&
 & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,PDVER,PVINTW,PVINTWSLD )  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMDYNA  , ONLY : LSLHD_OLD,SLHDKMIN ,SLHDKMAX , &
 &                    SLHDEPSH
USE YOMMP    , ONLY :    NFRSTLOFF
USE YOMLASCAW, ONLY : KPDUP

!**** *LASCAWAD - semi-LAgrangian scheme:   (adjoint version)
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
!        *CALL* *LASCAWAD(.........)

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
! ------------------ input variables (output in TL) ----------------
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
!          PDVER     - distance for vertical linear interpolation
!          PVINTW    - vertical cubic interpolation weights
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case
! ---------------------- trajectory variables ------------------------
!          PLON5   - Interpolation point longitude on the work sphere.
!          PLAT5   - Interpolation point latitude on the work sphere.
!          PLEV5   - vertical coordinate of the interpolation point.
!          PKAPPA5 - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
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

! ------------ output variables (input in TL) ----------------------
!          PLON    - Interpolation point longitude on the work sphere.
!          PLAT    - Interpolation point latitude on the work sphere.
!          PLEV    - vertical coordinate of the interpolation point.
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton, ECMWF

!     Modifications.
!     --------------
!        Original : 98/10/19.
!        Modified 98-12-29 by C.Temperton: Cleaning, following LASCAW.
!        Modified 99-10-01 by C.Temperton: 3D options added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 28-07-2006 R. El Khatib + NEC support team : optimization
!        for vector platforms (translation of VPP list_copy directives)
!        Modified 04-Aug-2008 : F. Vana - weights driven interpolation fully
!                              projected to TL (still excluding P/C and half
!                              level interpolation) + optimization for vect.
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) ! Argument NOT used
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAPPA(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLD(3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLDW(3,3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLASLD(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO(KPROMB,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLOSLD(KPROMB,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWSLD(KPROMB,KFLEV,3)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZVETA(0:KFLEV+1)

INTEGER(KIND=JPIM) :: IFLVM2, ILA, ILO, ILEV, ILEVV, IZLAT, &
 & JLEV, JROF, JLAT  

REAL(KIND=JPRB) ::  PD, Z1M2EPSH, ZD0, ZD1, ZD2, ZD3, ZDA, ZDB, ZDC, ZDD, &
 & ZFAC, ZWA1, ZWA2, ZWA3, ZWD1, ZWD2, ZWD3, ZWDS1, ZWDS2, ZWDS3, &
 & ZWH1, ZWH2, ZWH3, ZWL1, ZWL2, ZWL3, &
 & ZWA15, ZWA25, ZWA35, ZWD15, ZWD25, ZWD35, ZWDS15, ZWDS25, ZWDS35, &
 & ZWH15, ZWH25, ZWH35, ZWL15, ZWL25, ZWL35, &
 & ZDLAT5, ZDLO5, ZDVER5, ZLO

LOGICAL :: LLSLHD, LLSLHDQUAD, LLSLHD_OLD

! Duplicata of some dummy or local arrays for optimisation on NEC platform.
INTEGER(KIND=JPIM) :: J_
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

IF (LHOOK) CALL DR_HOOK('LASCAWAD',0,ZHOOK_HANDLE)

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

IFLVM2=KFLEV-2

! * matches with the case kslev=1 of lascaw (TL of kslev=0 not yet coded).
ZVETA(0:KFLEV+1)=PVETAF(0:KFLEV+1)

!CDIR SHORTLOOP
DO J_ = 1, KPDUP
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
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+&
       & PDLO(JROF,JLEV,1)*ZLSDEPI_(J_,ILA+1)+PDLO(JROF,JLEV,2)*ZLSDEPI_(J_,ILA+2)  

      ILEV  =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETA(ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/&
       & (ZVETA(ILEV+2)-ZVETA(ILEV+1))  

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
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+&
       & PDLO(JROF,JLEV,1)*ZLSDEPI_(J_,ILA+1)+PDLO(JROF,JLEV,2)*ZLSDEPI_(J_,ILA+2)  

      ILEVV =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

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

  ! Following block has been splitted for efficiency reasons (mainly to meet
  ! vectorization constraints) into fast standard weights computation and
  ! the more complex one (with extra trajectories computation) when LSLHD=.T.
  IF (LLSLHD) THEN

    DO JLEV=1,KFLEV
      IF (KHOR == 0) ILEV=JLEV
      IF (KHOR == 1) ILEV=KFLDN

!CDIR NODEP
      DO JROF=KSTART,KPROF

        J_ = MOD(JROF+1-KSTART,KPDUP)+1

        IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
        ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
        ZDLAT5=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
         & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

        ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA)
        ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1)
        ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+2)
        ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+3)

        ! trajectory
        ZWH15=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
        ZWH25=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
        ZWH35=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)
        IF (LLSLHDQUAD) THEN
          ZWL25=ZDLAT5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=ZSLD3_(J_,ILA+1)*ZWL15*ZWL25
          ZWL15=ZWL15+ZSLD1_(J_,ILA+1)*ZWL35
          ZWL25=ZWL25+ZSLD2_(J_,ILA+1)*ZWL35
        ELSEIF (LLSLHD_OLD) THEN
          ZWL25=ZDLAT5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=0.0_JPRB
#if defined(NECSX)
        ELSE
          ! unused scalars initialization (to meet vectorization condition)
          ZWL15=0.0_JPRB
          ZWL25=0.0_JPRB 
          ZWL35=0.0_JPRB 
#endif
        ENDIF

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
        ! adjoint
        PKAPPA(JROF,JLEV)=PKAPPA(JROF,JLEV)  &
         & + (ZWDS15-ZWA15)*PCLASLD(JROF,JLEV,1) &
         & + (ZWDS25-ZWA25)*PCLASLD(JROF,JLEV,2) &
         & + (ZWDS35-ZWA35)*PCLASLD(JROF,JLEV,3)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,1) &
         & + PCLA(JROF,JLEV,1)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,2) &
         & + PCLA(JROF,JLEV,2)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,3) &
         & + PCLA(JROF,JLEV,3)
        ZWDS1=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,1)
        ZWDS2=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,2)
        ZWDS3=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,3)
        ZWD1=ZSLDW_(J_,1,1,ILA+1)*ZWDS1+ZSLDW_(J_,2,1,ILA+1)*ZWDS2 &
         & +ZSLDW_(J_,3,1,ILA+1)*ZWDS3
        ZWD2=ZSLDW_(J_,1,2,ILA+1)*ZWDS1+ZSLDW_(J_,2,2,ILA+1)*ZWDS2 &
         & +ZSLDW_(J_,3,2,ILA+1)*ZWDS3
        ZWD3=ZSLDW_(J_,1,3,ILA+1)*ZWDS1+ZSLDW_(J_,2,3,ILA+1)*ZWDS2 &
         & +ZSLDW_(J_,3,3,ILA+1)*ZWDS3
        ZWH1=(1._JPRB-SLHDKMIN)*ZWA1+(1._JPRB-SLHDKMAX)*ZWD1
        ZWH2=(1._JPRB-SLHDKMIN)*ZWA2+(1._JPRB-SLHDKMAX)*ZWD2
        ZWH3=(1._JPRB-SLHDKMIN)*ZWA3+(1._JPRB-SLHDKMAX)*ZWD3
        ZWL1=SLHDKMIN*ZWA1+SLHDKMAX*ZWD1
        ZWL2=SLHDKMIN*ZWA2+SLHDKMAX*ZWD2
        ZWL3=SLHDKMIN*ZWA3+SLHDKMAX*ZWD3

        IF (LLSLHDQUAD) THEN
          ZWL3=ZWL3+ZSLD1_(J_,ILA+1)*ZWL1+ZSLD2_(J_,ILA+1)*ZWL2
          ZWL1=ZWL1+ZSLD3_(J_,ILA+1)*ZDLAT5*ZWL3 
          ZWL2=ZWL2+ZSLD3_(J_,ILA+1)*(1._JPRB-ZDLAT5)*ZWL3 
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ELSEIF (LLSLHD_OLD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ENDIF

        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)&
         & +(ZDA*(ZDC+ZDD)+ZDC*ZDD)*ZWH1*ZRIPI0_(J_,ILA+1)&
         & +(ZDA*(ZDB+ZDD)+ZDB*ZDD)*ZWH2*ZRIPI1_(J_,ILA+1)&
         & +(ZDA*(ZDB+ZDC)+ZDB*ZDC)*ZWH3*ZRIPI2_(J_,ILA+1)  

        ILEVV=KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
        IF(ILEVV < IFLVM2.AND.&
         & (PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  
        ZDVER5=(PLEV5(JROF,JLEV)-ZVETA(ILEVV+1))/&
         & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1)) 

        IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN  
          ZD0=PLEV5(JROF,JLEV)-ZVETA(ILEVV  )
          ZD1=PLEV5(JROF,JLEV)-ZVETA(ILEVV+1)
          ZD2=PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)
          ZD3=PLEV5(JROF,JLEV)-ZVETA(ILEVV+3)
          !trajectory
          ZWH15=ZD0    *ZD2*ZD3*ZVCUICO_(J_,2,ILEVV)
          ZWH25=ZD0*ZD1    *ZD3*ZVCUICO_(J_,3,ILEVV)
          ZWH35=ZD0*ZD1*ZD2    *ZVCUICO_(J_,4,ILEVV)
          IF (LLSLHDQUAD) THEN
            ZWL25=ZDVER5
            ZWL15=1.0_JPRB-ZWL25
            ZWL35=ZVSLD_(J_,3,ILEVV)*ZWL15*ZWL25
            ZWL15=ZWL15+ZVSLD_(J_,1,ILEVV)*ZWL35
            ZWL25=ZWL25+ZVSLD_(J_,2,ILEVV)*ZWL35
          ELSEIF (LLSLHD_OLD) THEN
            ZWL25=ZDVER5
            ZWL15=1.0_JPRB-ZWL25
            ZWL35=0.0_JPRB
          ENDIF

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
          !adjoint
          PKAPPA(JROF,JLEV) = PKAPPA(JROF,JLEV) &
           & +(ZWDS1-ZWA1)*PVINTWSLD(JROF,JLEV,1) &
           & +(ZWDS2-ZWA2)*PVINTWSLD(JROF,JLEV,2) &
           & +(ZWDS3-ZWA3)*PVINTWSLD(JROF,JLEV,3)
          ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PVINTWSLD(JROF,JLEV,1) &
           & + PVINTW(JROF,JLEV,1)
          ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PVINTWSLD(JROF,JLEV,2) &
           & + PVINTW(JROF,JLEV,2)
          ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PVINTWSLD(JROF,JLEV,3) &
           & + PVINTW(JROF,JLEV,3)
          ZWDS1=PKAPPA5(JROF,JLEV)*PVINTWSLD(JROF,JLEV,1)
          ZWDS2=PKAPPA5(JROF,JLEV)*PVINTWSLD(JROF,JLEV,2)
          ZWDS3=PKAPPA5(JROF,JLEV)*PVINTWSLD(JROF,JLEV,3)
          ZWD1=ZVSLDW_(J_,1,1,ILEVV)*ZWDS1 + ZVSLDW_(J_,2,1,ILEVV)*ZWDS2 &
           &  +ZVSLDW_(J_,3,1,ILEVV)*ZWDS3
          ZWD2=ZVSLDW_(J_,1,2,ILEVV)*ZWDS1 + ZVSLDW_(J_,2,2,ILEVV)*ZWDS2 &
           &  +ZVSLDW_(J_,3,2,ILEVV)*ZWDS3
          ZWD3=ZVSLDW_(J_,1,3,ILEVV)*ZWDS1 + ZVSLDW_(J_,2,3,ILEVV)*ZWDS2 &
           &  +ZVSLDW_(J_,3,3,ILEVV)*ZWDS3
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1 + (1._JPRB-SLHDKMAX)*ZWD1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2 + (1._JPRB-SLHDKMAX)*ZWD2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3 + (1._JPRB-SLHDKMAX)*ZWD3
          ZWL1=SLHDKMIN*ZWA1 + SLHDKMAX*ZWD1
          ZWL2=SLHDKMIN*ZWA2 + SLHDKMAX*ZWD2
          ZWL3=SLHDKMIN*ZWA3 + SLHDKMAX*ZWD3
          IF (LLSLHDQUAD) THEN
            ZWL3=ZWL3+ZVSLD_(J_,1,ILEVV)*ZWL1+ZVSLD_(J_,2,ILEVV)*ZWL2
            ZWL1=ZWL1+ZVSLD_(J_,3,ILEVV)*ZDVER5*ZWL3
            ZWL2=ZWL2+ZVSLD_(J_,3,ILEVV)*(1._JPRB-ZDVER5)*ZWL3
            PDVER(JROF,JLEV)=PDVER(JROF,JLEV)-ZWL1+ZWL2
          ELSEIF (LLSLHD_OLD) THEN
            PDVER(JROF,JLEV)=PDVER(JROF,JLEV)-ZWL1+ZWL2
          ENDIF
          PLEV(JROF,JLEV)= PLEV(JROF,JLEV) &
           & + (ZD0*(ZD2+ZD3)+ZD2*ZD3)*ZWH1*ZVCUICO_(J_,2,ILEVV) &
           & + (ZD0*(ZD1+ZD3)+ZD1*ZD3)*ZWH2*ZVCUICO_(J_,3,ILEVV) &
           & + (ZD0*(ZD1+ZD2)+ZD1*ZD2)*ZWH3*ZVCUICO_(J_,4,ILEVV)
        ELSE
          PVINTW(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)+PVINTWSLD(JROF,JLEV,1)
          PVINTW(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)+PVINTWSLD(JROF,JLEV,2)
          PVINTW(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)+PVINTWSLD(JROF,JLEV,3)
          PDVER(JROF,JLEV)=PDVER(JROF,JLEV) &
           & - PVINTW(JROF,JLEV,1) + PVINTW(JROF,JLEV,2)
        ENDIF

        ! To profit from vector computation, following part is manually
        ! unrolled

        ! we start with latitude 2
        JLAT=2
        ZLO  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+JLAT)
        ILO  =INT(ZLO)
        ZDLO5=ZLO-REAL(ILO,JPRB)

        ! trajectories
        ZWH15=FLAG1(ZDLO5)
        ZWH25=FLAG2(ZDLO5)
        ZWH35=FLAG3(ZDLO5)
        IF (LLSLHDQUAD) THEN
          ZWL15=FQUAD1(ZDLO5)
          ZWL25=FQUAD2(ZDLO5)
          ZWL35=FQUAD3(ZDLO5)
        ELSEIF (LLSLHD_OLD) THEN
          ZWL25=ZDLO5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=0.0_JPRB
        ENDIF

        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=Z1M2EPSH*ZWD15+SLHDEPSH*ZWD25
        ZWDS25=SLHDEPSH*ZWD15+Z1M2EPSH*ZWD25
        ZWDS35=SLHDEPSH*ZWD25+ZWD35
        ! adjoint
        PKAPPA(JROF,JLEV)=PKAPPA(JROF,JLEV) &
         & + (ZWDS15-ZWA15)*PCLOSLD(JROF,JLEV,1,JLAT) &
         & + (ZWDS25-ZWA25)*PCLOSLD(JROF,JLEV,2,JLAT) &
         & + (ZWDS35-ZWA35)*PCLOSLD(JROF,JLEV,3,JLAT)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,1,JLAT) &
         & + PCLO(JROF,JLEV,1,JLAT)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,2,JLAT) &
         & + PCLO(JROF,JLEV,2,JLAT)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,3,JLAT) &
         & + PCLO(JROF,JLEV,3,JLAT)
        ZWDS1=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,1,JLAT)
        ZWDS2=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,2,JLAT)
        ZWDS3=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,3,JLAT)
        ZWD1=Z1M2EPSH*ZWDS1+SLHDEPSH*ZWDS2
        ZWD2=SLHDEPSH*(ZWDS1+ZWDS3)+Z1M2EPSH*ZWDS2
        ZWD3=ZWDS3
        ZWH1=(1._JPRB-SLHDKMIN)*ZWA1+(1._JPRB-SLHDKMAX)*ZWD1
        ZWH2=(1._JPRB-SLHDKMIN)*ZWA2+(1._JPRB-SLHDKMAX)*ZWD2
        ZWH3=(1._JPRB-SLHDKMIN)*ZWA3+(1._JPRB-SLHDKMAX)*ZWD3
        ZWL1=SLHDKMIN*ZWA1+SLHDKMAX*ZWD1
        ZWL2=SLHDKMIN*ZWA2+SLHDKMAX*ZWD2
        ZWL3=SLHDKMIN*ZWA3+SLHDKMAX*ZWD3

        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
           & + FDQUAD1(ZDLO5)*ZWL1 + FDQUAD2(ZDLO5)*ZWL2  &
           & + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,JLAT)= PDLO(JROF,JLEV,JLAT) &
         & + FDLAG1(ZDLO5)*ZWH1 + FDLAG2(ZDLO5)*ZWH2  &
         & + FDLAG3(ZDLO5)*ZWH3

        ! once again for JLAT=1
        JLAT=1
        ZLO  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+JLAT)
        ILO  =INT(ZLO)
        ZDLO5=ZLO-REAL(ILO,JPRB)

        ! trajectories
        ZWH15=FLAG1(ZDLO5)
        ZWH25=FLAG2(ZDLO5)
        ZWH35=FLAG3(ZDLO5)
        IF (LLSLHDQUAD) THEN
          ZWL15=FQUAD1(ZDLO5)
          ZWL25=FQUAD2(ZDLO5)
          ZWL35=FQUAD3(ZDLO5)
        ELSEIF (LLSLHD_OLD) THEN
          ZWL25=ZDLO5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=0.0_JPRB
        ENDIF

        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=Z1M2EPSH*ZWD15+SLHDEPSH*ZWD25
        ZWDS25=SLHDEPSH*ZWD15+Z1M2EPSH*ZWD25
        ZWDS35=SLHDEPSH*ZWD25+ZWD35
        ! adjoint
        PKAPPA(JROF,JLEV)=PKAPPA(JROF,JLEV) &
         & + (ZWDS15-ZWA15)*PCLOSLD(JROF,JLEV,1,JLAT) &
         & + (ZWDS25-ZWA25)*PCLOSLD(JROF,JLEV,2,JLAT) &
         & + (ZWDS35-ZWA35)*PCLOSLD(JROF,JLEV,3,JLAT)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,1,JLAT) &
         & + PCLO(JROF,JLEV,1,JLAT)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,2,JLAT) &
         & + PCLO(JROF,JLEV,2,JLAT)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,3,JLAT) &
         & + PCLO(JROF,JLEV,3,JLAT)
        ZWDS1=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,1,JLAT)
        ZWDS2=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,2,JLAT)
        ZWDS3=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,3,JLAT)
        ZWD1=Z1M2EPSH*ZWDS1+SLHDEPSH*ZWDS2
        ZWD2=SLHDEPSH*(ZWDS1+ZWDS3)+Z1M2EPSH*ZWDS2
        ZWD3=ZWDS3
        ZWH1=(1._JPRB-SLHDKMIN)*ZWA1+(1._JPRB-SLHDKMAX)*ZWD1
        ZWH2=(1._JPRB-SLHDKMIN)*ZWA2+(1._JPRB-SLHDKMAX)*ZWD2
        ZWH3=(1._JPRB-SLHDKMIN)*ZWA3+(1._JPRB-SLHDKMAX)*ZWD3
        ZWL1=SLHDKMIN*ZWA1+SLHDKMAX*ZWD1
        ZWL2=SLHDKMIN*ZWA2+SLHDKMAX*ZWD2
        ZWL3=SLHDKMIN*ZWA3+SLHDKMAX*ZWD3

        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
           & + FDQUAD1(ZDLO5)*ZWL1 + FDQUAD2(ZDLO5)*ZWL2  &
           & + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,JLAT)= PDLO(JROF,JLEV,JLAT) &
         & + FDLAG1(ZDLO5)*ZWH1 + FDLAG2(ZDLO5)*ZWH2  &
         & + FDLAG3(ZDLO5)*ZWH3
        !end of unrolled block

        PLON(JROF,JLEV)=PLON(JROF,JLEV)&
         & +PDLO(JROF,JLEV,0)*ZLSDEPI_(J_,ILA  )&
         & +PDLO(JROF,JLEV,1)*ZLSDEPI_(J_,ILA+1)&
         & +PDLO(JROF,JLEV,2)*ZLSDEPI_(J_,ILA+2)&
         & +PDLO(JROF,JLEV,3)*ZLSDEPI_(J_,ILA+3)  

        PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV) &
         & /(ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV) &
         & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ENDDO
    ENDDO

  ELSE ! case when LLSLHD=.F.

    DO JLEV=1,KFLEV
      IF (KHOR == 0) ILEV=JLEV
      IF (KHOR == 1) ILEV=KFLDN

!CDIR NODEP
      DO JROF=KSTART,KPROF

        J_ = MOD(JROF+1-KSTART,KPDUP)+1

        IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
        ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
        ZDLAT5=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
         & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

        ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA)
        ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1)
        ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+2)
        ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+3)

        IF (LLSLHDQUAD) THEN
          ZWA1=PCLA(JROF,JLEV,1)
          ZWA2=PCLA(JROF,JLEV,2)
          ZWA3=PCLA(JROF,JLEV,3)
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
          ZWL1=SLHDKMIN*ZWA1
          ZWL2=SLHDKMIN*ZWA2
          ZWL3=SLHDKMIN*ZWA3
        ELSE
          ZWH1=PCLA(JROF,JLEV,1)
          ZWH2=PCLA(JROF,JLEV,2)
          ZWH3=PCLA(JROF,JLEV,3)
#if defined(NECSX)
          ! unused scalars initialization (to meet vectorization condition)
          ZWA1=0.0_JPRB
          ZWA2=0.0_JPRB
          ZWA3=0.0_JPRB
          ZWL1=0.0_JPRB
          ZWL2=0.0_JPRB
          ZWL3=0.0_JPRB
#endif

        ENDIF

        IF (LLSLHDQUAD) THEN
          ZWL3=ZWL3+ZSLD1_(J_,ILA+1)*ZWL1+ZSLD2_(J_,ILA+1)*ZWL2
          ZWL1=ZWL1+ZSLD3_(J_,ILA+1)*ZDLAT5*ZWL3 
          ZWL2=ZWL2+ZSLD3_(J_,ILA+1)*(1._JPRB-ZDLAT5)*ZWL3 
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ELSEIF (LLSLHD_OLD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ENDIF

        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)&
         & +(ZDA*(ZDC+ZDD)+ZDC*ZDD)*ZWH1*ZRIPI0_(J_,ILA+1)&
         & +(ZDA*(ZDB+ZDD)+ZDB*ZDD)*ZWH2*ZRIPI1_(J_,ILA+1)&
         & +(ZDA*(ZDB+ZDC)+ZDB*ZDC)*ZWH3*ZRIPI2_(J_,ILA+1)  

        ILEVV=KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
        IF(ILEVV < IFLVM2.AND.&
         & (PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  
        ZDVER5=(PLEV5(JROF,JLEV)-ZVETA(ILEVV+1))/&
         & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1)) 

        IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN  
          ZD0=PLEV5(JROF,JLEV)-ZVETA(ILEVV  )
          ZD1=PLEV5(JROF,JLEV)-ZVETA(ILEVV+1)
          ZD2=PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)
          ZD3=PLEV5(JROF,JLEV)-ZVETA(ILEVV+3)
          IF (LLSLHDQUAD) THEN
            ZWA1=PVINTW(JROF,JLEV,1)
            ZWA2=PVINTW(JROF,JLEV,2)
            ZWA3=PVINTW(JROF,JLEV,3)
            ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
            ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
            ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
            ZWL1=SLHDKMIN*ZWA1
            ZWL2=SLHDKMIN*ZWA2
            ZWL3=SLHDKMIN*ZWA3
          ELSE
            ZWH1=PVINTW(JROF,JLEV,1)
            ZWH2=PVINTW(JROF,JLEV,2)
            ZWH3=PVINTW(JROF,JLEV,3)
          ENDIF
          IF (LLSLHDQUAD) THEN
            ZWL3=ZWL3+ZVSLD_(J_,1,ILEVV)*ZWL1+ZVSLD_(J_,2,ILEVV)*ZWL2
            ZWL1=ZWL1+ZVSLD_(J_,3,ILEVV)*ZDVER5*ZWL3
            ZWL2=ZWL2+ZVSLD_(J_,3,ILEVV)*(1._JPRB-ZDVER5)*ZWL3
            PDVER(JROF,JLEV)=PDVER(JROF,JLEV)-ZWL1+ZWL2
          ELSEIF (LLSLHD_OLD) THEN
            PDVER(JROF,JLEV)=PDVER(JROF,JLEV)-ZWL1+ZWL2
          ENDIF
          PLEV(JROF,JLEV)= PLEV(JROF,JLEV) &
           & + (ZD0*(ZD2+ZD3)+ZD2*ZD3)*ZWH1*ZVCUICO_(J_,2,ILEVV) &
           & + (ZD0*(ZD1+ZD3)+ZD1*ZD3)*ZWH2*ZVCUICO_(J_,3,ILEVV) &
           & + (ZD0*(ZD1+ZD2)+ZD1*ZD2)*ZWH3*ZVCUICO_(J_,4,ILEVV)
        ELSE
          PVINTW(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)
          PVINTW(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)
          PVINTW(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)
          PDVER(JROF,JLEV)=PDVER(JROF,JLEV) &
           & - PVINTW(JROF,JLEV,1) + PVINTW(JROF,JLEV,2)
        ENDIF

        ! To profit from vector computation, following part is manually
        ! unrolled

        ! we start with latitude 2
        JLAT=2
        ZLO  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+JLAT)
        ILO  =INT(ZLO)
        ZDLO5=ZLO-REAL(ILO,JPRB)
        IF (LLSLHDQUAD) THEN
          ZWA1=PCLO(JROF,JLEV,1,JLAT)
          ZWA2=PCLO(JROF,JLEV,2,JLAT)
          ZWA3=PCLO(JROF,JLEV,3,JLAT)
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
          ZWL1=SLHDKMIN*ZWA1
          ZWL2=SLHDKMIN*ZWA2
          ZWL3=SLHDKMIN*ZWA3
        ELSE
          ZWH1=PCLO(JROF,JLEV,1,JLAT)
          ZWH2=PCLO(JROF,JLEV,2,JLAT)
          ZWH3=PCLO(JROF,JLEV,3,JLAT)
        ENDIF

        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
           & + FDQUAD1(ZDLO5)*ZWL1 + FDQUAD2(ZDLO5)*ZWL2  &
           & + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,JLAT)= PDLO(JROF,JLEV,JLAT) &
         & + FDLAG1(ZDLO5)*ZWH1 + FDLAG2(ZDLO5)*ZWH2  &
         & + FDLAG3(ZDLO5)*ZWH3

        ! once again for JLAT=1
        JLAT=1
        ZLO  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+JLAT)
        ILO  =INT(ZLO)
        ZDLO5=ZLO-REAL(ILO,JPRB)
        IF (LLSLHDQUAD) THEN
          ZWA1=PCLO(JROF,JLEV,1,JLAT)
          ZWA2=PCLO(JROF,JLEV,2,JLAT)
          ZWA3=PCLO(JROF,JLEV,3,JLAT)
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
          ZWL1=SLHDKMIN*ZWA1
          ZWL2=SLHDKMIN*ZWA2
          ZWL3=SLHDKMIN*ZWA3
        ELSE
          ZWH1=PCLO(JROF,JLEV,1,JLAT)
          ZWH2=PCLO(JROF,JLEV,2,JLAT)
          ZWH3=PCLO(JROF,JLEV,3,JLAT)
        ENDIF

        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
           & + FDQUAD1(ZDLO5)*ZWL1 + FDQUAD2(ZDLO5)*ZWL2  &
           & + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,JLAT)= PDLO(JROF,JLEV,JLAT) &
         & + FDLAG1(ZDLO5)*ZWH1 + FDLAG2(ZDLO5)*ZWH2  &
         & + FDLAG3(ZDLO5)*ZWH3
        !end of unrolled block

        PLON(JROF,JLEV)=PLON(JROF,JLEV)&
         & +PDLO(JROF,JLEV,0)*ZLSDEPI_(J_,ILA  )&
         & +PDLO(JROF,JLEV,1)*ZLSDEPI_(J_,ILA+1)&
         & +PDLO(JROF,JLEV,2)*ZLSDEPI_(J_,ILA+2)&
         & +PDLO(JROF,JLEV,3)*ZLSDEPI_(J_,ILA+3)  

        PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV) &
         & /(ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV) &
         & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ENDDO
    ENDDO

  ENDIF

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations 4 points cubic
!              interpolations and Hermite cubic interpolations are used.

IF (KWIS == 104) THEN     !!! AD not supported !!!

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
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV) +&
       & PDLAT(JROF,JLEV) / (ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)&
       & +PDLO(JROF,JLEV,1)*ZLSDEPI_(J_,ILA+1)&
       & +PDLO(JROF,JLEV,2)*ZLSDEPI_(J_,ILA+2)  

    ENDDO
  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  ! Following block has been splitted for efficiency reasons (mainly to meet
  ! vectorization constraints) into fast standard weights computation and
  ! the more complex one (with extra trajectories computation) when LSLHD=.T.
  IF (LLSLHD) THEN

    DO JLEV=1,KFLEV
      IF (KHOR == 0) ILEV=JLEV
      IF (KHOR == 1) ILEV=KFLDN
!CDIR NODEP
      DO JROF=KSTART,KPROF

        J_ = MOD(JROF+1-KSTART,KPDUP)+1

        IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
        ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
        ZDLAT5=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
         & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

        ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA)
        ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1)
        ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+2)
        ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+3)

        ! following block is manually unrolled to ensure vectorization
        !  first for latitude 2
        JLAT=2
        ZLO  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+JLAT)
        ILO  =INT(ZLO)
        ZDLO5=ZLO-REAL(ILO,JPRB)

        !trajectory
        ZWH15=FLAG1(ZDLO5)
        ZWH25=FLAG2(ZDLO5)
        ZWH35=FLAG3(ZDLO5)
        IF (LLSLHDQUAD) THEN
          ZWL15=FQUAD1(ZDLO5)
          ZWL25=FQUAD2(ZDLO5)
          ZWL35=FQUAD3(ZDLO5)
        ELSEIF (LLSLHD_OLD) THEN
          ZWL25=ZDLO5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=0.0_JPRB
#if defined(NECSX)
        ELSE
          ! unused scalars initialization (to meet vectorization condition)
          ZWL15=0.0_JPRB
          ZWL25=0.0_JPRB
          ZWL35=0.0_JPRB
#endif
        ENDIF

        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=Z1M2EPSH*ZWD15+SLHDEPSH*ZWD25
        ZWDS25=SLHDEPSH*ZWD15+Z1M2EPSH*ZWD25
        ZWDS35=SLHDEPSH*ZWD25+ZWD35
        !adjoint
        PKAPPA(JROF,JLEV)=PKAPPA(JROF,JLEV) &
         & +(ZWDS15-ZWA15)*PCLOSLD(JROF,JLEV,1,JLAT) &
         & +(ZWDS25-ZWA25)*PCLOSLD(JROF,JLEV,2,JLAT) &
         & +(ZWDS35-ZWA35)*PCLOSLD(JROF,JLEV,3,JLAT)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,1,JLAT) &
         & + PCLO(JROF,JLEV,1,JLAT)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,2,JLAT) &
         & + PCLO(JROF,JLEV,2,JLAT)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,3,JLAT) &
         & + PCLO(JROF,JLEV,3,JLAT)
        ZWDS1=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,1,JLAT)
        ZWDS2=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,2,JLAT)
        ZWDS3=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,3,JLAT)
        ZWD1=Z1M2EPSH*ZWDS1+SLHDEPSH*ZWDS2
        ZWD2=SLHDEPSH*(ZWDS1+ZWDS3)+Z1M2EPSH*ZWDS2
        ZWD3=ZWDS3
        ZWH1=(1._JPRB-SLHDKMIN)*ZWA1+(1._JPRB-SLHDKMAX)*ZWD1
        ZWH2=(1._JPRB-SLHDKMIN)*ZWA2+(1._JPRB-SLHDKMAX)*ZWD2
        ZWH3=(1._JPRB-SLHDKMIN)*ZWA3+(1._JPRB-SLHDKMAX)*ZWD3
        ZWL1=SLHDKMIN*ZWA1+SLHDKMAX*ZWD1
        ZWL2=SLHDKMIN*ZWA2+SLHDKMAX*ZWD2
        ZWL3=SLHDKMIN*ZWA3+SLHDKMAX*ZWD3

        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
           & + FDQUAD1(ZDLO5)*ZWL1 + FDQUAD2(ZDLO5)*ZWL2  &
           & + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
         & + FDLAG1(ZDLO5)*ZWH1 + FDLAG2(ZDLO5)*ZWH2  &
         & + FDLAG3(ZDLO5)*ZWH3

        !  and once again for latitude 1
        JLAT=1
        ZLO =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+JLAT)
        ILO =INT(ZLO)
        ZDLO5=ZLO-REAL(ILO,JPRB)

        !trajectory
        ZWH15=FLAG1(ZDLO5)
        ZWH25=FLAG2(ZDLO5)
        ZWH35=FLAG3(ZDLO5)
        IF (LLSLHDQUAD) THEN
          ZWL15=FQUAD1(ZDLO5)
          ZWL25=FQUAD2(ZDLO5)
          ZWL35=FQUAD3(ZDLO5)
        ELSEIF (LLSLHD_OLD) THEN
          ZWL25=ZDLO5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=0.0_JPRB
        ENDIF

        ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
        ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
        ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
        ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
        ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
        ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
        ZWDS15=Z1M2EPSH*ZWD15+SLHDEPSH*ZWD25
        ZWDS25=SLHDEPSH*ZWD15+Z1M2EPSH*ZWD25
        ZWDS35=SLHDEPSH*ZWD25+ZWD35

        !adjoint
        PKAPPA(JROF,JLEV)=PKAPPA(JROF,JLEV) &
         & +(ZWDS15-ZWA15)*PCLOSLD(JROF,JLEV,1,JLAT) &
         & +(ZWDS25-ZWA25)*PCLOSLD(JROF,JLEV,2,JLAT) &
         & +(ZWDS35-ZWA35)*PCLOSLD(JROF,JLEV,3,JLAT)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,1,JLAT) &
         & + PCLO(JROF,JLEV,1,JLAT)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,2,JLAT) &
         & + PCLO(JROF,JLEV,2,JLAT)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,3,JLAT) &
         & + PCLO(JROF,JLEV,3,JLAT)
        ZWDS1=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,1,JLAT)
        ZWDS2=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,2,JLAT)
        ZWDS3=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,3,JLAT)
        ZWD1=Z1M2EPSH*ZWDS1+SLHDEPSH*ZWDS2
        ZWD2=SLHDEPSH*(ZWDS1+ZWDS3)+Z1M2EPSH*ZWDS2
        ZWD3=ZWDS3
        ZWH1=(1._JPRB-SLHDKMIN)*ZWA1+(1._JPRB-SLHDKMAX)*ZWD1
        ZWH2=(1._JPRB-SLHDKMIN)*ZWA2+(1._JPRB-SLHDKMAX)*ZWD2
        ZWH3=(1._JPRB-SLHDKMIN)*ZWA3+(1._JPRB-SLHDKMAX)*ZWD3
        ZWL1=SLHDKMIN*ZWA1+SLHDKMAX*ZWD1
        ZWL2=SLHDKMIN*ZWA2+SLHDKMAX*ZWD2
        ZWL3=SLHDKMIN*ZWA3+SLHDKMAX*ZWD3

        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
           & + FDQUAD1(ZDLO5)*ZWL1 + FDQUAD2(ZDLO5)*ZWL2  &
           & + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
         & + FDLAG1(ZDLO5)*ZWH1 + FDLAG2(ZDLO5)*ZWH2  &
         & + FDLAG3(ZDLO5)*ZWH3
        ! end of unrolled block

        PLON(JROF,JLEV)=PLON(JROF,JLEV)&
         & +PDLO(JROF,JLEV,0)*ZLSDEPI_(J_,ILA  )&
         & +PDLO(JROF,JLEV,1)*ZLSDEPI_(J_,ILA+1)&
         & +PDLO(JROF,JLEV,2)*ZLSDEPI_(J_,ILA+2)&
         & +PDLO(JROF,JLEV,3)*ZLSDEPI_(J_,ILA+3)  

        !trajectory
        ZWH15=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
        ZWH25=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
        ZWH35=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)
        IF (LLSLHDQUAD) THEN
          ZWL25=ZDLAT5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=ZSLD3_(J_,ILA+1)*ZWL15*ZWL25
          ZWL15=ZWL15+ZSLD1_(J_,ILA+1)*ZWL35
          ZWL25=ZWL25+ZSLD2_(J_,ILA+1)*ZWL35
        ELSEIF (LLSLHD_OLD) THEN
          ZWL25=ZDLAT5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=0.0_JPRB
        ENDIF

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
        !adjoint
        PKAPPA(JROF,JLEV)=PKAPPA(JROF,JLEV) &
         & + (ZWDS15-ZWA15)*PCLASLD(JROF,JLEV,1) &
         & + (ZWDS25-ZWA25)*PCLASLD(JROF,JLEV,2) &
         & + (ZWDS35-ZWA35)*PCLASLD(JROF,JLEV,3)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,1) &
         & + PCLA(JROF,JLEV,1)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,2) &
         & + PCLA(JROF,JLEV,2)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,3) &
         & + PCLA(JROF,JLEV,3)
        ZWDS1=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,1)
        ZWDS2=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,2)
        ZWDS3=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,3)
        ZWD1=ZSLDW_(J_,1,1,ILA+1)*ZWDS1+ZSLDW_(J_,2,1,ILA+1)*ZWDS2 &
         &  +ZSLDW_(J_,3,1,ILA+1)*ZWDS3
        ZWD2=ZSLDW_(J_,1,2,ILA+1)*ZWDS1+ZSLDW_(J_,2,2,ILA+1)*ZWDS2 &
         &  +ZSLDW_(J_,3,2,ILA+1)*ZWDS3
        ZWD3=ZSLDW_(J_,1,3,ILA+1)*ZWDS1+ZSLDW_(J_,2,3,ILA+1)*ZWDS2 &
         &  +ZSLDW_(J_,3,3,ILA+1)*ZWDS3
        ZWH1=(1._JPRB-SLHDKMIN)*ZWA1+(1._JPRB-SLHDKMAX)*ZWD1
        ZWH2=(1._JPRB-SLHDKMIN)*ZWA2+(1._JPRB-SLHDKMAX)*ZWD2
        ZWH3=(1._JPRB-SLHDKMIN)*ZWA3+(1._JPRB-SLHDKMAX)*ZWD3
        ZWL1=SLHDKMIN*ZWA1+SLHDKMAX*ZWD1
        ZWL2=SLHDKMIN*ZWA2+SLHDKMAX*ZWD2
        ZWL3=SLHDKMIN*ZWA3+SLHDKMAX*ZWD3

        IF (LLSLHDQUAD) THEN
          ZWL3=ZWL3+ZSLD1_(J_,ILA+1)*ZWL1+ZSLD2_(J_,ILA+1)*ZWL2
          ZWL1=ZWL1+ZSLD3_(J_,ILA+1)*ZDLAT5*ZWL3
          ZWL2=ZWL2+ZSLD3_(J_,ILA+1)*(1._JPRB-ZDLAT5)*ZWL3
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ELSEIF (LLSLHD_OLD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ENDIF
        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)&
         & +(ZDA*(ZDC+ZDD)+ZDC*ZDD)*ZWH1*ZRIPI0_(J_,ILA+1)&
         & +(ZDA*(ZDB+ZDD)+ZDB*ZDD)*ZWH2*ZRIPI1_(J_,ILA+1)&
         & +(ZDA*(ZDB+ZDC)+ZDB*ZDC)*ZWH3*ZRIPI2_(J_,ILA+1)  

        PLAT(JROF,JLEV)=PLAT(JROF,JLEV) +&
         & PDLAT(JROF,JLEV) / (ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ENDDO
    ENDDO

  ELSE ! case when LLSLHD=.F.

    DO JLEV=1,KFLEV
      IF (KHOR == 0) ILEV=JLEV
      IF (KHOR == 1) ILEV=KFLDN
!CDIR NODEP
      DO JROF=KSTART,KPROF

        J_ = MOD(JROF+1-KSTART,KPDUP)+1

        IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
        ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
        ZDLAT5=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
         & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

        ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA)
        ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1)
        ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+2)
        ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+3)

        ! following block is manually unrolled to ensure vectorization
        !  first for latitude 2
        JLAT=2
        ZLO  =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+JLAT)
        ILO  =INT(ZLO)
        ZDLO5=ZLO-REAL(ILO,JPRB)

        IF (LLSLHDQUAD) THEN
          ZWA1=PCLO(JROF,JLEV,1,JLAT)
          ZWA2=PCLO(JROF,JLEV,2,JLAT)
          ZWA3=PCLO(JROF,JLEV,3,JLAT)
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
          ZWL1=SLHDKMIN*ZWA1
          ZWL2=SLHDKMIN*ZWA2
          ZWL3=SLHDKMIN*ZWA3
        ELSE
          ZWH1=PCLO(JROF,JLEV,1,JLAT)
          ZWH2=PCLO(JROF,JLEV,2,JLAT)
          ZWH3=PCLO(JROF,JLEV,3,JLAT)
#if defined(NECSX)
          ! unused scalars initialization (to meet vectorization condition)
          ZWA1=0.0_JPRB
          ZWA2=0.0_JPRB
          ZWA3=0.0_JPRB
          ZWL1=0.0_JPRB
          ZWL2=0.0_JPRB
          ZWL3=0.0_JPRB
#endif
        ENDIF

        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
           & + FDQUAD1(ZDLO5)*ZWL1 + FDQUAD2(ZDLO5)*ZWL2  &
           & + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
         & + FDLAG1(ZDLO5)*ZWH1 + FDLAG2(ZDLO5)*ZWH2  &
         & + FDLAG3(ZDLO5)*ZWH3

        !  and once again for latitude 1
        JLAT=1
        ZLO =PLON5(JROF,JLEV)*ZLSDEPI_(J_,ILA+JLAT)
        ILO =INT(ZLO)
        ZDLO5=ZLO-REAL(ILO,JPRB)

        IF (LLSLHDQUAD) THEN
          ZWA1=PCLO(JROF,JLEV,1,JLAT)
          ZWA2=PCLO(JROF,JLEV,2,JLAT)
          ZWA3=PCLO(JROF,JLEV,3,JLAT)
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
          ZWL1=SLHDKMIN*ZWA1
          ZWL2=SLHDKMIN*ZWA2
          ZWL3=SLHDKMIN*ZWA3
        ELSE
          ZWH1=PCLO(JROF,JLEV,1,JLAT)
          ZWH2=PCLO(JROF,JLEV,2,JLAT)
          ZWH3=PCLO(JROF,JLEV,3,JLAT)
        ENDIF

        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
           & + FDQUAD1(ZDLO5)*ZWL1 + FDQUAD2(ZDLO5)*ZWL2  &
           & + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,JLAT)=PDLO(JROF,JLEV,JLAT) &
         & + FDLAG1(ZDLO5)*ZWH1 + FDLAG2(ZDLO5)*ZWH2  &
         & + FDLAG3(ZDLO5)*ZWH3
        ! end of unrolled block

        PLON(JROF,JLEV)=PLON(JROF,JLEV)&
         & +PDLO(JROF,JLEV,0)*ZLSDEPI_(J_,ILA  )&
         & +PDLO(JROF,JLEV,1)*ZLSDEPI_(J_,ILA+1)&
         & +PDLO(JROF,JLEV,2)*ZLSDEPI_(J_,ILA+2)&
         & +PDLO(JROF,JLEV,3)*ZLSDEPI_(J_,ILA+3)  

        IF (LLSLHDQUAD) THEN
          ZWA1=PCLA(JROF,JLEV,1)
          ZWA2=PCLA(JROF,JLEV,2)
          ZWA3=PCLA(JROF,JLEV,3)
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
          ZWL1=SLHDKMIN*ZWA1
          ZWL2=SLHDKMIN*ZWA2
          ZWL3=SLHDKMIN*ZWA3
        ELSE
          ZWH1=PCLA(JROF,JLEV,1)
          ZWH2=PCLA(JROF,JLEV,2)
          ZWH3=PCLA(JROF,JLEV,3)
        ENDIF

        IF (LLSLHDQUAD) THEN
          ZWL3=ZWL3+ZSLD1_(J_,ILA+1)*ZWL1+ZSLD2_(J_,ILA+1)*ZWL2
          ZWL1=ZWL1+ZSLD3_(J_,ILA+1)*ZDLAT5*ZWL3
          ZWL2=ZWL2+ZSLD3_(J_,ILA+1)*(1._JPRB-ZDLAT5)*ZWL3
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ELSEIF (LLSLHD_OLD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ENDIF
        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)&
         & +(ZDA*(ZDC+ZDD)+ZDC*ZDD)*ZWH1*ZRIPI0_(J_,ILA+1)&
         & +(ZDA*(ZDB+ZDD)+ZDB*ZDD)*ZWH2*ZRIPI1_(J_,ILA+1)&
         & +(ZDA*(ZDB+ZDC)+ZDB*ZDC)*ZWH3*ZRIPI2_(J_,ILA+1)  

        PLAT(JROF,JLEV)=PLAT(JROF,JLEV) +&
         & PDLAT(JROF,JLEV) / (ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ENDDO
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAWAD',1,ZHOOK_HANDLE)
END SUBROUTINE LASCAWAD
