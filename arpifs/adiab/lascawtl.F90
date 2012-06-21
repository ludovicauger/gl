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
 & KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,&
 & P4JP,PIS2,PLSDEPI,PLATI,&
 & PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV,&
 & PLON5,PLAT5,PLEV5,&
 & PVETAF,PVETAH,KVAUTF,&
 & PVCUICO,KRLEVX,PVRLEVX,&
 & PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW,&
 & PDLAT5,PCLA5,PDLO5,PDVER5,PVINTW5 )  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF
USE YOMMASK  , ONLY : MASK_SL2, LSLONDEM_ACTIVE, MASK_SL2A, LNEW_MASK_SL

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
!          KBUFP   - position of the latitudes in the buffer.
!          KWIS    - kind of interpolation.
!          KHOR    - 0: Horizontal interpolation for each level
!                       of a 3D variable.
!                    1: Interpolation for all origin points corresponding
!                       to a final point of a 2D variable.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PIS2    - PI / 2
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   - coefficients for the bicubic interpolations.
!          PIPI2   - coefficients for the bicubic interpolations.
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
!          KRLEVX  - Dimension of KVAUTF
!          PVRLEVX - FLOAT(KRLEVX).

!        OUTPUT:
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
! ---------------------- trajectory variables ------------------------
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
! --------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!                    Hermite interpolations or 12 points interpolations.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations (LAIVRE).
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights
! ---------------------- trajectory variables ------------------------
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights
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
INTEGER(KIND=JPIM)               :: KBUFP(KGLN:KGLX) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA5(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO5(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW5(KPROMB,KFLEV,2:4) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZVETA(0:KFLEV+1)

INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IFLVM2, ILA, ILEV, ILEVV,&
 & ILO, ILO1, ILO2, ILO3, IZLAT, JLAT, JLEV, &
 & JROF  

REAL(KIND=JPRB) ::  ZD1, ZD2, ZD3, ZD4, ZDA, ZDB, ZDC, ZDD, ZFAC, ZLO, ZLO1, ZLO2, &
 & ZLO3  

! Duplicata of some dummy or local arrays for optimisation on NEC platform.
INTEGER(KIND=JPIM), PARAMETER :: JPDUP=33
INTEGER(KIND=JPIM) :: J_, JK_
INTEGER(KIND=JPIM) :: IADDR_(JPDUP,KGLN:KGLX)
! REAL(KIND=JPRB) :: ZVETAF_(JPDUP,0:KFLEV+1)
REAL(KIND=JPRB) :: ZVCUICO_(JPDUP,4,0:KFLEV-1)
REAL(KIND=JPRB) :: ZLSDEPI_(JPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRLATI_(JPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI0_(JPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI1_(JPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI2_(JPDUP,KGLN:KGLX)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAWTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)
ENDDO

IFLVM2=KFLEV-2

! * matches with the case kslev=1 of lascaw (AD of kslev=0 not yet coded).
ZVETA(0:KFLEV+1)=PVETAF(0:KFLEV+1)

DO J_ = 1, JPDUP
  DO JK_ = KGLN, KGLX
    IADDR_(J_,JK_)=IADDR(JK_)
  ENDDO
ENDDO
DO J_ = 1, JPDUP
! ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZVCUICO_(J_,1,0:KFLEV-1)=PVCUICO(1,0:KFLEV-1)
  ZVCUICO_(J_,2,0:KFLEV-1)=PVCUICO(2,0:KFLEV-1)
  ZVCUICO_(J_,3,0:KFLEV-1)=PVCUICO(3,0:KFLEV-1)
  ZVCUICO_(J_,4,0:KFLEV-1)=PVCUICO(4,0:KFLEV-1)
  ZLSDEPI_(J_,KGLN:KGLX)=PLSDEPI(KGLN:KGLX)
  ZRLATI_(J_,KGLN:KGLX)=PLATI(KGLN:KGLX)
  ZRIPI0_(J_,KGLN:KGLX)=PIPI0(KGLN:KGLX)
  ZRIPI1_(J_,KGLN:KGLX)=PIPI1(KGLN:KGLX)
  ZRIPI2_(J_,KGLN:KGLX)=PIPI2(KGLN:KGLX)
ENDDO

!     ------------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
!OCL NOVREC
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,JPDUP)+1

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
!OCL NOVREC
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,JPDUP)+1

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
!OCL NOVREC
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,JPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)/(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA)
      ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+3)

      PCLA5(JROF,JLEV,2)=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
      PCLA5(JROF,JLEV,3)=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
      PCLA5(JROF,JLEV,4)=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)

      PCLA(JROF,JLEV,2)=(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)*ZRIPI0_(J_,ILA+1)
      PCLA(JROF,JLEV,3)=(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)*ZRIPI1_(J_,ILA+1)
      PCLA(JROF,JLEV,4)=(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)*ZRIPI2_(J_,ILA+1)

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
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV5(JROF,JLEV)-ZVETA(ILEVV  )
        ZD2=PLEV5(JROF,JLEV)-ZVETA(ILEVV+1)
        ZD3=PLEV5(JROF,JLEV)-ZVETA(ILEVV+2)
        ZD4=PLEV5(JROF,JLEV)-ZVETA(ILEVV+3)
        PVINTW5(JROF,JLEV,2)=ZD1    *ZD3*ZD4*ZVCUICO_(J_,2,ILEVV)
        PVINTW5(JROF,JLEV,3)=ZD1*ZD2    *ZD4*ZVCUICO_(J_,3,ILEVV)
        PVINTW5(JROF,JLEV,4)=ZD1*ZD2*ZD3    *ZVCUICO_(J_,4,ILEVV)
        PVINTW(JROF,JLEV,2)=(ZD1*(ZD3+ZD4)+ZD3*ZD4)&
         & *PLEV(JROF,JLEV)*ZVCUICO_(J_,2,ILEVV)  
        PVINTW(JROF,JLEV,3)=(ZD1*(ZD2+ZD4)+ZD2*ZD4)&
         & *PLEV(JROF,JLEV)*ZVCUICO_(J_,3,ILEVV)  
        PVINTW(JROF,JLEV,4)=(ZD1*(ZD2+ZD3)+ZD2*ZD3)&
         & *PLEV(JROF,JLEV)*ZVCUICO_(J_,4,ILEVV)  
      ELSE
        PVINTW5(JROF,JLEV,2)=1.0_JPRB-PDVER5(JROF,JLEV)
        PVINTW5(JROF,JLEV,3)=PDVER5(JROF,JLEV)
        PVINTW5(JROF,JLEV,4)=0.0_JPRB
        PVINTW(JROF,JLEV,2)=-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=0.0_JPRB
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
!OCL NOVREC
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,JPDUP)+1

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
!OCL NOVREC
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,JPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV) /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA)
      ZDB   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-ZRLATI_(J_,ILA+3)

      PCLA5(JROF,JLEV,2)=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
      PCLA5(JROF,JLEV,3)=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
      PCLA5(JROF,JLEV,4)=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)

      PCLA(JROF,JLEV,2)=(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)*ZRIPI0_(J_,ILA+1)
      PCLA(JROF,JLEV,3)=(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)*ZRIPI1_(J_,ILA+1)
      PCLA(JROF,JLEV,4)=(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)*ZRIPI2_(J_,ILA+1)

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
