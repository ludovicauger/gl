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
!OCL  NOEVAL
SUBROUTINE LASCAW(&
 ! --- INPUT -------------------------------------------------
 & KPROMA,KPROMB,KSTART,KPROF,KSLEV,KFLEV,KGLN,KGLX,&
 & KFLDN,KFLDX,KSTABUF,KWIS,KHOR,KHVI,&
 & LDSLHD,LDSLHDQUAD,&
 & P4JP,PIS2,PLSDEPI,PLATI,&
 & PIPI0,PIPI1,PIPI2,PSLD1,PSLD2,PSLD3,PSLDW,&
 & PLON,PLAT,PLEV,&
 & PVETAF,PVETAH,KVAUT,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,PKAPPA,&
 ! --- OUTPUT ------------------------------------------------
 & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,&
 & KL0,KLH0,KLEV,&
 & PDVER,PVINTW,PVINTWSLD,PVINTWS,&
 & PVDERW,PHVW&
 & )  

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMDYNA  , ONLY : LSLHD_OLD,SLHDKMIN ,SLHDKMAX , &
 &                    SLHDEPSH
USE YOMCT0   , ONLY : NPROC

USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF
USE YOMMASK  , ONLY : MASK_SL2 ,LSLONDEM_ACTIVE, MASK_SL2A, LNEW_MASK_SL
USE YOMCVER  , ONLY : RFAA ,RFBB ,RFCC ,RFDD 
USE YOMLUN   , ONLY : NULOUT
USE YOMLASCAW, ONLY : KPDUP

!     ------------------------------------------------------------------

!**** *LASCAW  -  semi-LAgrangian scheme:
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
!        *CALL* *LASCAW( ... )

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point quantities.
!          KSTART  - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KSLEV   - start vertical dimension (0 or 1).
!                    if zero, the routine is used for interlayer data.
!                    if one, the routine is used for layer data.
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
!          KHVI    - 1/0: filling weights arrays PVDERW and PHVW is
!                    necessary/not necessary.
!          LDSLHD  - key activating SLHD weights precomputation
!          LDSLHDQUAD - key activating quadratic weights precomputation
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PIS2    - PI / 2
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   - coefficients for the bicubic interpolations.
!          PIPI2   - coefficients for the bicubic interpolations.
!          PSLD1   - auxiliary quantity for SLHD interpolation in latitude
!          PSLD2   - auxiliary quantity for SLHD interpolation in latitude
!          PSLD3   - auxiliary quantity for SLHD interpolation in latitude
!          PSLDW   - weights for SLHD Laplacian smoother in latitude
!          PLON    - Interpolation point longitude on the computational sphere.
!          PLAT    - Interpolation point latitude on the computational sphere.
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          KVAUT   - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Denominators of the vertical cubic interpolation
!                    coefficients
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          KRLEVX  - Dimension of KVAUT
!          PVRLEVX - REAL(KRLEVX).
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F

!        OUTPUT:
!          PDLAT     - distance for horizontal linear interpolations
!                      in latitude
!          PCLA      - weights for horizontal cubic interpolations
!                      in latitude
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
!          KLEV      - lower level of the vertical interpolation
!                      grid needed for vertical interpolations.
!          PDVER     - distance for vertical linear interpolation
!          PVINTW    - vertical cubic interpolation weights
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case
!          PVINTWS   - Vertical spline interpolation weights.
!          PVDERW    - weights to compute vertical derivatives necessary for
!                      Hermite cubic vertical interpolation.
!          PHVW      - Hermite vertical cubic interpolation weights.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------

!        No external.
!        Called by LARCIN, LARCIN2, SLINT, SLINTAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGINT1
!        written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : MARCH 1992.
!        Modifications:
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!               (possible use of an irregularly spaced vertical coordinate).
!        K. YESSAD: December 1992 (non interpolating vertical scheme).
!        Modified 93-12-14 by K. YESSAD and C. TEMPERTON:
!               interpolations at medium point for semi-lagrangian
!               temperature and moisture equations, changing values
!               for switch KWIS.
!        K. YESSAD (AUGUST 1996): Hermite vertical interpolations.
!        K. YESSAD (JULY 1998): cleaning
!          - removal of the useless sequence 2.02 (KWIS=202)
!          - removal of the useless dummy argument PIL.
!          - correction of false comments.
!          - complete declaration of dummy arguments.
!        M. Hamrud & D. Salmond  (Sept 1999): 
!          - Mask for Semi Lagrangian Communications
!        C. Temperton 00-02-11: always output  ILEV array 
!                      (used to compute NVSEP for S/L adjoint)
!        A. Untch (Sept 2001): vertical cubic spline interpolation
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hortal      01-Dec-2003 Info on 16 points even for trajectory computation
!        F. Vana (Nov 2004): 4-points cubic spline interpolation
!        J.Hague       22-Nov-2005 Optimisations
!        Modified 28-07-2006 R. El Khatib + NEC support team : optimization
!        for vector platforms (translation of VPP list_copy directives)
!        F. Vana 28-Aug-2007  removed 4-points cubic spline interpolation
!   07-Nov-2007 J. Masek   New weights for SLHD interpolators.
!        F. Vana 26-Aug-2008  vectorization support
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM)               :: KFLDX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUT(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-KSLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLD(3,0:KFLEV-KSLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLDW(3,3,0:KFLEV-KSLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMB,KSLEV:KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLASLD(KPROMB,KSLEV:KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KPROMB,KSLEV:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO(KPROMB,KSLEV:KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLOSLD(KPROMB,KSLEV:KFLEV,3,2)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMB,KSLEV:KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMB,KSLEV:KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMB,KSLEV:KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWSLD(KPROMB,KSLEV:KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWS(KPROMB,KSLEV:KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVDERW(KPROMB,KSLEV:KFLEV,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHVW(KPROMB,KSLEV:KFLEV,4*KHVI) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IFLVM2, ILA, ILEV, ILEVV,&
 & ILO, ILO1, ILO2, ILO3, IZLAT, JLAT, JLEV, JROF, IDIF

REAL(KIND=JPRB) :: PD, Z1M2EPSH, ZD0, ZD1, ZD2, ZD3, ZDA, ZDB, ZDC, ZDD,&
 & ZDEN1, ZDEN2, ZDVER, ZFAC, ZLO, ZLO1, ZLO2, ZLO3, ZNUM, &
 & ZWA1, ZWA2, ZWA3, ZWD1, ZWD2, ZWD3, ZWDS1, ZWDS2, ZWDS3, &
 & ZWH1, ZWH2, ZWH3, ZWL1, ZWL2, ZWL3

REAL(KIND=JPRB) :: ZVETA(0:KFLEV+KSLEV)
REAL(KIND=JPRB) :: ZKAPPA(KPROMB,0:KFLEV)

LOGICAL :: LLSLHD, LLSLHDQUAD, LLSLHD_OLD

INTEGER(KIND=JPIM) :: J_, JK_
INTEGER(KIND=JPIM) :: IADDR_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZVETAF_(KPDUP,0:KFLEV+1)
REAL(KIND=JPRB) :: ZVETAH_(KPDUP,0:KFLEV)
REAL(KIND=JPRB) :: ZVCUICO_(KPDUP,4,0:KFLEV-KSLEV)
REAL(KIND=JPRB) :: ZVSLD_(KPDUP,3,0:KFLEV-KSLEV)
REAL(KIND=JPRB) :: ZVSLDW_(KPDUP,3,3,0:KFLEV-KSLEV)
REAL(KIND=JPRB) :: ZLSDEPI_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRLATI_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI0_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI1_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZRIPI2_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZSLD1_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZSLD2_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZSLD3_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZSLDW_(KPDUP,3,3,KGLN:KGLX)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB),PARAMETER :: Z6_R=1.0_JPRB/6.0_JPRB

REAL(KIND=JPRB) :: FHLO1, FHLO2, FHLO3, FHLO4
REAL(KIND=JPRB) :: FLAG1, FLAG2, FLAG3
REAL(KIND=JPRB) :: FQUAD1, FQUAD2, FQUAD3

!     ------------------------------------------------------------------
! functions

! auxiliary functions for Hermite cubic interpolation
FHLO1(PD)= (1.0_JPRB-PD)*(1.0_JPRB-PD)*(1.0_JPRB+2.0_JPRB*PD)
FHLO2(PD)= PD*PD*(3._JPRB-2.0_JPRB*PD)
FHLO3(PD)= PD*(1.0_JPRB-PD)*(1.0_JPRB-PD)
FHLO4(PD)=-PD*PD*(1.0_JPRB-PD)

! weights for cubic Lagrange interpolation (regular nodes)
FLAG1(PD)= 0.5_JPRB*(PD+1.0_JPRB)   *(PD-1.0_JPRB)*(PD-2.0_JPRB)
FLAG2(PD)=-0.5_JPRB*(PD+1.0_JPRB)*PD              *(PD-2.0_JPRB)
FLAG3(PD)= Z6_R    *(PD+1.0_JPRB)*PD*(PD-1.0_JPRB)

! weights for quadratic SLHD interpolation (regular nodes)
FQUAD1(PD)=(1.0_JPRB-PD)*(1.0_JPRB+0.25_JPRB*PD)
FQUAD2(PD)=PD*(1.25_JPRB-0.25_JPRB*PD)
FQUAD3(PD)=0.25_JPRB*PD*(PD-1.0_JPRB)

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAW',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! cases relevant for SLHD scheme (switches LDSLHD, LDSLHDQUAD are
! deactivated during computation of medium points in LAPINEA)
LLSLHD=LDSLHD.AND. &
 & (KWIS==103.OR. &
 &  KWIS==104.OR. &
 &  KWIS==105.OR. &
 &  KWIS==203)
LLSLHDQUAD=LDSLHDQUAD.AND. &
 & (KWIS==103.OR. &
 &  KWIS==104.OR. &
 &  KWIS==105.OR. &
 &  KWIS==203)

! iterative schemes: SLHD is active only in the last iteration
IF (NSITER > 0) THEN
  LLSLHD    =LLSLHD    .AND.(NCURRENT_ITER==NSITER)
  LLSLHDQUAD=LLSLHDQUAD.AND.(NCURRENT_ITER==NSITER)
ENDIF

! switch for old SLHD scheme
LLSLHD_OLD=LLSLHD.AND.LSLHD_OLD

! auxiliary quantity for Laplacian smoother
Z1M2EPSH=1.0_JPRB-2.0_JPRB*SLHDEPSH

DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)+KPROMA*(1-KSLEV)
ENDDO

DO J_ = 1, KPDUP
  DO JK_ = KGLN, KGLX
    IADDR_(J_,JK_)=IADDR(JK_)
  ENDDO
ENDDO
!CDIR SHORTLOOP
DO J_ = 1, KPDUP
  ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZVETAH_ (J_,  0:KFLEV)  =PVETAH (0:KFLEV)
  ZLSDEPI_(J_,KGLN:KGLX)=PLSDEPI(KGLN:KGLX)
  ZRLATI_(J_,KGLN:KGLX)=PLATI(KGLN:KGLX)
  ZRIPI0_(J_,KGLN:KGLX)=PIPI0(KGLN:KGLX)
  ZRIPI1_(J_,KGLN:KGLX)=PIPI1(KGLN:KGLX)
  ZRIPI2_(J_,KGLN:KGLX)=PIPI2(KGLN:KGLX)
  !CDIR COLLAPSE
  ZVCUICO_(J_,1:4,0:KFLEV-KSLEV)=PVCUICO(1:4,0:KFLEV-KSLEV)
ENDDO
IF (LLSLHDQUAD) THEN
!CDIR SHORTLOOP
  DO J_ = 1, KPDUP
    ZSLD1_(J_,KGLN:KGLX)=PSLD1(KGLN:KGLX)
    ZSLD2_(J_,KGLN:KGLX)=PSLD2(KGLN:KGLX)
    ZSLD3_(J_,KGLN:KGLX)=PSLD3(KGLN:KGLX)
    !CDIR COLLAPSE
    ZVSLD_(J_,1:3,0:KFLEV-KSLEV)=PVSLD(1:3,0:KFLEV-KSLEV)
  ENDDO
ENDIF
IF ( LLSLHD ) THEN
  DO J_ = 1, KPDUP
    !CDIR COLLAPSE
    ZSLDW_(J_,1:3,1:3,KGLN:KGLX)=PSLDW(1:3,1:3,KGLN:KGLX)
    !CDIR COLLAPSE
    ZVSLDW_(J_,1:3,1:3,0:KFLEV-KSLEV)=PVSLDW(1:3,1:3,0:KFLEV-KSLEV)
  ENDDO
  IF (KSLEV==0) THEN

    ! determine half level kappa
    DO JROF=KSTART,KPROF
      ZKAPPA(JROF,0)    =PKAPPA(JROF,1)
      ZKAPPA(JROF,KFLEV)=PKAPPA(JROF,KFLEV)
    ENDDO
    DO JLEV=1,KFLEV-1
      DO JROF=KSTART,KPROF
        ZKAPPA(JROF,JLEV)=0.5_JPRB*(PKAPPA(JROF,JLEV)+PKAPPA(JROF,JLEV+1))
      ENDDO
    ENDDO

  ELSEIF (KSLEV==1) THEN

    ! copy full level kappa
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZKAPPA(JROF,JLEV)=PKAPPA(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF
ENDIF

IFLVM2=KFLEV-2

IF (KSLEV==1) ZVETA(0:KFLEV+KSLEV)=PVETAF(0:KFLEV+KSLEV)
IF (KSLEV==0) ZVETA(0:KFLEV+KSLEV)=PVETAH(0:KFLEV+KSLEV)
IF (KSLEV==0) THEN
  IDIF=KPROMA
ELSE
  IDIF=0
ENDIF

!     ------------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
!OCL NOVREC
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ZLO   =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      ILEV  =KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      KLEV(JROF,JLEV)=ILEV

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEV+1))/&
       & (ZVETA(ILEV+2)-ZVETA(ILEV+1))  

      ILO=IADDR_(J_,ILA  )+NSLEXT(ILO ,ILA  )
      ILO1=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      ILO2=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)
      ILO3=IADDR_(J_,ILA+3)+NSLEXT(ILO3,ILA+3)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(ILO-IDIF)=4
        MASK_SL2(ILO1-IDIF)=4
        MASK_SL2(ILO2-IDIF)=4
        MASK_SL2(ILO3-IDIF)=4
      ENDIF

      KL0(JROF,JLEV,0)=ILO+KPROMA*ILEV
      KL0(JROF,JLEV,1)=ILO1+KPROMA*ILEV
      KL0(JROF,JLEV,2)=ILO2+KPROMA*ILEV
      KL0(JROF,JLEV,3)=ILO3+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        1.02  Coordinates and weights for trilinear interpolations
!              + 4 points interpolations.

IF (KWIS == 102) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!OCL NOVREC
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ZLO1  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)

      ILEVV =KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILO1=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      ILO2=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(ILO1-IDIF)=2
          MASK_SL2A(ILO2-IDIF)=2
        ELSE
          MASK_SL2(ILO1-IDIF)=4
          MASK_SL2(ILO2-IDIF)=4
        ENDIF
      ENDIF

      KL0(JROF,JLEV,1)=ILO1+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=ILO2+KPROMA*ILEVV

      KLH0(JROF,JLEV,1)=ILO1+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=ILO2+KPROMA*ILEV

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

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

!OCL NOVREC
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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ZDA   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA)
      ZDB   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1)
      ZDC   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+2)
      ZDD   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+3)

      ZWH1=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
      ZWH2=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
      ZWH3=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)
      IF (LLSLHDQUAD) THEN
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=ZSLD3_(J_,ILA+1)*ZWL1*ZWL2
        ZWL1=ZWL1+ZSLD1_(J_,ILA+1)*ZWL3
        ZWL2=ZWL2+ZSLD2_(J_,ILA+1)*ZWL3
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLASLD(JROF,JLEV,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLASLD(JROF,JLEV,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLASLD(JROF,JLEV,3)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLA(JROF,JLEV,1)=ZWA1
        PCLA(JROF,JLEV,2)=ZWA2
        PCLA(JROF,JLEV,3)=ZWA3
        PCLASLD(JROF,JLEV,1)=ZWA1
        PCLASLD(JROF,JLEV,2)=ZWA2
        PCLASLD(JROF,JLEV,3)=ZWA3
      ELSE
        PCLA(JROF,JLEV,1)=ZWH1
        PCLA(JROF,JLEV,2)=ZWH2
        PCLA(JROF,JLEV,3)=ZWH3
        PCLASLD(JROF,JLEV,1)=ZWH1
        PCLASLD(JROF,JLEV,2)=ZWH2
        PCLASLD(JROF,JLEV,3)=ZWH3
      ENDIF

      ZLO   =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      !to help vectorization this part is manually unrolled JLAT=1
      ZWH1=FLAG1(PDLO(JROF,JLEV,1))
      ZWH2=FLAG2(PDLO(JROF,JLEV,1))
      ZWH3=FLAG3(PDLO(JROF,JLEV,1))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLO(JROF,JLEV,1))
        ZWL2=FQUAD2(PDLO(JROF,JLEV,1))
        ZWL3=FQUAD3(PDLO(JROF,JLEV,1))
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLO(JROF,JLEV,1)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLOSLD(JROF,JLEV,1,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,1)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,1)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,1)=ZWA1
        PCLO(JROF,JLEV,2,1)=ZWA2
        PCLO(JROF,JLEV,3,1)=ZWA3
        PCLOSLD(JROF,JLEV,1,1)=ZWA1
        PCLOSLD(JROF,JLEV,2,1)=ZWA2
        PCLOSLD(JROF,JLEV,3,1)=ZWA3
      ELSE
        PCLO(JROF,JLEV,1,1)=ZWH1
        PCLO(JROF,JLEV,2,1)=ZWH2
        PCLO(JROF,JLEV,3,1)=ZWH3
        PCLOSLD(JROF,JLEV,1,1)=ZWH1
        PCLOSLD(JROF,JLEV,2,1)=ZWH2
        PCLOSLD(JROF,JLEV,3,1)=ZWH3
      ENDIF

      ! and now the same with JLAT=2
      ZWH1=FLAG1(PDLO(JROF,JLEV,2))
      ZWH2=FLAG2(PDLO(JROF,JLEV,2))
      ZWH3=FLAG3(PDLO(JROF,JLEV,2))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLO(JROF,JLEV,2))
        ZWL2=FQUAD2(PDLO(JROF,JLEV,2))
        ZWL3=FQUAD3(PDLO(JROF,JLEV,2))
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLO(JROF,JLEV,2)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLOSLD(JROF,JLEV,1,2)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,2)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,2)=ZWA1
        PCLO(JROF,JLEV,2,2)=ZWA2
        PCLO(JROF,JLEV,3,2)=ZWA3
        PCLOSLD(JROF,JLEV,1,2)=ZWA1
        PCLOSLD(JROF,JLEV,2,2)=ZWA2
        PCLOSLD(JROF,JLEV,3,2)=ZWA3
      ELSE
        PCLO(JROF,JLEV,1,2)=ZWH1
        PCLO(JROF,JLEV,2,2)=ZWH2
        PCLO(JROF,JLEV,3,2)=ZWH3
        PCLOSLD(JROF,JLEV,1,2)=ZWH1
        PCLOSLD(JROF,JLEV,2,2)=ZWH2
        PCLOSLD(JROF,JLEV,3,2)=ZWH3
      ENDIF
      ! end of unrolled region


      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILO=IADDR_(J_,ILA  )+NSLEXT(ILO ,ILA  )
      ILO1=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      ILO2=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)
      ILO3=IADDR_(J_,ILA+3)+NSLEXT(ILO3,ILA+3)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(ILO-IDIF)=2
          MASK_SL2(ILO1-IDIF)=4
          MASK_SL2(ILO2-IDIF)=4
          MASK_SL2A(ILO3-IDIF)=2
        ELSE
          MASK_SL2(ILO-IDIF)=4
          MASK_SL2(ILO1-IDIF)=4
          MASK_SL2(ILO2-IDIF)=4
          MASK_SL2(ILO3-IDIF)=4
        ENDIF
      ENDIF

      KL0(JROF,JLEV,0)=ILO+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=ILO1+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=ILO2+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=ILO3+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=ILO+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=ILO1+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=ILO2+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=ILO3+KPROMA*ILEV

    ENDDO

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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILEVV=KLEV(JROF,JLEV)
      IF (ILEVV >= KSLEV.AND.ILEVV <= KFLEV-3) THEN
        ZD0=PLEV(JROF,JLEV)-ZVETA(ILEVV  )
        ZD1=PLEV(JROF,JLEV)-ZVETA(ILEVV+1)
        ZD2=PLEV(JROF,JLEV)-ZVETA(ILEVV+2)
        ZD3=PLEV(JROF,JLEV)-ZVETA(ILEVV+3)
        ZWH1=ZD0    *ZD2*ZD3*ZVCUICO_(J_,2,ILEVV)
        ZWH2=ZD0*ZD1    *ZD3*ZVCUICO_(J_,3,ILEVV)
        ZWH3=ZD0*ZD1*ZD2    *ZVCUICO_(J_,4,ILEVV)
        IF (LLSLHDQUAD) THEN
          ZWL2=PDVER(JROF,JLEV)
          ZWL1=1.0_JPRB-ZWL2
          ZWL3=ZVSLD_(J_,3,ILEVV)*ZWL1*ZWL2
          ZWL1=ZWL1+ZVSLD_(J_,1,ILEVV)*ZWL3
          ZWL2=ZWL2+ZVSLD_(J_,2,ILEVV)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          ZWL2=PDVER(JROF,JLEV)
          ZWL1=1.0_JPRB-ZWL2
          ZWL3=0.0_JPRB
        ENDIF
        IF (LLSLHD) THEN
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
          PVINTWSLD(JROF,JLEV,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
          PVINTWSLD(JROF,JLEV,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
          PVINTWSLD(JROF,JLEV,3)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
        ELSEIF (LLSLHDQUAD) THEN
          ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
          ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
          ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
          PVINTW(JROF,JLEV,1)=ZWA1
          PVINTW(JROF,JLEV,2)=ZWA2
          PVINTW(JROF,JLEV,3)=ZWA3
          PVINTWSLD(JROF,JLEV,1)=ZWA1
          PVINTWSLD(JROF,JLEV,2)=ZWA2
          PVINTWSLD(JROF,JLEV,3)=ZWA3
        ELSE
          PVINTW(JROF,JLEV,1)=ZWH1
          PVINTW(JROF,JLEV,2)=ZWH2
          PVINTW(JROF,JLEV,3)=ZWH3
          PVINTWSLD(JROF,JLEV,1)=ZWH1
          PVINTWSLD(JROF,JLEV,2)=ZWH2
          PVINTWSLD(JROF,JLEV,3)=ZWH3
        ENDIF
      ELSE
        PVINTW(JROF,JLEV,1)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,2)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=0.0_JPRB
        PVINTWSLD(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)
        PVINTWSLD(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)
        PVINTWSLD(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)
      ENDIF
    ENDDO
  ENDDO

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations 4 points cubic
!              interpolations and Hermite cubic interpolations are used.

IF (KWIS == 104) THEN

  ! * !!! case KWIS=104 valid only for KSLEV=1 !!!

  IF (KSLEV == 0) THEN
    WRITE(NULOUT,*) ' LASCAW: OPTION KWIS=104 IS NOT YET CODED'
    WRITE(NULOUT,*) ' FOR INTERPOLATIONS ON HALF-LAYER DATA.'
    CALL ABOR1(' LASCAW: ABOR1')
  ENDIF

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV

    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

!OCL NOVREC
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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ZDA   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA)
      ZDB   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1)
      ZDC   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+2)
      ZDD   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+3)

      ZWH1=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
      ZWH2=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
      ZWH3=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)
      IF (LLSLHDQUAD) THEN
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=ZSLD3_(J_,ILA+1)*ZWL1*ZWL2
        ZWL1=ZWL1+ZSLD1_(J_,ILA+1)*ZWL3
        ZWL2=ZWL2+ZSLD2_(J_,ILA+1)*ZWL3
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLASLD(JROF,JLEV,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLASLD(JROF,JLEV,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLASLD(JROF,JLEV,3)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLA(JROF,JLEV,1)=ZWA1
        PCLA(JROF,JLEV,2)=ZWA2
        PCLA(JROF,JLEV,3)=ZWA3
        PCLASLD(JROF,JLEV,1)=ZWA1
        PCLASLD(JROF,JLEV,2)=ZWA2
        PCLASLD(JROF,JLEV,3)=ZWA3
      ELSE
        PCLA(JROF,JLEV,1)=ZWH1
        PCLA(JROF,JLEV,2)=ZWH2
        PCLA(JROF,JLEV,3)=ZWH3
        PCLASLD(JROF,JLEV,1)=ZWH1
        PCLASLD(JROF,JLEV,2)=ZWH2
        PCLASLD(JROF,JLEV,3)=ZWH3
      ENDIF

      ZLO   =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      !to help vectorization this part is manually unrolled, JLAT=1
      ZWH1=FLAG1(PDLO(JROF,JLEV,1))
      ZWH2=FLAG2(PDLO(JROF,JLEV,1))
      ZWH3=FLAG3(PDLO(JROF,JLEV,1))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLO(JROF,JLEV,1))
        ZWL2=FQUAD2(PDLO(JROF,JLEV,1))
        ZWL3=FQUAD3(PDLO(JROF,JLEV,1))
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLO(JROF,JLEV,1)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLOSLD(JROF,JLEV,1,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,1)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,1)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,1)=ZWA1
        PCLO(JROF,JLEV,2,1)=ZWA2
        PCLO(JROF,JLEV,3,1)=ZWA3
        PCLOSLD(JROF,JLEV,1,1)=ZWA1
        PCLOSLD(JROF,JLEV,2,1)=ZWA2
        PCLOSLD(JROF,JLEV,3,1)=ZWA3
      ELSE
        PCLO(JROF,JLEV,1,1)=ZWH1
        PCLO(JROF,JLEV,2,1)=ZWH2
        PCLO(JROF,JLEV,3,1)=ZWH3
        PCLOSLD(JROF,JLEV,1,1)=ZWH1
        PCLOSLD(JROF,JLEV,2,1)=ZWH2
        PCLOSLD(JROF,JLEV,3,1)=ZWH3
      ENDIF

      ! and once again for JLAT=2
      ZWH1=FLAG1(PDLO(JROF,JLEV,2))
      ZWH2=FLAG2(PDLO(JROF,JLEV,2))
      ZWH3=FLAG3(PDLO(JROF,JLEV,2))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLO(JROF,JLEV,2))
        ZWL2=FQUAD2(PDLO(JROF,JLEV,2))
        ZWL3=FQUAD3(PDLO(JROF,JLEV,2))
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLO(JROF,JLEV,2)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLOSLD(JROF,JLEV,1,2)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,2)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,2)=ZWA1
        PCLO(JROF,JLEV,2,2)=ZWA2
        PCLO(JROF,JLEV,3,2)=ZWA3
        PCLOSLD(JROF,JLEV,1,2)=ZWA1
        PCLOSLD(JROF,JLEV,2,2)=ZWA2
        PCLOSLD(JROF,JLEV,3,2)=ZWA3
      ELSE
        PCLO(JROF,JLEV,1,2)=ZWH1
        PCLO(JROF,JLEV,2,2)=ZWH2
        PCLO(JROF,JLEV,3,2)=ZWH3
        PCLOSLD(JROF,JLEV,1,2)=ZWH1
        PCLOSLD(JROF,JLEV,2,2)=ZWH2
        PCLOSLD(JROF,JLEV,3,2)=ZWH3
      ENDIF
      !end of unrolled region

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+1))/&
       & (ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  

      ZDVER=PDVER(JROF,JLEV)
      PHVW(JROF,JLEV,1)=FHLO1(ZDVER)
      PHVW(JROF,JLEV,2)=FHLO2(ZDVER)
      PHVW(JROF,JLEV,3)=FHLO3(ZDVER)
      PHVW(JROF,JLEV,4)=FHLO4(ZDVER)

      ILO=IADDR_(J_,ILA  )+NSLEXT(ILO ,ILA  )
      ILO1=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      ILO2=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)
      ILO3=IADDR_(J_,ILA+3)+NSLEXT(ILO3,ILA+3)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(ILO)=4
        MASK_SL2(ILO1)=4
        MASK_SL2(ILO2)=4
        MASK_SL2(ILO3)=4
      ENDIF

      KL0(JROF,JLEV,0)=ILO+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=ILO1+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=ILO2+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=ILO3+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=ILO +KPROMA*ILEV
      KLH0(JROF,JLEV,1)=ILO1+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=ILO2+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=ILO3+KPROMA*ILEV

    ENDDO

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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD0=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV  )
        ZD1=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+1)
        ZD2=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)
        ZD3=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+3)
        ZWH1=ZD0    *ZD2*ZD3*ZVCUICO_(J_,2,ILEVV)
        ZWH2=ZD0*ZD1    *ZD3*ZVCUICO_(J_,3,ILEVV)
        ZWH3=ZD0*ZD1*ZD2    *ZVCUICO_(J_,4,ILEVV)
        IF (LLSLHDQUAD) THEN
          ZWL2=PDVER(JROF,JLEV)
          ZWL1=1.0_JPRB-ZWL2
          ZWL3=ZVSLD_(J_,3,ILEVV)*ZWL1*ZWL2
          ZWL1=ZWL1+ZVSLD_(J_,1,ILEVV)*ZWL3
          ZWL2=ZWL2+ZVSLD_(J_,2,ILEVV)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          ZWL2=PDVER(JROF,JLEV)
          ZWL1=1.0_JPRB-ZWL2
          ZWL3=0.0_JPRB
        ENDIF
        IF (LLSLHD) THEN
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
          PVINTWSLD(JROF,JLEV,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
          PVINTWSLD(JROF,JLEV,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
          PVINTWSLD(JROF,JLEV,3)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
        ELSEIF (LLSLHDQUAD) THEN
          ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
          ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
          ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
          PVINTW(JROF,JLEV,1)=ZWA1
          PVINTW(JROF,JLEV,2)=ZWA2
          PVINTW(JROF,JLEV,3)=ZWA3
          PVINTWSLD(JROF,JLEV,1)=ZWA1
          PVINTWSLD(JROF,JLEV,2)=ZWA2
          PVINTWSLD(JROF,JLEV,3)=ZWA3
        ELSE
          PVINTW(JROF,JLEV,1)=ZWH1
          PVINTW(JROF,JLEV,2)=ZWH2
          PVINTW(JROF,JLEV,3)=ZWH3
          PVINTWSLD(JROF,JLEV,1)=ZWH1
          PVINTWSLD(JROF,JLEV,2)=ZWH2
          PVINTWSLD(JROF,JLEV,3)=ZWH3
        ENDIF
        ZNUM=ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1)
        ZDEN1=ZVETAH_(J_,ILEVV+1)-ZVETAH_(J_,ILEVV)
        ZDEN2=ZVETAH_(J_,ILEVV+2)-ZVETAH_(J_,ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=0.5_JPRB*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,2,1)=0.5_JPRB*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=0.5_JPRB*ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=0.5_JPRB*ZNUM/ZDEN2
      ELSEIF (ILEVV == 0) THEN
        PVINTW(JROF,JLEV,1)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,2)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=0.0_JPRB
        PVINTWSLD(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)
        PVINTWSLD(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)
        PVINTWSLD(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)
        ZNUM=ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1)
        ZDEN1=ZVETAH_(J_,ILEVV+1)-ZVETAH_(J_,ILEVV)
        ZDEN2=ZVETAH_(J_,ILEVV+2)-ZVETAH_(J_,ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=0.0_JPRB
        PVDERW(JROF,JLEV,2,1)=ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=0.5_JPRB*ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=0.5_JPRB*ZNUM/ZDEN2
      ELSEIF (ILEVV == KFLEV-2) THEN
        PVINTW(JROF,JLEV,1)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,2)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=0.0_JPRB
        PVINTWSLD(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)
        PVINTWSLD(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)
        PVINTWSLD(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)
        ZNUM=ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1)
        ZDEN1=ZVETAH_(J_,ILEVV+1)-ZVETAH_(J_,ILEVV)
        ZDEN2=ZVETAH_(J_,ILEVV+2)-ZVETAH_(J_,ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=0.5_JPRB*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,2,1)=0.5_JPRB*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=0.0_JPRB
      ENDIF
    ENDDO

  ENDDO

ENDIF

!        1.05  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations cubic B-spline
!              interpolations are used.

IF (KWIS == 105) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

!OCL NOVREC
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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ZDA   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA)
      ZDB   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1)
      ZDC   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+2)
      ZDD   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+3)

      ZWH1=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
      ZWH2=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
      ZWH3=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)
      IF (LLSLHDQUAD) THEN
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=ZSLD3_(J_,ILA+1)*ZWL1*ZWL2
        ZWL1=ZWL1+ZSLD1_(J_,ILA+1)*ZWL3
        ZWL2=ZWL2+ZSLD2_(J_,ILA+1)*ZWL3
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLASLD(JROF,JLEV,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLASLD(JROF,JLEV,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLASLD(JROF,JLEV,3)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLA(JROF,JLEV,1)=ZWA1
        PCLA(JROF,JLEV,2)=ZWA2
        PCLA(JROF,JLEV,3)=ZWA3
        PCLASLD(JROF,JLEV,1)=ZWA1
        PCLASLD(JROF,JLEV,2)=ZWA2
        PCLASLD(JROF,JLEV,3)=ZWA3
      ELSE
        PCLA(JROF,JLEV,1)=ZWH1
        PCLA(JROF,JLEV,2)=ZWH2
        PCLA(JROF,JLEV,3)=ZWH3
        PCLASLD(JROF,JLEV,1)=ZWH1
        PCLASLD(JROF,JLEV,2)=ZWH2
        PCLASLD(JROF,JLEV,3)=ZWH3
      ENDIF

      ZLO   =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      !to help vectorization this part is manually unrolled, JLAT=1
      ZWH1=FLAG1(PDLO(JROF,JLEV,1))
      ZWH2=FLAG2(PDLO(JROF,JLEV,1))
      ZWH3=FLAG3(PDLO(JROF,JLEV,1))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLO(JROF,JLEV,1))
        ZWL2=FQUAD2(PDLO(JROF,JLEV,1))
        ZWL3=FQUAD3(PDLO(JROF,JLEV,1))
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLO(JROF,JLEV,1)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLOSLD(JROF,JLEV,1,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,1)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,1)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,1)=ZWA1
        PCLO(JROF,JLEV,2,1)=ZWA2
        PCLO(JROF,JLEV,3,1)=ZWA3
        PCLOSLD(JROF,JLEV,1,1)=ZWA1
        PCLOSLD(JROF,JLEV,2,1)=ZWA2
        PCLOSLD(JROF,JLEV,3,1)=ZWA3
      ELSE
        PCLO(JROF,JLEV,1,1)=ZWH1
        PCLO(JROF,JLEV,2,1)=ZWH2
        PCLO(JROF,JLEV,3,1)=ZWH3
        PCLOSLD(JROF,JLEV,1,1)=ZWH1
        PCLOSLD(JROF,JLEV,2,1)=ZWH2
        PCLOSLD(JROF,JLEV,3,1)=ZWH3
      ENDIF

      ! once again the same for JLAT=2
      ZWH1=FLAG1(PDLO(JROF,JLEV,2))
      ZWH2=FLAG2(PDLO(JROF,JLEV,2))
      ZWH3=FLAG3(PDLO(JROF,JLEV,2))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLO(JROF,JLEV,2))
        ZWL2=FQUAD2(PDLO(JROF,JLEV,2))
        ZWL3=FQUAD3(PDLO(JROF,JLEV,2))
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLO(JROF,JLEV,2)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLOSLD(JROF,JLEV,1,2)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,2)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,2)=ZWA1
        PCLO(JROF,JLEV,2,2)=ZWA2
        PCLO(JROF,JLEV,3,2)=ZWA3
        PCLOSLD(JROF,JLEV,1,2)=ZWA1
        PCLOSLD(JROF,JLEV,2,2)=ZWA2
        PCLOSLD(JROF,JLEV,3,2)=ZWA3
      ELSE
        PCLO(JROF,JLEV,1,2)=ZWH1
        PCLO(JROF,JLEV,2,2)=ZWH2
        PCLO(JROF,JLEV,3,2)=ZWH3
        PCLOSLD(JROF,JLEV,1,2)=ZWH1
        PCLOSLD(JROF,JLEV,2,2)=ZWH2
        PCLOSLD(JROF,JLEV,3,2)=ZWH3
      ENDIF
     ! end of unrolled region

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILO=IADDR_(J_,ILA  )+NSLEXT(ILO ,ILA  )
      ILO1=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      ILO2=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)
      ILO3=IADDR_(J_,ILA+3)+NSLEXT(ILO3,ILA+3)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(ILO)=4
        MASK_SL2(ILO1)=4
        MASK_SL2(ILO2)=4
        MASK_SL2(ILO3)=4
      ENDIF

      KL0(JROF,JLEV,0)=ILO+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=ILO1+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=ILO2+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=ILO3+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=ILO+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=ILO1+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=ILO2+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=ILO3+KPROMA*ILEV

    ENDDO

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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILEVV=KLEV(JROF,JLEV)

      ! weights for cubic Lagrange interpolation
      IF(ILEVV >= KSLEV.AND.ILEVV <= KFLEV-3) THEN
        ZD0=PLEV(JROF,JLEV)-ZVETA(ILEVV  )
        ZD1=PLEV(JROF,JLEV)-ZVETA(ILEVV+1)
        ZD2=PLEV(JROF,JLEV)-ZVETA(ILEVV+2)
        ZD3=PLEV(JROF,JLEV)-ZVETA(ILEVV+3)
        ZWH1=ZD0    *ZD2*ZD3*ZVCUICO_(J_,2,ILEVV)
        ZWH2=ZD0*ZD1    *ZD3*ZVCUICO_(J_,3,ILEVV)
        ZWH3=ZD0*ZD1*ZD2    *ZVCUICO_(J_,4,ILEVV)
        IF (LLSLHDQUAD) THEN
          ZWL2=PDVER(JROF,JLEV)
          ZWL1=1.0_JPRB-ZWL2
          ZWL3=ZVSLD_(J_,3,ILEVV)*ZWL1*ZWL2
          ZWL1=ZWL1+ZVSLD_(J_,1,ILEVV)*ZWL3
          ZWL2=ZWL2+ZVSLD_(J_,2,ILEVV)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          ZWL2=PDVER(JROF,JLEV)
          ZWL1=1.0_JPRB-ZWL2
          ZWL3=0.0_JPRB
        ENDIF
        IF (LLSLHD) THEN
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
          PVINTWSLD(JROF,JLEV,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
          PVINTWSLD(JROF,JLEV,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
          PVINTWSLD(JROF,JLEV,3)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
        ELSEIF (LLSLHDQUAD) THEN
          ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
          ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
          ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
          PVINTW(JROF,JLEV,1)=ZWA1
          PVINTW(JROF,JLEV,2)=ZWA2
          PVINTW(JROF,JLEV,3)=ZWA3
          PVINTWSLD(JROF,JLEV,1)=ZWA1
          PVINTWSLD(JROF,JLEV,2)=ZWA2
          PVINTWSLD(JROF,JLEV,3)=ZWA3
        ELSE
          PVINTW(JROF,JLEV,1)=ZWH1
          PVINTW(JROF,JLEV,2)=ZWH2
          PVINTW(JROF,JLEV,3)=ZWH3
          PVINTWSLD(JROF,JLEV,1)=ZWH1
          PVINTWSLD(JROF,JLEV,2)=ZWH2
          PVINTWSLD(JROF,JLEV,3)=ZWH3
        ENDIF
      ELSE
        PVINTW(JROF,JLEV,1)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,2)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=0.0_JPRB
        PVINTWSLD(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)
        PVINTWSLD(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)
        PVINTWSLD(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)
      ENDIF

      ! weights for cubic spline interpolation

      ZD2=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+1)

      PVINTWS(JROF,JLEV,1)=RFAA(4,ILEVV  )+ZD2*( RFBB(4,ILEVV  ) + &
       & ZD2*(RFCC(4,ILEVV   ) + ZD2*RFDD(4,ILEVV  ) ) )  
      PVINTWS(JROF,JLEV,2)=RFAA(3,ILEVV+1)+ZD2*( RFBB(3,ILEVV+1) + &
       & ZD2*( RFCC(3,ILEVV+1) + ZD2*RFDD(3,ILEVV+1) ) )  
      PVINTWS(JROF,JLEV,3)=RFAA(2,ILEVV+2)+ZD2*( RFBB(2,ILEVV+2) + &
       & ZD2*( RFCC(2,ILEVV+2) + ZD2*RFDD(2,ILEVV+2) ) )  
      PVINTWS(JROF,JLEV,4)=RFAA(1,ILEVV+3)+ZD2*( RFBB(1,ILEVV+3) + &
       & ZD2*( RFCC(1,ILEVV+3) + ZD2*RFDD(1,ILEVV+3) ) )  

    ENDDO
  ENDDO

ENDIF

!     ----------------------------------------------------------------

!*       2.    2D MODEL AND CASES IN THE 3D MODEL WHERE ONLY
!              2D INTERPOLATIONS ARE NEEDED.
!              ---------------------------------------------

!        2.01  Coordinates and weights for bilinear interpolations.

IF (KWIS == 201) THEN

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!OCL NOVREC
    DO JROF=KSTART,KPROF

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ZLO1  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)

      KL0(JROF,JLEV,1)=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!OCL NOVREC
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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,ZRLATI_(J_,IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1))&
       & /(ZRLATI_(J_,ILA+2)-ZRLATI_(J_,ILA+1))  

      ZDA   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA)
      ZDB   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+1)
      ZDC   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+2)
      ZDD   =PLAT(JROF,JLEV)-ZRLATI_(J_,ILA+3)

      ZWH1=(ZDA*ZDC)*ZDD*ZRIPI0_(J_,ILA+1)
      ZWH2=(ZDA*ZDB)*ZDD*ZRIPI1_(J_,ILA+1)
      ZWH3=(ZDA*ZDB)*ZDC*ZRIPI2_(J_,ILA+1)
      IF (LLSLHDQUAD) THEN
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=ZSLD3_(J_,ILA+1)*ZWL1*ZWL2
        ZWL1=ZWL1+ZSLD1_(J_,ILA+1)*ZWL3
        ZWL2=ZWL2+ZSLD2_(J_,ILA+1)*ZWL3
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLAT(JROF,JLEV)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLASLD(JROF,JLEV,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLASLD(JROF,JLEV,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLASLD(JROF,JLEV,3)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLA(JROF,JLEV,1)=ZWA1
        PCLA(JROF,JLEV,2)=ZWA2
        PCLA(JROF,JLEV,3)=ZWA3
        PCLASLD(JROF,JLEV,1)=ZWA1
        PCLASLD(JROF,JLEV,2)=ZWA2
        PCLASLD(JROF,JLEV,3)=ZWA3
      ELSE
        PCLA(JROF,JLEV,1)=ZWH1
        PCLA(JROF,JLEV,2)=ZWH2
        PCLA(JROF,JLEV,3)=ZWH3
        PCLASLD(JROF,JLEV,1)=ZWH1
        PCLASLD(JROF,JLEV,2)=ZWH2
        PCLASLD(JROF,JLEV,3)=ZWH3
      ENDIF

      ZLO   =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*ZLSDEPI_(J_,ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      ! to help vectorization following part is manualy unrolled, JLAT=1
      ZWH1=FLAG1(PDLO(JROF,JLEV,1))
      ZWH2=FLAG2(PDLO(JROF,JLEV,1))
      ZWH3=FLAG3(PDLO(JROF,JLEV,1))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLO(JROF,JLEV,1))
        ZWL2=FQUAD2(PDLO(JROF,JLEV,1))
        ZWL3=FQUAD3(PDLO(JROF,JLEV,1))
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLO(JROF,JLEV,1)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLOSLD(JROF,JLEV,1,1)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,1)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,1)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,1)=ZWA1
        PCLO(JROF,JLEV,2,1)=ZWA2
        PCLO(JROF,JLEV,3,1)=ZWA3
        PCLOSLD(JROF,JLEV,1,1)=ZWA1
        PCLOSLD(JROF,JLEV,2,1)=ZWA2
        PCLOSLD(JROF,JLEV,3,1)=ZWA3
      ELSE
        PCLO(JROF,JLEV,1,1)=ZWH1
        PCLO(JROF,JLEV,2,1)=ZWH2
        PCLO(JROF,JLEV,3,1)=ZWH3
        PCLOSLD(JROF,JLEV,1,1)=ZWH1
        PCLOSLD(JROF,JLEV,2,1)=ZWH2
        PCLOSLD(JROF,JLEV,3,1)=ZWH3
      ENDIF

      ! once again the same with JLAT=2 
      ZWH1=FLAG1(PDLO(JROF,JLEV,2))
      ZWH2=FLAG2(PDLO(JROF,JLEV,2))
      ZWH3=FLAG3(PDLO(JROF,JLEV,2))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLO(JROF,JLEV,2))
        ZWL2=FQUAD2(PDLO(JROF,JLEV,2))
        ZWL3=FQUAD3(PDLO(JROF,JLEV,2))
      ELSEIF (LLSLHD_OLD) THEN
        ZWL2=PDLO(JROF,JLEV,2)
        ZWL1=1.0_JPRB-ZWL2
        ZWL3=0.0_JPRB
      ENDIF

      IF (LLSLHD) THEN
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
        PCLOSLD(JROF,JLEV,1,2)=ZWA1+ZKAPPA(JROF,JLEV)*(ZWDS1-ZWA1)
        PCLOSLD(JROF,JLEV,2,2)=ZWA2+ZKAPPA(JROF,JLEV)*(ZWDS2-ZWA2)
        PCLOSLD(JROF,JLEV,3,2)=ZWA3+ZKAPPA(JROF,JLEV)*(ZWDS3-ZWA3)
      ELSEIF (LLSLHDQUAD) THEN
        ZWA1=ZWH1+SLHDKMIN*(ZWL1-ZWH1)
        ZWA2=ZWH2+SLHDKMIN*(ZWL2-ZWH2)
        ZWA3=ZWH3+SLHDKMIN*(ZWL3-ZWH3)
        PCLO(JROF,JLEV,1,2)=ZWA1
        PCLO(JROF,JLEV,2,2)=ZWA2
        PCLO(JROF,JLEV,3,2)=ZWA3
        PCLOSLD(JROF,JLEV,1,2)=ZWA1
        PCLOSLD(JROF,JLEV,2,2)=ZWA2
        PCLOSLD(JROF,JLEV,3,2)=ZWA3
      ELSE
        PCLO(JROF,JLEV,1,2)=ZWH1
        PCLO(JROF,JLEV,2,2)=ZWH2
        PCLO(JROF,JLEV,3,2)=ZWH3
        PCLOSLD(JROF,JLEV,1,2)=ZWH1
        PCLOSLD(JROF,JLEV,2,2)=ZWH2
        PCLOSLD(JROF,JLEV,3,2)=ZWH3
      ENDIF
      ! end of unrolled region

      ILO=IADDR_(J_,ILA  )+NSLEXT(ILO ,ILA  )
      ILO1=IADDR_(J_,ILA+1)+NSLEXT(ILO1,ILA+1)
      ILO2=IADDR_(J_,ILA+2)+NSLEXT(ILO2,ILA+2)
      ILO3=IADDR_(J_,ILA+3)+NSLEXT(ILO3,ILA+3)

      KL0(JROF,JLEV,0)=ILO+KPROMA*ILEV
      KL0(JROF,JLEV,1)=ILO1+KPROMA*ILEV
      KL0(JROF,JLEV,2)=ILO2+KPROMA*ILEV
      KL0(JROF,JLEV,3)=ILO3+KPROMA*ILEV

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0))=4
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
        MASK_SL2(KL0(JROF,JLEV,3))=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAW',1,ZHOOK_HANDLE)
END SUBROUTINE LASCAW
