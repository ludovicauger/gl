!option! -O extendreorder
SUBROUTINE LASCAW(&
 ! --- INPUT -------------------------------------------------
 & YDVSPLIP,YDDYN,YDSL,KPROMB,KDIMK,KST,KPROF,KSLEV,KFLEV,&
 & KFLDN,KSTABUF,KWIS,KHOR,KHVI,&
 & LDSLHD,LDSLHDQUAD,LDSLHD_OLD,LD3DTURB,&
 & LDCOMAD,LDCOMADH,LDCOMADV,KSPLTHOI,&
 & P4JP,PIS2,PLSDEPI,PLATI,&
 & PIPI,PSLD,PSLDW,P3DTW,&
 & PLON,PLAT,PLEV,&
 & PVETAF,PVETAH,KVAUT,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,&
 & PKAPPA,PKAPPAT,PKAPPAM,PKAPPAH,&
 & PSTDDISU,PSTDDISV,PSTDDISW,&
 ! --- OUTPUT ------------------------------------------------
 & PDLAT,PDLAMAD,PCLA,PCLASLD,PCLASLT,PCLAMAD,&
 & PDLO ,PDLOMAD,PCLO,PCLOSLD,PCLOSLT,PCLOMAD,&
 & KL0,KLH0,KLEV,&
 & PDVER,PDVERMAD,PVINTW,PVINTWSLD,PVINTWSLT,PVINTWMAD,PVINTWS,&
 & PVDERW,PHVW&
 & )  

!     ------------------------------------------------------------------

!**** *LASCAW  -  Externalisable interpolator:
!                 Storage of Coordinates And Weights.
!                 Spherical geometry version (Gaussian grids)

!     Purpose.
!     --------
!       Determines the interpolation grid:
!       - computation of the coordinates of the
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
!          YDSL    - SL_STRUCT definition
!          KPROMB  - horizontal dimension for interpolation point quantities.
!          KDIMK   - last dimension for some non-linear weights.
!          KST     - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KSLEV   - start vertical dimension (0 or 1).
!                    if 0, routine is used for half level (0 to kflev-1) data.
!                    if 1, routine is used for full level (1 to kflev) data.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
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
!          LDSLHD_OLD - use old SLHD interpolator
!          LD3DTURB- key activating 3D turbulence weights precomputation
!          LDCOMAD -  key activating COMAD weight computation
!          LDCOMADH-  key activating hor. COMAD
!          LDCOMADV-  key activating ver. COMAD
!          KSPLTHOI- controls additional weights precomputation
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PIS2    - PI / 2
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI    - coefficients for the bicubic interpolations.
!          PSLD    - auxiliary quantity for SLHD interpolation in latitude
!          PSLDW   - weights for SLHD Laplacian smoother in latitude
!          P3DTW   - weights for 3D turb. Laplacian smoother in latitude
!          PLON    - Interpolation point longitude on the computational sphere.
!          PLAT    - Interpolation point latitude on the computational sphere.
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          KVAUT   - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Denominators of the vertical cubic interpolation coefficients
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          KRLEVX  - Dimension of KVAUT
!          PVRLEVX - REAL(KRLEVX).
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
!          PKAPPAT - PKAPPA for heat variable
!          PKAPPAM - horizontal exchange coefficient for momentum in 3D turb. 
!          PKAPPAH - horizontal exchange coefficient for heat in 3D turb.
!          PSTDDISU- COMAD correction coefficient based on estimated flow deformation
!                    along zonal direction of the trajectory but computed
!                    with wind derivatives at instant "t" at the final point F
!          PSTDDISV- COMAD correction coefficient based on estimated flow deformation
!                    along meridional direction of the trajectory but computed
!                    with wind derivatives at instant "t" at the final point F
!          PSTDDISW- COMAD correction coefficient based on estimated flow deformation
!                    along vertical direction of the trajectory but computed
!                    with wind derivatives at instant "t" at the final point F
!        OUTPUT:
!          PDLAT     - distance for horizontal linear interpolations in latitude
!          PDLAMAD   - PDLAT, COMAD case
!          PCLA      - weights for horizontal cubic interpolations in latitude
!          PCLASLD   - weights for horizontal cubic interpolations in latitude, SLHD case
!          PCLAMAD   - PCLA, COMAD case
!          PCLASLT   - weights for horizontal cubic interpolations in latitude, SLHD case on T
!          PDLO      - distances for horizontal linear interpolations
!                      in longitude (latitude rows 0, 1, 2, 3)
!          PDLOMAD   - PDLO, COMAD case
!          PCLO      - weights for horizontal cubic interpolations in
!                      longitude (latitude rows 1, 2)
!          PCLOSLD   - weights for horizontal cubic interpolations in
!                      longitude, SLHD case (latitude rows 1, 2)
!          PCLOMAD   - PCLO, COMAD case
!          PCLOSLT   - weights for horizontal cubic interpolations in
!                      longitude, SLHD case (latitude rows 1, 2) on T
!          KL0       - index of the four western points
!                      of the 16 points interpolation grid.
!          KLH0      - second value of index of the four western points
!                      of the 16 points interpolation grid if needed.
!          KLEV      - lower level of the vertical interpolation
!                      grid needed for vertical interpolations.
!          PDVER     - distance for vertical linear interpolation
!          PDVERMAD  - PDVER, COMAD case
!          PVINTW    - vertical cubic interpolation weights
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case
!          PVINTWMAD - PVINTW, COMAD case
!          PVINTWSLT - vertical cubic interpolation weights, SLHD case on T
!          PVINTWS   - Vertical spline interpolation weights.
!          PVDERW    - weights to compute vertical derivatives necessary for
!                      Hermite cubic vertical interpolation.
!          PHVW      - Hermite vertical cubic interpolation weights.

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
!      K. YESSAD, after the subroutine LAGINT1
!      written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!      METEO-FRANCE, CNRM/GMAP.
!      Original : MARCH 1992.

!     Modifications.
!     --------------
!      A. Untch (Sept 2001): vertical cubic spline interpolation
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hortal      01-Dec-2003 Info on 16 points even for trajectory computation
!      F. Vana (Nov 2004): 4-points cubic spline interpolation
!      J.Hague       22-Nov-2005 Optimisations
!      Modified 28-07-2006 R. El Khatib + NEC support team : optimization
!        for vector platforms (translation of VPP list_copy directives)
!      F. Vana 28-Aug-2007  removed 4-points cubic spline interpolation
!      07-Nov-2007 J. Masek   New weights for SLHD interpolators.
!      F. Vana 26-Aug-2008  vectorization support
!      K. Yessad (Dec 2008): remove useless dummy arguments
!      K. Yessad (Feb 2009): split loops, rewrite in a shorter way.
!      R. El Khatib 07-08-2009 Optimisation directive for NEC
!      K. Yessad (Aug 2009): use RIPI, RSLD
!      F. Vana 22-Feb-2011: Extra weights for horiz. turbulence and phy. diff
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G.Mozdzynski (Aug 2011): support higher order interpolation
!      G. Mozdzynski (May 2012): further cleaning
!      F. Vana 13-feb-2014 SLHD weights for heat variables
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      S. Malardel (Nov 2013): COMAD weights for SL interpolations
! End Modifications
!     ------------------------------------------------------------------

USE YOMVSPLIP , ONLY : TVSPLIP
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK

! arp/ifs dependencies to be solved later.
USE YOMDYNA   , ONLY : LSLHD, LSLHDQUAD
USE YOMDYN    , ONLY : TDYN
USE YOMMP0    , ONLY : NPROC
USE EINT_MOD  , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVSPLIP)     ,INTENT(IN)    :: YDVSPLIP
TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMK
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(YDSL%NDGSAH:YDSL%NDGENH) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
LOGICAL           ,INTENT(IN)    :: LDSLHD_OLD
LOGICAL           ,INTENT(IN)    :: LD3DTURB
LOGICAL           ,INTENT(IN)    :: LDCOMAD
LOGICAL           ,INTENT(IN)    :: LDCOMADH
LOGICAL           ,INTENT(IN)    :: LDCOMADV
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPLTHOI
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(YDSL%NDGSAH:YDSL%NDGENH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(YDSL%NDGSAH:YDSL%NDGENH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI(YDSL%NDGSAH:YDSL%NDGENH,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD(YDSL%NDGSAH:YDSL%NDGENH,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLDW(3,3,YDSL%NDGSAH:YDSL%NDGENH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P3DTW(3,3,YDSL%NDGSAH:YDSL%NDGENH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB,KSLEV:KFLEV+KSLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB,KSLEV:KFLEV+KSLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(KPROMB,KSLEV:KFLEV+KSLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUT(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-KSLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLD(3,0:KFLEV-KSLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLDW(3,3,0:KFLEV-KSLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPAT(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPAM(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPAH(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTDDISU(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTDDISV(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTDDISW(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMB,KSLEV:KFLEV+KSLEV-1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAMAD(KPROMB,KSLEV:KFLEV+KSLEV-1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMB,KSLEV:KFLEV+KSLEV-1,3,KDIMK) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLASLD(KPROMB,KSLEV:KFLEV+KSLEV-1,3,KDIMK)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLAMAD(KPROMB,KSLEV:KFLEV+KSLEV-1,3,KDIMK)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KPROMB,KSLEV:KFLEV+KSLEV-1,0:3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLOMAD(KPROMB,KSLEV:KFLEV+KSLEV-1,0:3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLASLT(KPROMB,KSLEV:KFLEV+KSLEV-1,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO(KPROMB,KSLEV:KFLEV+KSLEV-1,3,2,KDIMK)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLOSLD(KPROMB,KSLEV:KFLEV+KSLEV-1,3,2,KDIMK)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLOMAD(KPROMB,KSLEV:KFLEV+KSLEV-1,3,2,KDIMK)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMB,KSLEV:KFLEV+KSLEV-1,0:3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLOSLT(KPROMB,KSLEV:KFLEV+KSLEV-1,3,2)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMB,KSLEV:KFLEV+KSLEV-1,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMB,KSLEV:KFLEV+KSLEV-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(KPROMB,KSLEV:KFLEV+KSLEV-1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVERMAD(KPROMB,KSLEV:KFLEV+KSLEV-1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMB,KSLEV:KFLEV+KSLEV-1,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWSLD(KPROMB,KSLEV:KFLEV+KSLEV-1,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWMAD(KPROMB,KSLEV:KFLEV+KSLEV-1,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWSLT(KPROMB,KSLEV:KFLEV+KSLEV-1,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWS(KPROMB,KSLEV:KFLEV+KSLEV-1,1:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVDERW(KPROMB,KSLEV:KFLEV+KSLEV-1,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHVW(KPROMB,KSLEV:KFLEV+KSLEV-1,4*KHVI)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IADDR(YDSL%NDGSAH:YDSL%NDGENH)

INTEGER(KIND=JPIM) :: IFLVM2,ILA,ILEV,ILEVV,IZLAT,JLAT,JLEV,JROF,IDIF,IJ_,J_
!IK add

INTEGER(KIND=JPIM) :: ILAV(KST:KPROF,KSLEV:KFLEV+KSLEV-1)
INTEGER(KIND=JPIM) :: IZLATV(KST:KPROF,KSLEV:KFLEV+KSLEV-1)
INTEGER(KIND=JPIM) :: ILATV(KST:KPROF,KSLEV:KFLEV+KSLEV-1)

INTEGER(KIND=JPIM) :: JJ
INTEGER(KIND=JPIM) :: ILO(KPROMB), ILO1(KPROMB), ILO2(KPROMB), ILO3(KPROMB)
INTEGER(KIND=JPIM) :: ILOIK(KST:KPROF,KSLEV:KFLEV+KSLEV-1), ILO1IK(KST:KPROF,KSLEV:KFLEV+KSLEV-1)
INTEGER(KIND=JPIM) :: ILO2IK(KST:KPROF,KSLEV:KFLEV+KSLEV-1), ILO3IK(KST:KPROF,KSLEV:KFLEV+KSLEV-1)
INTEGER(KIND=JPIM) :: IILA(KPROMB,KSLEV:KFLEV+KSLEV-1)

REAL(KIND=JPRB) :: PD, ZD2, ZDA, ZDB, ZDC, ZDD,&
 & ZDEN1, ZDEN2, ZDVER, ZFAC, ZLO, ZLO1, ZLO2, ZLO3, ZNUM


REAL(KIND=JPRB) :: ZVETA(0:KFLEV+KSLEV)
REAL(KIND=JPRB) :: ZKAPPA(KPROMB,0:KFLEV), ZKAPPAT(KPROMB,0:KFLEV) 
REAL(KIND=JPRB) :: ZKHTURB(KPROMB,0:KFLEV,KDIMK)
REAL(KIND=JPRB) :: ZSTDDISU(KPROMB,0:KFLEV)
REAL(KIND=JPRB) :: ZSTDDISV(KPROMB,0:KFLEV)
REAL(KIND=JPRB) :: ZSTDDISW(KPROMB,0:KFLEV)
LOGICAL         :: LLT_SLHD(4),LLT_PHYS(4),LLSLHD,LLSLHDQUAD,LLSLHD_OLD,LL3DTURB
LOGICAL         :: LLCOMAD,LLCOMADH,LLCOMADV
REAL(KIND=JPRB) :: ZSLD1_(YDSL%NDGSAH:YDSL%NDGENH)
REAL(KIND=JPRB) :: ZSLD2_(YDSL%NDGSAH:YDSL%NDGENH)
REAL(KIND=JPRB) :: ZSLD3_(YDSL%NDGSAH:YDSL%NDGENH)
REAL(KIND=JPRB) :: ZZWH(KPROMB,3,KSLEV:KFLEV+KSLEV-1)
REAL(KIND=JPRB) :: ZZWHMAD(KPROMB,3,KSLEV:KFLEV+KSLEV-1)
REAL(KIND=JPRB) :: ZCLA(KPROMB,KSLEV:KFLEV+KSLEV-1,3) 
REAL(KIND=JPRB) :: ZCLO(KPROMB,KSLEV:KFLEV+KSLEV-1,3,2)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
! functions

REAL(KIND=JPRB) :: FHLO1, FHLO2, FHLO3, FHLO4

! auxiliary functions for Hermite cubic interpolation
FHLO1(PD)= (1.0_JPRB-PD)*(1.0_JPRB-PD)*(1.0_JPRB+2.0_JPRB*PD)
FHLO2(PD)= PD*PD*(3._JPRB-2.0_JPRB*PD)
FHLO3(PD)= PD*(1.0_JPRB-PD)*(1.0_JPRB-PD)
FHLO4(PD)=-PD*PD*(1.0_JPRB-PD)

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lascaw_cla.intfb.h"
#include "lascaw_clo.intfb.h"
#include "lascaw_vintw.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASCAW',0,ZHOOK_HANDLE)
ASSOCIATE(RFVV=>YDVSPLIP%RFVV,LSLHDHEAT=>YDDYN%LSLHDHEAT)
!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! cases relevant for SLHD scheme (switches LDSLHD, LDSLHDQUAD are
! deactivated during computation of medium points in LAPINEA)
LLSLHD=LDSLHD.AND.(KWIS==103.OR.KWIS==104.OR.KWIS==105.OR.KWIS==203)
LLSLHDQUAD=LDSLHDQUAD.AND.(KWIS==103.OR.KWIS==104.OR.KWIS==105.OR.KWIS==203)
LL3DTURB=LD3DTURB.AND.(KWIS==103.OR.KWIS==104.OR.KWIS==105)

! switch for old SLHD scheme
LLSLHD_OLD=LLSLHD.AND.LDSLHD_OLD

LLT_SLHD(1)=LLSLHD
LLT_SLHD(2)=LLSLHDQUAD
LLT_SLHD(3)=LLSLHD_OLD
LLT_SLHD(4)=.FALSE.

! cases relevant for COMAD scheme (switches LDCOMADH and LDCOMADV  are
! deactivated during computation of interpolation points in LAPINEA)
LLCOMAD =LDCOMAD.AND.(KWIS==103.OR.KWIS==104.OR.KWIS==105.OR.KWIS==203)
LLCOMADH=LLCOMAD.AND.LDCOMADH
LLCOMADV=LLCOMAD.AND.LDCOMADV

! switches for interpolation of physics 
! It holds the same value for every iteration step (in ICI scheme). 
LLT_PHYS(1)=LSLHD
LLT_PHYS(2)=LSLHDQUAD
LLT_PHYS(3)=LDSLHD_OLD
LLT_PHYS(4)=.FALSE.

DO JLAT=YDSL%NDGSAH,YDSL%NDGENH
  IADDR(JLAT)=KSTABUF(JLAT)+YDSL%NASLB1*(0-KFLDN)+YDSL%NASLB1*(1-KSLEV)
ENDDO

IF (LLSLHDQUAD) THEN
  ZSLD1_(YDSL%NDGSAH:YDSL%NDGENH)=PSLD(YDSL%NDGSAH:YDSL%NDGENH,1)
  ZSLD2_(YDSL%NDGSAH:YDSL%NDGENH)=PSLD(YDSL%NDGSAH:YDSL%NDGENH,2)
  ZSLD3_(YDSL%NDGSAH:YDSL%NDGENH)=PSLD(YDSL%NDGSAH:YDSL%NDGENH,3)
ENDIF
IF ( LLSLHD ) THEN
  IF (KSLEV==0) THEN
    ! determine half level kappa
    ZKAPPA(KST:KPROF,0)=PKAPPA(KST:KPROF,1)
    ZKAPPA(KST:KPROF,KFLEV)=PKAPPA(KST:KPROF,KFLEV)
    DO JLEV=1,KFLEV-1
      DO JROF=KST,KPROF
        ZKAPPA(JROF,JLEV)=0.5_JPRB*(ABS(PKAPPA(JROF,JLEV))+ABS(PKAPPA(JROF,JLEV+1)))
        ZKAPPA(JROF,JLEV)=SIGN(ZKAPPA(JROF,JLEV),PKAPPA(JROF,JLEV+1))
      ENDDO
    ENDDO
    IF (LSLHDHEAT) THEN
      ZKAPPAT(KST:KPROF,0)=PKAPPAT(KST:KPROF,1)
      ZKAPPAT(KST:KPROF,KFLEV)=PKAPPAT(KST:KPROF,KFLEV)
      DO JLEV=1,KFLEV-1
        DO JROF=KST,KPROF
          ZKAPPAT(JROF,JLEV)=0.5_JPRB*(ABS(PKAPPAT(JROF,JLEV))+ABS(PKAPPAT(JROF,JLEV+1)))
          ZKAPPAT(JROF,JLEV)=SIGN(ZKAPPAT(JROF,JLEV),PKAPPAT(JROF,JLEV+1))
        ENDDO
      ENDDO
    ENDIF
  ELSEIF (KSLEV==1) THEN
    ! copy full level kappa
    ZKAPPA(KST:KPROF,1:KFLEV)=PKAPPA(KST:KPROF,1:KFLEV)
    IF (LSLHDHEAT) ZKAPPAT(KST:KPROF,1:KFLEV)=PKAPPAT(KST:KPROF,1:KFLEV)
  ENDIF
ENDIF
IF ( LL3DTURB ) THEN
  IF (KSLEV==0) THEN
    ! determine half level kappa
    ZKHTURB(KST:KPROF,0,2)=PKAPPAM(KST:KPROF,1)
    ZKHTURB(KST:KPROF,KFLEV,2)=PKAPPAM(KST:KPROF,KFLEV)
    ZKHTURB(KST:KPROF,0,3)=PKAPPAH(KST:KPROF,1)
    ZKHTURB(KST:KPROF,KFLEV,3)=PKAPPAH(KST:KPROF,KFLEV)
    DO JLEV=1,KFLEV-1
      DO JROF=KST,KPROF
        ZKHTURB(JROF,JLEV,2)=0.5_JPRB*(PKAPPAM(JROF,JLEV)+PKAPPAM(JROF,JLEV+1))
        ZKHTURB(JROF,JLEV,3)=0.5_JPRB*(PKAPPAH(JROF,JLEV)+PKAPPAH(JROF,JLEV+1))
      ENDDO
    ENDDO
  ELSEIF (KSLEV==1) THEN
    ! copy full level kappa
    ZKHTURB(KST:KPROF,1:KFLEV,2)=PKAPPAM(KST:KPROF,1:KFLEV)
    ZKHTURB(KST:KPROF,1:KFLEV,3)=PKAPPAH(KST:KPROF,1:KFLEV)
  ENDIF
ENDIF
IF (LLCOMAD) THEN
  IF (KSLEV==0) THEN
    ! determine half level STDDISx
    ZSTDDISU(KST:KPROF,0)=PSTDDISU(KST:KPROF,1)
    ZSTDDISU(KST:KPROF,KFLEV)=PSTDDISU(KST:KPROF,KFLEV)
    ZSTDDISV(KST:KPROF,0)=PSTDDISV(KST:KPROF,1)
    ZSTDDISV(KST:KPROF,KFLEV)=PSTDDISV(KST:KPROF,KFLEV)
    ZSTDDISW(KST:KPROF,0)=PSTDDISW(KST:KPROF,1)
    ZSTDDISW(KST:KPROF,KFLEV)=PSTDDISW(KST:KPROF,KFLEV)
    DO JLEV=1,KFLEV-1
      DO JROF=KST,KPROF
        ZSTDDISU(JROF,JLEV)=0.5_JPRB*(PSTDDISU(JROF,JLEV)+PSTDDISU(JROF,JLEV+1))
        ZSTDDISV(JROF,JLEV)=0.5_JPRB*(PSTDDISV(JROF,JLEV)+PSTDDISV(JROF,JLEV+1))
        ZSTDDISW(JROF,JLEV)=0.5_JPRB*(PSTDDISW(JROF,JLEV)+PSTDDISW(JROF,JLEV+1))
      ENDDO
    ENDDO
  ELSEIF (KSLEV==1) THEN
    ! copy full level STDDISx
    ZSTDDISU(KST:KPROF,1:KFLEV)=PSTDDISU(KST:KPROF,1:KFLEV)
    ZSTDDISV(KST:KPROF,1:KFLEV)=PSTDDISV(KST:KPROF,1:KFLEV)
    ZSTDDISW(KST:KPROF,1:KFLEV)=PSTDDISW(KST:KPROF,1:KFLEV)
  ENDIF
ENDIF

IF (KSPLTHOI == 1) THEN
  ! In this case the ZKHTURB is set to static mode with maximum diffusion.
  ZKHTURB(KST:KPROF,KSLEV:KFLEV,KDIMK)=1._JPRB
ENDIF

IFLVM2=(KFLEV+KSLEV-1)-2

IF (KSLEV==1) ZVETA(0:KFLEV+KSLEV)=PVETAF(0:KFLEV+KSLEV)
IF (KSLEV==0) ZVETA(0:KFLEV+KSLEV)=PVETAH(0:KFLEV+KSLEV)
IDIF=YDSL%NASLB1*(1-KSLEV)

!     ------------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101 .OR. KWIS == 103 .OR. KWIS == 104 .OR. KWIS == 105 .OR. KWIS == 201 .OR. KWIS == 203) THEN
  DO JLEV=KSLEV,KFLEV+KSLEV-1
    ! * Calculation of linear weights, KL0.
    DO JROF=KST,KPROF
      IZLATV(JROF,JLEV)=INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-YDSL%NFRSTLOFF
      ILAV(JROF,JLEV)=IZLATV(JROF,JLEV)+NINT(SIGN(0.5_JPRB,PLATI(IZLATV(JROF,JLEV))-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+1))&
       & /(PLATI(ILAV(JROF,JLEV)+2)-PLATI(ILAV(JROF,JLEV)+1))  
    ENDDO
  ENDDO
ENDIF


IF (KWIS == 101) THEN
  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))
!CDIR NODEP
  DO JLEV=KSLEV,KFLEV+KSLEV-1
!CDIR NODEP
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF
      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)  )
      ILOIK(JROF,JLEV)   =INT(ZLO)
      PDLO(JROF,JLEV,0)=ZLO -REAL(INT(ZLO) ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+1)
      ILO1IK(JROF,JLEV)  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(INT(ZLO1),JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+2)
      ILO2IK(JROF,JLEV)  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(INT(ZLO2),JPRB)
      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+3)
      ILO3IK(JROF,JLEV)  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(INT(ZLO3),JPRB)
    ENDDO
  ENDDO
  DO JLEV=KSLEV,KFLEV+KSLEV-1
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF
      ILOIK(JROF,JLEV)=IADDR(ILAV(JROF,JLEV)  )+YDSL%NSLEXT(ILOIK(JROF,JLEV) ,ILAV(JROF,JLEV) )
      ILO1IK(JROF,JLEV)=IADDR(ILAV(JROF,JLEV)+1)+YDSL%NSLEXT(ILO1IK(JROF,JLEV),ILAV(JROF,JLEV)+1)
      ILO2IK(JROF,JLEV)=IADDR(ILAV(JROF,JLEV)+2)+YDSL%NSLEXT(ILO2IK(JROF,JLEV),ILAV(JROF,JLEV)+2)
      ILO3IK(JROF,JLEV)=IADDR(ILAV(JROF,JLEV)+3)+YDSL%NSLEXT(ILO3IK(JROF,JLEV),ILAV(JROF,JLEV)+3)
    ENDDO
  ENDDO

!CDIR NODEP
  DO JLEV=KSLEV,KFLEV+KSLEV-1
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF

      ILEV  =KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  
      KLEV(JROF,JLEV)=ILEV
      KL0(JROF,JLEV,0)=ILOIK(JROF,JLEV)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,1)=ILO1IK(JROF,JLEV)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,2)=ILO2IK(JROF,JLEV)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,3)=ILO3IK(JROF,JLEV)+YDSL%NASLB1*ILEV

    ENDDO
   ENDDO

  DO JLEV=KSLEV,KFLEV+KSLEV-1
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF
      ILEV=KLEV(JROF,JLEV)
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEV+1))/&
       & (ZVETA(ILEV+2)-ZVETA(ILEV+1))
    ENDDO
  ENDDO

    ! * Mask calculation for on-demand communications:
  IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
    DO JLEV=KSLEV,KFLEV+KSLEV-1
      DO JROF=KST,KPROF
        JJ=ILOIK (JROF,JLEV)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO1IK(JROF,JLEV)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO2IK(JROF,JLEV)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO3IK(JROF,JLEV)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
      ENDDO
    ENDDO
  ENDIF

ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              Optionally, Hermite cubic or cubic B-spline vertical interpolations weights are computed.

IF (KWIS == 103 .OR. KWIS == 104 .OR. KWIS == 105) THEN

IF(.NOT.LLCOMADH.AND..NOT.LLCOMADV)THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    ! * Calculation of linear weights, KL0, KLH0.
!CDIR NODEP
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF

      !IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-YDSL%NFRSTLOFF
      !ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)

      ! meridional interpolation: linear weights and input for cubic weights (LASCAW_CLA)
      ! general case 
      ZDA   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV))
      ZDB   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+1)
      ZDC   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+2)
      ZDD   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+3)
      ZZWH(JROF,1,JLEV)=(ZDA*ZDC)*ZDD*PIPI(ILAV(JROF,JLEV)+1,1)
      ZZWH(JROF,2,JLEV)=(ZDA*ZDB)*ZDD*PIPI(ILAV(JROF,JLEV)+1,2)
      ZZWH(JROF,3,JLEV)=(ZDA*ZDB)*ZDC*PIPI(ILAV(JROF,JLEV)+1,3)
    ENDDO
    IILA(KST:KPROF,JLEV)=ILAV(KST:KPROF,JLEV)
    PDLAMAD(KST:KPROF,JLEV)=PDLAT(KST:KPROF,JLEV)
    ZZWHMAD(KST:KPROF,1:3,JLEV)=ZZWH(KST:KPROF,1:3,JLEV)
  ENDDO

  DO JLEV=KSLEV,KFLEV+KSLEV-1
!CDIR NODEP
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF
      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)  )
      ILOIK(JROF,JLEV)   =INT(ZLO)
      PDLO(JROF,JLEV,0)=ZLO -REAL(INT(ZLO) ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+1)
      ILO1IK(JROF,JLEV)  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(INT(ZLO1),JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+2)
      ILO2IK(JROF,JLEV)  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(INT(ZLO2),JPRB)
      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+3)
      ILO3IK(JROF,JLEV)  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(INT(ZLO3),JPRB)
    ENDDO
  ENDDO
  DO JLEV=KSLEV,KFLEV+KSLEV-1
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF
      ILOIK(JROF,JLEV)=IADDR(ILAV(JROF,JLEV)  )+YDSL%NSLEXT(ILOIK(JROF,JLEV) ,ILAV(JROF,JLEV) )
      ILO1IK(JROF,JLEV)=IADDR(ILAV(JROF,JLEV)+1)+YDSL%NSLEXT(ILO1IK(JROF,JLEV),ILAV(JROF,JLEV)+1)
      ILO2IK(JROF,JLEV)=IADDR(ILAV(JROF,JLEV)+2)+YDSL%NSLEXT(ILO2IK(JROF,JLEV),ILAV(JROF,JLEV)+2)
      ILO3IK(JROF,JLEV)=IADDR(ILAV(JROF,JLEV)+3)+YDSL%NSLEXT(ILO3IK(JROF,JLEV),ILAV(JROF,JLEV)+3)
    ENDDO
  ENDDO

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    PDLOMAD(KST:KPROF,JLEV,0)=PDLO(KST:KPROF,JLEV,0)
    PDLOMAD(KST:KPROF,JLEV,1)=PDLO(KST:KPROF,JLEV,1)
    PDLOMAD(KST:KPROF,JLEV,2)=PDLO(KST:KPROF,JLEV,2)
    PDLOMAD(KST:KPROF,JLEV,3)=PDLO(KST:KPROF,JLEV,3)
  ENDDO

  DO JLEV=KSLEV,KFLEV+KSLEV-1
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF
      ! vertical interpolation: linear weights
      ! the cubic weight computation are done in 
      ! LASCAW_VINTW (including terms for grid irregularity)
      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  
      KLEV(JROF,JLEV)=ILEVV
      ! general case
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  
      PDVERMAD(JROF,JLEV)=PDVER(JROF,JLEV)
    ENDDO
  ENDDO

!CDIR NODEP
  DO JLEV=KSLEV,KFLEV+KSLEV-1
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF
      KL0(JROF,JLEV,0)=ILOIK(JROF,JLEV)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,1)=ILO1IK(JROF,JLEV)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=ILO2IK(JROF,JLEV)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,3)=ILO3IK(JROF,JLEV)+YDSL%NASLB1*KLEV(JROF,JLEV)

      KLH0(JROF,JLEV,0)=ILOIK(JROF,JLEV)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,1)=ILO1IK(JROF,JLEV)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,2)=ILO2IK(JROF,JLEV)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,3)=ILO3IK(JROF,JLEV)+YDSL%NASLB1*ILEV

    ENDDO
  ENDDO

    ! * Mask calculation for on-demand communications:
  IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
    DO JLEV=KSLEV,KFLEV+KSLEV-1
      DO JROF=KST,KPROF
        JJ=ILOIK (JROF,JLEV)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO1IK(JROF,JLEV)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO2IK(JROF,JLEV)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO3IK(JROF,JLEV)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
      ENDDO
    ENDDO
  ENDIF

ELSE

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0, KLH0.
!CDIR NODEP
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF

      ! meridional interpolation: linear weights and input for cubic weights (LASCAW_CLA)
      ! general case 
      ZDA   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV))
      ZDB   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+1)
      ZDC   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+2)
      ZDD   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+3)
      IILA(JROF,JLEV)=ILAV(JROF,JLEV)
      ZZWH(JROF,1,JLEV)=(ZDA*ZDC)*ZDD*PIPI(ILAV(JROF,JLEV)+1,1)
      ZZWH(JROF,2,JLEV)=(ZDA*ZDB)*ZDD*PIPI(ILAV(JROF,JLEV)+1,2)
      ZZWH(JROF,3,JLEV)=(ZDA*ZDB)*ZDC*PIPI(ILAV(JROF,JLEV)+1,3)

      ! COMAD meridional interpolation 
      IF (LLCOMADH) THEN
        PDLAMAD(JROF,JLEV)=PDLAT(JROF,JLEV)*ZSTDDISV(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISV(JROF,JLEV))
        ZDA = (ZDA-ZDB)/ZSTDDISV(JROF,JLEV)
        ZDD = (ZDD-ZDC)/ZSTDDISV(JROF,JLEV)
        ZDB = ZDB +0.5_JPRB*(PLATI(ILAV(JROF,JLEV)+2)-PLATI(ILAV(JROF,JLEV)+1)) *&
         & (1._JPRB-ZSTDDISV(JROF,JLEV)) /ZSTDDISV(JROF,JLEV)
        ZDC = ZDC -0.5_JPRB*(PLATI(ILAV(JROF,JLEV)+2)-PLATI(ILAV(JROF,JLEV)+1)) *&
         & (1._JPRB-ZSTDDISV(JROF,JLEV)) /ZSTDDISV(JROF,JLEV)
        ZDA = ZDA + ZDB
        ZDD = ZDD + ZDC

        IILA(JROF,JLEV)=ILAV(JROF,JLEV)
        ZZWHMAD(JROF,1,JLEV)=(ZDA*ZDC)*ZDD*PIPI(ILAV(JROF,JLEV)+1,1)&
         & *ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)
        ZZWHMAD(JROF,2,JLEV)=(ZDA*ZDB)*ZDD*PIPI(ILAV(JROF,JLEV)+1,2)&
         & *ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)
        ZZWHMAD(JROF,3,JLEV)=(ZDA*ZDB)*ZDC*PIPI(ILAV(JROF,JLEV)+1,3)&
         & *ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)
      ELSE
        PDLAMAD(JROF,JLEV)=PDLAT(JROF,JLEV)
        ZZWHMAD(JROF,1,JLEV)=ZZWH(JROF,1,JLEV)
        ZZWHMAD(JROF,2,JLEV)=ZZWH(JROF,2,JLEV)
        ZZWHMAD(JROF,3,JLEV)=ZZWH(JROF,3,JLEV)
      ENDIF

      ! zonal interpolation: linear weights for 4 lat. cicles
      ! as the grid is regular in the zonal direction,
      ! the cubic weight computation does not need 
      ! other input than linear weights (LASCAW_CLO)
      ! general case
      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)  )
      ILO(JROF)   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO(JROF) ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+1)
      ILO1(JROF)  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1(JROF),JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+2)
      ILO2(JROF)  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2(JROF),JPRB)
      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+3)
      ILO3(JROF)  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3(JROF),JPRB)

      ! COMAD zonal interpolation 
      IF (LLCOMADH) THEN
        PDLOMAD(JROF,JLEV,0)=PDLO(JROF,JLEV,0)*ZSTDDISU(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISU(JROF,JLEV))
        PDLOMAD(JROF,JLEV,1)=PDLO(JROF,JLEV,1)*ZSTDDISU(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISU(JROF,JLEV))
        PDLOMAD(JROF,JLEV,2)=PDLO(JROF,JLEV,2)*ZSTDDISU(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISU(JROF,JLEV))
        PDLOMAD(JROF,JLEV,3)=PDLO(JROF,JLEV,3)*ZSTDDISU(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISU(JROF,JLEV))
      ELSE
        PDLOMAD(JROF,JLEV,0)=PDLO(JROF,JLEV,0)
        PDLOMAD(JROF,JLEV,1)=PDLO(JROF,JLEV,1)
        PDLOMAD(JROF,JLEV,2)=PDLO(JROF,JLEV,2)
        PDLOMAD(JROF,JLEV,3)=PDLO(JROF,JLEV,3)
      ENDIF

      ! vertical interpolation: linear weights
      ! the cubic weight computation are done in 
      ! LASCAW_VINTW (including terms for grid irregularity)
      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  
      KLEV(JROF,JLEV)=ILEVV
      ! general case
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  
      ! COMAD vertical interpolation 
      IF (LLCOMADV) THEN
        PDVERMAD(JROF,JLEV)=PDVER(JROF,JLEV)*ZSTDDISW(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISW(JROF,JLEV))
      ELSE
        PDVERMAD(JROF,JLEV)=PDVER(JROF,JLEV)
      ENDIF

      ILO(JROF)=IADDR(ILAV(JROF,JLEV)  )+YDSL%NSLEXT(ILO(JROF) ,ILAV(JROF,JLEV)  )
      ILO1(JROF)=IADDR(ILAV(JROF,JLEV)+1)+YDSL%NSLEXT(ILO1(JROF),ILAV(JROF,JLEV)+1)
      ILO2(JROF)=IADDR(ILAV(JROF,JLEV)+2)+YDSL%NSLEXT(ILO2(JROF),ILAV(JROF,JLEV)+2)
      ILO3(JROF)=IADDR(ILAV(JROF,JLEV)+3)+YDSL%NSLEXT(ILO3(JROF),ILAV(JROF,JLEV)+3)

      KL0(JROF,JLEV,0)=ILO(JROF)+YDSL%NASLB1*ILEVV
      KL0(JROF,JLEV,1)=ILO1(JROF)+YDSL%NASLB1*ILEVV
      KL0(JROF,JLEV,2)=ILO2(JROF)+YDSL%NASLB1*ILEVV
      KL0(JROF,JLEV,3)=ILO3(JROF)+YDSL%NASLB1*ILEVV

      KLH0(JROF,JLEV,0)=ILO(JROF)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,1)=ILO1(JROF)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,2)=ILO2(JROF)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,3)=ILO3(JROF)+YDSL%NASLB1*ILEV

    ENDDO
  ENDDO

    ! * Mask calculation for on-demand communications:
  IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
    DO JLEV=KSLEV,KFLEV+KSLEV-1
      DO JROF=KST,KPROF
        JJ=ILO (JROF)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO1(JROF)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO2(JROF)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
        JJ=ILO3(JROF)-IDIF
        YDSL%MASK_SL2(JJ:JJ+3)=1
      ENDDO
    ENDDO
  ENDIF

ENDIF



  IF (LLSLHD.AND.LSLHDHEAT) THEN
    ! Computes the weights for heat fields affected by SLHD
    !  all the rest is recomputed once again bellow.
    LLT_SLHD(4)=.FALSE.

    ! * Calculation of PCLA and PCLASLD:
    CALL LASCAW_CLA(YDDYN,YDSL,KFLEV,KSLEV,KFLEV+KSLEV-1,&
     & KPROMB,KST,KPROF,LLT_SLHD,&
     & IILA,ZZWH,ZZWHMAD,PDLAT,PDLAMAD,ZKAPPAT,ZKHTURB(:,:,1),&
     & ZSLD1_,ZSLD2_,ZSLD3_,PSLDW,P3DTW,&
     & PCLA(:,:,:,1),PCLAMAD(:,:,:,1),PCLASLT(:,:,:))

    ! * Calculation of PCLO and PCLOSLD:
    CALL LASCAW_CLO(YDDYN,KFLEV,KSLEV,KFLEV+KSLEV-1,&
     & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,1),PDLOMAD(:,:,1),&
     & ZKAPPAT,ZKHTURB(:,:,1),&
     & PCLO(:,:,:,1:1,1),PCLOMAD(:,:,:,1:1,1),PCLOSLT(:,:,:,1:1))
    CALL LASCAW_CLO(YDDYN,KFLEV,KSLEV,KFLEV+KSLEV-1,&
     & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,2),PDLOMAD(:,:,2),&
     & ZKAPPAT,ZKHTURB(:,:,1),&
     & PCLO(:,:,:,2:2,1),PCLOMAD(:,:,:,2:2,1),PCLOSLT(:,:,:,2:2))

  ENDIF

  ! Loop over all horiz. weights for 3Dturb (computing in addition
  !                         two sets with and without SLHD)
  DO JJ=1,KDIMK
    IF ((KSPLTHOI == 1).AND.(JJ == KDIMK)) THEN
      ! Bit specific case computing diffusive weights for physical tendencies.
      ! In this case SLHD weights are of no use.

      ! * Calculation of PCLA and PCLASLD:
      CALL LASCAW_CLA(YDDYN,YDSL,KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,&
       & IILA,ZZWH,ZZWHMAD,PDLAT,PDLAMAD,ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),&
       & ZSLD1_,ZSLD2_,ZSLD3_,PSLDW,P3DTW,&
       & ZCLA(:,:,:),PCLAMAD(:,:,:,JJ),PCLA(:,:,:,JJ))

      ! * Calculation of PCLO and PCLOSLD:
      CALL LASCAW_CLO(YDDYN,KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,PDLO(:,:,1),PDLOMAD(:,:,1),&
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),&
       & ZCLO(:,:,:,1),PCLOMAD(:,:,:,1:1,JJ),PCLO(:,:,:,1:1,JJ))
      CALL LASCAW_CLO(YDDYN,KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,PDLO(:,:,2),PDLOMAD(:,:,2),&
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),&
       & ZCLO(:,:,:,2),PCLOMAD(:,:,:,2:2,JJ),PCLO(:,:,:,2:2,JJ))

    ELSE

      IF (JJ == 1) THEN
        LLT_SLHD(4)=.FALSE.
      ELSE
        LLT_SLHD(4)=LL3DTURB
      ENDIF

      ! * Calculation of PCLA, PCLAMAD and PCLASLD:
      CALL LASCAW_CLA(YDDYN,YDSL,KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,&
       & IILA,ZZWH,ZZWHMAD,PDLAT,PDLAMAD,ZKAPPA,ZKHTURB(:,:,JJ),&
       & ZSLD1_,ZSLD2_,ZSLD3_,PSLDW,P3DTW,&
       & PCLA(:,:,:,JJ),PCLAMAD(:,:,:,JJ),PCLASLD(:,:,:,JJ))

      ! * Calculation of PCLO and PCLOSLD for central lat 1 and 2
      ! (linear int. only for lat 0 and 3)
      CALL LASCAW_CLO(YDDYN,KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,1),PDLOMAD(:,:,1),&
       & ZKAPPA,ZKHTURB(:,:,JJ),&
       & PCLO(:,:,:,1:1,JJ),PCLOMAD(:,:,:,1:1,JJ),PCLOSLD(:,:,:,1:1,JJ))
      CALL LASCAW_CLO(YDDYN,KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,2),PDLOMAD(:,:,2),&
       & ZKAPPA,ZKHTURB(:,:,JJ),&
       & PCLO(:,:,:,2:2,JJ),PCLOMAD(:,:,:,2:2,JJ),PCLOSLD(:,:,:,2:2,JJ))

    ENDIF

  ENDDO

  ! * Calculation of PVINTW and PVINTWSLD:
  CALL LASCAW_VINTW(YDDYN,KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KFLEV,KSLEV,KST,KPROF,LLCOMADV,LLT_SLHD,KLEV,&
   & PLEV,PDVER,PDVERMAD,ZSTDDISW,ZKAPPA,ZKAPPAT,ZVETA,PVCUICO,PVSLD,PVSLDW,&
   & PVINTW,PVINTWMAD,PVINTWSLD,PVINTWSLT)

  IF (KWIS == 104) THEN
    IF (KSLEV == 0) THEN
      CALL ABOR1(' LASCAW: KWIS=104 works for KSLEV=1 only')
    ENDIF
    DO JLEV=1,KFLEV
      ! * Calculation of PHVW:
      DO JROF=KST,KPROF
        ZDVER=PDVER(JROF,JLEV)
        PHVW(JROF,JLEV,1)=FHLO1(ZDVER)
        PHVW(JROF,JLEV,2)=FHLO2(ZDVER)
        PHVW(JROF,JLEV,3)=FHLO3(ZDVER)
        PHVW(JROF,JLEV,4)=FHLO4(ZDVER)
      ENDDO
      ! * Calculation of PVDERW (this piece of code is coded for KSLEV=1 only):
      DO JROF=KST,KPROF
        ILEVV=KLEV(JROF,JLEV)
        ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
        ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
        ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
        IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
          PVDERW(JROF,JLEV,1,1)=0.5_JPRB*ZNUM/ZDEN1
          PVDERW(JROF,JLEV,2,1)=0.5_JPRB*ZNUM/ZDEN1
          PVDERW(JROF,JLEV,1,2)=0.5_JPRB*ZNUM/ZDEN2
          PVDERW(JROF,JLEV,2,2)=0.5_JPRB*ZNUM/ZDEN2
        ELSEIF (ILEVV == 0) THEN
          PVDERW(JROF,JLEV,1,1)=0.0_JPRB
          PVDERW(JROF,JLEV,2,1)=ZNUM/ZDEN1
          PVDERW(JROF,JLEV,1,2)=0.5_JPRB*ZNUM/ZDEN2
          PVDERW(JROF,JLEV,2,2)=0.5_JPRB*ZNUM/ZDEN2
        ELSEIF (ILEVV == KFLEV-2) THEN
          PVDERW(JROF,JLEV,1,1)=0.5_JPRB*ZNUM/ZDEN1
          PVDERW(JROF,JLEV,2,1)=0.5_JPRB*ZNUM/ZDEN1
          PVDERW(JROF,JLEV,1,2)=ZNUM/ZDEN2
          PVDERW(JROF,JLEV,2,2)=0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  IF (KWIS == 105) THEN
    ! * Calculation of PVINTWS (weights for cubic spline interpolation).
    DO JLEV=KSLEV,KFLEV+KSLEV-1
      DO JROF=KST,KPROF
        ILEVV=KLEV(JROF,JLEV)
        ZD2=PLEV(JROF,JLEV)-PVETAF(ILEVV+1)
        PVINTWS(JROF,JLEV,1)=RFVV(4,ILEVV  ,1)+ZD2*( RFVV(4,ILEVV  ,2) +&
         & ZD2*(RFVV(4,ILEVV   ,3) + ZD2*RFVV(4,ILEVV  ,4) ) )  
        PVINTWS(JROF,JLEV,2)=RFVV(3,ILEVV+1,1)+ZD2*( RFVV(3,ILEVV+1,2) +&
         & ZD2*( RFVV(3,ILEVV+1,3) + ZD2*RFVV(3,ILEVV+1,4) ) )  
        PVINTWS(JROF,JLEV,3)=RFVV(2,ILEVV+2,1)+ZD2*( RFVV(2,ILEVV+2,2) +&
         & ZD2*( RFVV(2,ILEVV+2,3) + ZD2*RFVV(2,ILEVV+2,4) ) )  
        PVINTWS(JROF,JLEV,4)=RFVV(1,ILEVV+3,1)+ZD2*( RFVV(1,ILEVV+3,2) +&
         & ZD2*( RFVV(1,ILEVV+3,3) + ZD2*RFVV(1,ILEVV+3,4) ) )  
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ----------------------------------------------------------------

!*       2.    2D MODEL AND CASES IN THE 3D MODEL WHERE ONLY
!              2D INTERPOLATIONS ARE NEEDED.
!              ---------------------------------------------

!        2.01  Coordinates and weights for bilinear interpolations.

IF (KWIS == 201) THEN

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0.
!CDIR NODEP
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF


      !IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-YDSL%NFRSTLOFF
      !ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+1)
      ILO1(JROF)  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1(JROF),JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+2)
      ILO2(JROF)  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2(JROF),JPRB)

      KL0(JROF,JLEV,1)=IADDR(ILAV(JROF,JLEV)+1)+YDSL%NSLEXT(ILO1(JROF),ILAV(JROF,JLEV)+1)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,2)=IADDR(ILAV(JROF,JLEV)+2)+YDSL%NSLEXT(ILO2(JROF),ILAV(JROF,JLEV)+2)+YDSL%NASLB1*ILEV

    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
      DO JROF=KST,KPROF
        YDSL%MASK_SL2(KL0(JROF,JLEV,1):KL0(JROF,JLEV,1)+3)=1
        YDSL%MASK_SL2(KL0(JROF,JLEV,2):KL0(JROF,JLEV,2)+3)=1
      ENDDO
    ENDIF

  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0.
!CDIR NODEP
!DIR$ PREFERVECTOR
    DO JROF=KST,KPROF

      ! meridional interpolation: linear weights and input for cubic weights (LASCAW_CLA)
      ! general case 
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+1))&
       & /(PLATI(ILAV(JROF,JLEV)+2)-PLATI(ILAV(JROF,JLEV)+1))  
      ZDA   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV))
      ZDB   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+1)
      ZDC   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+2)
      ZDD   =PLAT(JROF,JLEV)-PLATI(ILAV(JROF,JLEV)+3)

      IILA(JROF,JLEV)=ILAV(JROF,JLEV)
      ZZWH(JROF,1,JLEV)=(ZDA*ZDC)*ZDD*PIPI(ILAV(JROF,JLEV)+1,1)
      ZZWH(JROF,2,JLEV)=(ZDA*ZDB)*ZDD*PIPI(ILAV(JROF,JLEV)+1,2)
      ZZWH(JROF,3,JLEV)=(ZDA*ZDB)*ZDC*PIPI(ILAV(JROF,JLEV)+1,3)

      ! COMAD meridional interpolation 
      IF (LLCOMADH) THEN
        PDLAMAD(JROF,JLEV)=PDLAT(JROF,JLEV)*ZSTDDISV(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISV(JROF,JLEV))
        ZDA = (ZDA-ZDB)/ZSTDDISV(JROF,JLEV)
        ZDD = (ZDD-ZDC)/ZSTDDISV(JROF,JLEV)
        ZDB = ZDB +0.5_JPRB*(PLATI(ILAV(JROF,JLEV)+2)-PLATI(ILAV(JROF,JLEV)+1)) *&
         & (1._JPRB-ZSTDDISV(JROF,JLEV)) /ZSTDDISV(JROF,JLEV)
        ZDC = ZDC -0.5_JPRB*(PLATI(ILAV(JROF,JLEV)+2)-PLATI(ILAV(JROF,JLEV)+1)) *&
         & (1._JPRB-ZSTDDISV(JROF,JLEV)) /ZSTDDISV(JROF,JLEV)
        ZDA = ZDA + ZDB
        ZDD = ZDD + ZDC

        IILA(JROF,JLEV)=ILAV(JROF,JLEV)
        ZZWHMAD(JROF,1,JLEV)=(ZDA*ZDC)*ZDD*PIPI(ILAV(JROF,JLEV)+1,1)&
         & *ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)
        ZZWHMAD(JROF,2,JLEV)=(ZDA*ZDB)*ZDD*PIPI(ILAV(JROF,JLEV)+1,2)&
         & *ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)
        ZZWHMAD(JROF,3,JLEV)=(ZDA*ZDB)*ZDC*PIPI(ILAV(JROF,JLEV)+1,3)&
         & *ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)*ZSTDDISV(JROF,JLEV)
      ELSE
        PDLAMAD(JROF,JLEV)=PDLAT(JROF,JLEV)
        ZZWHMAD(JROF,1,JLEV)=ZZWH(JROF,1,JLEV)
        ZZWHMAD(JROF,2,JLEV)=ZZWH(JROF,2,JLEV)
        ZZWHMAD(JROF,3,JLEV)=ZZWH(JROF,3,JLEV)
      ENDIF

      ! zonal interpolation: linear weights for 4 lat. cicles
      ! as the grid is regular in the zonal direction,
      ! the cubic weight computation does not need 
      ! other input than linear weights (LASCAW_CLO)
      ! general case
      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)  )
      ILO(JROF)   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO(JROF) ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+1)
      ILO1(JROF)  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1(JROF),JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+2)
      ILO2(JROF)  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2(JROF),JPRB)
      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILAV(JROF,JLEV)+3)
      ILO3(JROF)  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3(JROF),JPRB)

      ! COMAD zonal interpolation 
      IF (LLCOMADH) THEN
        PDLOMAD(JROF,JLEV,0)=PDLO(JROF,JLEV,0)*ZSTDDISU(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISU(JROF,JLEV))
        PDLOMAD(JROF,JLEV,1)=PDLO(JROF,JLEV,1)*ZSTDDISU(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISU(JROF,JLEV))
        PDLOMAD(JROF,JLEV,2)=PDLO(JROF,JLEV,2)*ZSTDDISU(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISU(JROF,JLEV))
        PDLOMAD(JROF,JLEV,3)=PDLO(JROF,JLEV,3)*ZSTDDISU(JROF,JLEV) + 0.5_JPRB * (1._JPRB-ZSTDDISU(JROF,JLEV))
      ELSE
        PDLOMAD(JROF,JLEV,0)= PDLO(JROF,JLEV,0)
        PDLOMAD(JROF,JLEV,1)= PDLO(JROF,JLEV,1)
        PDLOMAD(JROF,JLEV,2)= PDLO(JROF,JLEV,2)
        PDLOMAD(JROF,JLEV,3)= PDLO(JROF,JLEV,3)
      ENDIF

      ILO(JROF)=IADDR(ILAV(JROF,JLEV)  )+YDSL%NSLEXT(ILO(JROF) ,ILAV(JROF,JLEV)  )
      ILO1(JROF)=IADDR(ILAV(JROF,JLEV)+1)+YDSL%NSLEXT(ILO1(JROF),ILAV(JROF,JLEV)+1)
      ILO2(JROF)=IADDR(ILAV(JROF,JLEV)+2)+YDSL%NSLEXT(ILO2(JROF),ILAV(JROF,JLEV)+2)
      ILO3(JROF)=IADDR(ILAV(JROF,JLEV)+3)+YDSL%NSLEXT(ILO3(JROF),ILAV(JROF,JLEV)+3)

      KL0(JROF,JLEV,0)=ILO(JROF)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,1)=ILO1(JROF)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,2)=ILO2(JROF)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,3)=ILO3(JROF)+YDSL%NASLB1*ILEV

    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
      DO JROF=KST,KPROF
        YDSL%MASK_SL2(KL0(JROF,JLEV,0):KL0(JROF,JLEV,0)+3)=1
        YDSL%MASK_SL2(KL0(JROF,JLEV,1):KL0(JROF,JLEV,1)+3)=1
        YDSL%MASK_SL2(KL0(JROF,JLEV,2):KL0(JROF,JLEV,2)+3)=1
        YDSL%MASK_SL2(KL0(JROF,JLEV,3):KL0(JROF,JLEV,3)+3)=1
      ENDDO
    ENDIF

  ENDDO

  ! * Calculation of PCLA and PCLASLD:
  CALL LASCAW_CLA(YDDYN,YDSL,KFLEV,KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KST,KPROF,LLT_SLHD,&
   & IILA,ZZWH,ZZWHMAD,PDLAT,PDLAMAD,ZKAPPA,ZKHTURB(:,:,1),&
   & ZSLD1_,ZSLD2_,ZSLD3_,PSLDW,P3DTW,&
   & PCLA(:,:,:,1),PCLAMAD(:,:,:,1),PCLASLD(:,:,:,1))

  ! * Calculation of PCLO and PCLOSLD:
  CALL LASCAW_CLO(YDDYN,KFLEV,KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,1),PDLOMAD(:,:,1),&
   & ZKAPPA,ZKHTURB(:,:,1),&
   & PCLO(:,:,:,1:1,1),PCLOMAD(:,:,:,1:1,1),PCLOSLD(:,:,:,1:1,1))
  CALL LASCAW_CLO(YDDYN,KFLEV,KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,2),PDLOMAD(:,:,2),&
   & ZKAPPA,ZKHTURB(:,:,1),&
   & PCLO(:,:,:,2:2,1),PCLOMAD(:,:,:,2:2,1),PCLOSLD(:,:,:,2:2,1))

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LASCAW',1,ZHOOK_HANDLE)
END SUBROUTINE LASCAW
