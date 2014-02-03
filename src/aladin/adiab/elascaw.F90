!option! -O extendreorder
SUBROUTINE ELASCAW(&
 ! --- INPUT -------------------------------------------------
 & YDSL,KPROMB,KDIMK,KST,KPROF,KSLEV,KFLEV,KGLN,KGLX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KFLDN,KFLDX,KSTABUF,KWIS,KHOR,KHVI,&
 & LDSLHD,LDSLHDQUAD,LDSLHD_OLD,LD3DTURB,KSPLTHOI,&
 & PLON,PLAT,PLEV,&
 & PVETAF,PVETAH,KVAUT,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,&
 & PKAPPA,PKAPPAM,PKAPPAH,KLATGPP,KLONGPP,&
 ! --- OUTPUT ------------------------------------------------
 & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,&
 & KL0,KLH0,KLEV,&
 & PDVER,PVINTW,PVINTWSLD,PVINTWS,&
 & PVDERW,PHVW,KDEP)  

!**** *ELASCAW  -  semi-Lagrangian scheme:
!                 Storage of Coordinates And Weights.
!                 ALADIN version

!     Purpose.
!     --------
!       Determines the interpolation grid:
!       - computation of the coordinates of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - computation of weights.
!       Storage of coordinates and weights.
!       This routine can be used for both layer and interlayer data
!       for parts 1.01, 1.02, 1.03, 2.01, 2.02.
!       Part 1.04 is currently valid for layer data only.

!**   Interface.
!     ----------
!        *CALL* *ELASCAW( ... )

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
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KDLUN   - the right edge of C+I zone of LAM area
!          KDLUX   - the left  edge of C+I zone of LAM area
!          KDGUN   - the bottom edge of C+I zone of LAM area
!          KDGUX   - the upper  edge of C+I zone of LAM area
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMB arrays.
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
!          KSPLTHOI- controls additional weights precomputation
!          PLON    - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUNG;NDLON>)
!          PLAT    - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSAG;NDGENG>)
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          KVAUT   - Help table for vertical box search: gives the number
!                    of the layer or interlayer immediately above eta.
!          PVCUICO - Denominators of the vertical cubic interpolation coefficients
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          KRLEVX  - Dimension of KVAUT
!          PVRLEVX - REAL(KRLEVX).
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
!          PKAPPAM - horizontal exchange coefficient for momentum in 3D turb. 
!          PKAPPAH - horizontal exchange coefficient for heat in 3D turb.
!                    (Both are valid at t+dt for the final point F.)
!          KLATGPP - Global row number
!          KLONGPP - Global column number

!        OUTPUT:
!          PDLAT     - distance for horizontal linear interpolations in latitude
!          PCLA      - weights for horizontal cubic interpolations in latitude
!          PCLASLD   - weights for horizontal cubic interpolations in latitude, SLHD case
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
!          PVINTWS   - Vertical spline interpolation weights.
!          PVDERW    - weights to compute vertical derivatives necessary for
!                      Hermite cubic vertical interpolation.
!          PHVW      - Hermite vertical cubic interpolation weights.
!          KDEP      - indication of the interpolation stencil latitudial
!                      dependences (used for LVECADIN=.T. option in adjoint)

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
!        M. JANOUSEK, after the subroutine LASCAW written by K. YESSAD
!        METEO-FRANCE, CNRM/GMAP/EXT
!        Original : MARCH 1994.

!     Modifications.
!     --------------
!        Modified 01-03-16 by M. Janousek: adaptation to on-demand s-L comm.
!        Modified 02-03-21 by A. Bogatchev:pruning kwis=204,205, clean variables
!                          kvautn, ilevm1, ilevp1, following LASCAW
!        Modified 02-03-21 by K. YESSAD: adapt to LASCAW (including pruning)
!        01-09-05 : C. Fischer - debug mask computation for on-demand SL/screening
!        R. El Khatib : 01-12-06 Cleaning sm variables
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!         => adapt to use this routine for both interlayer and layer data.
!        Modified 04-2003 : O.Spaniel phasing CY26
!        Modified 19-09-2003 : A. Bogatchev phasing to CY26_r4
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 04-10-07 : A.Trojakova phasing CY29
!        Modified 04-10-17 : A.Bogatchev  bug-fix
!        Modified 09-11-2004 F. Vana : - vertical distances for 4p-spline,
!                                      - optimalization for NEC
!        Modified 28-07-2006 R. El Khatib + NEC support team : optimization
!        for vector platforms (translation of VPP list_copy directives)
!        F.Vana   08-Jan-2007 KDEP for vectorized SL adjoint
!        Modified 28-Aug-2007 F. Vana : removing distances for 4p-splines
!        07-Nov-2007 J. Masek   New weights for SLHD interpolators.
!        Modified 02-Jun-2008 A. Bogatchev - use YOMLASCAW et c.
!        F. Vana  23-Jul-2008 support for vectorization
!        K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!        K. Yessad (Feb 2009): split loops, rewrite in a shorter way.
!        R. El Khatib 07-08-2009 Optimisation directive for NEC
!        F. Vana  23-Feb-2011: Horizontal turbulence + diff of phys. tend.
!        G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!        Y. Seity  20-Jan-2012: activation of SLHD in Preditor in case LPC_CHEAP
!        M. Hortal (Oct 2013): Avoid clipping to C+I trajectories arriving
!           to ponts in E
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMCT0   , ONLY : NPROC    ,LPC_CHEAP
USE YOMDIM   , ONLY : NDLON
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMDYNA  , ONLY : LSLHD    ,LSLHDQUAD
USE YOMMP    , ONLY : NFRSTLOFF        ,MYPROC
USE YOMCVER  , ONLY : RFAA     ,RFBB     ,RFCC     ,RFDD
USE YOMLUN   , ONLY : NULOUT
USE YOMLASCAW, ONLY : KPDUP
USE YOMPLDSW , ONLY : LOPT_SCALAR
USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMK
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
LOGICAL           ,INTENT(IN)    :: LDSLHD_OLD
LOGICAL           ,INTENT(IN)    :: LD3DTURB
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPLTHOI
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPAM(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPAH(KPROMB,KFLEV)
INTEGER(KIND=JPIM),INTENT(IN)    :: KLATGPP(KPROMB),KLONGPP(KPROMB)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMB,KSLEV:KFLEV+KSLEV-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMB,KSLEV:KFLEV+KSLEV-1,3,KDIMK) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLASLD(KPROMB,KSLEV:KFLEV+KSLEV-1,3,KDIMK)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KPROMB,KSLEV:KFLEV+KSLEV-1,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO(KPROMB,KSLEV:KFLEV+KSLEV-1,3,2,KDIMK)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLOSLD(KPROMB,KSLEV:KFLEV+KSLEV-1,3,2,KDIMK)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KPROMB,KSLEV:KFLEV+KSLEV-1,0:3)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMB,KSLEV:KFLEV+KSLEV-1,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMB,KSLEV:KFLEV+KSLEV-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(KPROMB,KSLEV:KFLEV+KSLEV-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMB,KSLEV:KFLEV+KSLEV-1,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWSLD(KPROMB,KSLEV:KFLEV+KSLEV-1,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWS(KPROMB,KSLEV:KFLEV+KSLEV-1,1:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVDERW(KPROMB,KSLEV:KFLEV+KSLEV-1,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHVW(KPROMB,KSLEV:KFLEV+KSLEV-1,4*KHVI) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDEP(KPROMB,KSLEV:KFLEV)

!     ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IDIF, IDLUN1, IDLUX1, IFLVM2, ILA, ILA1, ILA2, ILA3,&
 & ILAG, ILEV, ILEVV, ILO, JLAT, JLEV, JROF, JJ, IJ_, J_

REAL(KIND=JPRB) :: PD, ZD2, ZDEN1, ZDEN2, ZDVER, ZFAC, ZNUM

REAL(KIND=JPRB) :: ZVETA(0:KFLEV+KSLEV)
REAL(KIND=JPRB) :: ZKAPPA(KPROMB,0:KFLEV)
REAL(KIND=JPRB) :: ZKHTURB(KPROMB,0:KFLEV,KDIMK)

LOGICAL :: LLT_SLHD(4),LLT_PHYS(4),LLSLHD,LLSLHDQUAD,LLSLHD_OLD,LL3DTURB

REAL(KIND=JPRB) :: ZCLA(KPROMB,KSLEV:KFLEV+KSLEV-1,3) 
REAL(KIND=JPRB) :: ZCLO(KPROMB,KSLEV:KFLEV+KSLEV-1,3,2)

! Duplicata of some dummy or local arrays for optimisation on NEC platform.
INTEGER(KIND=JPIM) :: IADDR_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZVETAF_(KPDUP,0:KFLEV+1)
REAL(KIND=JPRB) :: ZVETAH_(KPDUP,0:KFLEV)
REAL(KIND=JPRB) :: ZVCUICO_(KPDUP,4,0:KFLEV-KSLEV)
REAL(KIND=JPRB) :: ZVSLD_(KPDUP,3,0:KFLEV-KSLEV)
REAL(KIND=JPRB) :: ZVSLDW_(KPDUP,3,3,0:KFLEV-KSLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------

REAL(KIND=JPRB) :: FHLO1, FHLO2, FHLO3, FHLO4

! functions
! auxiliary functions for Hermite cubic interpolation
FHLO1(PD)= (1.0_JPRB-PD)*(1.0_JPRB-PD)*(1.0_JPRB+2.0_JPRB*PD)
FHLO2(PD)= PD*PD*(3._JPRB-2.0_JPRB*PD)
FHLO3(PD)= PD*(1.0_JPRB-PD)*(1.0_JPRB-PD)
FHLO4(PD)=-PD*PD*(1.0_JPRB-PD)

!     ----------------------------------------------------------------

#include "abor1.intfb.h"
#include "lascaw_clo.intfb.h"
#include "lascaw_vintw.intfb.h"

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAW',0,ZHOOK_HANDLE)

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! cases relevant for SLHD scheme (switches LSLHD, LSLHDQUAD are
! deactivated during computation of medium points in LAPINEA)
LLSLHD=LDSLHD.AND.(KWIS==103.OR.KWIS==104.OR.KWIS==105.OR.KWIS==203)
LLSLHDQUAD=LDSLHDQUAD.AND.(KWIS==103.OR.KWIS==104.OR.KWIS==105.OR.KWIS==203)
LL3DTURB=LD3DTURB.AND.(KWIS==103.OR.KWIS==104.OR.KWIS==105)

! iterative schemes with lpc_cheap=false: SLHD is active only in the last iteration
IF (NSITER > 0 .AND. .NOT.LPC_CHEAP) THEN
  LLSLHD    =LLSLHD    .AND.(NCURRENT_ITER==NSITER)
  LLSLHDQUAD=LLSLHDQUAD.AND.(NCURRENT_ITER==NSITER)
ENDIF

! switch for old SLHD scheme
LLSLHD_OLD=LLSLHD.AND.LDSLHD_OLD

LLT_SLHD(1)=LLSLHD
LLT_SLHD(2)=LLSLHDQUAD
LLT_SLHD(3)=LLSLHD_OLD
LLT_SLHD(4)=.FALSE.

! switches for interpolation of physics 
! It holds the same value for every iteration step (in ICI scheme). 
LLT_PHYS(1)=LSLHD
LLT_PHYS(2)=LSLHDQUAD
LLT_PHYS(3)=LDSLHD_OLD
LLT_PHYS(4)=.FALSE.

DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+YDSL%NASLB1*(0-KFLDN)+YDSL%NASLB1*(1-KSLEV)
ENDDO

DO J_ = 1, KPDUP
  IADDR_(J_,KGLN:KGLX)=IADDR(KGLN:KGLX)
ENDDO
DO J_ = 1, KPDUP
  ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZVETAH_ (J_,  0:KFLEV)  =PVETAH (0:KFLEV)
  IF (LOPT_SCALAR) THEN
    ZVCUICO_(J_,1:4,0:KFLEV-KSLEV)=PVCUICO(1:4,0:KFLEV-KSLEV) 
  ELSE
!CDIR NOUNROLL
    DO JLEV=1,4*(KFLEV-KSLEV+1)
      ZVCUICO_(J_,JLEV,0)=PVCUICO(JLEV,0)
    ENDDO
  ENDIF
ENDDO
IF (LLSLHDQUAD) THEN
  DO J_ = 1, KPDUP
    IF (LOPT_SCALAR) THEN
      ZVSLD_(J_,1:3,0:KFLEV-KSLEV)=PVSLD(1:3,0:KFLEV-KSLEV)
    ELSE
!CDIR NOUNROLL
      DO JLEV=1,3*(KFLEV-KSLEV+1)
        ZVSLD_(J_,JLEV,0)=PVSLD(JLEV,0)
      ENDDO
    ENDIF
  ENDDO
ENDIF
IF (LLSLHD) THEN
  DO J_ = 1, KPDUP
    IF (LOPT_SCALAR) THEN
      ZVSLDW_(J_,1:3,1:3,0:KFLEV-KSLEV)=PVSLDW(1:3,1:3,0:KFLEV-KSLEV)
    ELSE
!CDIR NOUNROLL
      DO JLEV=1,9*(KFLEV-KSLEV+1)
        ZVSLDW_(J_,JLEV,1,0)=PVSLDW(JLEV,1,0)
      ENDDO
    ENDIF
  ENDDO
  IF (KSLEV==0) THEN
    ! determine half level kappa
    ZKAPPA(KST:KPROF,0)=PKAPPA(KST:KPROF,1)
    ZKAPPA(KST:KPROF,KFLEV)=PKAPPA(KST:KPROF,KFLEV)
    DO JLEV=1,KFLEV-1
      DO JROF=KST,KPROF
        ZKAPPA(JROF,JLEV)=0.5_JPRB*(PKAPPA(JROF,JLEV)+PKAPPA(JROF,JLEV+1))
      ENDDO
    ENDDO
  ELSEIF (KSLEV==1) THEN
    ! copy full level kappa
    ZKAPPA(KST:KPROF,1:KFLEV)=PKAPPA(KST:KPROF,1:KFLEV)
  ENDIF
ENDIF
IF (LL3DTURB) THEN
  IF (KSLEV==0) THEN
    ! determine half level kappa
    ! (Note that in this case it is double conversion, as the original
    !  Ks were computed on half levels in physics.)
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
IF (KSPLTHOI == 1) THEN
  ! In this case the ZKHTURB is set to static mode with maximum diffusion.
  ZKHTURB(KST:KPROF,KSLEV:KFLEV,KDIMK)=1._JPRB
ENDIF

IFLVM2=(KFLEV+KSLEV-1)-2

IF (KSLEV==1) ZVETA(0:KFLEV+KSLEV)=PVETAF(0:KFLEV+KSLEV)
IF (KSLEV==0) ZVETA(0:KFLEV+KSLEV)=PVETAH(0:KFLEV+KSLEV)
IDIF=YDSL%NASLB1*(1-KSLEV)

!     ----------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

IDLUN1=KDLUN-1
IDLUX1=KDLUX-1

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV+KSLEV-1

    ! * Calculation of linear weights, KL0.
!CDIR NODEP
    DO JROF=KST,KPROF
      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,1)
      PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,1)

      ILEV  =KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      KLEV(JROF,JLEV)=ILEV

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEV+1))/&
       & (ZVETA(ILEV+2)-ZVETA(ILEV+1))  

      ILA1=ILA+1
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
!      ILA1=MIN(MAX(ILA1,KGLN),KGLX)
      ILA2=ILA+2
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
!      ILA2=MIN(MAX(ILA2,KGLN),KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
!      ILO =MIN(MAX(ILO,IDLUN1),NDLON)
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,0)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,3)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
!CDIR NODEP
      DO JROF=KST,KPROF
        YDSL%MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDDO
    ENDIF

    DO JROF=KST,KPROF
      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+YDSL%NASLB1*KLEV(JROF,JLEV)
    ENDDO

  ENDDO

ENDIF

!        1.02  Coordinates and weights for trilinear interpolations
!              + 4 points interpolations.

IF (KWIS == 102) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0, KLH0.
!CDIR NODEP
    DO JROF=KST,KPROF
      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

      ILEVV =KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILA1=ILA+1
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
!      ILA1=MIN(MAX(ILA1,KGLN),KGLX)
      ILA2=ILA+2
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
!      ILA2=MIN(MAX(ILA2,KGLN),KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
!      ILO =MIN(MAX(ILO,IDLUN1),NDLON)
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7

      KLH0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)+YDSL%NASLB1*ILEV
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
      IF(YDSL%LNEW_MASK_SL)THEN
!CDIR NODEP
        DO JROF=KST,KPROF
          YDSL%MASK_SL2A(KL0(JROF,JLEV,1)-IDIF)=2
          YDSL%MASK_SL2A(KL0(JROF,JLEV,2)-IDIF)=2
        ENDDO
      ELSE
!CDIR NODEP
        DO JROF=KST,KPROF
          YDSL%MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          YDSL%MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        ENDDO
      ENDIF
    ENDIF

    DO JROF=KST,KPROF
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+YDSL%NASLB1*KLEV(JROF,JLEV)
    ENDDO

  ENDDO

ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0, KLH0.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILA1=ILA+1
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
!      ILA1=MIN(MAX(ILA1,KGLN),KGLX)
      ILA2=ILA+2
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
!      ILA2=MIN(MAX(ILA2,KGLN),KGLX)
      ILA3=ILA+3
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
!      ILA3=MIN(MAX(ILA3,KGLN),KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
!      ILA =MIN(MAX(ILA ,KGLN) ,KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
!      ILO =MIN(MAX(ILO,IDLUN1),NDLON)
      KL0(JROF,JLEV,0)=IADDR_(IJ_,ILA )+YDSL%NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(IJ_,ILA3)+YDSL%NSLEXT(ILO,ILA3)
      KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
       & + (ILA2 -ILA3 +1)*4

      KLH0(JROF,JLEV,0)=IADDR_(IJ_,ILA )+YDSL%NSLEXT(ILO,ILA)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(IJ_,ILA3)+YDSL%NSLEXT(ILO,ILA3)+YDSL%NASLB1*ILEV
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
      IF(YDSL%LNEW_MASK_SL)THEN
!CDIR NODEP
        DO JROF=KST,KPROF
          YDSL%MASK_SL2A(KL0(JROF,JLEV,0)-IDIF)=2
          YDSL%MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          YDSL%MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
          YDSL%MASK_SL2A(KL0(JROF,JLEV,3)-IDIF)=2
        ENDDO
      ELSE
!CDIR NODEP
        DO JROF=KST,KPROF
          YDSL%MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
          YDSL%MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          YDSL%MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
          YDSL%MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
        ENDDO
      ENDIF
    ENDIF

    DO JROF=KST,KPROF
      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+YDSL%NASLB1*KLEV(JROF,JLEV)
    ENDDO

  ENDDO

  ! Loop over all weights for 3Dturb (producing always two sets 
  !                                   with and without SLHD)
  DO JJ=1,KDIMK
    IF ((KSPLTHOI == 1).AND.(JJ == KDIMK)) THEN

      ! * Calculation of PCLA and PCLASLD:
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,PDLAT,       &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLA,PCLA(:,:,:,JJ))

      ! * Calculation of PCLO and PCLOSLD:
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,PDLO(:,:,1), &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLO(:,:,:,1),PCLO(:,:,:,1:1,JJ))
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,PDLO(:,:,2), &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLO(:,:,:,2),PCLO(:,:,:,2:2,JJ))

    ELSE

      IF (JJ == 1) THEN
        LLT_SLHD(4)=.FALSE.
      ELSE
        LLT_SLHD(4)=LL3DTURB
      ENDIF

      ! * Calculation of PCLA and PCLASLD:
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,PDLAT,       &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLA(:,:,:,JJ),PCLASLD(:,:,:,JJ))

      ! * Calculation of PCLO and PCLOSLD:
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,1), &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLO(:,:,:,1:1,JJ),PCLOSLD(:,:,:,1:1,JJ))
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,2), &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLO(:,:,:,2:2,JJ),PCLOSLD(:,:,:,2:2,JJ))

    ENDIF
  ENDDO

  ! * Calculation of PVINTW and PVINTWSLD:
  CALL LASCAW_VINTW(KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KFLEV,KSLEV,KST,KPROF,LLT_SLHD(1:3),KLEV,&
   & PLEV,PDVER,ZKAPPA,ZVETA,ZVCUICO_,ZVSLD_,ZVSLDW_,PVINTW,PVINTWSLD)

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical Hermite cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.

IF (KWIS == 104) THEN

  ! * !!! case KWIS=104 valid only for KSLEV=1 !!!

  IF (KSLEV == 0) THEN
    WRITE(NULOUT,*) ' ELASCAW: OPTION KWIS=104 IS NOT YET CODED'
    WRITE(NULOUT,*) ' FOR INTERPOLATIONS ON HALF-LAYER DATA.'
    CALL ABOR1(' ELASCAW: ABOR1')
  ENDIF

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0, KLH0.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETAF_(IJ_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETAF_(IJ_,ILEVV+1))/&
       & (ZVETAF_(IJ_,ILEVV+2)-ZVETAF_(IJ_,ILEVV+1))  
      ZDVER=PDVER(JROF,JLEV)
      PHVW(JROF,JLEV,1)=FHLO1(ZDVER)
      PHVW(JROF,JLEV,2)=FHLO2(ZDVER)
      PHVW(JROF,JLEV,3)=FHLO3(ZDVER)
      PHVW(JROF,JLEV,4)=FHLO4(ZDVER)

      ILA1=ILA+1
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
!      ILA1=MIN(MAX(ILA1,KGLN),KGLX)
      ILA2=ILA+2
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
!      ILA2=MIN(MAX(ILA2,KGLN),KGLX)
      ILA3=ILA+3
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
!      ILA3=MIN(MAX(ILA3,KGLN),KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
!      ILA =MIN(MAX(ILA ,KGLN),KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
!      ILO =MIN(MAX(ILO,IDLUN1),NDLON)
      KL0(JROF,JLEV,0)=IADDR_(IJ_,ILA )+YDSL%NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(IJ_,ILA3)+YDSL%NSLEXT(ILO,ILA3)
      ! ky: missing calculation of KDEP, probably cf. 1.03

      KLH0(JROF,JLEV,0)=IADDR_(IJ_,ILA )+YDSL%NSLEXT(ILO,ILA)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(IJ_,ILA3)+YDSL%NSLEXT(ILO,ILA3)+YDSL%NASLB1*ILEV
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
!CDIR NODEP
      DO JROF=KST,KPROF
        YDSL%MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDDO
    ENDIF

    DO JROF=KST,KPROF
      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+YDSL%NASLB1*KLEV(JROF,JLEV)
    ENDDO

  ENDDO

  ! Loop over all weights for 3Dturb (producing always two sets 
  !                                   with and without SLHD)
  DO JJ=1,KDIMK
    IF ((KSPLTHOI == 1).AND.(JJ == KDIMK)) THEN

      ! * Calculation of PCLA and PCLASLD:
      CALL LASCAW_CLO(KFLEV,1,KFLEV,            &
       & KPROMB,KST,KPROF,LLT_PHYS,PDLAT,       &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLA,PCLA(:,:,:,JJ))

      ! * Calculation of PCLO and PCLOSLD:
      CALL LASCAW_CLO(KFLEV,1,KFLEV,            &
       & KPROMB,KST,KPROF,LLT_PHYS,PDLO(:,:,1), &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLO(:,:,:,1),PCLO(:,:,:,1:1,JJ))
      CALL LASCAW_CLO(KFLEV,1,KFLEV,            &
       & KPROMB,KST,KPROF,LLT_PHYS,PDLO(:,:,2), &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLO(:,:,:,2),PCLO(:,:,:,2:2,JJ))

    ELSE

      IF (JJ == 1) THEN
        LLT_SLHD(4)=.FALSE.
      ELSE
        LLT_SLHD(4)=LL3DTURB
      ENDIF

      ! * Calculation of PCLA and PCLASLD:
      CALL LASCAW_CLO(KFLEV,1,KFLEV,            &
       & KPROMB,KST,KPROF,LLT_SLHD,PDLAT,       &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLA(:,:,:,JJ),PCLASLD(:,:,:,JJ))

      ! * Calculation of PCLO and PCLOSLD:
      CALL LASCAW_CLO(KFLEV,1,KFLEV,            &
       & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,1), &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLO(:,:,:,1:1,JJ),PCLOSLD(:,:,:,1:1,JJ))
      CALL LASCAW_CLO(KFLEV,1,KFLEV,            &
       & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,2), &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLO(:,:,:,2:2,JJ),PCLOSLD(:,:,:,2:2,JJ))

    ENDIF
  ENDDO

  ! * Calculation of PVINTW and PVINTWSLD:
  CALL LASCAW_VINTW(1,KFLEV,&
   & KPROMB,KFLEV,KSLEV,KST,KPROF,LLT_SLHD(1:3),KLEV,&
   & PLEV,PDVER,ZKAPPA,ZVETA,ZVCUICO_,ZVSLD_,ZVSLDW_,PVINTW,PVINTWSLD)

  ! * Calculation of PVDERW (this piece of code is coded for KSLEV=1 only):
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      ILEVV=KLEV(JROF,JLEV)
      ZNUM=ZVETAF_(IJ_,ILEVV+2)-ZVETAF_(IJ_,ILEVV+1)
      ZDEN1=ZVETAH_(IJ_,ILEVV+1)-ZVETAH_(IJ_,ILEVV)
      ZDEN2=ZVETAH_(IJ_,ILEVV+2)-ZVETAH_(IJ_,ILEVV+1)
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

!        1.05  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.
!              For vertical interpolation cubic B-spline
!              interpolation are used.  

IF (KWIS == 105) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0, KLH0.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILA1=ILA+1
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
!      ILA1=MIN(MAX(ILA1,KGLN),KGLX)
      ILA2=ILA+2
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
!      ILA2=MIN(MAX(ILA2,KGLN),KGLX)
      ILA3=ILA+3
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
!      ILA3=MIN(MAX(ILA3,KGLN),KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
!      ILA =MIN(MAX(ILA ,KGLN) ,KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
!      ILO =MIN(MAX(ILO,IDLUN1),NDLON)
      KL0(JROF,JLEV,0)=IADDR_(IJ_,ILA )+YDSL%NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(IJ_,ILA3)+YDSL%NSLEXT(ILO,ILA3)
      ! ky: missing calculation of KDEP, probably cf. 1.03

      KLH0(JROF,JLEV,0)=IADDR_(IJ_,ILA )+YDSL%NSLEXT(ILO,ILA)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)+YDSL%NASLB1*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(IJ_,ILA3)+YDSL%NSLEXT(ILO,ILA3)+YDSL%NASLB1*ILEV
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
!CDIR NODEP
      DO JROF=KST,KPROF
        YDSL%MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDDO
    ENDIF

    DO JROF=KST,KPROF
      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+YDSL%NASLB1*KLEV(JROF,JLEV)
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+YDSL%NASLB1*KLEV(JROF,JLEV)
    ENDDO

  ENDDO

  ! Loop over all weights for 3Dturb (producing always two sets 
  !                                   with and without SLHD)
  DO JJ=1,KDIMK
    IF ((KSPLTHOI == 1).AND.(JJ == KDIMK)) THEN

      ! * Calculation of PCLA and PCLASLD:
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,PDLAT,       &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLA,PCLA(:,:,:,JJ))

      ! * Calculation of PCLO and PCLOSLD:
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,PDLO(:,:,1), &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLO(:,:,:,1),PCLO(:,:,:,1:1,JJ))
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_PHYS,PDLO(:,:,2), &
       & ZKHTURB(:,:,JJ),ZKHTURB(:,:,JJ),       &
       & ZCLO(:,:,:,2),PCLO(:,:,:,2:2,JJ))

    ELSE

      IF (JJ == 1) THEN
        LLT_SLHD(4)=.FALSE.
      ELSE
        LLT_SLHD(4)=LL3DTURB
      ENDIF

      ! * Calculation of PCLA and PCLASLD:
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,PDLAT,       &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLA(:,:,:,JJ),PCLASLD(:,:,:,JJ))

      ! * Calculation of PCLO and PCLOSLD:
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,1), &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLO(:,:,:,1:1,JJ),PCLOSLD(:,:,:,1:1,JJ))
      CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
       & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,2), &
       & ZKAPPA,ZKHTURB(:,:,JJ),                &
       & PCLO(:,:,:,2:2,JJ),PCLOSLD(:,:,:,2:2,JJ))

    ENDIF
  ENDDO

  ! * Calculation of PVINTW and PVINTWSLD:
  CALL LASCAW_VINTW(KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KFLEV,KSLEV,KST,KPROF,LLT_SLHD(1:3),KLEV,&
   & PLEV,PDVER,ZKAPPA,ZVETA,ZVCUICO_,ZVSLD_,ZVSLDW_,PVINTW,PVINTWSLD)

  ! * Calculation of PVINTWS (weights for cubic spline interpolation)
  DO JLEV=KSLEV,KFLEV+KSLEV-1
    DO JROF=KST,KPROF
      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      ILEVV=KLEV(JROF,JLEV)
      ZD2=PLEV(JROF,JLEV)-ZVETAF_(IJ_,ILEVV+1)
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

  DO JLEV=KSLEV,KFLEV+KSLEV-1
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * Calculation of linear weights, KL0.
!CDIR NODEP
    DO JROF=KST,KPROF
      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

      ILA1=ILA+1
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
!      ILA1=MIN(MAX(ILA1,KGLN),KGLX)
      ILA2=ILA+2
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
!      ILA2=MIN(MAX(ILA2,KGLN),KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
!      ILO =MIN(MAX(ILO,IDLUN1),NDLON)
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)+YDSL%NASLB1*ILEV
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
!CDIR NODEP
      DO JROF=KST,KPROF
        YDSL%MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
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
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ILO =INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILA1=ILA+1
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
!      ILA1=MIN(MAX(ILA1,KGLN),KGLX)
      ILA2=ILA+2
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
!      ILA2=MIN(MAX(ILA2,KGLN),KGLX)
      ILA3=ILA+3
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
!      ILA3=MIN(MAX(ILA3,KGLN),KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
!      ILA =MIN(MAX(ILA ,KGLN) ,KGLX)
!      IF(KLATGPP(JROF) <= KDGUX .AND. KLONGPP(JROF) <= KDLUX) &
!      &ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
!      ILO =MIN(MAX(ILO,IDLUN1),NDLON)
      KL0(JROF,JLEV,0)=IADDR_(IJ_,ILA )+YDSL%NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(IJ_,ILA1)+YDSL%NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(IJ_,ILA2)+YDSL%NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(IJ_,ILA3)+YDSL%NSLEXT(ILO,ILA3)
      KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
       &              + (ILA2 -ILA3 +1)*4

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+YDSL%NASLB1*ILEV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+YDSL%NASLB1*ILEV
    ENDDO

    ! * Mask calculation for on-demand communications:
    IF(NPROC > 1.AND.YDSL%LSLONDEM_ACTIVE)THEN
!CDIR NODEP
      DO JROF=KST,KPROF
        YDSL%MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        YDSL%MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDDO
    ENDIF

  ENDDO

  ! * Calculation of PCLA and PCLASLD:
  CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KST,KPROF,LLT_SLHD,PDLAT,       &
   & ZKAPPA,ZKHTURB(:,:,1),                 &
   & PCLA(:,:,:,1),PCLASLD(:,:,:,1))

  ! * Calculation of PCLO and PCLOSLD:
  CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,1), &
   & ZKAPPA,ZKHTURB(:,:,1),                 &
   & PCLO(:,:,:,1:1,1),PCLOSLD(:,:,:,1:1,1))
  CALL LASCAW_CLO(KFLEV,KSLEV,KFLEV+KSLEV-1,&
   & KPROMB,KST,KPROF,LLT_SLHD,PDLO(:,:,2), &
   & ZKAPPA,ZKHTURB(:,:,1),                 &
   & PCLO(:,:,:,2:2,1),PCLOSLD(:,:,:,2:2,1))

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAW',1,ZHOOK_HANDLE)
END SUBROUTINE ELASCAW
