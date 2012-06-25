!ocl list_copy(32,IADDR)
!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVETAH)
!ocl list_copy(32,PVCUICO)
SUBROUTINE ELASCAW(&
 ! --- INPUT -------------------------------------------------
 & KPROMA,KPROMB,KSTART,KPROF,KSLEV,KFLEV,KGLN,KGLX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KFLDN,KFLDX,KSTABUF,KWIS,KHOR,KHVI,&
 & LDSLHD,LDSLHDQUAD,&
 & PLON,PLAT,PLEV,&
 & PVETAF,PVETAH,KVAUT,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,PKAPPA,&
 ! --- OUTPUT ------------------------------------------------
 & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,&
 & KL0,KLH0,KLEV,&
 & PDVER,PVINTW,PVINTWSLD,PVINTWS,&
 & PVDERW,PHVW,KDEP,&
 ! --- INPUT-TEST --------------------------------------------
 & CDLOCK)  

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
!          PLON    - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUNG;NDLON>)
!          PLAT    - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSAG;NDGENG>)
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels.
!          KVAUT   - Help table for vertical box search: gives the number
!                    of the layer or interlayer immediately above eta.
!          PVCUICO - Denominators of the vertical cubic interpolation coef.
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          KRLEVX  - Dimension of KVAUT.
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
!                      Hermite interpolations or 12 points interpolations.
!          KLEV      - lower level of the vertical interpolation
!                      grid needed for vertical interpolations.
!          PDVER     - distance for vertical linear interpolation
!          PVINTW    - vertical cubic interpolation weights
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case
!          PVINTWS   - Vertical spline interpolation weights
!          PVDERW    - weights to compute vertical derivatives necessary for
!                      Hermite cubic vertical interpolation.
!          PHVW      - Hermite vertical cubic interpolation weights.
!          KDEP      - indication of the interpolation stencil latitudial
!                      dependences (used for LVECADIN=.T. option in adjoint)

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments. 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINA and LARCINHA.

!     Reference.
!     ----------

!     Author.
!     -------
!        M. JANOUSEK, after the subroutine LASCAW written by K. YESSAD
!        METEO-FRANCE, CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : MARCH 1994.
!        Modifications: 17.01. 1995: by Radmila: phasing with cy13
!                                                optimization of calcul
!                       22.11.96 M. EL ABED phasing with cy15t4
!        Modified 10-11-00 by I. GOSPODINOV: phasing with cy23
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
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMDYNA  , ONLY : LSLHD_OLD,SLHDKMIN ,SLHDKMAX , &
 &                    SLHDEPSH
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF
USE YOMMASK  , ONLY : MASK_SL2 ,LSLONDEM_ACTIVE    ,MASK_SL2A, &
 &                    LNEW_MASK_SL
USE YOMCVER  , ONLY : RFAA     ,RFBB     ,RFCC     ,RFDD
USE YOMLUN   , ONLY : NULOUT
USE YOMLASCAW, ONLY : KPDUP

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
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
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KPROMB,KSLEV:KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMB,KSLEV:KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMB,KSLEV:KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWSLD(KPROMB,KSLEV:KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWS(KPROMB,KSLEV:KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVDERW(KPROMB,KSLEV:KFLEV,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHVW(KPROMB,KSLEV:KFLEV,4*KHVI) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDEP(KPROMB,KSLEV:KFLEV)
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
!     ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IDIF, IDLUN1, IDLUX1, IFLVM2, ILA, ILA1, ILA2, ILA3,&
 & ILAG, ILEV, ILEVV, ILO, JLAT, JLEV, JROF  

REAL(KIND=JPRB) :: PD, Z1M2EPSH, ZD0, ZD1, ZD2, ZD3, &
 & ZDEN1, ZDEN2, ZDVER, ZFAC, ZNUM, &
 & ZWA1, ZWA2, ZWA3, ZWD1, ZWD2, ZWD3, ZWDS1, ZWDS2, ZWDS3, &
 & ZWH1, ZWH2, ZWH3, ZWL1, ZWL2, ZWL3

REAL(KIND=JPRB) :: ZVETA(0:KFLEV+KSLEV)
REAL(KIND=JPRB) :: ZKAPPA(KPROMB,0:KFLEV)

LOGICAL :: LLSLHD, LLSLHDQUAD, LLSLHD_OLD

! Duplicata of some dummy or local arrays for optimisation on NEC platform.
INTEGER(KIND=JPIM) :: J_, JK_
INTEGER(KIND=JPIM) :: IADDR_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB) :: ZVETAF_(KPDUP,0:KFLEV+1) 
REAL(KIND=JPRB) :: ZVETAH_(KPDUP,0:KFLEV) 
REAL(KIND=JPRB) :: ZVCUICO_(KPDUP,4,0:KFLEV-KSLEV) 
REAL(KIND=JPRB) :: ZVSLD_(KPDUP,3,0:KFLEV-KSLEV)
REAL(KIND=JPRB) :: ZVSLDW_(KPDUP,3,3,0:KFLEV-KSLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB),PARAMETER :: Z6_R=1.0_JPRB/6.0_JPRB

REAL(KIND=JPRB) :: FHLO1, FHLO2, FHLO3, FHLO4
REAL(KIND=JPRB) :: FLAG1, FLAG2, FLAG3
REAL(KIND=JPRB) :: FQUAD1, FQUAD2, FQUAD3

!     ----------------------------------------------------------------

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

!     ----------------------------------------------------------------

#include "abor1.intfb.h"

!     ----------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('ELASCAW',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'ELASCAW') CALL ABOR1('ELASCAW: BAD NUMBER OF ARGUMENTS!')

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! cases relevant for SLHD scheme (switches LSLHD, LSLHDQUAD are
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
  !CDIR COLLAPSE
  ZVCUICO_(J_,1:4,0:KFLEV-KSLEV)=PVCUICO(1:4,0:KFLEV-KSLEV)
ENDDO
IF (LLSLHDQUAD) THEN
!CDIR SHORTLOOP
  DO J_ = 1, KPDUP 
    !CDIR COLLAPSE
    ZVSLD_(J_,1:3,0:KFLEV-KSLEV)=PVSLD(1:3,0:KFLEV-KSLEV)
  ENDDO
ENDIF
IF (LLSLHD) THEN
!CDIR SHORTLOOP
  DO J_ = 1, KPDUP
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

!     ----------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

IDLUN1=KDLUN-1
IDLUX1=KDLUX-1

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
!CDIR NODEP
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1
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
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEV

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
!CDIR NODEP
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1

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
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(KL0(JROF,JLEV,1)-IDIF)=2
          MASK_SL2A(KL0(JROF,JLEV,2)-IDIF)=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        ENDIF
      ENDIF

      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV

      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ZWH1=FLAG1(PDLAT(JROF,JLEV))
      ZWH2=FLAG2(PDLAT(JROF,JLEV))
      ZWH3=FLAG3(PDLAT(JROF,JLEV))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLAT(JROF,JLEV))
        ZWL2=FQUAD2(PDLAT(JROF,JLEV))
        ZWL3=FQUAD3(PDLAT(JROF,JLEV))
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
        ZWDS1=Z1M2EPSH*ZWD1+SLHDEPSH*ZWD2
        ZWDS2=SLHDEPSH*ZWD1+Z1M2EPSH*ZWD2
        ZWDS3=SLHDEPSH*ZWD2+ZWD3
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

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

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
      PCLO(JROF,JLEV,1,2)=PCLO(JROF,JLEV,1,1)
      PCLO(JROF,JLEV,2,2)=PCLO(JROF,JLEV,2,1)
      PCLO(JROF,JLEV,3,2)=PCLO(JROF,JLEV,3,1)
      PCLOSLD(JROF,JLEV,1,2)=PCLOSLD(JROF,JLEV,1,1)
      PCLOSLD(JROF,JLEV,2,2)=PCLOSLD(JROF,JLEV,2,1)
      PCLOSLD(JROF,JLEV,3,2)=PCLOSLD(JROF,JLEV,3,1)

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)
      KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
       &              + (ILA2 -ILA3 +1)*4

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(KL0(JROF,JLEV,0)-IDIF)=2
          MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
          MASK_SL2A(KL0(JROF,JLEV,3)-IDIF)=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
        ENDIF
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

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

      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= KSLEV.AND.ILEVV <= KFLEV-3) THEN
        ZD0=PLEV(JROF,JLEV)-ZVETA(ILEVV  )
        ZD1=PLEV(JROF,JLEV)-ZVETA(ILEVV+1)
        ZD2=PLEV(JROF,JLEV)-ZVETA(ILEVV+2)
        ZD3=PLEV(JROF,JLEV)-ZVETA(ILEVV+3)
        J_ = MOD(JROF+1-KSTART,KPDUP)+1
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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ZWH1=FLAG1(PDLAT(JROF,JLEV))
      ZWH2=FLAG2(PDLAT(JROF,JLEV))
      ZWH3=FLAG3(PDLAT(JROF,JLEV))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLAT(JROF,JLEV))
        ZWL2=FQUAD2(PDLAT(JROF,JLEV))
        ZWL3=FQUAD3(PDLAT(JROF,JLEV))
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
        ZWDS1=Z1M2EPSH*ZWD1+SLHDEPSH*ZWD2
        ZWDS2=SLHDEPSH*ZWD1+Z1M2EPSH*ZWD2
        ZWDS3=SLHDEPSH*ZWD2+ZWD3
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

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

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
      PCLO(JROF,JLEV,1,2)=PCLO(JROF,JLEV,1,1)
      PCLO(JROF,JLEV,2,2)=PCLO(JROF,JLEV,2,1)
      PCLO(JROF,JLEV,3,2)=PCLO(JROF,JLEV,3,1)
      PCLOSLD(JROF,JLEV,1,2)=PCLOSLD(JROF,JLEV,1,1)
      PCLOSLD(JROF,JLEV,2,2)=PCLOSLD(JROF,JLEV,2,1)
      PCLOSLD(JROF,JLEV,3,2)=PCLOSLD(JROF,JLEV,3,1)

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

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)
      ! Not yet coded for TL/AD
      !KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
      ! &              + (ILA2 -ILA3 +1)*4

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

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
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.
!              For vertical interpolation cubic B-spline
!              interpolation are used.  

IF (KWIS == 105) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ZWH1=FLAG1(PDLAT(JROF,JLEV))
      ZWH2=FLAG2(PDLAT(JROF,JLEV))
      ZWH3=FLAG3(PDLAT(JROF,JLEV))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLAT(JROF,JLEV))
        ZWL2=FQUAD2(PDLAT(JROF,JLEV))
        ZWL3=FQUAD3(PDLAT(JROF,JLEV))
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
        ZWDS1=Z1M2EPSH*ZWD1+SLHDEPSH*ZWD2
        ZWDS2=SLHDEPSH*ZWD1+Z1M2EPSH*ZWD2
        ZWDS3=SLHDEPSH*ZWD2+ZWD3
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

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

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
      PCLO(JROF,JLEV,1,2)=PCLO(JROF,JLEV,1,1)
      PCLO(JROF,JLEV,2,2)=PCLO(JROF,JLEV,2,1)
      PCLO(JROF,JLEV,3,2)=PCLO(JROF,JLEV,3,1)
      PCLOSLD(JROF,JLEV,1,2)=PCLOSLD(JROF,JLEV,1,1)
      PCLOSLD(JROF,JLEV,2,2)=PCLOSLD(JROF,JLEV,2,1)
      PCLOSLD(JROF,JLEV,3,2)=PCLOSLD(JROF,JLEV,3,1)

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)
      ! Not yet coded for TL/AD
      !KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
      ! &              + (ILA2 -ILA3 +1)*4

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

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
!CDIR NODEP
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=KSLEV,KFLEV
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
#endif

      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ZWH1=FLAG1(PDLAT(JROF,JLEV))
      ZWH2=FLAG2(PDLAT(JROF,JLEV))
      ZWH3=FLAG3(PDLAT(JROF,JLEV))
      IF (LLSLHDQUAD) THEN
        ZWL1=FQUAD1(PDLAT(JROF,JLEV))
        ZWL2=FQUAD2(PDLAT(JROF,JLEV))
        ZWL3=FQUAD3(PDLAT(JROF,JLEV))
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
        ZWDS1=Z1M2EPSH*ZWD1+SLHDEPSH*ZWD2
        ZWDS2=SLHDEPSH*ZWD1+Z1M2EPSH*ZWD2
        ZWDS3=SLHDEPSH*ZWD2+ZWD3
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

      ILO =INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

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
      PCLO(JROF,JLEV,1,2)=PCLO(JROF,JLEV,1,1)
      PCLO(JROF,JLEV,2,2)=PCLO(JROF,JLEV,2,1)
      PCLO(JROF,JLEV,3,2)=PCLO(JROF,JLEV,3,1)
      PCLOSLD(JROF,JLEV,1,2)=PCLOSLD(JROF,JLEV,1,1)
      PCLOSLD(JROF,JLEV,2,2)=PCLOSLD(JROF,JLEV,2,1)
      PCLOSLD(JROF,JLEV,3,2)=PCLOSLD(JROF,JLEV,3,1)

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)
      KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
       &              + (ILA2 -ILA3 +1)*4

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEV

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAW',1,ZHOOK_HANDLE)
END SUBROUTINE ELASCAW
