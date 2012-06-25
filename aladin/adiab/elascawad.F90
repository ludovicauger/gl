!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVCUICO)
SUBROUTINE ELASCAWAD(&
 ! --- INPUT -------------------------------------------------
 & KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KFLDN,KFLDX,KSTABUF,KWIS,KHOR,&
 & LDSLHD,LDSLHDQUAD,&
 ! --- OUTPUT (input in TL) ----------------------------------
 & PLON,PLAT,PLEV,PKAPPA,&
 ! --- INPUT -------------------------------------------------
 & PLON5,PLAT5,PLEV5,PKAPPA5,&
 & PVETAF,PVETAH,KVAUT,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,&
 ! --- INPUT/OUTPUT (output in TL) ---------------------------
 & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,&
 & PDVER,PVINTW,PVINTWSLD,&
 ! --- INPUT-TEST --------------------------------------------
 & CDLOCK)  

!**** *ELASCAWAD  -  semi-Lagrangian scheme (adjoint code):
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

!**   Interface.
!     ----------
!        *CALL* *ELASCAWAD( ... )

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point quantities.
!          KSTART  - first element of arrays where computations are performed.
!          KPROF   - depth of work.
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
!          LDSLHD  - key activating SLHD weights precomputation
!          LDSLHDQUAD - key activating quadratic weights precomputation
!  ------------------- Trajectory variables ------------------------
!          PLON5   - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUNG;NDLON>)
!          PLAT5   - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSAG;NDGENG>)
!          PLEV5   - vertical coordinate of the interpolation point.
!          PKAPPA5 - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
!  -----------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels.
!          KVAUT   - Help table for vertical box search: gives the number
!                    of the layer or interlayer immediately above eta.
!          PVCUICO - Denominators of the vertical cubic interpolation coef.
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          KRLEVX  - Dimension of KVAUT.
!          PVRLEVX - REAL(KRLEVX).

! ----------------- INOUT (OUTPUT of TL) --------------------------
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
! ----------------------------------------------------------------
!        OUTPUT: (input of TL)
!          PLON    - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUNG;NDLON>)
!          PLAT    - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSAG;NDGENG>)
!          PLEV    - vertical coordinate of the interpolation point.
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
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
!        Called by LARCINAAD

!     Reference.
!     ----------

!     Author.
!     -------
!        F. VANA, being inspired by LASCAWTL/AD
!        * ALADIN/LACE *

!     Modifications.
!     --------------
!        Original : SEPTEMBER 2006.
!        Modifications:
!        02-Jun-2008 A. Bogatchev - USE YOMLASCAW et c.
!        F. Vana  23-Jul-2008 : weights driven interpolation (including SLHD)

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMMP    , ONLY : NFRSTLOFF
USE YOMDYNA  , ONLY : LSLHD_OLD,SLHDKMIN ,SLHDKMAX , &
 &                    SLHDEPSH
USE YOMLASCAW, ONLY : KPDUP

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAPPA(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV)  ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUT(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLD(3,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLDW(3,3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLASLD(KPROMB,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMB,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO(KPROMB,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLOSLD(KPROMB,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMB,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWSLD(KPROMB,KFLEV,3)
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDLUN1, IDLUX1, IFLVM2, ILA, ILO,&
 & ILAG, ILEV, ILEVV, JLEV, JROF  

REAL(KIND=JPRB) :: PD, Z1M2EPSH, ZFAC, ZD0, ZD1, ZD2, ZD3, &
 & ZWA1, ZWA2, ZWA3, ZWD1, ZWD2, ZWD3, ZWDS1, ZWDS2, ZWDS3, &
 & ZWH1, ZWH2, ZWH3, ZWL1, ZWL2, ZWL3, &
 & ZWA15, ZWA25, ZWA35, ZWD15, ZWD25, ZWD35, ZWDS15, ZWDS25, ZWDS35, &
 & ZWH15, ZWH25, ZWH35, ZWL15, ZWL25, ZWL35, &
 & ZDLAT5, ZDLO5, ZDVER5

LOGICAL :: LLSLHD, LLSLHDQUAD, LLSLHD_OLD

INTEGER(KIND=JPIM) :: J_
REAL(KIND=JPRB)    :: ZVETAF_(KPDUP,0:KFLEV+1) 
REAL(KIND=JPRB)    :: ZVCUICO_(KPDUP,2:4,0:KFLEV-1)
REAL(KIND=JPRB)    :: ZVSLD_(KPDUP,3,0:KFLEV-1)
REAL(KIND=JPRB)    :: ZVSLDW_(KPDUP,3,3,0:KFLEV-1)

REAL(KIND=JPRB),PARAMETER :: Z6_R=1.0_JPRB/6.0_JPRB
REAL(KIND=JPRB) :: FLAG1, FLAG2, FLAG3
REAL(KIND=JPRB) :: FDLAG1, FDLAG2, FDLAG3
REAL(KIND=JPRB) :: FQUAD1, FQUAD2, FQUAD3
REAL(KIND=JPRB) :: FDQUAD1, FDQUAD2, FDQUAD3

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------
! Functions

! weights for cubic Lagrange interpolation (regular nodes)
!  and its derivatives
FLAG1(PD)= 0.5_JPRB*(PD+1.0_JPRB)   *(PD-1.0_JPRB)*(PD-2.0_JPRB)
FLAG2(PD)=-0.5_JPRB*(PD+1.0_JPRB)*PD              *(PD-2.0_JPRB)
FLAG3(PD)= Z6_R    *(PD+1.0_JPRB)*PD*(PD-1.0_JPRB)
FDLAG1(PD)= 0.5_JPRB*(3.0_JPRB*PD*PD-4.0_JPRB*PD-1.0_JPRB)
FDLAG2(PD)=-0.5_JPRB*(3.0_JPRB*PD*PD-2.0_JPRB*PD-2.0_JPRB)
FDLAG3(PD)= Z6_R    *(3.0_JPRB*PD*PD-1.0_JPRB)

! weights for quadratic SLHD interpolation (regular nodes)
!  and its derivatives
FQUAD1(PD)=(1.0_JPRB-PD)*(1.0_JPRB+0.25_JPRB*PD)
FQUAD2(PD)=PD*(1.25_JPRB-0.25_JPRB*PD)
FQUAD3(PD)=0.25_JPRB*PD*(PD-1.0_JPRB)
FDQUAD1(PD)=-0.5_JPRB*PD - 0.75_JPRB
FDQUAD2(PD)=-0.5_JPRB*PD + 1.25_JPRB
FDQUAD3(PD)= 0.5_JPRB*PD - 0.25_JPRB

!     ----------------------------------------------------------------

#include "abor1.intfb.h"

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAWAD',0,ZHOOK_HANDLE)

!     ----------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'ELASCAWAD') CALL ABOR1('ELASCAWAD: BAD NUMBER OF ARGUMENTS!')

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! cases relevant for SLHD scheme (switches LSLHD, LSLHDQUAD are
! deactivated during computation of medium points in LAPINEA)
! Note that KWIS=104 and KWIS=105 are not yet supported by TL/AD models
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

!CDIR SHORTLOOP
DO J_ = 1, KPDUP 
  ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZVCUICO_(J_,2,0:KFLEV-1)=PVCUICO(2,0:KFLEV-1)
  ZVCUICO_(J_,3,0:KFLEV-1)=PVCUICO(3,0:KFLEV-1)
  ZVCUICO_(J_,4,0:KFLEV-1)=PVCUICO(4,0:KFLEV-1)
ENDDO
IF (LLSLHDQUAD) THEN
!CDIR SHORTLOOP
  DO J_ = 1, KPDUP 
!CDIR COLLAPSE
    ZVSLD_(J_,1:3,0:KFLEV-1)=PVSLD(1:3,0:KFLEV-1)
  ENDDO
ENDIF
IF (LLSLHD) THEN
!CDIR SHORTLOOP
  DO J_ = 1, KPDUP
!CDIR COLLAPSE
    ZVSLDW_(J_,1:3,1:3,0:KFLEV-1)=PVSLDW(1:3,1:3,0:KFLEV-1)
  ENDDO
ENDIF


IFLVM2=KFLEV-2

!     ----------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

IDLUN1=KDLUN-1
IDLUX1=KDLUX-1

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
!CDIR NODEP
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
       & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)

      ILEV  =KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      PLEV(JROF,JLEV) = PLEV(JROF,JLEV) + &
       & PDVER(JROF,JLEV)/(ZVETAF_(J_,ILEV+2)-ZVETAF_(J_,ILEV+1))  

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

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)

      ILEVV =KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/ &
       & (ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  

    ENDDO
  ENDDO

ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  ! Following loop has been splitted for efficiency reasons (mainly
  ! to ease vectorization). The SLHD case is more complex and requires
  ! extra trajectories computation.
  IF(LLSLHD) THEN

    DO JLEV=1,KFLEV
      IF (KHOR == 0) ILEV=JLEV
      IF (KHOR == 1) ILEV=KFLDN

!CDIR NODEP
      DO JROF=KSTART,KPROF

        J_ = MOD(JROF+1-KSTART,KPDUP)+1
        ILAG=INT(PLAT5(JROF,JLEV))-1
        ILA=ILAG - NFRSTLOFF

        ZDLAT5=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)
        ZWH15=FLAG1(ZDLAT5)
        ZWH25=FLAG2(ZDLAT5)
        ZWH35=FLAG3(ZDLAT5)
        IF (LLSLHDQUAD) THEN
          ZWL15=FQUAD1(ZDLAT5)
          ZWL25=FQUAD2(ZDLAT5)
          ZWL35=FQUAD3(ZDLAT5)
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

        ! trajectory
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
         & +(ZWDS15-ZWA15)*PCLASLD(JROF,JLEV,1) &
         & +(ZWDS25-ZWA25)*PCLASLD(JROF,JLEV,2) &
         & +(ZWDS35-ZWA35)*PCLASLD(JROF,JLEV,3)
        ZWDS1=PCLASLD(JROF,JLEV,1)*PKAPPA5(JROF,JLEV)
        ZWDS2=PCLASLD(JROF,JLEV,2)*PKAPPA5(JROF,JLEV)
        ZWDS3=PCLASLD(JROF,JLEV,3)*PKAPPA5(JROF,JLEV)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,1)+PCLA(JROF,JLEV,1)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,2)+PCLA(JROF,JLEV,2)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,3)+PCLA(JROF,JLEV,3)
        ZWD1=SLHDEPSH*ZWDS2+Z1M2EPSH*ZWDS1
        ZWD2=SLHDEPSH*(ZWDS1+ZWDS3)+Z1M2EPSH*ZWDS2
        ZWD3=ZWDS3
        ZWL1=SLHDKMIN*ZWA1+SLHDKMAX*ZWD1
        ZWL2=SLHDKMIN*ZWA2+SLHDKMAX*ZWD2
        ZWL3=SLHDKMIN*ZWA3+SLHDKMAX*ZWD3
        ZWH1=(1._JPRB-SLHDKMAX)*ZWD1+(1._JPRB-SLHDKMIN)*ZWA1
        ZWH2=(1._JPRB-SLHDKMAX)*ZWD2+(1._JPRB-SLHDKMIN)*ZWA2
        ZWH3=(1._JPRB-SLHDKMAX)*ZWD3+(1._JPRB-SLHDKMIN)*ZWA3
        IF (LLSLHDQUAD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV) + FDQUAD1(ZDLAT5)*ZWL1 &
           &         + FDQUAD2(ZDLAT5)*ZWL2 + FDQUAD3(ZDLAT5)*ZWL3 
        ELSEIF (LLSLHD_OLD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ENDIF
        PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV) + FDLAG1(ZDLAT5)*ZWH1 &
         &          + FDLAG2(ZDLAT5)*ZWH2 + FDLAG3(ZDLAT5)*ZWH3
        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

        ILO=INT(PLON5(JROF,JLEV))-1
        ZDLO5=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)
        ! trajectory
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

        PCLOSLD(JROF,JLEV,1,1)=PCLOSLD(JROF,JLEV,1,1)+PCLOSLD(JROF,JLEV,1,2)
        PCLOSLD(JROF,JLEV,2,1)=PCLOSLD(JROF,JLEV,2,1)+PCLOSLD(JROF,JLEV,2,2)
        PCLOSLD(JROF,JLEV,3,1)=PCLOSLD(JROF,JLEV,3,1)+PCLOSLD(JROF,JLEV,3,2)
        PCLO(JROF,JLEV,1,1)=PCLO(JROF,JLEV,1,1)+PCLO(JROF,JLEV,1,2)
        PCLO(JROF,JLEV,2,1)=PCLO(JROF,JLEV,2,1)+PCLO(JROF,JLEV,2,2)
        PCLO(JROF,JLEV,3,1)=PCLO(JROF,JLEV,3,1)+PCLO(JROF,JLEV,3,2)
        ! trajectory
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
         & +(ZWDS15-ZWA15)*PCLOSLD(JROF,JLEV,1,1) &
         & +(ZWDS25-ZWA25)*PCLOSLD(JROF,JLEV,2,1) &
         & +(ZWDS35-ZWA35)*PCLOSLD(JROF,JLEV,3,1)
        ZWDS1=PCLOSLD(JROF,JLEV,1,1)*PKAPPA5(JROF,JLEV)
        ZWDS2=PCLOSLD(JROF,JLEV,2,1)*PKAPPA5(JROF,JLEV)
        ZWDS3=PCLOSLD(JROF,JLEV,3,1)*PKAPPA5(JROF,JLEV)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,1,1) &
         & +PCLO(JROF,JLEV,1,1)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,2,1) &
         & +PCLO(JROF,JLEV,2,1)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,3,1) &
         & +PCLO(JROF,JLEV,3,1)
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
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1) + FDQUAD1(ZDLO5)*ZWL1 &
           &            + FDQUAD2(ZDLO5)*ZWL2 + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ FDLAG1(ZDLO5)*ZWH1 &
         &            + FDLAG2(ZDLO5)*ZWH2 + FDLAG3(ZDLO5)*ZWH3
        PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
         & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)

        ILEVV=KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
        IF(ILEVV < IFLVM2.AND.&
         & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  
        ZDVER5=(PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+1))/&
         & (ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))

        IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
          ZD0=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV  )
          ZD1=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+1)
          ZD2=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)
          ZD3=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+3)
          ! trajectory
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

          ! trajectory
          ZWA15=ZWH15+SLHDKMIN*(ZWL15-ZWH15)
          ZWA25=ZWH25+SLHDKMIN*(ZWL25-ZWH25)
          ZWA35=ZWH35+SLHDKMIN*(ZWL35-ZWH35)
          ZWD15=ZWH15+SLHDKMAX*(ZWL15-ZWH15)
          ZWD25=ZWH25+SLHDKMAX*(ZWL25-ZWH25)
          ZWD35=ZWH35+SLHDKMAX*(ZWL35-ZWH35)
          ZWDS15=ZVSLDW_(J_,1,1,ILEVV)*ZWD15+ZVSLDW_(J_,1,2,ILEVV)*ZWD25+ &
           &     ZVSLDW_(J_,1,3,ILEVV)*ZWD35
          ZWDS25=ZVSLDW_(J_,2,1,ILEVV)*ZWD15+ZVSLDW_(J_,2,2,ILEVV)*ZWD25+ &
           &     ZVSLDW_(J_,2,3,ILEVV)*ZWD35
          ZWDS35=ZVSLDW_(J_,3,1,ILEVV)*ZWD15+ZVSLDW_(J_,3,2,ILEVV)*ZWD25+ &
           &     ZVSLDW_(J_,3,3,ILEVV)*ZWD35
          ! adjoint
          PKAPPA(JROF,JLEV)=PKAPPA(JROF,JLEV) &
           & +(ZWDS15-ZWA15)*PVINTWSLD(JROF,JLEV,1) &
           & +(ZWDS25-ZWA25)*PVINTWSLD(JROF,JLEV,2) &
           & +(ZWDS35-ZWA35)*PVINTWSLD(JROF,JLEV,3)
          ZWDS1=PVINTWSLD(JROF,JLEV,1)*PKAPPA5(JROF,JLEV)
          ZWDS2=PVINTWSLD(JROF,JLEV,2)*PKAPPA5(JROF,JLEV)
          ZWDS3=PVINTWSLD(JROF,JLEV,3)*PKAPPA5(JROF,JLEV)
          ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PVINTWSLD(JROF,JLEV,1) &
           & +PVINTW(JROF,JLEV,1)
          ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PVINTWSLD(JROF,JLEV,2) &
           & +PVINTW(JROF,JLEV,2)
          ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PVINTWSLD(JROF,JLEV,3) &
           & +PVINTW(JROF,JLEV,3)
          ZWD1=ZVSLDW_(J_,1,1,ILEVV)*ZWDS1 + ZVSLDW_(J_,2,1,ILEVV)*ZWDS2 &
           & + ZVSLDW_(J_,3,1,ILEVV)*ZWDS3
          ZWD2=ZVSLDW_(J_,1,2,ILEVV)*ZWDS1 + ZVSLDW_(J_,2,2,ILEVV)*ZWDS2 &
           & + ZVSLDW_(J_,3,2,ILEVV)*ZWDS3
          ZWD3=ZVSLDW_(J_,1,3,ILEVV)*ZWDS1 + ZVSLDW_(J_,2,3,ILEVV)*ZWDS2 &
           & + ZVSLDW_(J_,3,3,ILEVV)*ZWDS3
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1+(1._JPRB-SLHDKMAX)*ZWD1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2+(1._JPRB-SLHDKMAX)*ZWD2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3+(1._JPRB-SLHDKMAX)*ZWD3
          ZWL1=SLHDKMIN*ZWA1+SLHDKMAX*ZWD1
          ZWL2=SLHDKMIN*ZWA2+SLHDKMAX*ZWD2
          ZWL3=SLHDKMIN*ZWA3+SLHDKMAX*ZWD3

          IF (LLSLHDQUAD) THEN
            ZWL3=ZWL3+ZVSLD_(J_,1,ILEVV)*ZWL1+ZVSLD_(J_,2,ILEVV)*ZWL2
            ZWL1=ZWL1+ZVSLD_(J_,3,ILEVV)*ZDVER5*ZWL3
            ZWL2=ZWL2+ZVSLD_(J_,3,ILEVV)*(1._JPRB-ZDVER5)*ZWL3
            PDVER(JROF,JLEV)=PDVER(JROF,JLEV)-ZWL1+ZWL2
          ELSEIF (LLSLHD_OLD) THEN
            PDVER(JROF,JLEV)=PDVER(JROF,JLEV)-ZWL1+ZWL2
          ENDIF
          PLEV(JROF,JLEV)=PLEV(JROF,JLEV) &
           & +(ZD0*(ZD2+ZD3)+ZD2*ZD3)*ZWH1*ZVCUICO_(J_,2,ILEVV) &
           & +(ZD0*(ZD1+ZD3)+ZD1*ZD3)*ZWH2*ZVCUICO_(J_,3,ILEVV) &
           & +(ZD0*(ZD1+ZD2)+ZD1*ZD2)*ZWH3*ZVCUICO_(J_,4,ILEVV)
        ELSE
          PVINTW(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)+PVINTWSLD(JROF,JLEV,1)
          PVINTW(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)+PVINTWSLD(JROF,JLEV,2)
          PVINTW(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)+PVINTWSLD(JROF,JLEV,3)
          PDVER(JROF,JLEV)=PDVER(JROF,JLEV) &
           & -PVINTW(JROF,JLEV,1) + PVINTW(JROF,JLEV,2)
        ENDIF

        PLEV(JROF,JLEV)=PLEV(JROF,JLEV) &
         & + PDVER(JROF,JLEV)/(ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  

      ENDDO
    ENDDO

  ELSE  ! case when LLSLHD=.F.

    DO JLEV=1,KFLEV
      IF (KHOR == 0) ILEV=JLEV
      IF (KHOR == 1) ILEV=KFLDN

!CDIR NODEP
      DO JROF=KSTART,KPROF

        J_ = MOD(JROF+1-KSTART,KPDUP)+1
        ILAG=INT(PLAT5(JROF,JLEV))-1
        ILA=ILAG - NFRSTLOFF
        ZDLAT5=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)

        IF(LLSLHDQUAD) THEN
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
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV) + FDQUAD1(ZDLAT5)*ZWL1 &
           &         + FDQUAD2(ZDLAT5)*ZWL2 + FDQUAD3(ZDLAT5)*ZWL3 
        ELSEIF (LLSLHD_OLD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ENDIF
        PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV) + FDLAG1(ZDLAT5)*ZWH1 &
         &          + FDLAG2(ZDLAT5)*ZWH2 + FDLAG3(ZDLAT5)*ZWH3
        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

        ILO=INT(PLON5(JROF,JLEV))-1
        ZDLO5=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)

        PCLO(JROF,JLEV,1,1)=PCLO(JROF,JLEV,1,1)+PCLO(JROF,JLEV,1,2)
        PCLO(JROF,JLEV,2,1)=PCLO(JROF,JLEV,2,1)+PCLO(JROF,JLEV,2,2)
        PCLO(JROF,JLEV,3,1)=PCLO(JROF,JLEV,3,1)+PCLO(JROF,JLEV,3,2)
        IF (LLSLHDQUAD) THEN
          ZWA1=PCLO(JROF,JLEV,1,1)
          ZWA2=PCLO(JROF,JLEV,2,1)
          ZWA3=PCLO(JROF,JLEV,3,1)
          ZWL1=SLHDKMIN*ZWA1
          ZWL2=SLHDKMIN*ZWA2
          ZWL3=SLHDKMIN*ZWA3
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
        ELSE
          ZWH1=PCLO(JROF,JLEV,1,1)
          ZWH2=PCLO(JROF,JLEV,2,1)
          ZWH3=PCLO(JROF,JLEV,3,1)
        ENDIF
        IF (LLSLHDQUAD) THEN
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1) + FDQUAD1(ZDLO5)*ZWL1 &
           &            + FDQUAD2(ZDLO5)*ZWL2 + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ FDLAG1(ZDLO5)*ZWH1 &
         &            + FDLAG2(ZDLO5)*ZWH2 + FDLAG3(ZDLO5)*ZWH3
        PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
         & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)

        ILEVV=KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
        IF(ILEVV < IFLVM2.AND.&
         & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  
        ZDVER5=(PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+1))/&
         & (ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))

        IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
          ZD0=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV  )
          ZD1=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+1)
          ZD2=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)
          ZD3=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+3)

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
          PLEV(JROF,JLEV)=PLEV(JROF,JLEV) &
           & +(ZD0*(ZD2+ZD3)+ZD2*ZD3)*ZWH1*ZVCUICO_(J_,2,ILEVV) &
           & +(ZD0*(ZD1+ZD3)+ZD1*ZD3)*ZWH2*ZVCUICO_(J_,3,ILEVV) &
           & +(ZD0*(ZD1+ZD2)+ZD1*ZD2)*ZWH3*ZVCUICO_(J_,4,ILEVV)
        ELSE
          PVINTW(JROF,JLEV,1)=PVINTW(JROF,JLEV,1)
          PVINTW(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)
          PVINTW(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)
          PDVER(JROF,JLEV)=PDVER(JROF,JLEV) &
           & -PVINTW(JROF,JLEV,1) + PVINTW(JROF,JLEV,2)
        ENDIF

        PLEV(JROF,JLEV)=PLEV(JROF,JLEV) &
         & + PDVER(JROF,JLEV)/(ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  

      ENDDO
    ENDDO

  ENDIF

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical Hermite cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.

IF (KWIS == 104) THEN  !!! AD not supported !!!

  CALL ABOR1('ELASCAWAD: The option KWIS=104 is not supported by AD code')

ENDIF

!        1.05  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.
!              For vertical interpolation cubic B-spline
!              interpolation are used.  

IF (KWIS == 105) THEN !!! AD not supported !!!

  CALL ABOR1('ELASCAWAD: The option KWIS=105 is not supported by AD code')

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

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)

    ENDDO
  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  ! Following loop has been splitted for efficiency reasons (mainly
  ! to ease vectorization). The SLHD case is more complex and requires
  ! extra trajectories computation.
  IF (LLSLHD) THEN

    DO JLEV=1,KFLEV
      IF (KHOR == 0) ILEV=JLEV
      IF (KHOR == 1) ILEV=KFLDN
!CDIR NODEP
      DO JROF=KSTART,KPROF
        J_ = MOD(JROF+1-KSTART,KPDUP)+1

        ILAG=INT(PLAT5(JROF,JLEV))-1
        ILA=ILAG - NFRSTLOFF
        ILO =INT(PLON5(JROF,JLEV))-1

        ! trajectory
        ZDLO5=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)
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

        PCLOSLD(JROF,JLEV,1,1)=PCLOSLD(JROF,JLEV,1,1)+PCLOSLD(JROF,JLEV,1,2)
        PCLOSLD(JROF,JLEV,2,1)=PCLOSLD(JROF,JLEV,2,1)+PCLOSLD(JROF,JLEV,2,2)
        PCLOSLD(JROF,JLEV,3,1)=PCLOSLD(JROF,JLEV,3,1)+PCLOSLD(JROF,JLEV,3,2)
        PCLO(JROF,JLEV,1,1)=PCLO(JROF,JLEV,1,1)+PCLO(JROF,JLEV,1,2)
        PCLO(JROF,JLEV,2,1)=PCLO(JROF,JLEV,2,1)+PCLO(JROF,JLEV,2,2)
        PCLO(JROF,JLEV,3,1)=PCLO(JROF,JLEV,3,1)+PCLO(JROF,JLEV,3,2)
        !trajectory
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
         & +(ZWDS15-ZWA15)*PCLOSLD(JROF,JLEV,1,1) &
         & +(ZWDS25-ZWA25)*PCLOSLD(JROF,JLEV,2,1) &
         & +(ZWDS35-ZWA35)*PCLOSLD(JROF,JLEV,3,1)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,1,1) &
         & + PCLO(JROF,JLEV,1,1)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,2,1) &
         & + PCLO(JROF,JLEV,2,1)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLOSLD(JROF,JLEV,3,1) &
         & + PCLO(JROF,JLEV,3,1)
        ZWDS1=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,1,1)
        ZWDS2=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,2,1)
        ZWDS3=PKAPPA5(JROF,JLEV)*PCLOSLD(JROF,JLEV,3,1)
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
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1) + FDQUAD1(ZDLO5)*ZWL1 &
           &            + FDQUAD2(ZDLO5)*ZWL2 + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1) + FDLAG1(ZDLO5)*ZWH1 &
         &             + FDLAG2(ZDLO5)*ZWH2 + FDLAG3(ZDLO5)*ZWH3
        PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
         & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)

        ! trajectory 
        ZDLAT5=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)
        ZWH15=FLAG1(ZDLAT5)
        ZWH25=FLAG2(ZDLAT5)
        ZWH35=FLAG3(ZDLAT5)
        IF (LLSLHDQUAD) THEN
          ZWL15=FQUAD1(ZDLAT5)
          ZWL25=FQUAD2(ZDLAT5)
          ZWL35=FQUAD3(ZDLAT5)
        ELSEIF (LLSLHD_OLD) THEN
          ZWL25=ZDLAT5
          ZWL15=1.0_JPRB-ZWL25
          ZWL35=0.0_JPRB
        ENDIF
        ! trajectory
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
         & +(ZWDS15-ZWA15)*PCLASLD(JROF,JLEV,1) &
         & +(ZWDS25-ZWA25)*PCLASLD(JROF,JLEV,2) &
         & +(ZWDS35-ZWA35)*PCLASLD(JROF,JLEV,3)
        ZWA1=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,1) &
         & + PCLA(JROF,JLEV,1)
        ZWA2=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,2) &
         & + PCLA(JROF,JLEV,2)
        ZWA3=(1._JPRB-PKAPPA5(JROF,JLEV))*PCLASLD(JROF,JLEV,3) &
         & + PCLA(JROF,JLEV,3)
        ZWDS1=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,1)
        ZWDS2=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,2)
        ZWDS3=PKAPPA5(JROF,JLEV)*PCLASLD(JROF,JLEV,3)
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
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV) + FDQUAD1(ZDLAT5)*ZWL1 &
           &         + FDQUAD2(ZDLAT5)*ZWL2 + FDQUAD3(ZDLAT5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ENDIF
        PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV) + FDLAG1(ZDLAT5)*ZWH1 &
         &          + FDLAG2(ZDLAT5)*ZWH2 + FDLAG3(ZDLAT5)*ZWH3
        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

      ENDDO
    ENDDO

  ELSE ! case LLSLHD=.F

    DO JLEV=1,KFLEV
      IF (KHOR == 0) ILEV=JLEV
      IF (KHOR == 1) ILEV=KFLDN
!CDIR NODEP
      DO JROF=KSTART,KPROF
        J_ = MOD(JROF+1-KSTART,KPDUP)+1

        ILAG=INT(PLAT5(JROF,JLEV))-1
        ILA=ILAG - NFRSTLOFF
        ILO =INT(PLON5(JROF,JLEV))-1

        ZDLO5=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)

        PCLO(JROF,JLEV,1,1)=PCLO(JROF,JLEV,1,1)+PCLO(JROF,JLEV,1,2)
        PCLO(JROF,JLEV,2,1)=PCLO(JROF,JLEV,2,1)+PCLO(JROF,JLEV,2,2)
        PCLO(JROF,JLEV,3,1)=PCLO(JROF,JLEV,3,1)+PCLO(JROF,JLEV,3,2)
        IF (LLSLHDQUAD) THEN
          ZWA1=PCLO(JROF,JLEV,1,1)
          ZWA2=PCLO(JROF,JLEV,2,1)
          ZWA3=PCLO(JROF,JLEV,3,1)
          ZWH1=(1._JPRB-SLHDKMIN)*ZWA1
          ZWH2=(1._JPRB-SLHDKMIN)*ZWA2
          ZWH3=(1._JPRB-SLHDKMIN)*ZWA3
          ZWL1=SLHDKMIN*ZWA1
          ZWL2=SLHDKMIN*ZWA2
          ZWL3=SLHDKMIN*ZWA3
        ELSE
          ZWH1=PCLO(JROF,JLEV,1,1)
          ZWH2=PCLO(JROF,JLEV,2,1)
          ZWH3=PCLO(JROF,JLEV,3,1)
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
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1) + FDQUAD1(ZDLO5)*ZWL1 &
           &            + FDQUAD2(ZDLO5)*ZWL2 + FDQUAD3(ZDLO5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)-ZWL1+ZWL2
        ENDIF
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1) + FDLAG1(ZDLO5)*ZWH1 &
         &             + FDLAG2(ZDLO5)*ZWH2 + FDLAG3(ZDLO5)*ZWH3
        PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
         & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)

        ZDLAT5=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)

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
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV) + FDQUAD1(ZDLAT5)*ZWL1 &
           &         + FDQUAD2(ZDLAT5)*ZWL2 + FDQUAD3(ZDLAT5)*ZWL3
        ELSEIF (LLSLHD_OLD) THEN
          PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)-ZWL1+ZWL2
        ENDIF
        PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV) + FDLAG1(ZDLAT5)*ZWH1 &
         &          + FDLAG2(ZDLAT5)*ZWH2 + FDLAG3(ZDLAT5)*ZWH3
        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

      ENDDO
    ENDDO

  ENDIF

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAWAD',1,ZHOOK_HANDLE)
END SUBROUTINE ELASCAWAD
