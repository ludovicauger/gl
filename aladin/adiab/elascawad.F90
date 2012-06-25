!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVCUICO)
SUBROUTINE ELASCAWAD(&
 ! --- INPUT -------------------------------------------------
 & KPROMB,KST,KPROF,KFLEV,&
 & KDLUN,KDLUX,&
 & KFLDN,KWIS,KHOR,&
 & LDSLHD,LDSLHDQUAD,&
 ! --- OUTPUT (input in TL) ----------------------------------
 & PLON,PLAT,PLEV,PKAPPA,&
 ! --- INPUT -------------------------------------------------
 & PLON5,PLAT5,PLEV5,PKAPPA5,&
 & PVETAF,KVAUT,&
 & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,&
 ! --- INPUT/OUTPUT (output in TL) ---------------------------
 & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,&
 & PDVER,PVINTW,PVINTWSLD)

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
!          KPROMB  - horizontal dimension for interpolation point quantities.
!          KST     - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KDLUN   - the right edge of C+I zone of LAM area
!          KDLUX   - the left  edge of C+I zone of LAM area
!          KFLDN   - number of the first field.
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
!        F. VANA, being inspired by LASCAWTL/AD
!        * ALADIN/LACE *

!     Modifications.
!     --------------
!        Original : SEPTEMBER 2006.
!        Modifications:
!        02-Jun-2008 A. Bogatchev - USE YOMLASCAW et c.
!        F. Vana  23-Jul-2008 : weights driven interpolation (including SLHD)
!        K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!        K. Yessad + F. Vana (Feb 2009): split loops, rewrite in a shorter way.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMMP    , ONLY : NFRSTLOFF
USE YOMDYNA  , ONLY : LSLHD_OLD
USE YOMLASCAW, ONLY : KPDUP
USE YOMPLDSW , ONLY : LOPT_SCALAR

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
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

!     ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDLUN1, IDLUX1, IFLVM2, ILA, ILO,&
 & ILAG, ILEV, ILEVV, JLEV, JROF, IJ_, J_
INTEGER(KIND=JPIM) :: IILEV(KPROMB)

REAL(KIND=JPRB) :: ZFAC, ZDLAT5(KPROMB), ZDLO5(KPROMB), ZDVER5(KPROMB)

LOGICAL :: LLT_SLHD(3),LLSLHD,LLSLHDQUAD,LLSLHD_OLD

REAL(KIND=JPRB)    :: ZVETAF_(KPDUP,0:KFLEV+1) 
REAL(KIND=JPRB)    :: ZVCUICO_(KPDUP,4,0:KFLEV-1)
REAL(KIND=JPRB)    :: ZVSLD_(KPDUP,3,0:KFLEV-1)
REAL(KIND=JPRB)    :: ZVSLDW_(KPDUP,3,3,0:KFLEV-1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------

#include "abor1.intfb.h"
#include "lascaw_clo_ad.intfb.h"
#include "lascaw_vintw_ad.intfb.h"

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAWAD',0,ZHOOK_HANDLE)

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! cases relevant for SLHD scheme (switches LSLHD, LSLHDQUAD are
! deactivated during computation of medium points in LAPINEA)
! Note that KWIS=104 and KWIS=105 are not yet supported by TL/AD models
LLSLHD=LDSLHD.AND. &
 & (KWIS==103.OR.KWIS==203)
LLSLHDQUAD=LDSLHDQUAD.AND. &
 & (KWIS==103.OR.KWIS==203)

! switch for old SLHD scheme
LLSLHD_OLD=LLSLHD.AND.LSLHD_OLD

LLT_SLHD(1)=LLSLHD
LLT_SLHD(2)=LLSLHDQUAD
LLT_SLHD(3)=LLSLHD_OLD

DO J_ = 1, KPDUP 
  ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZVCUICO_(J_,2,0:KFLEV-1)=PVCUICO(2,0:KFLEV-1)
  ZVCUICO_(J_,3,0:KFLEV-1)=PVCUICO(3,0:KFLEV-1)
  ZVCUICO_(J_,4,0:KFLEV-1)=PVCUICO(4,0:KFLEV-1)
ENDDO
IF (LLSLHDQUAD) THEN
  DO J_ = 1, KPDUP 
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
IF (LLSLHD) THEN
  DO J_ = 1, KPDUP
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

    ! * AD calculation of linear weights.
!CDIR NODEP
    DO JROF=KST,KPROF
      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
       & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)

      ILEV  =KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(IJ_,ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      PLEV(JROF,JLEV) = PLEV(JROF,JLEV) + &
       & PDVER(JROF,JLEV)/(ZVETAF_(IJ_,ILEV+2)-ZVETAF_(IJ_,ILEV+1))  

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

    ! * AD calculation of linear weights. 
!CDIR NODEP
    DO JROF=KST,KPROF
      IJ_ = MOD(JROF+1-KST,KPDUP)+1

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)

      ILEVV =KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(IJ_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/ &
       & (ZVETAF_(IJ_,ILEVV+2)-ZVETAF_(IJ_,ILEVV+1))  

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

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * AD of calculation of linear weights: trajectory.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      ZDLAT5(JROF)=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ILO=INT(PLON5(JROF,JLEV))-1
      ZDLO5(JROF)=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)

      ILEVV=KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(IJ_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1

      IILEV(JROF)=ILEVV
      ZDVER5(JROF)=(PLEV5(JROF,JLEV)-ZVETAF_(IJ_,ILEVV+1))/&
       & (ZVETAF_(IJ_,ILEVV+2)-ZVETAF_(IJ_,ILEVV+1))

    ENDDO

    ! * AD of calculation of PVINTW and PVINTWSLD:
    CALL LASCAW_VINTW_AD(KPROMB,KFLEV,1,KST,KPROF,LLT_SLHD,IILEV,&
    & PLEV(1,JLEV),PDVER(1,JLEV),PKAPPA(1,JLEV),PVETAF,ZVCUICO_,ZVSLD_,ZVSLDW_,&
    & PLEV5(1,JLEV),ZDVER5,PKAPPA5(1,JLEV),&
    & PVINTW(1:KPROMB,JLEV:JLEV,1:3),PVINTWSLD(1:KPROMB,JLEV:JLEV,1:3))

    ! * AD of calculation of PCLO and PCLOSLD:
    CALL LASCAW_CLO_AD(KPROMB,KST,KPROF,LLT_SLHD,PDLO(1,JLEV,2),PKAPPA(1,JLEV),&
     & ZDLO5,PKAPPA5(1,JLEV),&
     & PCLO(1:KPROMB,JLEV:JLEV,1:3,2:2),PCLOSLD(1:KPROMB,JLEV:JLEV,1:3,2:2))
    CALL LASCAW_CLO_AD(KPROMB,KST,KPROF,LLT_SLHD,PDLO(1,JLEV,1),PKAPPA(1,JLEV),&
     & ZDLO5,PKAPPA5(1,JLEV),&
     & PCLO(1:KPROMB,JLEV:JLEV,1:3,1:1),PCLOSLD(1:KPROMB,JLEV:JLEV,1:3,1:1))

    ! * AD of calculation of PCLA and PCLASLD:
    CALL LASCAW_CLO_AD(KPROMB,KST,KPROF,LLT_SLHD,&
     & PDLAT(1,JLEV),PKAPPA(1,JLEV),ZDLAT5,PKAPPA5(1,JLEV),&
     & PCLA(1:KPROMB,JLEV:JLEV,1:3),PCLASLD(1:KPROMB,JLEV:JLEV,1:3))

    ! * AD of calculation of linear weights: increment.
!CDIR NODEP
    DO JROF=KST,KPROF

      IJ_ = MOD(JROF+1-KST,KPDUP)+1
      PLEV(JROF,JLEV)=PLEV(JROF,JLEV) + &
       & PDVER(JROF,JLEV)/(ZVETAF_(IJ_,IILEV(JROF)+2)-ZVETAF_(IJ_,IILEV(JROF)+1))  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
       & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)

      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

    ENDDO
  ENDDO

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

    ! * AD calculation of linear weights.
!CDIR NODEP
    DO JROF=KST,KPROF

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

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    ! * AD of calculation of linear weights: trajectory.
!CDIR NODEP
    DO JROF=KST,KPROF

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      ZDLAT5(JROF)=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)

      ILO=INT(PLON5(JROF,JLEV))-1
      ZDLO5(JROF)=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)

    ENDDO

    ! * AD of calculation of PCLO and PCLOSLD:
    CALL LASCAW_CLO_AD(KPROMB,KST,KPROF,LLT_SLHD,PDLO(1,JLEV,2),PKAPPA(1,JLEV),&
     & ZDLO5,PKAPPA5(1,JLEV),&
     & PCLO(1:KPROMB,JLEV:JLEV,1:3,2:2),PCLOSLD(1:KPROMB,JLEV:JLEV,1:3,2:2))
    CALL LASCAW_CLO_AD(KPROMB,KST,KPROF,LLT_SLHD,PDLO(1,JLEV,1),PKAPPA(1,JLEV),&
     & ZDLO5,PKAPPA5(1,JLEV),&
     & PCLO(1:KPROMB,JLEV:JLEV,1:3,1:1),PCLOSLD(1:KPROMB,JLEV:JLEV,1:3,1:1))

    ! * AD of calculation of PCLA and PCLASLD:
    CALL LASCAW_CLO_AD(KPROMB,KST,KPROF,LLT_SLHD,&
     & PDLAT(1,JLEV),PKAPPA(1,JLEV),ZDLAT5,PKAPPA5(1,JLEV),&
     & PCLA(1:KPROMB,JLEV:JLEV,1:3),PCLASLD(1:KPROMB,JLEV:JLEV,1:3))

    ! * AD of calculation of linear weights: increment.
!CDIR NODEP
    DO JROF=KST,KPROF

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
       & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)

      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)

    ENDDO
  ENDDO

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAWAD',1,ZHOOK_HANDLE)
END SUBROUTINE ELASCAWAD
