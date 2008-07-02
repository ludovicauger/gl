!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVCUICO)
SUBROUTINE ELASCAWAD(&
 ! --- INPUT -------------------------------------------------
 & KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,&
 ! --- OUTPUT (input in TL) ----------------------------------
 & PLON,PLAT,PLEV,&
 ! --- INPUT -------------------------------------------------
 & PLON5,PLAT5,PLEV5,&
 & PVETAF,PVETAH,KVAUT,&
 & PVCUICO,KRLEVX,PVRLEVX,&
 ! --- INPUT (output in TL) ----------------------------------
 & PDLAT,PCLA,PDLO,&
 ! --- OUTPUT ------------------------------------------------
 & PDVER,PVINTW,&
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
!          KBUFP   - position of the latitudes in the buffer.
!          KWIS    - kind of interpolation.
!          KHOR    - 0: Horizontal interpolation for each level
!                       of a 3D variable.
!                    1: Interpolation for all origin points corresponding
!                       to a final point of a 2D variable.
!  ------------------- Trajectory variables ------------------------
!          PLON5   - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUNG;NDLON>)
!          PLAT5   - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSAG;NDGENG>)
!          PLEV5   - vertical coordinate of the interpolation point.
!  -----------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels.
!          KVAUT   - Help table for vertical box search: gives the number
!                    of the layer or interlayer immediately above eta.
!          PVCUICO - Denominators of the vertical cubic interpolation coef.
!          KRLEVX  - Dimension of KVAUT.
!          PVRLEVX - REAL(KRLEVX).
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.

!        OUTPUT:
!          PLON    - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUNG;NDLON>)
!          PLAT    - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSAG;NDGENG>)
!          PLEV    - vertical coordinate of the interpolation point.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights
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

!     02-Jun-2008 A. Bogatchev - USE YOMLASCAW et c.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : NFRSTLOFF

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KBUFP(KGLN:KGLX) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON5(KPROMB,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV)  ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUT(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMB,KFLEV,2:4) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDLUN1, IDLUX1, IFLVM2, ILA,&
 & ILAG, ILEV, ILEVV, JLEV, JROF  

REAL(KIND=JPRB) :: ZD1, ZD2, ZD3, ZD4, ZDA, ZDB, ZDC, ZDD, ZFAC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: J_
REAL(KIND=JPRB)    :: ZVETAF_(KPDUP,0:KFLEV+1) 
REAL(KIND=JPRB)    :: ZVCUICO_(KPDUP,2:4,0:KFLEV-1)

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

DO J_ = 1, KPDUP 
  ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZVCUICO_(J_,2,0:KFLEV-1)=PVCUICO(2,0:KFLEV-1)
  ZVCUICO_(J_,3,0:KFLEV-1)=PVCUICO(3,0:KFLEV-1)
  ZVCUICO_(J_,4,0:KFLEV-1)=PVCUICO(4,0:KFLEV-1)
ENDDO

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
      PDLAT(JROF,JLEV)=0.0_JPRB

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
       & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)
      PDLO(JROF,JLEV,0:3)=0.0_JPRB

      ILEV  =KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      PLEV(JROF,JLEV) = PLEV(JROF,JLEV) + &
       & PDVER(JROF,JLEV)/(ZVETAF_(J_,ILEV+2)-ZVETAF_(J_,ILEV+1))  
      PDVER(JROF,JLEV)=0.0_JPRB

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
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)
      PDLAT(JROF,JLEV)=0.0_JPRB

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)
      PDLO(JROF,JLEV,1:2)=0.0_JPRB

      ILEVV =KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/ &
       & (ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  
      PDVER(JROF,JLEV)=0.0_JPRB

    ENDDO
  ENDDO

ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)
      PDLAT(JROF,JLEV)=0.0_JPRB

      ZDA=PLAT5(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-1.0_JPRB
      ZDC=ZDA-2.0_JPRB
      ZDD=ZDA-3._JPRB
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV) &
       & +(ZDC*ZDD+ZDA*(ZDC+ZDD))*PCLA(JROF,JLEV,2)/2.0_JPRB &
       & -(ZDB*ZDD+ZDA*(ZDB+ZDD))*PCLA(JROF,JLEV,3)/2.0_JPRB &
       & +(ZDB*ZDC+ZDA*(ZDB+ZDC))*PCLA(JROF,JLEV,4)/6.0_JPRB
      PCLA(JROF,JLEV,2:4)=0.0_JPRB

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
       & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)
      PDLO(JROF,JLEV,0:3)=0.0_JPRB

      ILEVV=KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV  )
        ZD2=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+1)
        ZD3=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)
        ZD4=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+3)
        PLEV(JROF,JLEV)=PLEV(JROF,JLEV) &
         & +(ZD1*(ZD3+ZD4)+ZD3*ZD4)*PVINTW(JROF,JLEV,2)*ZVCUICO_(J_,2,ILEVV) &
         & +(ZD1*(ZD2+ZD4)+ZD2*ZD4)*PVINTW(JROF,JLEV,3)*ZVCUICO_(J_,3,ILEVV) &
         & +(ZD1*(ZD2+ZD3)+ZD2*ZD3)*PVINTW(JROF,JLEV,4)*ZVCUICO_(J_,4,ILEVV)
      ELSE
        PDVER(JROF,JLEV)=PDVER(JROF,JLEV) &
         & -PVINTW(JROF,JLEV,2) + PVINTW(JROF,JLEV,3)
      ENDIF
      PVINTW(JROF,JLEV,2:4)=0.0_JPRB

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV) &
       & + PDVER(JROF,JLEV)/(ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  
      PDVER(JROF,JLEV)=0.0_JPRB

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
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)
      PDLAT(JROF,JLEV)=0.0_JPRB

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)
      PDLO(JROF,JLEV,1:2)=0.0_JPRB

    ENDDO
  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)
      PDLAT(JROF,JLEV)=0.0_JPRB

      ZDA=PLAT5(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-1.0_JPRB
      ZDC=ZDA-2.0_JPRB
      ZDD=ZDA-3._JPRB
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV) &
       & +(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PCLA(JROF,JLEV,2)/2.0_JPRB &
       & -(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PCLA(JROF,JLEV,3)/2.0_JPRB &
       & +(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PCLA(JROF,JLEV,4)/6.0_JPRB
      PCLA(JROF,JLEV,2:4)=0.0_JPRB

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+PDLO(JROF,JLEV,0)+ &
       & PDLO(JROF,JLEV,1)+PDLO(JROF,JLEV,2)+PDLO(JROF,JLEV,3)
      PDLO(JROF,JLEV,0:3)=0.0_JPRB

    ENDDO
  ENDDO

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAWAD',1,ZHOOK_HANDLE)
END SUBROUTINE ELASCAWAD
