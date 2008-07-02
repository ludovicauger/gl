!ocl list_copy(32,IADDR)
!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVCUICO)
SUBROUTINE ELASCAWTL(&
 ! --- INPUT -------------------------------------------------
 & KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,&
 & PLON,PLAT,PLEV,&
 & PLON5,PLAT5,PLEV5,&
 & PVETAF,PVETAH,KVAUT,&
 & PVCUICO,KRLEVX,PVRLEVX,&
 ! --- OUTPUT ------------------------------------------------
 & PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW,&
 & PDLAT5,PCLA5,PDLO5,PDVER5,PVINTW5,&
 ! --- INPUT-TEST --------------------------------------------
 & CDLOCK)  

!**** *ELASCAWTL  -  semi-Lagrangian scheme:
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
!        *CALL* *ELASCAWTL( ... )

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
!          PLON    - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUNG;NDLON>)
!          PLAT    - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSAG;NDGENG>)
!          PLEV    - vertical coordinate of the interpolation point.
!  ------------------- Trajectory vriables -------------------------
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

!        OUTPUT:
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!                    Hermite interpolations or 12 points interpolations.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights
!  ------------------- Trajectory vriables -------------------------
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights
!  -----------------------------------------------------------------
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
!        Called by LARCINATL

!     Reference.
!     ----------

!     Author.
!     -------
!        F. VANA, being inspired by LASCAWTL
!        * ALADIN/LACE *

!     Modifications.
!     --------------
!        Original : JUNE 2006.
!        Modifications:
!        Modified 04-Sep-2006 : F. Vana - optim. reducing bank conflicts
!        Modified 02-Jun-2008 : A. Bogatchev - USE YOMLASCAW et c.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF
USE YOMMASK  , ONLY : MASK_SL2, LSLONDEM_ACTIVE, MASK_SL2A, LNEW_MASK_SL
USE YOMLASCAW, ONLY : KPDUP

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBUFP(KGLN:KGLX) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV)  ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUT(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA5(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO5(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW5(KPROMB,KFLEV,2:4) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IDLUN1, IDLUX1, IFLVM2, ILA, ILA1, ILA2, ILA3,&
 & ILAG, ILEV, ILEVV, ILO, JLAT, JLEV, JROF  

REAL(KIND=JPRB) :: ZD1, ZD2, ZD3, ZD4, ZDA, ZDB, ZDC, ZDD, ZFAC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: J_, JK_
INTEGER(KIND=JPIM) :: IADDR_(KPDUP,KGLN:KGLX)
REAL(KIND=JPRB)    :: ZVETAF_(KPDUP,0:KFLEV+1) 
REAL(KIND=JPRB)    :: ZVCUICO_(KPDUP,2:4,0:KFLEV-1)

!     ----------------------------------------------------------------

#include "abor1.intfb.h"

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAWTL',0,ZHOOK_HANDLE)

!     ----------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'ELASCAWTL') CALL ABOR1('ELASCAWTL: BAD NUMBER OF ARGUMENTS!')

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)
ENDDO

DO J_ = 1, KPDUP 
DO JK_ = KGLN, KGLX
  IADDR_(J_,JK_)=IADDR(JK_)
ENDDO
ENDDO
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
!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT5(JROF,JLEV)=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)
      ILO=INT(PLON5(JROF,JLEV))-1
      PDLO5(JROF,JLEV,0:3)=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,0:3)=PLON(JROF,JLEV)

      ILEV  =KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      KLEV(JROF,JLEV)=ILEV

      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEV+1))/&
       & (ZVETAF_(J_,ILEV+2)-ZVETAF_(J_,ILEV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETAF_(J_,ILEV+2)-ZVETAF_(J_,ILEV+1))  

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL) THEN
          MASK_SL2A(KL0(JROF,JLEV,1))=2
          MASK_SL2A(KL0(JROF,JLEV,2))=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,1) )=4
          MASK_SL2(KL0(JROF,JLEV,2) )=4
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
      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT5(JROF,JLEV)=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)
      ILO=INT(PLON5(JROF,JLEV))-1
      PDLO5(JROF,JLEV,1:2)=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1:2)=PLON(JROF,JLEV)

      ILEVV =KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV

      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+1))/&
       & (ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(KL0(JROF,JLEV,1))=2
          MASK_SL2A(KL0(JROF,JLEV,2))=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,1))=4
          MASK_SL2(KL0(JROF,JLEV,2))=4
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

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,KPDUP)+1
      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT5(JROF,JLEV)=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)
      ZDA=PLAT5(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-1.0_JPRB
      ZDC=ZDA-2.0_JPRB
      ZDD=ZDA-3._JPRB
      PCLA5(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.0_JPRB
      PCLA5(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.0_JPRB
      PCLA5(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB
      PCLA(JROF,JLEV,2)= (ZDC*ZDD+ZDA*(ZDC+ZDD))*PLAT(JROF,JLEV)/2.0_JPRB
      PCLA(JROF,JLEV,3)=-(ZDB*ZDD+ZDA*(ZDB+ZDD))*PLAT(JROF,JLEV)/2.0_JPRB
      PCLA(JROF,JLEV,4)= (ZDB*ZDC+ZDA*(ZDB+ZDC))*PLAT(JROF,JLEV)/6.0_JPRB

      ILO=INT(PLON5(JROF,JLEV))-1
      PDLO5(JROF,JLEV,0:3)=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,0:3)=PLON(JROF,JLEV)

      ILEVV=KVAUT(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER5(JROF,JLEV)=(PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+1))/&
       & (ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  
      PDVER(JROF,JLEV)=PLEV(JROF,JLEV)/(ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  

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

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(KL0(JROF,JLEV,0))=2
          MASK_SL2(KL0(JROF,JLEV,1))=4
          MASK_SL2(KL0(JROF,JLEV,2))=4
          MASK_SL2A(KL0(JROF,JLEV,3))=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,0))=4
          MASK_SL2(KL0(JROF,JLEV,1))=4
          MASK_SL2(KL0(JROF,JLEV,2))=4
          MASK_SL2(KL0(JROF,JLEV,3))=4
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
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        J_ = MOD(JROF+1-KSTART,KPDUP)+1
        ZD1=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV  )
        ZD2=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+1)
        ZD3=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)
        ZD4=PLEV5(JROF,JLEV)-ZVETAF_(J_,ILEVV+3)
        PVINTW5(JROF,JLEV,2)=ZD1    *ZD3*ZD4*ZVCUICO_(J_,2,ILEVV)
        PVINTW5(JROF,JLEV,3)=ZD1*ZD2    *ZD4*ZVCUICO_(J_,3,ILEVV)
        PVINTW5(JROF,JLEV,4)=ZD1*ZD2*ZD3    *ZVCUICO_(J_,4,ILEVV)
        PVINTW(JROF,JLEV,2)=(ZD1*(ZD3+ZD4)+ZD3*ZD4)*PLEV(JROF,JLEV)*ZVCUICO_(J_,2,ILEVV)
        PVINTW(JROF,JLEV,3)=(ZD1*(ZD2+ZD4)+ZD2*ZD4)*PLEV(JROF,JLEV)*ZVCUICO_(J_,3,ILEVV)
        PVINTW(JROF,JLEV,4)=(ZD1*(ZD2+ZD3)+ZD2*ZD3)*PLEV(JROF,JLEV)*ZVCUICO_(J_,4,ILEVV)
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
!              + vertical Hermite cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.

IF (KWIS == 104) THEN  !!! TL not supported !!!

  CALL ABOR1('ELASCAWTL: The option KWIS=104 is not supported by TL code')

ENDIF

!        1.05  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.
!              For vertical interpolation cubic B-spline
!              interpolation are used.  

IF (KWIS == 105) THEN !!! TL not supported !!!

  CALL ABOR1('ELASCAWTL: The option KWIS=105 is not supported by TL code')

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
      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT5(JROF,JLEV)=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)
      ILO=INT(PLON5(JROF,JLEV))-1
      PDLO5(JROF,JLEV,1:2)=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1:2)=PLON(JROF,JLEV)

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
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
      J_ = MOD(JROF+1-KSTART,KPDUP)+1

      ILAG=INT(PLAT5(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT5(JROF,JLEV)=PLAT5(JROF,JLEV)-REAL(ILAG+1,JPRB)
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)
      ZDA=PLAT5(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-1.0_JPRB
      ZDC=ZDA-2.0_JPRB
      ZDD=ZDA-3._JPRB
      PCLA5(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.0_JPRB
      PCLA5(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.0_JPRB
      PCLA5(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB
      PCLA(JROF,JLEV,2)= (ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)/2.0_JPRB
      PCLA(JROF,JLEV,3)=-(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)/2.0_JPRB
      PCLA(JROF,JLEV,4)= (ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)/6.0_JPRB

      ILO =INT(PLON5(JROF,JLEV))-1
      PDLO5(JROF,JLEV,0:3)=PLON5(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,0:3)=PLON(JROF,JLEV)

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

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEV

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0))=4
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
        MASK_SL2(KL0(JROF,JLEV,3))=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAWTL',1,ZHOOK_HANDLE)
END SUBROUTINE ELASCAWTL
