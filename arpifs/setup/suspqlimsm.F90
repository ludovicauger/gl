SUBROUTINE SUSPQLIMSM(PFTDAT,PFQDAT,PSPGP,PDQREF,&
                      &PDTREF,PQOLD,KLEVEL,KLEVI,PTMIN)

!**** *SUSPQLIMSM*  - Limit gridpoint Q to within 0-1 in relative humidity
!                     after correction above 300 hPa.

!**   Interface.
!     ----------
!        *CALL* *SUSPQLIMSM(.....)*

!     Externals.  SPEREE - spectral to grid-point transform
!     ----------

!     Modifications.
!     --------------
!        J.N. Thepaut : 96-07-03  original
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument LLPOLE in 'CALL SPEREE'.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NFLEV    ,NSPEC    ,NDLON
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD
USE YOMDYN   , ONLY : NLOSP
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,NBDYSZ
USE YOMPHY   , ONLY : LNEIGE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVEL
INTEGER_M :: KLEVI



REAL_B :: PFTDAT(2*NSPEC), PFQDAT(2*NSPEC), PSPGP(NBDYSZ)
REAL_B :: PDQREF(NBDYSZ), PDTREF(NBDYSZ)
REAL_B :: PQOLD(2*NSPEC)
REAL_B :: PTMIN(NBDYSZ)


REAL_B :: ZREET(NBDYSZ), ZREEQ(NBDYSZ), ZRQOLD(NBDYSZ)
REAL_B :: ZPRSHO(NDLON,0:NFLEV)
REAL_B :: ZPRSFO(NDLON,NFLEV)
REAL_B :: ZFULLP(0:NDLON+2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IIND, ILON, JGL, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZDELTA, ZDELTA1, ZDELTA2, ZESLEV, ZPRESS, ZQSAT, ZT, ZTMINI, ZTREF


#include "fcttrm.h"

!     ------------------------------------------------------------------
!*       1.  RE-ORDER AND CONVERT TO GRIDPOINT SPACE.
!            ---------------------------------------

!*      1.1  TRANSFORM T, Q and Qold

CALL SPEREE(1,1,PFTDAT,ZREET)
CALL SPEREE(1,1,PFQDAT,ZREEQ)
IF (KLEVEL  <=  KLEVI) THEN
  CALL SPEREE(1,1,PQOLD,ZRQOLD)
ENDIF

DO JGL=1,NDGL
  ZREET(0+NSTAGP(JGL))            = ZREET(NLOEN(JGL)+NSTAGP(JGL))
  ZREET(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREET(1+NSTAGP(JGL))
  ZREET(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREET(2+NSTAGP(JGL))
  ZREEQ(0+NSTAGP(JGL))            = ZREEQ(NLOEN(JGL)+NSTAGP(JGL))
  ZREEQ(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREEQ(1+NSTAGP(JGL))
  ZREEQ(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREEQ(2+NSTAGP(JGL))
  IF (KLEVEL  <=  KLEVI) THEN
    ZRQOLD(0+NSTAGP(JGL))          = ZRQOLD(NLOEN(JGL)+NSTAGP(JGL))
    ZRQOLD(NLOEN(JGL)+1+NSTAGP(JGL)) = ZRQOLD(1+NSTAGP(JGL))
    ZRQOLD(NLOEN(JGL)+2+NSTAGP(JGL)) = ZRQOLD(2+NSTAGP(JGL))
  ENDIF
ENDDO

!*     1.2 remplir TMIN
IF (KLEVEL  ==  KLEVI+1) THEN
  PTMIN = ZREET
ELSEIF (KLEVEL  <=  KLEVI) THEN
  PTMIN = MIN(PTMIN, ZREET)
ENDIF
!     ------------------------------------------------------------------
!*       2.  ADD TO UPPER AIR GRIDPOINT WORKFILE.
!            -----------------------------------

DO JGL=1,NDGL

!*       2.1  FIND SURFACE PRESSURE

  IF (NLOSP == 1) THEN
    DO JLON=1,NLOEN(JGL)
      ZPRSHO(JLON,NFLEV) = PSPGP(JLON+NSTAGP(JGL))
    ENDDO
  ELSE
    DO JLON=1,NLOEN(JGL)
      ZPRSHO(JLON,NFLEV) = EXP(PSPGP(JLON+NSTAGP(JGL)))
    ENDDO
  ENDIF

!*       2.2  COMPUTE PRESSURES OF ETA LEVELS

  ILON=NLOEN(JGL)
  CALL GPPRE(NDLON,1,ILON,NFLEV,VAH,VBH,ZPRSHO,ZPRSFO)

  DO JLON=1,ILON
    ZFULLP(JLON)=ZPRSFO(JLON,KLEVEL)
  ENDDO
  ZFULLP(0)=ZPRSFO(NLOEN(JGL),KLEVEL)
  ZFULLP(NLOEN(JGL)+1)=ZPRSFO(1,KLEVEL)
  ZFULLP(NLOEN(JGL)+2)=ZPRSFO(2,KLEVEL)

!*      2.3   TREAT LEVELS SMALLER THAN ILEVI AND LIMIT ALL LEVELS

  DO JLON=0,NLOEN(JGL)+2
    IIND=JLON+NSTAGP(JGL)
    ZT=ZREET(IIND)
    ZPRESS=ZFULLP(JLON)
    IF (LNEIGE) THEN
      ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-ZT))
    ELSE
      ZDELTA=0._JPRB
    ENDIF
    ZESLEV=FOEW(ZT,ZDELTA)
    ZQSAT=FOQS(ZESLEV/ZPRESS)

    IF(KLEVEL <= KLEVI) THEN
      ZTMINI = PTMIN(IIND)
      ZTREF = PDTREF(IIND)
      IF (LNEIGE) THEN
        ZDELTA1=MAX(_ZERO_,SIGN(_ONE_,RTT-ZTMINI))
        ZDELTA2=MAX(_ZERO_,SIGN(_ONE_,RTT-ZTREF))
      ELSE
        ZDELTA1=0._JPRB
        ZDELTA2=0._JPRB
      ENDIF

      ZREEQ(IIND)=ZRQOLD(IIND) + FOEW(ZTMINI,ZDELTA1) /&
       &FOEW(ZTREF,ZDELTA2) * PDQREF(IIND)
    ENDIF

!*            LIMIT VALUES

    ZREEQ(IIND)=MAX(_ZERO_,MIN(ZREEQ(IIND),ZQSAT))
  ENDDO
ENDDO

!*       2.4  TRANSFORM BACK Q TO SPECTRAL SPACE.

CALL REESPE(1,1,PFQDAT,ZREEQ)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SUSPQLIMSM
