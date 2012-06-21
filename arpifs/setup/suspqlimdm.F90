SUBROUTINE SUSPQLIMDM(PFTDAT,PFQDAT,PSPGP,PDQREF,&
                      &PDTREF,PQOLD,KLEVEL,KLEVI,PTMIN)

!**** *SUSPQLIMDM*  - Limit gridpoint Q to within 0-1 in relative humidity
!                     after correction above 300 hPa.

!**   Interface.
!     ----------
!        *CALL* *SUSPQLIMDM(.....)*

!     Externals.  SPEREE - spectral to grid-point transform
!     ----------

!     Modifications.
!     --------------
!        J.N. Thepaut : 96-07-03  original
!        F. Taillefer : 98-03-28  message passing implementation
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument LLPOLE in 'CALL SPEREE'.
!        R. El Khatib : 01-08-07 Pruning options
!        K.YESSAD     : 2003-05-16 Allow LSPLIT=T.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2   ,NPROMA
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD
USE YOMGEM   , ONLY : VBH      ,VAH      ,NGPTOT
USE YOMPHY   , ONLY : LNEIGE
USE YOMCT0   , ONLY : NPRGPEW
IMPLICIT NONE


! * DUMMY:
INTEGER_M,INTENT(IN) :: KLEVEL
INTEGER_M,INTENT(IN) :: KLEVI
REAL_B,INTENT(IN)    :: PFTDAT(NSPEC2)
REAL_B,INTENT(INOUT) :: PFQDAT(NSPEC2)
REAL_B,INTENT(IN)    :: PSPGP(NGPTOT)
REAL_B,INTENT(IN)    :: PDQREF(NGPTOT)
REAL_B,INTENT(IN)    :: PDTREF(NGPTOT)
REAL_B,INTENT(IN)    :: PQOLD(NSPEC2)
REAL_B,INTENT(OUT)   :: PTMIN(NGPTOT)

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZREET(NGPTOT), ZREEQ(NGPTOT), ZRQOLD(NGPTOT)
REAL_B :: ZPRSHO(NPROMA,0:NFLEVG)
REAL_B :: ZPRSFO(NPROMA,NFLEVG)
REAL_B :: ZFULLP(NPROMA)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IIND,IST,IEND,IPROF,JROF,JST

! * LOCAL REAL SCALARS:
REAL_B :: ZDELTA, ZDELTA1, ZDELTA2, ZESLEV, ZPRESS, ZQSAT, ZT, ZTMINI, ZTREF


#include "fcttrm.h"

!     ------------------------------------------------------------------
!*       1.  RE-ORDER AND CONVERT TO GRIDPOINT SPACE.
!            ---------------------------------------
IF(NPRGPEW > 1 ) THEN
  ! NPRGPEW > 1 has to be validated.
  CALL ABOR1 ('SUSPQLIMDM:(NPRGPEW > 1')
ENDIF

!*      1.1  TRANSFORM T, Q and Qold
CALL SPEREE(1,1,PFTDAT,ZREET)
CALL SPEREE(1,1,PFQDAT,ZREEQ)
IF (KLEVEL  <=  KLEVI) THEN
  CALL SPEREE(1,1,PQOLD,ZRQOLD)
ENDIF

!*     1.2 remplir TMIN
IF (KLEVEL  ==  KLEVI+1) THEN
  PTMIN = ZREET
ELSEIF (KLEVEL  <=  KLEVI) THEN
  PTMIN = MIN(PTMIN, ZREET)
ENDIF
!     ------------------------------------------------------------------
!*       2.  ADD TO UPPER AIR GRIDPOINT WORKFILE.
!            -----------------------------------

DO JST=1,NGPTOT,NPROMA

  IST=JST
  IEND=MIN(IST+NPROMA-1,NGPTOT)
  IPROF=IEND-IST+1

!*       2.1  FIND SURFACE PRESSURE

  DO JROF=IST,IEND
    ZPRSHO(JROF-IST+1,NFLEVG) = EXP(PSPGP(JROF))
  ENDDO

!*       2.2  COMPUTE PRESSURES OF ETA LEVELS

  CALL GPPRE(NPROMA,1,IPROF,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)

  ZFULLP(1:IPROF)=ZPRSFO(1:IPROF,KLEVEL)

!*       2.3   TREAT LEVELS SMALLER THAN ILEVI AND LIMIT ALL LEVELS

  DO JROF=1,IPROF
    IIND=JROF+IST-1
    ZT=ZREET(IIND)
    ZPRESS=ZFULLP(JROF)
    IF (LNEIGE) THEN
      ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-ZT))
    ELSE
      ZDELTA=_ZERO_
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
        ZDELTA1=_ZERO_
        ZDELTA2=_ZERO_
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
END SUBROUTINE SUSPQLIMDM
