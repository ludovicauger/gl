SUBROUTINE SUEQLIMSAT

!**** *SUEQLIMSAT*  - Limit gridpoint Q to within 0-1 in relative humidity
!                     after conversion to gridpoint space, 
!                     then go back and resume run
!     adapted from rdfpinc and suspqlimdm

!**   Interface.
!     ----------
!        *CALL* *SUEQLIMSAT*

!     Externals.  ESPEREE/EREESPE - spectral to grid-point transform
!     ----------  GPNORM3 - compute gridpoint norms to verify the in/output

!     Original: Claude Fischer  *Meteo-France*

!     Modifications.
!     --------------
!     2004-09-27: Original
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RALPD    ,RBETD    ,RGAMD  
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2   ,NPROMA   ,NGPBLKS
USE YOMGEM   , ONLY : VBH      ,VAH      ,NGPTOT
USE YOMPHY   , ONLY : LNEIGE
USE YOMCT0   , ONLY : LSPRT    ,LCANARI  ,NPRGPEW  ,LELAM
USE YOMCT0B  , ONLY : LECMWF
USE YOMSP    , ONLY : SPT      ,SPQ      ,SPSP
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ
USE YOMMP    , ONLY : NPSP
USE YOMCMA   , ONLY : NRESUPD
USE YOMVAR   , ONLY : NUPTRA
USE YOMJG    , ONLY : LJB_NONLINEAR_CVHUM

IMPLICIT NONE

! * DUMMY:

! * LOCAL:
REAL(KIND=JPRB) :: ZSPGP(NGPTOT)
INTEGER(KIND=JPIM):: JLEVEL, ILEVI, IIND, IST, IEND, IPROF, JST, JROF
INTEGER(KIND=JPIM):: JGFL, IBLKS
REAL(KIND=JPRB) :: ZGFL(NPROMA,NFLEVG,YGFL%NDIM0,NGPBLKS)
!abREAL(KIND=JPRB) :: ZREET(NGPTOT,NFLEVL), ZREEQ(NGPTOT,NFLEVL)
REAL(KIND=JPRB) :: ZREET(NGPTOT,NFLEVG), ZREEQ(NGPTOT,NFLEVG)
REAL(KIND=JPRB) :: ZPRSHO(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZPRSFO(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZFULLP(NPROMA)
REAL(KIND=JPRB) :: ZDELTA, ZDELTA1, ZDELTA2, ZESLEV
REAL(KIND=JPRB) :: ZPRESS, ZQSAT, ZT, ZTMINI, ZTREF
REAL(KIND=JPRB) :: ZPTEST, ZPREF
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL :: LLCOR,  LLSPRT
LOGICAL :: LLREQIN(YGFL%NUMFLDS)

#include "abor1.intfb.h"
#include "gppre.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm3.intfb.h"
#include "especrt.intfb.h"

#include "fcttrm.h"


!     ------------------------------------------------------------------


!     ------------------------------------------------------------------
!*       1.  RE-ORDER AND CONVERT TO GRIDPOINT SPACE.
!            ---------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEQLIMSAT',0,ZHOOK_HANDLE)
IF(NPRGPEW > 1 ) THEN
 ! NPRGPEW > 1 has to be validated.
!ab   CALL ABOR1 ('SUEQLIMSAT: NPRGPEW > 1')
ENDIF
IF(.NOT.LELAM) THEN
  CALL ABOR1 ('SUEQLIMSAT: ONLY LAM CASE IS CODED')
ENDIF

LLCOR=.NOT.YQ%LGP .AND..NOT.LECMWF.AND..NOT.(LCANARI.AND.NRESUPD>1)
! inactive so far, since we don't have the increment but only the full analysis
LLCOR=.FALSE.

WRITE(NULOUT,*) ' SUEQLIMSAT: NORMS OF HIGH-RES ANALYSIS'
CALL SPNORM(0)
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LGP) THEN
    WRITE(NULOUT,'(A)') YGFLC(JGFL)%CNAME
    CALL GPNORM3 (GFL,YGFL%NDIM,JGFL)
  ENDIF
ENDDO

!*      1.1  TRANSFORM T, Q, SP
!abCALL ESPEREE(NFLEVL,NFLEVL,SPT,ZREET)
CALL ESPEREE(NFLEVL,NFLEVG,SPT,ZREET)

IF (YQ%LGP) THEN

  IBLKS=0
  DO JST=1,NGPTOT,NPROMA
    IST=JST
    IEND=MIN(IST+NPROMA-1,NGPTOT)
    IPROF=IEND-IST+1
    IBLKS=IBLKS+1
    ZREEQ(IST:IST+IEND,1:NFLEVG)=&
     & GFL(1:IPROF,1:NFLEVG,YQ%MP,IBLKS)  
  ENDDO

ELSE
!ab  CALL ESPEREE(NFLEVL,NFLEVL,SPQ,ZREEQ)
  CALL ESPEREE(NFLEVL,NFLEVG,SPQ,ZREEQ)
ENDIF
CALL ESPEREE(1,1,SPSP,ZSPGP)

IF(LLCOR) THEN

!*    COMPUTE THE CRITICAL LEVEL TO APPLY Q CORRECTION

  ILEVI=0
  ZPTEST=30000._JPRB
  ZPREF=100000._JPRB

  DO JLEVEL=0,NFLEVG
    IF((VAH(JLEVEL)+VBH(JLEVEL)*ZPREF) <= ZPTEST) THEN
      ILEVI=ILEVI+1
    ENDIF
  ENDDO

  WRITE(NULOUT,*) 'SUEQLIMSAT: ILEVI = ', ILEVI

ENDIF

!*    1.2   Convert FG-HR TV to T if necessary.

IF (LSPRT) THEN
  CALL ESPECRT(1)
ENDIF
LLSPRT=LSPRT
LSPRT=.FALSE.

!     ------------------------------------------------------------------
!*    2.    Adjust Grid-Point specific humidity if LGPQ
!*          otherwise spectral Q.
!           -------------------------------------------
IF (.NOT. LJB_NONLINEAR_CVHUM) THEN

  DO JST=1,NGPTOT,NPROMA

    IST=JST
    IEND=MIN(IST+NPROMA-1,NGPTOT)
    IPROF=IEND-IST+1

!*       2.1  FIND SURFACE PRESSURE

    DO JROF=IST,IEND
      ZPRSHO(JROF-IST+1,NFLEVG) = EXP(ZSPGP(JROF))
    ENDDO

!*       2.2  COMPUTE PRESSURES OF ETA LEVELS

    CALL GPPRE(NPROMA,1,IPROF,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)

!*       2.25 LOOP OVER ALL VERTICAL LEVELS

    DO JLEVEL=NFLEVG,1,-1

      ZFULLP(1:IPROF)=ZPRSFO(1:IPROF,JLEVEL)

!*       2.3   TREAT LEVELS SMALLER THAN ILEVI AND LIMIT ALL LEVELS

      DO JROF=1,IPROF
        IIND=JROF+IST-1
        ZT=ZREET(IIND,JLEVEL)
        ZPRESS=ZFULLP(JROF)
        IF (LNEIGE) THEN
          ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-ZT))
        ELSE
          ZDELTA=0.0_JPRB
        ENDIF
        ZESLEV=FOEW(ZT,ZDELTA)
        ZQSAT=FOQS(ZESLEV/ZPRESS)

!        IF(JLEVEL <= ILEVI) THEN
!          ZTMINI = PTMIN(IIND)
!          ZTREF = PDTREF(IIND)
!          IF (LNEIGE) THEN
!            ZDELTA1=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-ZTMINI))
!            ZDELTA2=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-ZTREF))
!          ELSE
!            ZDELTA1=0.0_JPRB
!            ZDELTA2=0.0_JPRB
!          ENDIF

!          ZREEQ(IIND)=ZRQOLD(IIND) + FOEW(ZTMINI,ZDELTA1) /&
!           & FOEW(ZTREF,ZDELTA2) * PDQREF(IIND)  
!        ENDIF

!*            LIMIT VALUES

        ZREEQ(IIND,JLEVEL)=MAX(0.0_JPRB,MIN(ZREEQ(IIND,JLEVEL),ZQSAT))
      ENDDO

    ENDDO

  ENDDO

ENDIF


!*       3.1   Convert to RT from T, if necessary.

LSPRT = LLSPRT
IF (LSPRT) THEN
  CALL ESPECRT(0)
ENDIF

!*       3.2  TRANSFORM BACK Q TO SPECTRAL SPACE.

IF (YQ%LGP) THEN
  IBLKS=0
  DO JST=1,NGPTOT,NPROMA
    IST=JST
    IEND=MIN(IST+NPROMA-1,NGPTOT)
    IPROF=IEND-IST+1
    IBLKS=IBLKS+1
    GFL(1:IPROF,1:NFLEVG,YQ%MP,IBLKS)=&
     & ZREEQ(IST:IST+IEND,1:NFLEVG)
  ENDDO

ELSE
!ab  CALL EREESPE(NFLEVL,NFLEVL,SPQ,ZREEQ)
  CALL EREESPE(NFLEVL,NFLEVG,SPQ,ZREEQ)
ENDIF

!     ------------------------------------------------------------------
!*    4.    Finished
!           --------

WRITE(NULOUT,*) ' SUEQLIMSAT: NORMS OF INITIAL FIELDS AFTER ADJUSTMENT'
CALL SPNORM(0)
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LGP) THEN
    WRITE(NULOUT,'(A)') YGFLC(JGFL)%CNAME
    CALL GPNORM3 (GFL,YGFL%NDIM,JGFL)
  ENDIF
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEQLIMSAT',1,ZHOOK_HANDLE)
END SUBROUTINE SUEQLIMSAT
