SUBROUTINE SUEQLIMSAT(YDGEOMETRY,YDGFL,YDGFL5,YDSP)

!**** *SUEQLIMSAT*  - Limit gridpoint Q to within 0-1 in relative humidity
!                     after conversion to gridpoint space, 
!                     then go back and resume run
!     adapted from rdfpinc and suspqlim

!**   Interface.
!     ----------
!        *CALL* *SUEQLIMSAT*

!     Externals.  ESPEREE/EREESPE - spectral to grid-point transform
!     ----------  GPNORM3 - compute gridpoint norms to verify the in/output

!     Original: Claude Fischer  *Meteo-France*

!     Modifications.
!     --------------
!     2004-09-27: Original
!     A.Bogatchev 15-10-2010  : Fixes + cleaning
!     T. Montmerle (May 2011) : oopsimization
!     A.Bogatchev 2-09-2012  : Fixed bug
!     A.Bogatchev 11-04-2013:phasing cy40, coherence with modified modules
!                            and renamed namelists and functions
!                            O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!                            O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RALPD    ,RBETD    ,RGAMD  
USE YOMVERT  , ONLY : YRVAB
USE YOMPHY   , ONLY : YRPHY
USE YOMCT0   , ONLY : LSPRT    ,LELAM
USE YOM_YGFL , ONLY : YGFL
USE YOMJG    , ONLY : JB_STRUCT ! LJB_NONLINEAR_CVHUM
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL), INTENT(INOUT) :: YDGFL
TYPE(TGFL), INTENT(INOUT) :: YDGFL5
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
REAL(KIND=JPRB) :: ZSPGP(YDGEOMETRY%YRGEM%NGPTOT)
INTEGER(KIND=JPIM):: JLEVEL, ILEVI, IIND, IST, IEND, IPROF, JST, JROF
INTEGER(KIND=JPIM):: JGFL, IBLKS
REAL(KIND=JPRB) :: ZREET(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG),&
 &  ZREEQ(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPRSHO(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPRSFO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZFULLP(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZDELTA, ZESLEV, ZPRESS, ZQSAT, ZT
REAL(KIND=JPRB) :: ZPTEST, ZPREF
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL :: LLCOR,  LLSPRT

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gphpre.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm3.intfb.h"
#include "especrt.intfb.h"

#include "fcttrm.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEQLIMSAT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL, NFLEVG=>YDDIMV%NFLEVG, &
 & NSPEC2=>YDDIM%NSPEC2, NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & LNEIGE=>YRPHY%LNEIGE)
!     ------------------------------------------------------------------

!*       1.  RE-ORDER AND CONVERT TO GRIDPOINT SPACE.
!            ---------------------------------------

IF(.NOT.LELAM) THEN
  CALL ABOR1 ('SUEQLIMSAT: ONLY LAM CASE IS CODED')
ENDIF

LLCOR=.FALSE.

WRITE(NULOUT,*) ' SUEQLIMSAT: NORMS OF HIGH-RES ANALYSIS'
CALL SPNORM(YDGEOMETRY,YDSP)
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFL%YCOMP(JGFL)%LGP) THEN
    WRITE(NULOUT,'(A)') YGFL%YCOMP(JGFL)%CNAME
    CALL GPNORM3(YDGEOMETRY,YDGFL%GFL,YGFL%NDIM,JGFL)
  ENDIF
ENDDO

!*      1.1  TRANSFORM T, Q, SP
CALL ESPEREE(YDGEOMETRY,NFLEVL,NFLEVG,YDSP%T,ZREET)

IF (YGFL%YQ%LGP) THEN

  IBLKS=0
  DO JST=1,NGPTOT,NPROMA
    IST=JST
    IEND=MIN(IST+NPROMA-1,NGPTOT)
    IBLKS=IBLKS+1
    DO JLEVEL=1,NFLEVG
      IIND=0
      DO JROF=IST,IEND
        IIND=IIND+1
        ZREEQ(JROF,JLEVEL) = YDGFL%GFL(IIND,JLEVEL,YGFL%YQ%MP,IBLKS)  
      ENDDO
    ENDDO
  ENDDO

ELSE
  CALL ESPEREE(YDGEOMETRY,NFLEVL,NFLEVG,YDSP%Q,ZREEQ)
ENDIF
CALL ESPEREE(YDGEOMETRY,1,1,YDSP%SP,ZSPGP)

IF(LLCOR) THEN

!*    COMPUTE THE CRITICAL LEVEL TO APPLY Q CORRECTION

  ILEVI=0
  ZPTEST=30000._JPRB
  ZPREF=100000._JPRB

  DO JLEVEL=0,NFLEVG
    IF((YRVAB%VAH(JLEVEL)+YRVAB%VBH(JLEVEL)*ZPREF) <= ZPTEST) THEN
      ILEVI=ILEVI+1
    ENDIF
  ENDDO

  WRITE(NULOUT,*) 'SUEQLIMSAT: ILEVI = ', ILEVI

ENDIF

!*    1.2   Convert FG-HR TV to T if necessary.

IF (LSPRT) THEN
  CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,1,YDSP)
ENDIF
LLSPRT=LSPRT
LSPRT=.FALSE.

!     ------------------------------------------------------------------
!*    2.    Adjust Grid-Point specific humidity if LGPQ
!*          otherwise spectral Q.
!           -------------------------------------------
IF(ASSOCIATED(JB_STRUCT)) THEN
 IF (.NOT. JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM) THEN

   DO JST=1,NGPTOT,NPROMA
 
     IST=JST
     IEND=MIN(IST+NPROMA-1,NGPTOT)
     IPROF=IEND-IST+1

!*       2.1  FIND SURFACE PRESSURE

     DO JROF=IST,IEND
       ZPRSHO(JROF-IST+1,NFLEVG) = EXP(ZSPGP(JROF))
     ENDDO
 
!*       2.2  COMPUTE PRESSURES OF ETA LEVELS

     CALL GPHPRE(NPROMA,NFLEVG,1,IPROF,YRVAB,ZPRSHO,PRESF=ZPRSFO)
 
!*       2.25 LOOP OVER ALL VERTICAL LEVELS

     DO JLEVEL=NFLEVG,1,-1


!*       2.3   TREAT LEVELS 

       DO JROF=1,IPROF
         ZFULLP(JROF)=ZPRSFO(JROF,JLEVEL)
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
!*            LIMIT VALUES

         ZREEQ(IIND,JLEVEL)=MAX(0.0_JPRB,MIN(ZREEQ(IIND,JLEVEL),ZQSAT))
       ENDDO

     ENDDO

   ENDDO

 ENDIF
ENDIF 


!*       3.1   Convert to RT from T, if necessary.

LSPRT = LLSPRT
IF (LSPRT) THEN
  CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,0,YDSP)
ENDIF

!*       3.2  TRANSFORM BACK Q TO SPECTRAL SPACE.

IF (YGFL%YQ%LGP) THEN
  IBLKS=0
  DO JST=1,NGPTOT,NPROMA
    IST=JST
    IEND=MIN(IST+NPROMA-1,NGPTOT)
    IBLKS=IBLKS+1
    DO JLEVEL=1,NFLEVG
      IIND=0
      DO JROF=IST,IEND
        IIND=IIND+1
        YDGFL%GFL(IIND,JLEVEL,YGFL%YQ%MP,IBLKS) = ZREEQ(JROF,JLEVEL)
      ENDDO
    ENDDO
  ENDDO

ELSE
  CALL EREESPE(YDGEOMETRY,NFLEVL,NFLEVG,YDSP%Q,ZREEQ)
ENDIF

!     ------------------------------------------------------------------
!*    4.    Finished
!           --------

WRITE(NULOUT,*) ' SUEQLIMSAT: NORMS OF INITIAL FIELDS AFTER ADJUSTMENT'
CALL SPNORM(YDGEOMETRY,YDSP)
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFL%YCOMP(JGFL)%LGP) THEN
    WRITE(NULOUT,'(A)') YGFL%YCOMP(JGFL)%CNAME
    CALL GPNORM3(YDGEOMETRY,YDGFL%GFL,YGFL%NDIM,JGFL)
  ENDIF
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEQLIMSAT',1,ZHOOK_HANDLE)
END SUBROUTINE SUEQLIMSAT
