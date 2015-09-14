SUBROUTINE SUGPQLIM(YDGEOMETRY,YDGFL,YDGFL5)

!**** *SUGPQLIM*  - Limit gridpoint Q to within 0-1 in relative humidity

!     Purpose.
!     --------
!                  Limit gridpoint Q to within 0-1 in relative humidity

!**   Interface.
!     ----------
!        *CALL* *SUGPQLIM(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  SPEREE - spectral to grid-point transform
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Erik Andersson based on SUGPQLIM by Per Unden 
!      Mats Hamrud *ECMWF*
!      Original : 96-07-29

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Nov 2012): call GPHPRE.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMSP    , ONLY : SPA3
USE YOMCST   , ONLY : RV, RCPV, RETV, RCW, RCS, RLVTT, RLSTT, RTT, RALPW,&
 & RBETW, RGAMW, RALPS, RBETS, RGAMS, RALPD, RBETD, RGAMD  
USE YOETHF   , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES, R5ALVCP,&
 & R5ALSCP, RTWAT_RTICE_R, RTWAT_RTICECU_R, RALVDCP, RALSDCP, RTWAT, RTICE, RTICECU  
USE YOMVERT  , ONLY : YRVAB
USE YOMCT0   , ONLY : LSPRT, LECMWF
USE YOM_YGFL , ONLY : YGFL
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
REAL(KIND=JPRB) :: ZPRSHO(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPRSFO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZT(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS),&
 & ZZT(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPS(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZQSAT(YDGEOMETRY%YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: IBL, IBLOCK, ICOUNT, IEND, IKBEG, IKEND, IROF, IST, JK, JK1, JKGLO, JLEV, JROF

REAL(KIND=JPRB) :: ZESOP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gphpre.intfb.h"
#include "specrt.intfb.h"
#include "speree.intfb.h"

#include "fcttrm.func.h"
#include "fcttre.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGPQLIM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(YQ=>YGFL%YQ, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL)
!     ------------------------------------------------------------------

!*       1.  CONVERT TO GRIDPOINT SPACE.
!            ---------------------------
!     SPECRT is normally not called because LSPRT is set false
!     locally inside RDFPINC. Note, SPECRT is not exactly invertible.

IF(LSPRT) THEN
  WRITE(NULOUT,*) ' Calling SPECRT(1) in SUGPQLIM'
  CALL SPECRT(YDGEOMETRY,YDGFL,YDGFL5,1,SPA3)
ENDIF

CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%T,ZZT)
DO JLEV=1,NFLEVG
  IROF=0
  DO JK=1,NGPTOT,NPROMA
    IBLOCK=(JK-1)/NPROMA+1
    IKBEG =  JK
    IKEND=MIN(NGPTOT,JK+NPROMA-1)
    ICOUNT=0
    DO JK1=IKBEG,IKEND
      IROF=IROF+1
      ICOUNT=ICOUNT+1
      ZT(ICOUNT,JLEV,IBLOCK)=ZZT(IROF,JLEV)
    ENDDO
  ENDDO
ENDDO
CALL SPEREE(YDGEOMETRY,1,1,SPA3%SP,ZPS)

IF(LSPRT) THEN
  WRITE(NULOUT,*) ' Calling SPECRT(0) in SUGPQLIM'
  CALL SPECRT(YDGEOMETRY,YDGFL,YDGFL5,0,SPA3)
ENDIF

!     ------------------------------------------------------------------

!*       2.  ADD TO UPPER AIR GRIDPOINT WORKFILE.
!            ------------------------------------

DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IST  = 1
  IEND = MIN(NPROMA,NGPTOT-JKGLO+1)

  !*     2.1   FIND SURFACE PRESSURE

  DO JROF=IST,IEND
    ZPRSHO(JROF,NFLEVG)= EXP(ZPS(JROF,IBL))
  ENDDO

  !*     2.2   COMPUTE PRESSURES OF ETA LEVELS

  CALL GPHPRE(NPROMA,NFLEVG,IST,IEND,YRVAB,ZPRSHO,PRESF=ZPRSFO)

  !*     2.3  LIMIT GP Q TO SATURATION VALUE
  !*          MAKE SURE GP Q IS POSITIVE
  !           This is split in two loops in order to vectorize on Fj

  DO JLEV=1,NFLEVG
    IF(LECMWF) THEN
      DO JROF=IST,IEND
        ZQSAT(JROF)=FOEEWM(ZT(JROF,JLEV,IBL))/ZPRSFO(JROF,JLEV)
        ZQSAT(JROF)=MIN(0.5_JPRB,ZQSAT(JROF))
        ZQSAT(JROF)=ZQSAT(JROF)/(1.0_JPRB-RETV*ZQSAT(JROF))
      ENDDO
    ELSE
      DO JROF=IST,IEND
        ZESOP=ES(ZT(JROF,JLEV,IBL))/ZPRSFO(JROF,JLEV)
        ZQSAT(JROF)=FOQS(ZESOP)
      ENDDO
    ENDIF
    DO JROF=IST,IEND
      GFL(JROF,JLEV,YQ%MP,IBL) = MIN( GFL(JROF,JLEV,YQ%MP,IBL) , ZQSAT(JROF) )
      GFL(JROF,JLEV,YQ%MP,IBL) = MAX( GFL(JROF,JLEV,YQ%MP,IBL) , 0.0_JPRB )
    ENDDO
  ENDDO

ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGPQLIM',1,ZHOOK_HANDLE)
END SUBROUTINE SUGPQLIM
