SUBROUTINE SUECUV

!**** *SUECUV * - initialize the curvature terms for the CPG

!     Purpose.
!     --------
!           Initialize COMMON YEMCUV

!**   Interface.
!     ----------
!        *CALL* *SUECUV*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!              COMMON YEMCUV

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-07-03
!        Modified : 95-06-01  F90
!        Modified : 96-01-25  P. Le Moigne (useless initialization of
!                             RIPI* terms)
!        Modified : 97-06-20  P. Le Moigne cleaning + lmessp
!        Modified : 97-07-10  P. Le Moigne compute gaussian weights
!        Modified : 98-02-26  D. Giard (E923)
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!        Modified : 99-11-28 G. Radnoti (cleaning), no need of DM-global treatment 
!        Modified : 00-02-02 D. Giard (cleaning for e923)
!                   01-03-11 G. Radnoti new transpack, remove lmessp
!    R. El Khatib : 01-12-06 Cleaning sm variables
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LOUTPUT  ,NCONF
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDGENL   ,&
            &NDLSUR   ,NDLSM    ,NSPEC2   , NDLON,  NDSUR1
USE YOMLEG   , ONLY : RW       ,RSQM2
USE YOMGEM   , ONLY : RATATH   ,RATATX   ,NLOENG   ,NSTAGP   ,NGPTOT, NGPTOT
USE YEMGEO   , ONLY : LMAP
USE YOMGC    , ONLY : GM       ,GAW
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,NPTRFLOFF


IMPLICIT NONE
INTERFACE
#include "edir_trans.h"
#include "einv_trans.h"
END INTERFACE


REAL_B :: ZRM(NGPTOT,1,1)
REAL_B :: ZSPM(1,NSPEC2)
REAL_B :: ZRMOUT(NGPTOT,3,1)
!     LOCAL INTEGER SCALARS
INTEGER_M :: IENDLAT, IENDLON, IGLG, IROF, ISTLAT, ISTLON, JGL, JLON
!     LOCAL LOGICAL SCALARS


!     ------------------------------------------------------------------

!*       1.    Compute the derivatives of map factor
!              -------------------------------------


!    Just to prevent from aborting in spectral transforms in 923

IF (NCONF /= 923) THEN
  ZRM(1:NGPTOT,1,1)=GM(1:NGPTOT)
  CALL EDIR_TRANS(PSPSCALAR=ZSPM,PGP=ZRM,KPROMA=NGPTOT)
  ZRMOUT=_ZERO_
  RATATX=_ZERO_
  RATATH=_ZERO_
  CALL EINV_TRANS(PSPSCALAR=ZSPM,PGP=ZRMOUT,LDSCDERS=.TRUE.,KPROMA=NGPTOT)
  RATATH(1:NGPTOT)=ZRMOUT(1:NGPTOT,2,1)
  RATATX(1:NGPTOT)=ZRMOUT(1:NGPTOT,3,1)
ENDIF
!     ------------------------------------------------------------------

!*       2.    Initialize RSQM2,RATATH, RATATHX, RW
!              ------------------------------------



!     REMARK:   RW, RSQM2      COME FROM YOMLEG
!               RATATH, RATATX COME FROM YOMGEM

DO JGL=1,NDGLG
  RW(JGL)=_ONE_/REAL(NDGLG,JPRB)
ENDDO

IF (NCONF /= 923) THEN
  IF (LMAP) THEN
    DO JLON=1,NGPTOT
      RATATH(JLON)= _TWO_*RATATH(JLON)
      RATATX(JLON)=-_TWO_*RATATX(JLON)
    ENDDO
  ELSE
      RATATH=_ZERO_
      RATATX=_ZERO_
  ENDIF
ENDIF

ISTLAT=1
IENDLAT=NDGENL

IROF=1
DO JGL=ISTLAT,IENDLAT
    IGLG=MYLATS(JGL)
    ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
    IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
  DO JLON=ISTLON,IENDLON
    RSQM2 (IROF)=_ONE_
    GAW(IROF)=RW(IGLG)/REAL(NLOENG(IGLG),JPRB)
    IROF=IROF+1
  ENDDO
ENDDO

!* prints of YOMLEG :

IF (LOUTPUT) THEN
  WRITE(NULOUT,*)' HOMOGENEOUS SETTING OF YOMLEG IN ALADIN '
  WRITE(UNIT=NULOUT,FMT='('' RW ='',F9.3)')RW(1)
  WRITE(UNIT=NULOUT,FMT='('' GAW ='',F9.3)')GAW(1)
  WRITE(UNIT=NULOUT,FMT='('' RSQM2 ='',F9.3)')RSQM2(1)
ENDIF

RETURN
END SUBROUTINE SUECUV
