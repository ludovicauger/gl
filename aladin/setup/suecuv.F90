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
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LMESSP   ,LOUTPUT  ,NCONF
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDGENL   ,&
            &NDLSUR   ,NDLSM    ,NSPEC2   , NDLON,  NDSUR1
USE YOMLEG   , ONLY : RW       ,RSQM2
USE YOMGEM   , ONLY : RATATH   ,RATATX   ,NLOENG   ,NSTAGP   ,NBDYSZ
USE YEMGEO   , ONLY : LMAP
USE YOMGC    , ONLY : GM       ,GAW
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,NPTRFLOFF


IMPLICIT NONE



REAL_B :: ZRM(NBDYSZ),ZRMDX(NBDYSZ),ZRMDY(NBDYSZ)
REAL_B :: ZSPM(NSPEC2),ZSPMDX(NSPEC2),ZSPMDY(NSPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IENDLAT, IENDLON, IGLG, IROF, ISTLAT, ISTLON, JGL, JLON
!     LOCAL LOGICAL SCALARS


!     ------------------------------------------------------------------

!*       1.    Compute the derivatives of map factor
!              -------------------------------------


!    Just to prevent from aborting in spectral transforms in 923

IF (NCONF /= 923) THEN
  ZRM(:)=GM(:)
  IROF=1
  CALL EREESPE(1,1,ZSPM,ZRM)
  CALL ESPDXDY(1,1,ZSPM,ZSPMDX,ZSPMDY)
  RATATX=_ZERO_
  RATATH=_ZERO_
  CALL ESPEREE(1,1,ZSPMDX,RATATX)
  CALL ESPEREE(1,1,ZSPMDY,RATATH)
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
    DO JLON=1,NBDYSZ
      RATATH(JLON)= _TWO_*RATATH(JLON)
      RATATX(JLON)=-_TWO_*RATATX(JLON)
    ENDDO
  ELSE
      RATATH=_ZERO_
      RATATX=_ZERO_
  ENDIF
ENDIF

IF (LMESSP) THEN
  ISTLAT=1
  IENDLAT=NDGENL
ELSE
  ISTLAT=NDGSAG
  IENDLAT=NDGENG
ENDIF

IROF=1
DO JGL=ISTLAT,IENDLAT
  IF (LMESSP) THEN
    IGLG=MYLATS(JGL)
    ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
    IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
  ELSE
    IGLG=JGL
    IROF=NSTAGP(JGL)
    ISTLON=0
    IENDLON=NDLSM
  ENDIF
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
