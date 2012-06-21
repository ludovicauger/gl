SUBROUTINE SUPCZ

!      *SUPCZ*  - Initialize some constants for Sig Z. (Local Predictability Model)

!     Purpose.
!     --------
!           Setup some constants.

!     Interface.
!     ----------
!        *CALL* *SUPCZ*

!        Explicit arguments :     
!        --------------------     
!         None.        

!        Implicit arguments :
!        --------------------
!        qapass
!        qacoss

!     Method.
!     -------
!        See documentation

!     Externals.         
!     ----------            


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup   *Meteo-France*

!     Modifications.
!     --------------
!        Original : 95-12-25

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV    ,NFLEVG
USE YOMCST   , ONLY : RPI
USE YOMPM3B  , ONLY : RPOUR    ,RPOZ     ,RNU
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,VBH      ,VAH      ,VP00
USE YOMGC    , ONLY : GEMU
USE QAPASS   , ONLY : JPNVS
USE QACOSS   , ONLY : XPOHZ    ,XPOHUR   ,XPOHUD   ,XRNU
USE YOMANCS  , ONLY : RDEGREES




IMPLICIT NONE
REAL_B :: ZHUR(JPNVS),ZHUD(JPNVS),ZHZ(JPNVS),ZNU(JPNVS)
REAL_B :: ZPOHUD(NFLEVG,NDLON,NDGL),ZPRESI(0:NFLEVG),ZPRESG(NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILAT, JLA, JLEV, JLO


RDEGREES = 180._JPRB/RPI
CALL CANAPE
CALL CABANE

DO  JLA = 1 , NDGL
  DO  JLO = 1 , NLOENG(JLA)
    ILAT=NINT(RDEGREES*ASIN(GEMU(JLO+NSTAGP(JLA)))) / 10
    DO  JLEV=1,JPNVS
      ZHUR(JLEV)=XPOHUR(ILAT,JLEV)
      ZHUD(JLEV)=XPOHUD(ILAT,JLEV)
      ZHZ(JLEV) =XPOHZ(ILAT,JLEV)
      ZNU(JLEV) =XRNU(ILAT,JLEV)
    ENDDO
!          NB cela fait que les data sont en niveaux sigma variable avec VAH et VBH 
    ZPRESI(NFLEVG)=VP00
    CALL GPPRE(1, 1, 1, NFLEVG, VAH, VBH, ZPRESI, ZPRESG)
    CALL CAVERT(NFLEV,RPOZ,RPOUR,ZPOHUD,RNU,ZPRESG,JLA,JLO,ZHZ,ZHUR,ZHUD,ZNU)
  ENDDO
ENDDO

!    The end

RETURN
END SUBROUTINE SUPCZ


