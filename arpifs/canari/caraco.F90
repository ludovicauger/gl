SUBROUTINE CARACO(ROBHDR,YDGEM)
!--------------------------------------------------------------------
!   CARACO : mise a jour donnees sur observations
!   ------
!   auteur : Ph. Caille   04/90

!   Modifications:
!   --------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      F Suzat ROBHDR by argument.
!--------------------------------------------------------------------

USE YOMGEM   , ONLY : TGEM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIMO  , ONLY : JPNOTP
USE YOMCT0   , ONLY : LELAM    ,LRPLANE
USE YOMMP0   , ONLY : NPROC
USE YOMDIMO  , ONLY : NOBTOT
USE YOMOBA   , ONLY : MNBOTP   ,MNBOTPG
USE YOMDB
USE MPL_MODULE
USE QALORI   , ONLY : QCAOBS   ,RCALPH
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW

IMPLICIT NONE
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)      :: ROBHDR
TYPE(TGEM) , INTENT(IN) :: YDGEM

INTEGER(KIND=JPIM) :: IABOX, IOTP, JO

REAL(KIND=JPRB) :: ZGM, ZMUDEN, ZRMU, ZUS2C
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cabotu.intfb.h"


!--------------------------------------------------------------------
!  - 1 -  Initialisations
!         ---------------

IF (LHOOK) CALL DR_HOOK('CARACO',0,ZHOOK_HANDLE)
ASSOCIATE(RC2M1=>YDGEM%RC2M1, RC2P1=>YDGEM%RC2P1, RSTRET=>YDGEM%RSTRET)
ZUS2C = 0.0_JPRB
IF ( .NOT. LRPLANE ) ZUS2C = 1.0_JPRB / (2.0_JPRB*RSTRET)
IF ( LELAM ) ZGM = 3.5_JPRB

!--------------------------------------------------------------------
!  - 2 -  Boucle sur les observations
!         ---------------------------

DO JO = 1 , NOBTOT

!  - 2.1 -  calcul des numeros de boite pour chaque observation

  IABOX = 0
  CALL CABOTU (REAL(ROBHDR%HDR%LAT(JO),JPRB),REAL(ROBHDR%HDR%LON(JO),JPRB),IABOX)
  ROBHDR%HDR%SORTBOX(JO) = IABOX

!  - 2.2 -  alimentation tableau MNBOTP (nb obs par type - version locale)

  IOTP = ROBHDR%HDR%OBSTYPE(JO)
  MNBOTP(IOTP) = MNBOTP(IOTP) + 1

!  - 2.3 -  remplissage QCAOBS

  IF ( .NOT. LELAM ) THEN
    ZRMU   = SIN(ROBHDR%HDR%TRLAT(JO))
    ZMUDEN = RC2P1 + ZRMU * RC2M1
    ZGM    = ZMUDEN * ZUS2C
  ENDIF
  QCAOBS(2,JO) = EXP( RCALPH * (1.0_JPRB/ZGM - ZGM) )
  QCAOBS(1,JO) = QCAOBS(2,JO)**2

ENDDO

!  - 2.4 - mise a jour MNBOTPG (version globale de MNBOTP)

MNBOTPG(:)=MNBOTP(:)
IF (NPROC > 1) THEN
  CALL MPL_ALLREDUCE(MNBOTPG(1:JPNOTP),'SUM',LDREPROD=.FALSE., &
   & CDSTRING='CARACO : ')
ENDIF

!--------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CARACO',1,ZHOOK_HANDLE)


END SUBROUTINE CARACO
