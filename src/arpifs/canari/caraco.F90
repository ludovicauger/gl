SUBROUTINE CARACO(YDGEM, YDODB)
!--------------------------------------------------------------------
!   CARACO : mise a jour donnees sur observations
!   ------
!   auteur : Ph. Caille   04/90

!   Modifications:
!   --------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      D.Puech     03/2019  Cleaning and new odb calls
!--------------------------------------------------------------------

USE YOMGEM   , ONLY : TGEM
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIMO  , ONLY : JPNOTP
USE YOMCT0   , ONLY : LRPLANE
USE YOMMP0   , ONLY : NPROC
USE YOMDIMO  , ONLY : NOBTOT
USE YOMOBA   , ONLY : MNBOTP   ,MNBOTPG
USE MPL_MODULE, ONLY : MPL_ALLREDUCE
USE QALORI   , ONLY : RC2M1, RC2P1, ZUS2C 

USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

IMPLICIT NONE

TYPE(TGEM) , INTENT(IN) :: YDGEM

CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(IFS_DBASE_VIEW)      :: ROBHDR
TYPE(LL)              :: WHERE_CONDS

INTEGER(KIND=JPIM) :: IABOX, IOTP, JOBS, IRET

REAL(KIND=JPRB) :: ZSTRET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cabotu.intfb.h"

!--------------------------------------------------------------------
!  - 1 -  Initialisations
!         ---------------

IF (LHOOK) CALL DR_HOOK('CARACO',0,ZHOOK_HANDLE)
RC2M1=YDGEM%RC2M1
RC2P1=YDGEM%RC2P1
ZSTRET=YDGEM%RSTRET
ZUS2C = 0.0_JPRB
IF ( .NOT. LRPLANE ) ZUS2C = 1.0_JPRB / (2.0_JPRB*ZSTRET)

IRET = YDODB%SELECT('caraco_robhdr',  ROBHDR,  PARAMS_LL=WHERE_CONDS)
CALL ROBHDR%SETUP_COL_POINTERS()
IF (IRET > 0) THEN

!--------------------------------------------------------------------
!  - 2 -  Boucle sur les observations
!         ---------------------------

  DO JOBS = 1 , NOBTOT

!  - 2.1 -  calcul des numeros de boite pour chaque observation

<<<<<<< HEAD
  IABOX = 0
  CALL CABOTU (REAL(ROBHDR(JO,MDBLAT),JPRB),REAL(ROBHDR(JO,MDBLON),JPRB),IABOX)
  ROBHDR(JO,MDBBOX) = IABOX
=======
    IABOX = 0
    CALL CABOTU (REAL(ROBHDR%HDR%LAT(JOBS),JPRB),REAL(ROBHDR%HDR%LON(JOBS),JPRB),IABOX)
    ROBHDR%HDR%SORTBOX(JOBS) = IABOX
>>>>>>> mf-CY46T1_bf.02

!  - 2.2 -  alimentation tableau MNBOTP (nb obs par type - version locale)

    IOTP = ROBHDR%HDR%OBSTYPE(JOBS)
    MNBOTP(IOTP) = MNBOTP(IOTP) + 1

  ENDDO

ENDIF ! IF (IRET > 0) THEN
IRET = YDODB%PUT(ROBHDR)

!  - 2.4 - mise a jour MNBOTPG (version globale de MNBOTP)

MNBOTPG(:)=MNBOTP(:)
IF (NPROC > 1) THEN
  CALL MPL_ALLREDUCE(MNBOTPG(1:JPNOTP),'SUM',LDREPROD=.FALSE., &
   & CDSTRING='CARACO : ')
ENDIF

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARACO',1,ZHOOK_HANDLE)

END SUBROUTINE CARACO
