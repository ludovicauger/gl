SUBROUTINE CAMELO(YDGEM,YDODB)
!--------------------------------------------------------------------
!    CAMELO : Preparation des observations
!    ------
!    Auteur :    Ph. Caille   27/02/90
!--------------------------------------------------------------------
!  Sequence d'appel : CALL CAMELO
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------   
!  Sous-programmes aval : 
!  --------------------   
!     CABIYO : initialisation des ecarts-types d'erreur d'obs.
!     GETDB  : recuperation observations
!     CARACO : mise a jour informations sur les observations
!     CALICO : saisie des ecarts-types d'erreur d'obs et mise a jour
!              informations supplementaires sur les parametres observes
!     PUTDB  : mise a jour base des observations
!     CAPITO : impressions recapitulatives

!  COMMON utilises : YOMCMA - YOMLUN - YOMDIMO - QACTEX
!  ---------------    

!  Modifications :
!  -------------
!   M.Hamrud     10/03  CY28 Cleaning
!                  S.Saarinen   06/11  Fixed deadlock (in CARACO), when some empty pools
!   F.Suzat      08/04/18  YODB by argument
!------------------------------------------------------------------

USE YOMGEM   , ONLY : TGEM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NOBTOT
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW
IMPLICIT NONE
TYPE(IFS_DBASE_VIEW)      :: ROBHDR,ROBODY
CLASS(DBASE)     ,INTENT(INOUT) :: YDODB
TYPE(TGEM) , INTENT(IN) :: YDGEM

INTEGER(KIND=JPIM) :: INFO(1), IRET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abortdb.intfb.h"
#include "cabiyo.intfb.h"
#include "calico.intfb.h"
#include "capito.intfb.h"
#include "caraco.intfb.h"

IF (LHOOK) CALL DR_HOOK('CAMELO',0,ZHOOK_HANDLE)
WRITE (NULOUT,401)

!--------------------------------------------------------------------
!  - 1 -  Initialisation des ecarts-types d'erreurs d'observation
!         -------------------------------------------------------

CALL CABIYO

!--------------------------------------------------------------------
!  - 2 -  Saisie informations supplementaires
!         -----------------------------------

!  - 2.1 -  recuperation des observations en memoire
IRET = YDODB%SELECT('camelo_robhdr', ROBHDR)
IRET = YDODB%SELECT('camelo_robody', ROBODY)
CALL ROBHDR%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_REPORT_INDICES()
!CALL GETDB('CAMELO',0,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
!ssIF (IRET==0) THEN
!ss  IF (LHOOK) CALL DR_HOOK('CAMELO',1,ZHOOK_HANDLE)
!ss  RETURN
!ssENDIF
IF (ROBHDR%NROWS/=NOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)'  Expecting IOBTOT=',NOBTOT,', but got =',ROBHDR%NROWS
  CALL ABORTDB('CAMELO','INCONSISTENCIES FROM GETDB',ROBHDR%NROWS)
ENDIF

!  - 2.2 -  mise a jour donnees sur observations

CALL CARACO(ROBHDR,YDGEM)

!  - 2.3 -  saisie ecart-types d'erreur d'obs (+ autres donnees parametres)

CALL CALICO(ROBHDR,ROBODY)

!  - 2.4 -  mise a jour base de donnees

IRET = YDODB%PUT(ROBHDR)
IRET = YDODB%PUT(ROBODY)

!--------------------------------------------------------------------
!  - 3 -  Impressions recapitulatives
!         ---------------------------

CALL CAPITO( NULOUT )

WRITE (NULOUT,402)

!------------------------------------------------------------------
!  - 4 -  Formats
!         -------

401 FORMAT(///,'            *******************************',&
 & '*************************************************',&
 & '************',/,12X,'*',90(' '),'*',/,'          ',&
 & '  *      C H A R G E M E N T   D E S   O B S    E',&
 & ' N    M E M O I R E    C E N T R A L E      *',/,&
 & 12X,'*',90(' '),'*',/,'            ***************',&
 & '*************************************************',&
 & '****************************',//)  

402 FORMAT(//,'            *******************************',&
 & '*************************************************',&
 & '************',/,12X,'*',90(' '),'*',/,'          ',&
 & '  *                                F I N   D E   ',&
 & 'C A M E L O                                 *',/,&
 & 12X,'*',90(' '),'*',/,'            ***************',&
 & '*************************************************',&
 & '****************************',//)  

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAMELO',1,ZHOOK_HANDLE)
END SUBROUTINE CAMELO
