SUBROUTINE CAMELO(YDGEM, YDODB)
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
!   D.Puech     03/2019  Cleaning and new odb calls
!------------------------------------------------------------------

USE YOMGEM   , ONLY : TGEM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE DBASE_MOD, ONLY : DBASE

USE YOMLUN   , ONLY : NULOUT 

IMPLICIT NONE

TYPE(TGEM) , INTENT(IN) :: YDGEM

CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object

REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER (LEN=200) :: CLFORM

#include "calico.intfb.h"
#include "capito.intfb.h"
#include "caraco.intfb.h"

IF (LHOOK) CALL DR_HOOK('CAMELO',0,ZHOOK_HANDLE)
CLFORM = "(//,6x,49('*'),/,6X,'*   CHARGEMENT DES OBS EN MEMOIRE CENTRALE',"// &
 & "6x,'*',/,6X,49('*'),/)"
WRITE(NULOUT,CLFORM)

!--------------------------------------------------------------------
!  - 1 -  Initialisation des ecarts-types d'erreurs d'observation
!         -------------------------------------------------------

!CALL CABIYO

!--------------------------------------------------------------------
!  - 2 -  Saisie informations supplementaires
!         -----------------------------------

!  - 2.2 -  mise a jour donnees sur observations

CALL CARACO(YDGEM, YDODB)

!  - 2.3 -  saisie ecart-types d'erreur d'obs (+ autres donnees parametres)

CALL CALICO(YDODB)

!  - 2.4 -  mise a jour base de donnees

!--------------------------------------------------------------------
!  - 3 -  Impressions recapitulatives
!         ---------------------------

CALL CAPITO( NULOUT )

CLFORM = "(//,6x,49('*'),/,6X,'*   FIN DE CAMELO',31x,'*',/,6X,49('*'),/)"
WRITE(NULOUT,CLFORM)

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAMELO',1,ZHOOK_HANDLE)
END SUBROUTINE CAMELO
