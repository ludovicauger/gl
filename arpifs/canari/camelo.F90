SUBROUTINE CAMELO
!--------------------------------------------------------------------
!    CAMELO : Preparation des observations
!    ------
!    Auteur :    Ph. Caille   27/02/90
!--------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCMA   , ONLY : LECFIO
USE YOMDIMO  , ONLY : NOBTOT
USE QACTEX   , ONLY : LAEOBS
USE YOMLUN   , ONLY : NULOUT   ,NULERR

#ifdef DOC
!  Sequence d'appel : CALL CAMELO
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------   
!  Sous-programmes aval : 
!  --------------------   
!     CABIYO : initialisation des ecarts-types d'erreur d'obs.
!     NGETDB : recuperation observations
!     CARACO : mise a jour informations sur les observations
!     CALICO : saisie des ecarts-types d'erreur d'obs et mise a jour
!              informations supplementaires sur les parametres observes
!     NPUTDB : mise a jour base des observations
!     CAPITO : impressions recapitulatives

!  COMMON utilises : YOMCMA - YOMLUN - YOMDIMO - QACTEX
!  ---------------    
!  Modifications : Ph. Caille   05/93  passage du FOC au CMAFOC
!  -------------   Ph. Caille   03/96  passage du CMAFOC au CMAFOC
!                  F. Taillefer 08/00  passage du CMAFOC a ODB
!------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M :: INFO, IRET

!--------------------------------------------------------------------

IF ( .NOT. LAEOBS .OR. .NOT. LECFIO ) NOBTOT = 0
IF ( .NOT. LAEOBS ) THEN
  WRITE (NULOUT,501)
  GOTO 400
ENDIF
WRITE (NULOUT,502)
IF ( .NOT. LECFIO ) GOTO 300

!--------------------------------------------------------------------
!  - 1 -  Initialisation des ecarts-types d'erreurs d'observation
!         -------------------------------------------------------

CALL CABIYO

!--------------------------------------------------------------------
!  - 2 -  Saisie informations supplementaires
!         -----------------------------------

!  - 2.1 -  recuperation des observations en memoire

CALL NGETDB('CAMELO',0,IRET,INFO,0,-1,-1,-1,-1,-1)
IF (IRET==0) GOTO 400
IF (IRET/=NOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM NGETDB'')')
  WRITE(NULERR,*)'  Expecting IOBTOT=',NOBTOT,', but got =',IRET
  CALL ABORTDB('CAMELO','INCONSISTENCIES FROM NGETDB',IRET)
ENDIF

!  - 2.2 -  mise a jour donnees sur observations

CALL CARACO

!  - 2.3 -  saisie ecart-types d'erreur d'obs (+ autres donnees parametres)

CALL CALICO

!  - 2.4 -  mise a jour base de donnees

CALL NPUTDB('CAMELO',0,IRET,INFO,0)

!--------------------------------------------------------------------
!  - 3 -  Impressions recapitulatives
!         ---------------------------

300 CONTINUE

CALL CAPITO( NULOUT )

WRITE (NULOUT,503)

!------------------------------------------------------------------
!  - 4 -  Vidage du buffer de sortie
!         --------------------------

400 CONTINUE

CALL FLUSH( NULOUT )

!------------------------------------------------------------------
!  - 5 -  Formats
!         -------

501 FORMAT(/,8X,64('*'),/,8X,'*   La lecture des observations n''est',&
       &' pas demandee   *',/,8X,64('*'),//)

502 FORMAT(///,'            *******************************',&
       &'*************************************************',&
       &'************',/,12X,'*',90(' '),'*',/,'          ',&
       &'  *      C H A R G E M E N T   D E S   O B S    E',&
       &' N    M E M O I R E    C E N T R A L E      *',/,&
       &12X,'*',90(' '),'*',/,'            ***************',&
       &'*************************************************',&
       &'****************************',//)

503 FORMAT(//,'            *******************************',&
       &'*************************************************',&
       &'************',/,12X,'*',90(' '),'*',/,'          ',&
       &'  *                                F I N   D E   ',&
       &'C A M E L O                                 *',/,&
       &12X,'*',90(' '),'*',/,'            ***************',&
       &'*************************************************',&
       &'****************************',//)

!--------------------------------------------------------------------
RETURN
END SUBROUTINE CAMELO
