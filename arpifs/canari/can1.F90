SUBROUTINE CAN1
!--------------------------------------------------------------------
! CAN1 : Controle au niveau 1 de l'analyse par interpolation optimale
!--------------------------------------------------------------------
!  But : Controle au niveau 1 de l'analyse par interpolation opt.
!  ---
!  Sequence d'appel     : CALL CAN1
!  ----------------
!  Sous-programme amont : CNT0
!  --------------------
!  Sous-programmes aval :
!  --------------------
!    - SU1YOM : initialisation COMMON et variables de niveau 1
!    - SU2YOM : initialisation COMMON et variables de niveau 2
!    - SU3YOM : initialisation COMMON et variables de niveau 3
!    - SUOBS  : chargement des observations en memoire
!    - SUINIF : initialisation des champs du modele
!    - CANALI : lecture des NAMELIST necessaires a CANARI
!    - CANARI : analyse par interpolation optimale
!    - SPNORM : impression des normes des champs spectraux
!    - ABOR1  : arret si erreur d'execution

!  COMMON utilises : YOMCT0 - YOMCT3 - YOMLUN - YOMMP - YOMMPI -
!  ---------------   YOMTAG - YOMDAG

!  Algorithme :  - controle de la configuration
!  ----------    - initialisation des COMMON et autres variables
!                - chargement des observations
!                - chargement de l'ebauche
!                - initialisations specifiques a CANARI
!                - execution de l'analyse
!--------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LELAM    ,NPROC
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NSTRIN   ,MYPROC   ,NPRCIDS
USE YOMMPI   , ONLY : MINTET
USE YOMTAG   , ONLY : MTAGGLOBSI
USE YOMDAG
USE YOMCMA   , ONLY : LECFIO
USE MPL_MODULE
USE QACTEX   , ONLY : RCLIMCA  ,RCLISST
USE QACLIM

IMPLICIT NONE

INTEGER_M :: IBUFR(4), IBUFS(4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IKFILE,  ITAG, JP

!-----------------------------------------------------------------------
!  - 1 -  CONTROLE DE LA CONFIGURATION
!         ----------------------------

IF ( NCONF /= 701 ) THEN
  CALL ABOR1 (' Configuration interdite  (s/p CAN1) ')
ELSE
  WRITE (NULOUT,701) NCONF
ENDIF

!-----------------------------------------------------------------------
!  - 2 -  INITIALISATIONS DE COMMON ET AUTRES VARIABLES
!         ---------------------------------------------

!  - 2.1 -  initialisation des COMMON et var. de niveaux 1, 2 et 3

CALL SU1YOM
CALL SU2YOM
CALL SU3YOM

NSTEP = 0

!-----------------------------------------------------------------------
!  - 3 -  CHARGEMENT DES OBSERVATIONS
!         ---------------------------

CALL SUOBS

!-----------------------------------------------------------------------
!  - 4 -  LECTURE ET IMPRESSIONS DES NAMELIST NECESSAIRES A CANARI
!         --------------------------------------------------------

CALL CANAMI
CALL CANALI

!-----------------------------------------------------------------------
!  - 5 -  CHARGEMENT DE L'EBAUCHE
!         -----------------------

IF ( LELAM ) THEN
  CALL ELSAC
ELSE
  IKFILE = 0
  CALL SUINIF(IKFILE)
ENDIF
CALL SPNORM(0)

! plantage si rappel clim demande et fichier absent !
IF ((RCLIMCA /= _ZERO_ .OR. RCLISST /= _ZERO_).AND..NOT.LCLIM) THEN
  WRITE(NULOUT,'(/,'' INCOHERENCE POUR LA SURFACE: RAPPEL CLIM DEMANDE'',&
       &'' ET FICHIER ABSENT !'')')
  CALL ABOR1('CANALI : PB CLIM')
ENDIF

! Mise a jour common YOMDAG selon nb de processeurs de lecture
IF (NSTRIN < NPROC) THEN
  IF (MYPROC == 1) THEN
    IBUFR(1)=NDATGU
    IBUFR(2)=NRESGU
    IBUFR(3)=NECHGU
    IBUFR(4)=NTYPGU
    DO JP = NSTRIN+1,NPROC
      ITAG=MTAGGLOBSI+JP
      CALL MPL_SEND(IBUFR(1:4),KDEST=NPRCIDS(JP),KTAG=ITAG)
    ENDDO
  ENDIF
  IF (MYPROC > NSTRIN) THEN
    ITAG=MTAGGLOBSI+MYPROC
    CALL MPL_RECV(IBUFS(1:4),KSOURCE=NPRCIDS(1),KTAG=ITAG)
    NDATGU=IBUFS(1)
    NRESGU=IBUFS(2)
    NECHGU=IBUFS(3)
    NTYPGU=IBUFS(4)
  ENDIF
ENDIF

!-----------------------------------------------------------------------
!  - 6 -  LANCEMENT DE L'ANALYSE
!         ----------------------

IF (LECFIO) CALL CANARI

CALL SPNORM(0)

WRITE (NULOUT,702) NCONF

!-----------------------------------------------------------------------
!  - 7 -  FORMATS
!         -------

701 FORMAT(/,'    *********************************************',/,&
         &'    *                                           *',/,&
         &'    * BIENVENUE DANS L''ANALYSE OBJECTIVE CANARI *',/,&
         &'    *                                           *',/,&
         &'    *********************************************',/,&
         &' DEBUT D''ANALYSE  configuration demandee ',I6)

702 FORMAT(/,' ANALYSE TERMINEE  configuration demandee ',I6,//,&
           &'    *********************************************',/,&
           &'    *                                           *',/,&
           &'    * A BIENTOT DANS L''ANALYSE OBJECTIVE CANARI *',/,&
           &'    *                                           *',/,&
           &'    *********************************************')
!-----------------------------------------------------------------------
RETURN
END SUBROUTINE CAN1
