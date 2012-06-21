      SUBROUTINE CAN1
!--------------------------------------------------------------------
!    CAN1 : Controle au niveau 1 de l'analyse par interpolation
!    ----   optimale
!  Auteur          : Ch. Blondin     03/90
!  modifications   : Ph. Caille      08/92   03/96
!--------------------------------------------------------------------
!  But : Controle au niveau 1 de l'analyse par interpolation opt.
!  ---
!  Sequence d'appel     : CALL CAN1
!  ----------------
!  Arguments d'entree   : implicites  via les COMMON
!  ------------------
!  Arguments de sortie  : implicites via les COMMON
!  -------------------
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
!    - CAEXCO : echange d'obs entre processeurs si LMESSP=.T.
!    - CASINO : initialisations supplementaires
!    - CANARI : analyse par interpolation optimale
!    - SPNORM : impression des normes des champs spectraux
!    - ABOR1  : arret si erreur d'execution

!  COMMON utilises : YOMCT0 - YOMCT3 - YOMLUN
!  ---------------        
!  Algorithme :  - controle de la configuration
!  ----------    - initialisation des COMMON et autres variables
!                - chargement des observations
!                - chargement de l'ebauche
!                - initialisations specifiques a CANARI
!                - execution de l'analyse
!--------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF    ,LELAM    ,LMESSP
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMA   , ONLY : LECFIO

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------
!  - 1 -  CONTROLE DE LA CONFIGURATION
!         ----------------------------

      IF ( NCONF.NE.701 ) THEN
        WRITE (NULOUT,803) NCONF
        CALL ABOR1 (' Configuration interdite  (s/p CAN1) ')
      ELSE
        WRITE (NULOUT,801) NCONF
      ENDIF

!-----------------------------------------------------------------------
!  - 2 -  INITIALISATIONS DE COMMON ET AUTRES VARIABLES
!         ---------------------------------------------

!  - 2.1 -  initialisation des COMMON et var. de niveaux 1, 2 et 3

      CALL SU1YOM
      CALL SU2YOM
      CALL SU3YOM

      NSTEP = 0
      NSPLI = 1

!-----------------------------------------------------------------------
!  - 3 -  CHARGEMENT DES OBSERVATIONS
!         ---------------------------

      CALL SUOBS

!-----------------------------------------------------------------------
!  - 4 -  CHARGEMENT DE L'EBAUCHE
!         -----------------------

      IF ( LELAM ) THEN
        CALL ELSAC
        CALL ESPNORMSM(0)
      ELSE
        IKFILE = 0
        CALL SUINIF(IKFILE)
        CALL SPNORM(0)
      ENDIF

!-----------------------------------------------------------------------
!  - 5 -  LECTURE ET IMPRESSIONS DES NAMELIST NECESSAIRES A CANARI
!         --------------------------------------------------------

      CALL CANALI

!-----------------------------------------------------------------------
!  - 6 -  ECHANGE D'OBS ENTRE PROCESSEURS
!         -------------------------------

      IF ( LMESSP .AND. LECFIO ) CALL CAEXCO

!-----------------------------------------------------------------------
!  - 7 -  INITIALISATIONS SPECIFIQUES
!         ---------------------------

      CALL CASINO

!--------------------------------------------------------------------
!  - 8 -  LANCEMENT DE L'ANALYSE
!         ----------------------

      CALL CANARI

      IF ( LELAM ) THEN
        CALL ESPNORMSM(0)
      ELSE
        CALL SPNORM(0)
      ENDIF

      WRITE (NULOUT,802) NCONF

!-----------------------------------------------------------------------
!  - 9 -  FORMATS
!         -------

 801  FORMAT(/,'    *********************************************',/,
     &         '    *                                           *',/,
     &         '    * BIENVENUE DANS L''ANALYSE OBJECTIVE CANARI *',/,
     &         '    *                                           *',/,
     &         '    *********************************************',/,
     &         ' DEBUT D''ANALYSE  configuration demandee ',I6)
 802  FORMAT(///,' ANALYSE TERMINEE  configuration demandee ',I6,///,
     &           '    *********************************************',/,
     &           '    *                                           *',/,
     &           '    * A BIENTOT DANS L''ANALYSE OBJECTIVE CANARI *',/,
     &           '    *                                           *',/,
     &           '    *********************************************')
 803  FORMAT(' La configuration ',I6,' n''est pas encore utilisable ',
     &       ///,'    *********************************************',/,
     &           '    *                                           *',/,
     &           '    * A BIENTOT DANS L''ANALYSE OBJECTIVE CANARI *',/,
     &           '    *                                           *',/,
     &           '    *********************************************')

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAN1
