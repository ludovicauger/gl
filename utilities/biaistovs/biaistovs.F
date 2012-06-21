
      PROGRAM BIAISTOVS

!=====================================================================
!  Objet : calcul des coefficients de correction des donnees TOVS
!
!  Appels : 
!       biais_namelist.f : BIAIS_NAMELIST
!       biais_lecdata.f : BIAIS_LECDATA_0
!       biais_init.f : BIAIS_INIT
!       biais_impr.f : BIAIS_IMPR_1
!       biais_control.f : BIAIS_CONTROL_0
!       biais_calcul.f : BIAIS_CALCUL
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!  Derniere mise a jour : 01/98
!---------------------------------------------------------------------
!  References : Technical Memorandum N³186  J.R.Eyre
!               Script/programmes de R. Saunders
!               debiaisage.f    J. Bartik
!---------------------------------------------------------------------
!  Usage : fichier NAMELIST = NAMEBIAIS
!          procedures associees : proc_biaistovs et recup_biaistovs
!---------------------------------------------------------------------
!  Versions
!     3 : 12/1999
!         modif estimation du biais angulaires (interpolation)
!     4 : 01/1999
!         modif utilisation scan entre 3 et 16
!         modif utilisation du rogue-test (elim de toute l'obs)
!         ajout test glace de mer
!     5 : 02/1999
!         modif test canal 8
!         altitude max = 1500m
!---------------------------------------------------------------------
!  Compilation :
! 
!=====================================================================

!---------------------  INITIALISATIONS  -----------------------------

!  - 00 -  Declaration et initialisation des variables
      USE YOMBIAIS

!  - 01 -  Initialisations generales

      CALL BIAIS_INIT(ICRD)
      IF(ICRD == 1) STOP 1
      WRITE(NULOUT,1000)

!  - 02 -  Lecture de la NAMELIST

      CALL BIAIS_NAMELIST(ICRD)
      IF(ICRD == 1) STOP 1

!  - 03 -  Controle,traitement des donnees et impressions

      CALL BIAIS_CONTROL_1(ICRD)
      IF(ICRD == 1) STOP 1
      CALL BIAIS_IMPR_1

!  - 04 -  Recherche sommaire de dimensions des tableaux
! rejet cotes, clair/nuageux 
! pour canaux utilises : tb entre 150/350K, Tbres entre -20/20K
      CALL BIAIS_LECDATA_0(IOBS,INBTOT)
      IF(INBTOT == 0) STOP 1


!------------ CALCULS DES BIAIS et ARCHIVAGES ------------------

      CALL BIAIS_CALCUL(IOBS,INBTOT)


!---------------------------------------------------------------------

!  - 9 -  Formats
 1000 FORMAT(/,20X,'------------------------------',/,
     &         20X,'|  Execution de biaistovs.f  |',/,
     &         20X,'------------------------------',/)

      STOP

      END PROGRAM BIAISTOVS

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
