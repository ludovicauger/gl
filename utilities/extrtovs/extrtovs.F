
      PROGRAM EXTRTOVS

!=====================================================================
!  Objet : lecture des obs et des ecarts des TOVS sur cmafoc
!
!  Appels : 
!       extr_namelist.f : EXTR_NAMELIST
!       extr_init : EXTR_INIT
!       interne : EXTR_TOVS
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!---------------------------------------------------------------------
! 29/09/1999 : V04 : separation DATA_TOVS et Tb
!=====================================================================


!---------------------  INITIALISATIONS  -----------------------------

!  - 0 -  Declaration et initialisation des variables
      USE YOMEXTR
      CHARACTER*15 CLFIC

!  - 1 -  Initialisations generales et lecture NAMELIST
!         Verification des fichiers data_tovs

      CALL EXTR_INIT_0

      CALL EXTR_NAMELIST(ICRD)
      IF(ICRD == 1) STOP 1

!  - 2 -  Chargement du tableau de donnees (+ initialisations)

      CALL CMA_CHAR

      CALL EXTR_INIT_1

!  - 3 -  Lecture des obs de tovs et archivage

      DO JSAT=1,NBSAT
        INUMSAT=NTSAT(JSAT)
        NBCANO=NTNBCANO(INUMSAT)
        CALL EXTR_TOVS(INUMSAT)
      ENDDO

!  - 4 -  Fin de programme

      STOP

      END PROGRAM EXTRTOVS

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE EXTR_TOVS(KNUMSAT)

!=====================================================================
!  Objet : Recuperation des donnees tovs obs et residus
!          Archivage sur fichier
!
!     Entrees : KNUMSAT = numero satellite
!
!  Appel : 
!      extr_lecdata.f : EXTR_LEC
!      extr_archiv.f : EXTR_ARCHIV
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE EXTR_MODULE
      USE YOMEXTR

      INTEGER, INTENT(IN) :: KNUMSAT

      TYPE(REF_TOVS) :: REF_NEW
      TYPE(DATA_TOVS) :: TOVS_NEW(NBMOCMA)
      REAL ZTB_NEW(NBMOCMA,2,NBCANO)

!  - 1 -  Initialisation des tableaux

      CALL EXTR_INIT_2(TOVS_NEW,ZTB_NEW)

!  - 2 -  Recherche des donnees a archiver

      CALL EXTR_LEC(KNUMSAT,REF_NEW,TOVS_NEW,ZTB_NEW,ICRD)
      IF(ICRD == 2) STOP 2
      IF(ICRD == 1) RETURN

!  - 3 -  Archivage des donnees

      CALL EXTR_ARCHIV(KNUMSAT,REF_NEW,TOVS_NEW,ZTB_NEW,ICRD)
      IF(ICRD /=0 ) STOP 3

      RETURN

      END SUBROUTINE EXTR_TOVS

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


