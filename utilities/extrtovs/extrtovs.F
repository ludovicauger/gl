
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
!  Derniere mise a jour : 12/97
!---------------------------------------------------------------------
!  References : archivage.f    J. B.
!---------------------------------------------------------------------
!  Usage : fichier NAMELIST = NAMEEXTR
!          procedures associees : 
!---------------------------------------------------------------------
!  Compilation :
!     en local    sauf extr_module.f
!        cpp -R *.f  --> extr_cray.af
!        sed -f $HOME/bin/ote_dieze <extr_cray.af > extr_cray.f
!     sur cray
!        f90 -c -en -i64 extr_module.f
!        f90 -c -en -i64 extr_cray.f
!        bld r extrtovs.a *.o
!     laisser extr_module.o disponible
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
!  Derniere mise a jour : 
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE EXTR_MODULE
      USE YOMEXTR
!include "yomextr.h"

      INTEGER, INTENT(IN) :: KNUMSAT

      TYPE(DATA_TOVS) :: TOVS_NEW(NBMOCMA)
      TYPE(REF_TOVS) :: REF_NEW

!  - 1 -  Initialisation des tableaux

      CALL EXTR_INIT_2(TOVS_NEW)

!  - 2 -  Recherche des donnees a archiver

      CALL EXTR_LEC(KNUMSAT,REF_NEW,TOVS_NEW,ICRD)
      IF(ICRD /= 0) STOP 1

!  - 3 -  Archivage des donnees

      CALL EXTR_ARCHIV(KNUMSAT,REF_NEW,TOVS_NEW,ICRD)
      IF(ICRD /=0 ) STOP 1

      RETURN

      END SUBROUTINE EXTR_TOVS

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


