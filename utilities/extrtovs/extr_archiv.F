!#####################################################################
!
!  Objet : Archivage sur fichier "data_tovs_*"
!
!  Modules :
!     EXTR_ARCHIV     12/97
!     EXTR_ARCH_1     12/97
!     EXTR_ARCH_2     12/97
!     EXTR_ARCH_3     12/97
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!=====================================================================
!  21/05/1999 : V03 : suppression IOPER remplace par NBRESM
!  29/09/1999 : V04 : separation DATA_TOVS et Tb
!#####################################################################


      SUBROUTINE EXTR_ARCHIV(KNUMSAT,PREF_NEW,PTOVS_NEW,PTB_NEW,KCRD)

!=====================================================================
!  Objet : Archivage des donnees tovs obs et residus et infos
!
!     Entrees : KNUMSAT = numero satellite
!               PREF_NEW = date milieu periode, heure, nb de tovs
!               PTOVS_NEW = reseaux tovs
!               PTB_NEW = Tb
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!  Appel : 
!      extr_lecdata.f : EXTR_LECDATA_0
!      extr_lib.f : EXTR_POSRES
!      interne : EXTR_ARCH_1, EXTR_ARCH_2, EXTR_ARCH_3
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE EXTR_MODULE
      USE YOMEXTR

#include "param.h"
#include "yomfic.h"

      INTEGER, INTENT(IN) :: KNUMSAT
      TYPE(REF_TOVS), INTENT(IN) :: PREF_NEW       
      TYPE(DATA_TOVS), INTENT (IN) :: PTOVS_NEW(NBMOCMA)
      REAL, INTENT (IN) :: PTB_NEW(NBMOCMA,2,NBCANO)
      INTEGER, INTENT(OUT) :: KCRD

      TYPE(REF_TOVS) :: REF_ARCH(NBRESM)
      CHARACTER*15 CLFIC

      KCRD=1

!  - 1 - ouverture des fichiers

      WRITE(CLFIC,'(''DATA_TOVS_'',I3)') KNUMSAT
      OPEN(NULTOVS,FILE=CLFIC,FORM='UNFORMATTED',ERR=901)
      CLFIC=CLFIC(1:13)//'.N'
      OPEN(NULARCH,FILE=CLFIC,FORM='UNFORMATTED',STATUS='NEW',ERR=901)

!  - 2 -  Lecture infos generales du fichier d'archives

      CALL EXTR_LECDATA_0(INBRES,REF_ARCH,ICRD)
      INBTOVS=PREF_NEW%NBTOVS

!  - 3 -  Pas de fichier d'archive ou aucun reseau archive

      IF (ICRD /= 0) THEN
          WRITE(NULARCH,ERR=902)                                    ! art1
     &	    KNUMSAT,1,NBCANO,NTNUMCANO(KNUMSAT,1:NBCANO)       
          WRITE(NULARCH,ERR=902) PREF_NEW                           ! art 2
          CALL EXTR_ARCH_1(INBTOVS,NBMOCMA,PTOVS_NEW,PTB_NEW,ICRD)  !art 3++
          IF(ICRD /= 0) GOTO 902

!  - 4 - Insertion dans fichier

      ELSE
	  ICONST=1
	  IF ( INBRES < NBRESM ) ICONST=0
          CALL EXTR_POSRES(INBRES,REF_ARCH,PREF_NEW,IPOSRES,IEXIST)
          IF(IPOSRES*ICONST*IEXIST == 1) GOTO 903
          INBRESA=INBRES+IEXIST*(1-ICONST)
          WRITE(NULARCH,ERR=902)              ! article 1
     &	    KNUMSAT,INBRESA,NBCANO,NTNUMCANO(KNUMSAT,1:NBCANO)       
          CALL EXTR_ARCH_2(INBRES,REF_ARCH,PREF_NEW,IPOSRES,
     &       IEXIST,ICONST,ICRD)
          IF(ICRD /= 0) RETURN
          CALL EXTR_ARCH_3(INBRES,REF_ARCH,INBTOVS,PTOVS_NEW,
     &       PTB_NEW,IPOSRES,IEXIST,ICONST,ICRD)
      ENDIF

      KCRD=0
      CLOSE(NULTOVS)
      CLOSE(NULARCH)

      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats

 9001 FORMAT(' ERR : extr_archiv : Pb ouverture ',A15,/)
 9002 FORMAT(' ERR : extr_archiv : Pb ecriture '/)
 9003 FORMAT(' ERR : extr_archiv : Date trop ancienne '/)

!  - 6 -  Erreurs

 901  WRITE(NULOUT,9001) CLFIC
      CLOSE(NULTOVS)
      RETURN
 902  WRITE(NULOUT,9002)
      CLOSE(NULTOVS)
      RETURN
 903  WRITE(NULOUT,9003)
      RETURN
      CLOSE(NULARCH)
      CLOSE(NULTOVS)

      RETURN

      END SUBROUTINE EXTR_ARCHIV

C:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE EXTR_ARCH_1(KNBTOVS,KDIM,PTOVS_DATA,PTB,KCRD)

!=====================================================================
!  Objet : Archivage des donnees tovs obs et residus d'un message
!
!     Entrees : KNBTOVS = nb de tovs
!               KDIM = dimension des tableaux
!               PTOVS_DATA = reseau tovs a archiver
!               PTB = Tb
!
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE EXTR_MODULE
      USE YOMEXTR

      INTEGER, INTENT(IN) :: KNBTOVS, KDIM
      TYPE(DATA_TOVS), INTENT (IN) :: PTOVS_DATA(KDIM)
      REAL, INTENT (IN) :: PTB(KDIM,2,NBCANO)
      INTEGER, INTENT(OUT) :: KCRD
      KCRD=1

!  - 1 -  Ecriture de l'article

      WRITE(NULARCH,ERR=901) 
     &	(PTOVS_DATA(JO),PTB(JO,:,:),JO=1,KNBTOVS)
      KCRD=0

 901  RETURN

      END SUBROUTINE EXTR_ARCH_1

C:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

      SUBROUTINE EXTR_ARCH_2(KNBRES,PREF_ARCH,PREF_NEW,KPOSRES,
     &        KEXIST,KCONST,KCRD)

!=====================================================================
!  Objet : Archivage article 2 dans un fichier existant
!
!     Entrees : KNBRES = nb de messages tovs
!               PREF_ARCH = date, heure, nb obs par reseau
!               PREF_NEW = date, heure, nb obs du nouveau reseau
!               KPOSRES = position du reseau
!               KEXIST = 0:remplacement  1:ajout
!               KCONST = 0:augmentation  1:fichier constant
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE EXTR_MODULE
      USE YOMEXTR

#include "param.h"
#include "yomfic.h"

      INTEGER, INTENT(IN) :: KNBRES, KPOSRES, KEXIST
      TYPE(REF_TOVS), INTENT(IN) :: PREF_NEW
      TYPE(REF_TOVS), INTENT(IN) :: PREF_ARCH(NBRESM)  
      INTEGER, INTENT(OUT) :: KCRD
      TYPE(REF_TOVS) :: REF_NEWARCH(NBRESM)
      KCRD=1

!  - 1 -  Constitution du nouveau tableau de references

! donnees precedentes
      IDEB=KPOSRES-1
      IF(IDEB > KCONST*KEXIST) THEN
          DO JA=1+KCONST*KEXIST,IDEB
          REF_NEWARCH(JA-KCONST*KEXIST)=PREF_ARCH(JA)
          ENDDO
      ENDIF
! nouvelle donnee
      REF_NEWARCH(KPOSRES-KCONST*KEXIST)=PREF_NEW
! donnees suivantes
      INBRESA=KNBRES+KEXIST*(1-KCONST)
      DO JA=KPOSRES+1-KCONST*KEXIST,INBRESA
        REF_NEWARCH(JA)=PREF_ARCH(JA-KEXIST*(1-KCONST))
      ENDDO


!  - 2 -  Ecriture de l'article

      WRITE(NULARCH,ERR=901) (REF_NEWARCH(JO),JO=1,INBRESA)
      KCRD=0
      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 3 -  Formats

 9001 FORMAT(' ERR : extr_archiv_2 : Pb ecriture ',/)

!  - 4 -  Erreurs

 901  WRITE(NULOUT,9001)
      RETURN

      END SUBROUTINE EXTR_ARCH_2

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

      SUBROUTINE EXTR_ARCH_3(KNBRES,PREF_ARCH,KNBTOVS,PTOVS_NEW,
     &      PTB_NEW,KPOSRES,KEXIST,KCONST,KCRD)

!=====================================================================
!  Objet : Archivage articles de donnees dans un fichier existant
!
!     Entrees : KNBRES = nb de messages tovs
!               PREF_ARCH = date, heure, nb obs par reseau
!               KNBTOVS = nb de tovs
!               PTOVS_NEW = valeurs des tovs
!               PTB_NEW = Tb
!               KPOSRES = position du reseau
!               KEXIST = 0:remplacement  1:ajout
!               KCONST = 0:augmentation  1:fichier constant
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!  Appel : 
!      extr_lecdata : EXTR_LECARCH
!      interne : EXTR_ARCH_1
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE EXTR_MODULE
      USE YOMEXTR

      INTEGER, INTENT(IN) :: KNBRES, KNBTOVS, KPOSRES, KEXIST
      TYPE(REF_TOVS), INTENT(IN) :: PREF_ARCH(NBRESM)
      TYPE(DATA_TOVS), INTENT (IN) :: PTOVS_NEW(NBMOCMA)
      REAL, INTENT (IN) :: PTB_NEW(NBMOCMA,2,NBCANO)
      INTEGER, INTENT(OUT) :: KCRD

      TYPE(DATA_TOVS) :: TOVS_ARCH(NBMOBS)
      REAL PTB_ARCH(NBMOBS,2,NBCANO)

      KCRD=1

!  - 1 -  Lecture et ecriture des donnees precedentes

      IF( KCONST*KEXIST == 1) THEN
        INBO=PREF_ARCH(1)%NBTOVS
        CALL EXTR_LECARCH(INBO,TOVS_ARCH,PTB_ARCH,ICRD)
      ENDIF
      IDEB=KPOSRES-1
      IF(IDEB > KCONST*KEXIST) THEN
        DO JR=1+KCONST*KEXIST,IDEB
          INBO=PREF_ARCH(JR)%NBTOVS
          CALL EXTR_LECARCH(INBO,TOVS_ARCH,PTB_ARCH,ICRD)
          IF(ICRD /= 0) RETURN
          CALL EXTR_ARCH_1(INBO,NBMOBS,TOVS_ARCH,PTB_ARCH,ICRD)
          IF(ICRD /= 0) RETURN
        ENDDO
      ENDIF

!  - 2 -  Lecture et ecriture des nouvelles donnees

      CALL EXTR_ARCH_1(KNBTOVS,NBMOCMA,PTOVS_NEW,PTB_NEW,ICRD)
      IF(ICRD /= 0) RETURN
      IF((KEXIST == 0).AND.(KNBRES > 1)) THEN
        INBO=PREF_ARCH(KPOSRES)%NBTOVS
        CALL EXTR_LECARCH(INBO,TOVS_ARCH,PTB_ARCH,ICRD)
        IF(ICRD /= 0) RETURN
      ENDIF

!  - 3 -  Lecture et ecriture des donnees suivantes

      DO JR=KPOSRES+1-KEXIST,KNBRES
        INBO=PREF_ARCH(JR)%NBTOVS
        CALL EXTR_LECARCH(INBO,TOVS_ARCH,PTB_ARCH,ICRD)
        IF(ICRD /= 0) RETURN
        CALL EXTR_ARCH_1(INBO,NBMOBS,TOVS_ARCH,PTB_ARCH,ICRD)
        IF(ICRD /= 0) RETURN
      ENDDO

!  - 3 -  Fin du sous-programme

      KCRD=0
      RETURN

      END SUBROUTINE EXTR_ARCH_3

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

