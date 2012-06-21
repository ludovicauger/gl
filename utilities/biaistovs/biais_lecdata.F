!#####################################################################
!
!  Objet : Lecture du fichier "data_tovs" 
!
!  Modules :
!      BIAIS_LECDATA_0 + BIAIS_SELDATA_0         03/97
!      BIAIS_LECDATA_1        03/97
!      BIAIS_SELDATA_1        03/97
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!#####################################################################==


      SUBROUTINE BIAIS_LECDATA_0(KOBS,KNBTOT)

!=====================================================================
!
!  Objet : Lecture du fichier "data_tovs" pour initialisation des
!                Tableaux de donnees
!
!  Arguments =
!     Sortie  : KOBS = nb max d'obs par reseau
!               KNBTOT = nb d'obs total a utiliser
!
!  Appels = 
!      interne : BIAIS_SELDATA_0
!
!  Modifications
!    14/10/98 : passage test canal 10 a 8 - modif noms tableau
!               modif indice boucle 'JC =='
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS

      INTEGER, INTENT(OUT) :: KOBS, KNBTOT
      TYPE(REF_TOVS) :: REF(NBRESM)
      KNBTOT=0

!  - 1 -  Lecture des donnees generales

      WRITE(NULOUT,1000)
      OPEN(NULTOVS,FILE='data_tovs',FORM='UNFORMATTED',STATUS='OLD',
     & ERR=901)

      READ(NULTOVS,ERR=902) NUMSAT, INBRES
      NINDSAT=NUMSAT-(NUMSAT/10)*10
      IF (INBRES == 0) THEN
          WRITE(NULOUT,9003)
	  CLOSE(NULTOVS)
          RETURN
      ENDIF
      READ(NULTOVS,ERR=902,IOSTAT=numerr)  (REF(J), J=1,INBRES) 

!  - 2 -  mise a jour des bornes canal 8

      IF (NINT(VMIN8) /= NABSI) THEN
          VT8(1,2)=VMIN8
      ELSE
          VT8(1,2)=VTMIN8(NINDSAT)
      ENDIF
      VT8(1,1)=VT8(1,2)+V8TER
      VT8(1,3)=VT8(1,2)+V8ICE
      IF (NINT(VMAX8) /= NABSI) THEN
          VT8(2,:)=VMAX8
      ELSE
          VT8(2,:)=VTMAX8(NINDSAT)
      ENDIF

!  - 3 -  Traitement des donnees initiales

      KOBS= -NABSI
      DO J=1,INBRES
        KOBS = MAX(KOBS,REF(J)%NBTOVS)
      ENDDO

!  - 4 -  Comptage des donnees

      CALL BIAIS_SELDATA_0(INBRES,REF,KOBS,KNBTOT)
      IF (KNBTOT == 0) WRITE(NULOUT,9004)

!  - 5 - Impressions bornes 8

      CALL BIAIS_IMPR_2

      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 4 -  Formats
 1000 FORMAT(/,' Lecture preliminaire des donnees data_tovs ',/,
     & '--------------------------------------------')
 9001 FORMAT(' ERR : biais_lecdata_0 : Pas de fichier data_tovs',/)
 9002 FORMAT(' ERR : biais_lecdata_0 : Pb de lecture',/)
 9003 FORMAT(' ERR : biais_lecdata_0 : Pas de donnees utilisables',/)
 9004 FORMAT(' ERR : biais_lecdata_0 : Pb selection de donnees',/)

!  - 5 -  Erreurs

 901  WRITE(NULOUT,9001)
      RETURN
 902  WRITE(NULOUT,9002)
      RETURN

!  - 6 -  Fin du sous-programme avec PB

      END SUBROUTINE BIAIS_LECDATA_0

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE BIAIS_SELDATA_0(KNBRES,KREF,KOBS,KNBTOT)

!=====================================================================
!  Objet : selection des donnees
!          controle de qualite de base
!              qc1 = elim cote-absent, clair/nuageux-absent, 
!                   controle NSURF, bandes
!              qc2 = Tb entre 150K et 350K
!              qc3 = |Tbres| <20K 
!              qc0 = determination choix du canal
!
!  Arguments =
!     Entree  : KNBRES = nb de reseaux
!               KREF = references des donnees
!               KOBS = nb max d'obs par reseaux
!     Sorties : KNBTOT = Nb total d'obs retenues
!
!  Appels =
!      biais_lib.f : DATE_PLUS
!      biais_qc.f : LBIAIS_QC_0, LBIAIS_QC_1, LBIAIS_QC_2, LBIAIS_QC_3
!
!  Modifs
!    04/02/1999 : test canal 8 en dehors boucle masque canal
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KNBRES, KOBS
      TYPE (REF_TOVS), INTENT(IN) :: KREF(NBRESM)
      INTEGER, INTENT(OUT) :: KNBTOT

      TYPE (DATA_TOVS) :: TOVS(KOBS)
      INTEGER ITBD(5)

      KNBTOT=0
      ITBD(:)=0

C  - 1 -  Initialisations

      JDDEB=DATE_MOINS(NDATFIN,NBRESLU-1) != fic precedent
! verification fin de fichier
      JR=KNBRES
      DO WHILE ( (KREF(JR)%NDATE*100+KREF(JR)%NHEUR > NDATFIN).AND.
     &		 (JR >= 1) )
	JR=JR-1
      ENDDO
      IF (JR == 0) THEN
        WRITE(NULOUT,9002)
        RETURN
      ELSE
!	NDATFIN=KREF(JR)%NDATE*100+KREF(JR)%NHEUR
	JRFIN=JR
	JDFIN=KREF(JR)%NDATE*100+KREF(JR)%NHEUR
	NDATDEB=DATE_MOINS(JDFIN,NBRESLU-1) != fic precedent
      ENDIF
! verification debut de fichier
      JR=1
      DO WHILE ( (KREF(JR)%NDATE*100+KREF(JR)%NHEUR < NDATDEB).AND.
     &		 (JR <= KNBRES) )
        JR=JR+1
      ENDDO
      IF (JR > KNBRES) THEN
        WRITE(NULOUT,9003)
        RETURN
      ELSE
        NDATDEB=KREF(JR)%NDATE*100+KREF(JR)%NHEUR
	JRDEB=JR
      ENDIF

! Boucle de lecture des mesures
!------------------------------
      JR=0
      lecreseau : DO JRES=1, KNBRES
!  - 2 -  Lecture des donnees

        IDATRES=KREF(JRES)%NDATE*100+KREF(JRES)%NHEUR
        INBO=KREF(JRES)%NBTOVS

        READ(NULTOVS,ERR=901)  (TOVS(J),J=1,INBO)

!  - 3 -  selection des journees

        IF((IDATRES < NDATDEB).OR.(IDATRES > NDATFIN)) CYCLE lecreseau

!  - 4 -  controles de qualites preliminaires

        lecobs : DO JO=1,INBO
          IF (.NOT.LBIAIS_QC_1(TOVS(JO),ITBD) ) CYCLE lecobs
          IF ( .NOT.LBIAIS_QC_4(TOVS(JO)) ) CYCLE lecobs !canal 8
          leccanal : DO JC=1,NBCANO
          IF ( LBIAIS_QC_0(JC,TOVS(JO)) ) THEN
            IF ( .NOT.LBIAIS_QC_2(TOVS(JO)%VTB(1,JC)) ) CYCLE lecobs !Tb
            IF ( .NOT.LBIAIS_QC_3(TOVS(JO)%VTB(2,JC)) ) CYCLE lecobs !Re
          ENDIF
          ENDDO leccanal
          KNBTOT=KNBTOT+1
        ENDDO lecobs

! Fin de Boucle de lecture 
!------------------------------
	JR=JR+1
      ENDDO lecreseau
      NBRESLU=JR
      REWIND(NULTOVS)

!  - 5 -  Impressions de controle

      WRITE(NULOUT,1001) 'Demande  ',JDDEB,NDATFIN
      WRITE(NULOUT,1001) 'Effectif ',NDATDEB,JDFIN
      IF((JDFIN /= NDATFIN).OR.(JDDEB /= NDATDEB)) WRITE(NULOUT,1005) 
      WRITE(NULOUT,1002) NUMSAT,NTSAT(NINDSAT)
      WRITE(NULOUT,1003) NBRESLU
      WRITE(NULOUT,1004) KNBTOT
      RETURN

!  - 6 -  Formats

 1001 FORMAT(5X,A9,' du ',I10', au ',I10)
 1002 FORMAT('     Satellite n = ',I3,'  NOAA ',I2)
 1003 FORMAT('     Nb de reseaux = ',I4)
 1004 FORMAT('     Nb total de donnees retenues = ',I8)
 1005 FORMAT(' WAR_date ')
 9001 FORMAT(' ERR : biais_seldata_0 : Pb de lecture',/)
 9002 FORMAT(' ERR : biais_seldata_0 : Pb de date finale',/)
 9003 FORMAT(' ERR : biais_seldata_0 : Pb de date initiale',/)

!  - 7 -  Erreurs

 901  WRITE(NULOUT,9001)
      KNBTOT=0
      CLOSE(NULTOVS)

!  - 8 -  Fin du sous-programme

      RETURN

      END SUBROUTINE BIAIS_SELDATA_0

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE BIAIS_LECDATA_1(KOBS,KNBTOT,PTOVS)

!=====================================================================
!
!  Objet : Lecture du fichier "data_tovs" 
!
!  Arguments =
!     Entree  : KOBS = nb max d'obs par reseau
!               KNBTOT = nb d'obs total a utiliser
!     Sorties : PTOVS = donnees tovs
!
!  Appels =  
!      biais_lib.f : DATE_PLUS
!      biais_qc.f : LBIAIS_QC_1, LBIAIS_QC_2, LBIAIS_QC_
!
!  Modifications
!    14/10/1998 : modif indice boucle 'JC =='
!    04/02/1999 : test canal 8 en dehors boucle masque canal
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KOBS, KNBTOT
      TYPE (DATA_TOVS), INTENT(OUT) :: PTOVS(KNBTOT)

      TYPE (REF_TOVS) :: REF(NBRESM)
      TYPE (DATA_TOVS) :: LECTOVS(KOBS)
      INTEGER ITBD(5)

      ITBD(:)=0

!  - 1 -  Lecture des donnees generales

      WRITE(NULOUT,1000)

      READ(NULTOVS,ERR=902) IVAL, INBRES
      IF (INBRES == 0) THEN
          WRITE(NULOUT,9003)
          STOP 1
      ENDIF
      READ(NULTOVS,ERR=902,IOSTAT=numerr)  (REF(J), J=1,INBRES)

      JVAL=1

! Boucle de lecture des mesures
!------------------------------
      lecreseau : DO JRES=1, INBRES

!  - 2 -  Lecture des donnees

        IDATRES=REF(JRES)%NDATE*100+REF(JRES)%NHEUR
        INBO=REF(JRES)%NBTOVS

        READ(NULTOVS,ERR=902)  (LECTOVS(J),J=1,INBO)

!  - 3 -  selection des journees

        IF ((IDATRES < NDATDEB).OR.(IDATRES > NDATFIN)) CYCLE lecreseau

!  - 4 -  controles de qualites preliminaires cf seldata0
        lecobs : DO JO=1,INBO
          IF ( .NOT.LBIAIS_QC_1(LECTOVS(JO),ITBD) ) CYCLE lecobs
          IF ( .NOT.LBIAIS_QC_4(LECTOVS(JO)) ) CYCLE lecobs !canal 8
          leccanal : DO JC=1,NBCANO
          IF ( LBIAIS_QC_0(JC,LECTOVS(JO)) ) THEN
            IF ( .NOT.LBIAIS_QC_2(LECTOVS(JO)%VTB(1,JC)) ) CYCLE lecobs
            IF ( .NOT.LBIAIS_QC_3(LECTOVS(JO)%VTB(2,JC)) ) CYCLE lecobs
          ENDIF
          ENDDO leccanal
! sauvegardes des donnees
          PTOVS(JVAL)=LECTOVS(JO)
          JVAL=JVAL+1
        ENDDO lecobs

! Fin de Boucle de lecture 
!------------------------------
      ENDDO lecreseau
      CLOSE(NULTOVS)
      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats

 1000 FORMAT(/,' * Lecture des donnees data_tovs ')
 9002 FORMAT(' ERR : biais_lecdata_1 : Pb de lecture',/)
 9003 FORMAT(' ERR : biais_lecdata_1 : Pas de donnees utilisables',/)

!  - 6 -  Erreurs

 902  WRITE(NULOUT,9002)
      CLOSE(NULTOVS)
      STOP 1

!  - 7 -  Fin du sous-programme avec PB

      RETURN

      END SUBROUTINE BIAIS_LECDATA_1


!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
