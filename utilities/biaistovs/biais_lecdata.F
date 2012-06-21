!#####################################################################
!
!  Objet : Lecture du fichier "data_tovs" 
!
!  Modules :
!      BIAIS_LECDATA_0        26/03/1999
!      BIAIS_LECDATA_1        26/03/1999
!      BIAIS_SELDATA_1        26/03/1999
!      BIAIS_SELDATA_2        26/03/1999
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!=====================================================================
!  05/10/1999 : V08 : separation data_tovs et Tb
!  28/02/2001 : D.P. (?) : verrue pour 206 lecdata_0
!#####################################################################==


      SUBROUTINE BIAIS_LECDATA_0(KOBS,KNBTOT)

!=====================================================================
!
!  Objet : Lecture debut du fichier "data_tovs" pour initialisation des
!                Tableaux de donnees
!
!  Arguments =
!     Sortie  : KOBS = nb max d'obs par reseau
!               KNBTOT = nb d'obs total 
!
!  Modifications
!    14/10/98 : passage test canal 10 a 8 - modif noms tableau
!               modif indice boucle 'JC =='
!    26/03/99 : passage a version 7 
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

      READ(NULTOVS,ERR=902) 
     &	NUMSAT, INBRES, NBCANOA, NTNUMCANO(1:NBCANOA)
      NINDSAT=NUMSAT-(NUMSAT/10)*10
      IF (INBRES == 0) THEN
          WRITE(NULOUT,9003)
	  CLOSE(NULTOVS)
          RETURN
      ENDIF
      READ(NULTOVS,ERR=902,IOSTAT=numerr)  (REF(J), J=1,INBRES) 
! initialisation
      IF ( NUMSAT == 205 ) THEN
	NBORSCAN=2
      ELSE IF ( NUMSAT == 206 ) THEN
    	NBORSCAN=3
	NCCL(1:31)=0; NCNU(1:31)=0; NCMER(1:31)=0
	NCTER(1:31)=0; NCICE(1:31)=0
      ELSE IF ( NUMSAT == 207 ) THEN
        NBORSCAN=3
      ELSE
        WRITE(NULOUT,1006)
      ENDIF

!  - 3 -  Traitement des dates

      JDDEB=DATE_MOINS(NDATFIN,NBRESLU-1) != fic precedent
! verification fin de fichier
      JR=INBRES
      DO WHILE ( (REF(JR)%NDATE*100+REF(JR)%NHEUR > NDATFIN).AND.
     &		 (JR >= 1) )
	JR=JR-1
      ENDDO
      IF (JR == 0) THEN
        WRITE(NULOUT,9002)
        RETURN
      ELSE
!	NDATFIN=REF(JR)%NDATE*100+REF(JR)%NHEUR
	JRFIN=JR
	JDFIN=REF(JR)%NDATE*100+REF(JR)%NHEUR
	NDATDEB=DATE_MOINS(JDFIN,NBRESLU-1) != fic precedent
      ENDIF
! verification debut de fichier
      JR=1
      DO WHILE ( (REF(JR)%NDATE*100+REF(JR)%NHEUR < NDATDEB).AND.
     &		 (JR <= INBRES) )
        JR=JR+1
      ENDDO
      IF (JR > INBRES) THEN
        WRITE(NULOUT,9003)
        RETURN
      ELSE
        NDATDEB=REF(JR)%NDATE*100+REF(JR)%NHEUR
	JRDEB=JR
      ENDIF
! impressions
      WRITE(NULOUT,1001) 'Demande  ',JDDEB,NDATFIN
      WRITE(NULOUT,1001) 'Effectif ',NDATDEB,JDFIN
      IF((JDFIN /= NDATFIN).OR.(JDDEB /= NDATDEB)) WRITE(NULOUT,1005) 
      WRITE(NULOUT,1002) NUMSAT,NTSAT(NINDSAT)
      WRITE(NULOUT,1003) NBRESLU

!  - 3 -  decompte des données
      KOBS= -NABSI
      KNBTOT=0
      DO J=1,INBRES
        KOBS = MAX(KOBS,REF(J)%NBTOVS)
	IF((J>=JRDEB).AND.(J<=JRFIN)) KNBTOT=KNBTOT+REF(J)%NBTOVS
      ENDDO
      IF (KNBTOT == 0) WRITE(NULOUT,9004)

!  - 3 -  mise a jour des bornes canal 8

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
      CALL BIAIS_IMPR_2

      REWIND(NULTOVS)
      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 4 -  Formats
 1000 FORMAT(/,' Lecture preliminaire des donnees data_tovs ',/,
     & '--------------------------------------------')
 1001 FORMAT(5X,A9,' du ',I10', au ',I10)
 1002 FORMAT('     Satellite n = ',I3,'  NOAA ',I2)
 1003 FORMAT('     Nb de reseaux = ',I4)
 1005 FORMAT(' WAR_date ')
 1006 FORMAT(' SAT ID NOT REGISTERED IN BIAS_LECDATA')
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


      SUBROUTINE BIAIS_LECDATA_1(KOBS,KNBTOT,PTOVS,PTB)

!=====================================================================
!
!  Objet : Lecture du fichier "data_tovs" 
!
!  Arguments =
!     Entree  : KOBS = nb max d'obs par reseau
!               KNBTOT = nb d'obs total 
!     Sorties : PTOVS = donnees tovs
!               PTB = Tb
!
!  Appels =  
!      biais_lib.f : DATE_PLUS
!      biais_qc.f : LBIAIS_QC_1, LBIAIS_QC_2, LBIAIS_QC_
!
!  Modifications
!    14/10/1998 : modif indice boucle 'JC =='
!    04/02/1999 : test canal 8 en dehors boucle masque canal
!    26/03/1999 : passage version 7
!    05/10/1999 : V08 : separation data_tovs et Tb
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KOBS, KNBTOT
      TYPE (DATA_TOVS), INTENT(OUT) :: PTOVS(KNBTOT)
      REAL, INTENT(OUT) :: PTB(KNBTOT,2,NBCANOA)

      TYPE (REF_TOVS) :: REF(NBRESM)
      TYPE (DATA_TOVS) :: LECTOVS(KOBS)
      REAL :: LECPTB(KOBS,2,NBCANOA)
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
      JR=0

! Boucle de lecture des mesures
!------------------------------
      lecreseau : DO JRES=1, INBRES

!  - 2 -  Lecture des donnees

        IDATRES=REF(JRES)%NDATE*100+REF(JRES)%NHEUR
        INBO=REF(JRES)%NBTOVS

        READ(NULTOVS,ERR=902)  (LECTOVS(J),LECPTB(J,:,:),J=1,INBO)

!  - 3 -  selection des journees

        IF ((IDATRES < NDATDEB).OR.(IDATRES > NDATFIN)) CYCLE lecreseau
	JR=JR+1
	lecobs : DO JO=1,INBO
          PTOVS(JVAL)=LECTOVS(JO)
	  PTB(JVAL,:,:)=LECPTB(JO,:,:)
          JVAL=JVAL+1
        ENDDO lecobs

! Fin de Boucle de lecture 
!------------------------------
      ENDDO lecreseau
      CLOSE(NULTOVS)
      NBRESLU=JR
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


      SUBROUTINE BIAIS_SELDATA_1(KNBTOT,PTOVS,PTB,KTSEL)

!=====================================================================
!  Objet : selection des donnees pour scan
!          controle de qualite de base
!              qc1 = elim cote-absent, clair/nuageux-absent, 
!                   controle NSURF
!              qc2 = Tb entre 150K et 350K
!              qc3 = |Tbres| <20K 
!              qc0 = determination choix du canal
!
!  Arguments =
!     Entrees : KNBTOT = Nb total d'obs 
!               PTOVS = donnees
!               PTB = Tb
!     Sorties : KTSEL =  0=rejet   1=retenu
!
!  Appels =
!      biais_qc.f : LBIAIS_QC_0, LBIAIS_QC_1, LBIAIS_QC_2, LBIAIS_QC_3
!
!  Modifs
!    04/02/1999 : test canal 8 en dehors boucle masque canal
!    26/03/1999 : passage version 7 
!    05/10/1999 : V08 : separation data_tovs et Tb
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KNBTOT
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS(KNBTOT)
      REAL, INTENT(IN) :: PTB(KNBTOT,2,NBCANOA)
      INTEGER, INTENT(OUT) :: KTSEL(KNBTOT)

      INTEGER ITBD(5),ITSELBD(5)
      ITBD(:)=0
      ITSELBD=(/ 1,1,1,1,1 /)

      KTSEL(:)=0
      IT=0

      lecobs : DO JO=1,KNBTOT
        IF (.NOT.LBIAIS_QC_1(PTOVS(JO),ITBD,ITSELBD) )  CYCLE lecobs
        IF ( .NOT.LBIAIS_QC_4(PTOVS(JO),PTB(JO,:,:)) )  CYCLE lecobs !canal 8
        leccanal : DO JC=1,NBCANOA
	  IC=NTNUMCANO(JC)
          IF ( LBIAIS_QC_0(IC,PTOVS(JO)) ) THEN
            IF ( .NOT.LBIAIS_QC_2(PTB(JO,1,JC)) ) CYCLE lecobs !Tb
            IF ( .NOT.LBIAIS_QC_3(PTB(JO,2,JC)) ) CYCLE lecobs !Re
          ENDIF
        ENDDO leccanal
	KTSEL(JO)=1
      ENDDO lecobs

!  - 5 -  Impressions de controle

      WRITE(NULOUT,1010) SUM(KTSEL(:))
      RETURN

!  - 6 -  Formats

 1010 FORMAT('Selection pour scan : ',I10)


      END SUBROUTINE BIAIS_SELDATA_1

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE BIAIS_SELDATA_2(KNBTOT,PTOVS,PTB,KTSEL)

!=====================================================================
!  Objet : selection des donnees pour coef
!          controle de qualite de base
!              qc1 = elim cote-absent, clair/nuageux-absent, 
!                   selection par bande, controle NSURF
!              qc2 = Tb entre 150K et 350K
!              qc3 = |Tbres| <20K 
!              qc0 = determination choix du canal
!
!  Arguments =
!     Entrees : KNBTOT = Nb total d'obs 
!               PTOVS = donnees
!               PTB = Tb
!     Sorties : KTSEL =  0=rejet   1=retenu
!
!  Appels =
!      biais_qc.f : LBIAIS_QC_0, LBIAIS_QC_1, LBIAIS_QC_2, LBIAIS_QC_3
!
!  Modifs
!    04/02/1999 : test canal 8 en dehors boucle masque canal
!    26/03/1999 : passage version 7 
!    05/10/1999 : V08 : separation data_tovs et Tb
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KNBTOT
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS(KNBTOT)
      REAL, INTENT(IN) :: PTB(KNBTOT,2,NBCANOA)
      INTEGER, INTENT(OUT) :: KTSEL(KNBTOT)

      INTEGER ITBD(5),ITSELBD(5)
      ITBD(:)=0
      ITSELBD=(/ 1,1,4,1,1 /)

      KTSEL(:)=0

      lecobs : DO JO=1,KNBTOT
        IF (.NOT.LBIAIS_QC_1(PTOVS(JO),ITBD,ITSELBD) ) CYCLE lecobs
        IF ( .NOT.LBIAIS_QC_4(PTOVS(JO),PTB(JO,:,:)) ) CYCLE lecobs !canal 8
        leccanal : DO JC=1,NBCANOA
	  IC=NTNUMCANO(JC)
          IF ( LBIAIS_QC_0(IC,PTOVS(JO)) ) THEN
            IF ( .NOT.LBIAIS_QC_2(PTB(JO,1,JC)) ) CYCLE lecobs !Tb
            IF ( .NOT.LBIAIS_QC_3(PTB(JO,2,JC)) ) CYCLE lecobs !Tb
          ENDIF
        ENDDO leccanal
	KTSEL(JO)=1
      ENDDO lecobs

!  - 5 -  Impressions de controle

      WRITE(NULOUT,1010) SUM(KTSEL(:))

      RETURN

!  - 6 -  Formats

 1010 FORMAT('Selection pour coef : ',I10)

      END SUBROUTINE BIAIS_SELDATA_2

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
