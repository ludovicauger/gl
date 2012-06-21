!#####################################################################
!
!  Objet : Controles 
!
!  Modules :
!      BIAIS_CONTROL_1              03/97
!      BIAIS_CONTROL_2              03/97
!      BIAIS_CONTROL_3              03/97
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!
!#####################################################################


      SUBROUTINE BIAIS_CONTROL_1(KCRD)

!=====================================================================
!  Objet : Verification des donnees d'entree
!          Traitements des donnees
!
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS

      INTEGER, INTENT(OUT) :: KCRD
      KCRD=0

      WRITE(NULOUT,1000)

!  - 1 -  Controle archivage des fichiers

      IF (.NOT.LCSCAN) LFSCAN=.FALSE.
      IF (.NOT.LCCOEF) LFCOEF=.FALSE.

!  - 2 - validite des options de calcul

! aucun calcul demande
      IF ((.NOT.LCSCAN).AND.(.NOT.LCCOEF)) THEN
          WRITE(NULOUT,9021)
          KCRD=1
      ENDIF

! NSURF et calcul par canal
      IF (NSURF == 1) NCTER(:)=0
      IF (NSURF == 3) NCMER(:)=0

! calcul scan - lissage
      IF ( (NBBAND < NLISBD) .OR. (NBBAND+1 < 2*NLISBD) ) THEN
          WRITE(NULOUT,9022)
          KCRD=1
      ENDIF
      IF ( NLISBD < 1 ) THEN
          WRITE(NULOUT,9023)
          KCRD=1
      ENDIF

! calcul coeff - vecteur propre
      IF ( NBEIG > NBPRED) THEN
          WRITE(NULOUT,9024)
          KCRD=1
      ENDIF

!  - 3 -  Formats

 1000 FORMAT(/,' Controle des arguments du programme ',/,
     &'-------------------------------------')
 9021 FORMAT(' ERR : biais_control_1 : aucun calcul demande',/)
 9022 FORMAT(' ERR : biais_control_1 : Pb avec nbband ou nlisbd',/)
 9023 FORMAT(' ERR : biais_control_1 : nlisbd <= 0',/)
 9024 FORMAT(' ERR : biais_control_1 : nbeig > nbprep',/)

!  - 4 -  Fin du sous-programme

      RETURN

      END SUBROUTINE BIAIS_CONTROL_1

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE BIAIS_CONTROL_2(KNBTOT,PTOVS,PTB,KTSEL,PTMROG,PTSROG)

!=====================================================================
!  Objet : Verification des donnees d'entree pour scan
!
!  Arguments =
!     Entrees : KNBTOT = nb d'obs total a utiliser
!               PTOVS = données tovs
!               PTB = Tb
!     Sortie  : PTMROG, PTSROG = moy et sigma du rogue test
!
!---------------------------------------------------------------------
! 06/10/1999 : V08 : separation data_tovs et Tb
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KNBTOT, KTSEL(KNBTOT)
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS(KNBTOT)
      REAL, INTENT(IN) :: PTB(KNBTOT,2,NBCANOA)
      REAL, INTENT(OUT) :: PTMROG(NBCANO), PTSROG(NBCANO)
      INTEGER ITNB(NBCANO)
      PTMROG(:)=0.
      PTSROG(:)=0.
      ITNB(:)=0

      WRITE(NULOUT,1001)

!  - 1 -  Calcul moyenne et ecart-type general

      doobs : DO JO=1,KNBTOT
	IF( KTSEL(JO) == 0 ) CYCLE doobs
        docanal : DO JC=1,NBCANOA
	  IC=NTNUMCANO(JC)
          IF ( .NOT.LBIAIS_QC_0(IC,PTOVS(JO)) ) CYCLE docanal
          PTMROG(IC)=PTMROG(IC)+PTB(JO,2,JC)
          PTSROG(IC)=PTSROG(IC)+PTB(JO,2,JC)*PTB(JO,2,JC)
          ITNB(IC)=ITNB(IC)+1
        ENDDO docanal
      ENDDO doobs
      WHERE (ITNB(:) /= 0)
          PTMROG(:)=PTMROG(:)/FLOAT(ITNB(:))
          PTSROG(:)=PTSROG(:)/FLOAT(ITNB(:)) - PTMROG(:)*PTMROG(:)
          PTSROG(:)=SQRT(MAX(0.,PTSROG(:)))
      END WHERE

!  - 2 -  Formats
 1001 FORMAT('     - controle de qualite (rogue check)')

!  - 3 -  Fin du sous-programme

      RETURN

      END SUBROUTINE BIAIS_CONTROL_2

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE BIAIS_CONTROL_3(KNBTOT,PTOVS,PTB,KTSEL,PTMROG,PTSROG)

!=====================================================================
!  Objet : Verification des donnees d'entree pour coeff
!
!  Arguments =
!     Entrees : KNBTOT = nb d'obs total a utiliser
!               PTOVS = données tovs
!               KTSEL = valeurs à utiliser (1)  rejet (0)
!     Sortie  : PTMROG, PTSROG = moy et sigma du rogue test
!
!---------------------------------------------------------------------
! 06/10/1999 : V08 : separation data_tovs et Tb
! 22/10/1999 : V08 : supression masque RS
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KNBTOT, KTSEL(KNBTOT)
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS(KNBTOT)
      REAL, INTENT(IN) :: PTB(KNBTOT,2,NBCANOA)
      REAL, INTENT(OUT) :: PTMROG(NBCANO), PTSROG(NBCANO)
      INTEGER ITNB(NBCANO), ITHIN(3,5)
      PTMROG(:)=0.
      PTSROG(:)=0.
      ITNB(:)=0
      ITHIN(:,:)=0

      WRITE(NULOUT,1001)

!  - 1 -  Calcul moyenne et ecart-type general

      doobs : DO JO=1,KNBTOT
	IF( KTSEL(JO) == 0 ) CYCLE doobs
        IS=PTOVS(JO)%NSCAN
        IF ((IS <= NBORSCAN).OR.(IS >= NBSCAN-NBORSCAN+1)) CYCLE doobs
!        IF( .NOT.LBIAIS_MASKRS(PTOVS(JO)%VLAT,PTOVS(JO)%VLON) ) 
!     &	  CYCLE doobs
        IF( .NOT.LBIAIS_QC_THIN(PTOVS(JO),ITHIN) ) CYCLE doobs
        docanal : DO JC=1,NBCANO
	  IC=NTNUMCANO(JC)
          IF ( .NOT.LBIAIS_QC_0(IC,PTOVS(JO)) ) CYCLE docanal
          PTMROG(IC)=PTMROG(IC)+PTB(JO,2,JC)
          PTSROG(IC)=PTSROG(IC)+PTB(JO,2,JC)*PTB(JO,2,JC)
          ITNB(IC)=ITNB(IC)+1
        ENDDO docanal
      ENDDO doobs
      WHERE (ITNB(:) /= 0)
          PTMROG(:)=PTMROG(:)/FLOAT(ITNB(:))
          PTSROG(:)=PTSROG(:)/FLOAT(ITNB(:)) - PTMROG(:)*PTMROG(:)
          PTSROG(:)=SQRT(MAX(0.,PTSROG(:)))
      END WHERE

!  - 2 -  Formats
 1001 FORMAT('     - controle de qualite (rogue check)')

!  - 3 -  Fin du sous-programme

      RETURN

      END SUBROUTINE BIAIS_CONTROL_3

!=====================================================================

