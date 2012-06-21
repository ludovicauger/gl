!#####################################################################
!
!  Objet : Calcul des biais
!
!  Modules :
!      BIAIS_CALCUL = module principal   12/97
!      BIAIS_SCAN         12/97
!      BIAIS_LISS1        12/97
!      BIAIS_COEF         12/97
!      BIAIS_LECSCAN      12/97
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!
!#####################################################################


      SUBROUTINE BIAIS_CALCUL(KOBS,KNBTOT)

!=====================================================================
!
!  Objet : Calcul des corrections de biais
!          Archivage des donnees 
!
!  Arguments =
!     Entree  : KOBS = nb max d'obs par reseau
!               KNBTOT = nb d'obs total a utiliser
!
!  Appels : 
!      biais_lecdata.f : BIAIS_LECDATA_1, BIAIS_SELDATA_1
!      biais_archiv.f : BIAIS_ARCHIV
!      interne : BIAIS_SCAN, BIAIS_LECSCAN, BIAIS_MOINSCAN, BIAIS_COEF
!
!---------------------------------------------------------------------
! 05/10/1999 : V08 : separation data_tovs et Tb
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS

      INTEGER, INTENT(IN) :: KOBS, KNBTOT

      TYPE (DATA_TOVS) :: TOVS(KNBTOT)
      REAL :: ZTB(KNBTOT,2,NBCANOA)
      REAL ZTSCAN(NBCANO,NBSCAN,NBBAND),ZTCOEF(NBCANO,NBPRED+1)
      INTEGER ITNBSC(NBCANO,NBSCAN,NBBAND)

      WRITE(NULOUT,1000)

!  - 1 -  Lecture des donnees

      CALL BIAIS_LECDATA_1(KOBS,KNBTOT,TOVS,ZTB)

!  - 2 - Calcul ou lecture des scan
!====================================
      IF ( LCSCAN ) THEN
          CALL BIAIS_SCAN(KNBTOT,TOVS,ZTB,ZTSCAN,ITNBSC)
      ELSE
          CALL BIAIS_LECSCAN(ZTSCAN,KCRD)
      ENDIF

!  - 3 -  Calcul des coefficients de biais
!=========================================================
      IF ( LCCOEF ) THEN
! elimination des biais angulaires
          IF ( LUSCAN ) CALL BIAIS_MOINSCAN(KNBTOT,TOVS,ZTB,ZTSCAN)
! calculs
          CALL BIAIS_COEF(KNBTOT,TOVS,ZTB,ZTCOEF)
      ENDIF

!  - 4 -  Archivage des donnees

      CALL BIAIS_ARCHIV(KNBTOT,ZTSCAN,ITNBSC,ZTCOEF)


!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats
 1000 FORMAT(//,'  CALCUL DES BIAIS ',/,
     &         '====================')

!  - 6 -  Fin du sous-programme

      RETURN
      END SUBROUTINE BIAIS_CALCUL

!=====================================================================


      SUBROUTINE BIAIS_SCAN(KNBTOT,PTOVS,PTB,PTSCAN,KTNBSC)

!=====================================================================
!
!  Objet : Calcul des corrections de biais angulaires
!
!  Arguments =
!     Entrees : KNBTOT = nb d'obs total a utiliser
!               PTOVS = données tovs
!               PTB = Tb
!     Sortie  : PTSCAN = biais angulaires 
!                          tab(2,nb predictandes lus,nb angles)
!               KTNBSC = nb valeurs dans calcul  tab(nb angles)
!
!  Appel : 
!      biais_control.f : BIAIS_CONTROL_2
!
!---------------------------------------------------------------------
! 05/10/1999 : V08 : separation data_tovs et Tb
! 25/10/1999 : V08 : FAC=2
! 14/12/1999 : V08 : FAC=4
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KNBTOT
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS(KNBTOT)
      REAL, INTENT(IN) :: PTB(KNBTOT,2,NBCANOA)
      REAL, INTENT(OUT) :: PTSCAN(NBCANO,NBSCAN,NBBAND)
      INTEGER, INTENT(OUT) :: KTNBSC(NBCANO,NBSCAN,NBBAND)

      REAL ZTMOY(NBCANO,NBSCAN,NBBAND), ZTMROG(NBCANO)
      REAL ZTSROG(NBCANO)
      REAL ZTMOY1(NBCANO,NBSCAN,NBBAND), ZTMOY0(NBCANO,NBBAND)
      INTEGER  ITNB1(NBCANO,NBSCAN,NBBAND),ITSEL(KNBTOT)

      ZTMOY(:,:,:) = 0.
      ZTMOY1(:,:,:) = 0.
      PTSCAN(:,:,:) = 0.
      ZTMOY0(:,:) = 0.
      KTNBSC(:,:,:) = 0
      ITNB1(:,:,:) = 0
      ZFAC=4

      WRITE(NULOUT,1001)

!  - 1 -  Controle de qualite avec moyenne et sigma

      CALL BIAIS_SELDATA_2(KNBTOT,PTOVS,PTB,ITSEL)
      CALL BIAIS_CONTROL_2(KNBTOT,PTOVS,PTB,ITSEL,ZTMROG,ZTSROG)

!  - 2 -  Selection des donnees pour scan

      CALL BIAIS_SELDATA_1(KNBTOT,PTOVS,PTB,ITSEL)

!  - 3 -  Calcul des sommes en fonction des angles

      doobs : DO JO=1,KNBTOT
	IF( ITSEL(JO) == 0 ) CYCLE doobs
        IS=PTOVS(JO)%NSCAN
        IB = FLOOR(PTOVS(JO)%VLAT/VBDIV) + NBOFF
	IF( .NOT.LBIAIS_QC_RC(PTOVS(JO),PTB(JO,:,:),ZTMROG,ZTSROG,ZFAC) ) 
     &    CYCLE doobs
        docanal : DO JC=1,NBCANOA
	  IC=NTNUMCANO(JC)
          IF ( LBIAIS_QC_0(IC,PTOVS(JO)) ) THEN
            ZRES=PTB(JO,2,JC)
            ZTMOY(IC,IS,IB)=ZTMOY(IC,IS,IB)+ZRES
            KTNBSC(IC,IS,IB)=KTNBSC(IC,IS,IB)+1
	  ENDIF
        ENDDO docanal
      ENDDO doobs

!  - 3 -  1er lissage 

      CALL BIAIS_LISS1(ZTMOY,KTNBSC,ZTMOY1,ITNB1)

!  - 4 -  calcul des biais

      WHERE (ITNB1(:,:,:) /= 0)
         ZTMOY1(:,:,:)=ZTMOY1(:,:,:)/FLOAT(ITNB1(:,:,:))
      END WHERE
      ZTMOY0(:,:)=0.5*(ZTMOY1(:,9,:)+ZTMOY1(:,10,:))
      DO JS=1,NBSCAN
        ZTMOY1(:,JS,:)=ZTMOY1(:,JS,:)-ZTMOY0(:,:)
      ENDDO

!  - 3 -  2eme lissage 

      PTSCAN(:,:,1)=0.5*(ZTMOY1(:,:,1)+ZTMOY1(:,:,2))
      DO JB=2,NBBAND-1
        PTSCAN(:,:,JB) = 0.25*ZTMOY1(:,:,JB-1)
     &     + 0.50*ZTMOY1(:,:,JB) + 0.25*ZTMOY1(:,:,JB+1)
      ENDDO
      PTSCAN(:,:,NBBAND)=0.5*(ZTMOY1(:,:,NBBAND-1)+ZTMOY1(:,:,NBBAND))

!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats
 1001 FORMAT(/,' * Calcul des biais angulaires')

!  - 6 -  Fin du sous-programme

      RETURN
      END SUBROUTINE BIAIS_SCAN

!=====================================================================


      SUBROUTINE BIAIS_LISS1(PTMOY,KTNB,PTMOY1,KTNB1)

!=====================================================================
!
!  Objet : Calcul du 1er lissage de biais angulaires
!
!  Arguments =
!     Entrees : PTMOY = moyennes
!               KTNB = nb de valeurs
!     Sortie  : PTMOY1 = moyennes
!               KTNB1 = nb de valeurs
!
!---------------------------------------------------------------------

!  - 0 -  Declaration et initialisation des variables
      USE YOMBIAIS

      INTEGER, INTENT(IN) :: KTNB(NBCANO,NBSCAN,NBBAND)
      REAL, INTENT(IN) :: PTMOY(NBCANO,NBSCAN,NBBAND)
      INTEGER, INTENT(OUT) :: KTNB1(NBCANO,NBSCAN,NBBAND)
      REAL, INTENT(OUT) :: PTMOY1(NBCANO,NBSCAN,NBBAND)

      PTMOY1(:,:,:) = 0.
      KTNB1(:,:,:) = 0

!  - 1 - gestion bandes extremes

      DO JB1=1,NLISBD
        DO JB=1,2*NLISBD+1
          PTMOY1(:,:,JB1)=PTMOY1(:,:,JB1)+PTMOY(:,:,JB)
          KTNB1(:,:,JB1)=KTNB1(:,:,JB1)+KTNB(:,:,JB)
          IB1=NBBAND+1-JB1
          PTMOY1(:,:,IB1)=PTMOY1(:,:,IB1)+PTMOY(:,:,NBBAND+1-JB)
          KTNB1(:,:,IB1)=KTNB1(:,:,IB1)+KTNB(:,:,NBBAND+1-JB)
        ENDDO
      ENDDO

!  - 2 - gestion bandes intermediaires

      DO JB1=NLISBD+1,2*NLISBD
        IN=2*NLISBD+1-JB1
        DO JB=-IN,IN
          PTMOY1(:,:,JB1)=PTMOY1(:,:,JB1)+PTMOY(:,:,JB+JB1)
          KTNB1(:,:,JB1)=KTNB1(:,:,JB1)+KTNB(:,:,JB+JB1)
          IB1=NBBAND+1-JB1
          PTMOY1(:,:,IB1)=PTMOY1(:,:,IB1)+PTMOY(:,:,IB1+JB)
          KTNB1(:,:,IB1)=KTNB1(:,:,IB1)+KTNB(:,:,IB1+JB)
        ENDDO
      ENDDO

!  - 3 -gestion bandes centrales

      DO JB1=2*NLISBD+1,NBBAND-2*NLISBD
        PTMOY1(:,:,JB1)=PTMOY1(:,:,JB1)+PTMOY(:,:,JB1)
        KTNB1(:,:,JB1)=KTNB1(:,:,JB1)+KTNB(:,:,JB1)
      ENDDO

C  - 4 -  Fin du sous-programme

      RETURN
      END SUBROUTINE BIAIS_LISS1

!=====================================================================

      SUBROUTINE BIAIS_MOINSCAN(KNBTOT,PTOVS,PTB,PTSCAN)

!=====================================================================
!
!  Objet : Soustraction du biais angulaire
!
!  Arguments =
!     Entree  : KNBTOT = nb d'obs total a utiliser
!               PTOVS = données tovs
!               PTB = Tb
!               PTSCAN = biais angulaires 
!
!     Sortie  : PTOVS = Tb et Res modifies
!
!---------------------------------------------------------------------
! 05/10/1999 : V08 : separation data_tovs et Tb
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS

      INTEGER, INTENT(IN) :: KNBTOT
      TYPE (DATA_TOVS), INTENT(INOUT) :: PTOVS(KNBTOT)
      REAL, INTENT(INOUT) :: PTB(KNBTOT,2,NBCANOA)
      REAL, INTENT(IN) :: PTSCAN(NBCANO,NBSCAN,NBBAND)
      REAL ZTBIAIS(NBCANO)

      WRITE(NULOUT,1000)

!  - 1 -  Calculs

      doobs : DO JO=1, KNBTOT
        IS=PTOVS(JO)%NSCAN
	CALL GET_SCANBIAIS(IS,PTOVS(JO)%VLAT,PTSCAN,ZTBIAIS)
        DO JC=1,NBCANOA
	  IC=NTNUMCANO(JC)
          PTB(JO,1,JC)=PTB(JO,1,JC)-ZTBIAIS(IC)
          PTB(JO,2,JC)=PTB(JO,2,JC)-ZTBIAIS(IC)
        ENDDO
      ENDDO doobs

!  - 2 -  Formats

 1000 FORMAT('     - elimination des biais angulaires')

!  - 3 -  Fin sous-programme
      RETURN
      END SUBROUTINE BIAIS_MOINSCAN

!=====================================================================

      SUBROUTINE BIAIS_COEF(KNBTOT,PTOVS,PTB,PTCOEF)

!=====================================================================
!
!  Objet : Calcul des corrections de biais
!
!  Arguments =
!     Entrees : KNBTOT = nb d'obs total a utiliser
!               PTOVS = donnees tovs
!     Sortie  : PTCOEF = coeff. biais 
!
!  Appels = 
!      biais_control.f : BIAIS_CONTROL_3
!      biais_lib.f : INVMAT
!
!---------------------------------------------------------------------
! 05/10/1999 : V08 : separation data_tovs et Tb
! 22/10/1999 : V08 : chgt ordre MASK et THIN
! 25/10/1999 : V08 : FAC=2  constant - modif appel thinning
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KNBTOT
      TYPE (DATA_TOVS), INTENT(IN) :: PTOVS(KNBTOT)
      REAL, INTENT(IN) :: PTB(KNBTOT,2,NBCANOA)
      REAL, INTENT(OUT) :: PTCOEF(NBCANO,NBPRED+1)

      REAL ZTMROG(NBCANO), ZTSROG(NBCANO)
      REAL ZTYMOY(NBCANO), ZTXMOY(NBCANO,NBPRED), ZTYCOV(NBCANO)
      REAL ZTXYCOV(NBCANO,NBPRED), ZTXCOV(NBCANO,NBPRED,NBPRED)
      INTEGER ITHIN(3,5), ITNB(NBCANO), ITSEL(KNBTOT)
      REAL ZTXYC2(NBPRED), ZTVAP(NBPRED), ZTVEP(NBPRED,NBPRED)
      REAL ZTW(4900), ZTD(NBPRED)

      ZFAC=4
      ITHIN(:,:)=0
      ZTYMOY(:)=0.
      ZTXMOY(:,:)=0.
      ZTXYCOV(:,:)=0.
      ZTYCOV(:)=0.
      ZTXCOV(:,:,:)=0.
      ITNB(:)=0
      PTCOEF(:,:)=0.

      WRITE(NULOUT,1001)

!  - 1 -  Selection des donnees

      CALL BIAIS_SELDATA_2(KNBTOT,PTOVS,PTB,ITSEL)

!  - 2 -  Controle de qualite avec moyenne et sigma

      CALL BIAIS_CONTROL_3(KNBTOT,PTOVS,PTB,ITSEL,ZTMROG,ZTSROG)

!  - 3 -  Calcul des sommes 

      WRITE(NULOUT,1002)

      doobs : DO JO=1,KNBTOT
        IF( ITSEL(JO) == 0 ) CYCLE doobs
        IS=PTOVS(JO)%NSCAN
        IF ((IS <= NBORSCAN).OR.(IS >= NBSCAN-NBORSCAN+1)) CYCLE doobs
        IF( .NOT.LBIAIS_QC_THIN(PTOVS(JO),ITHIN) ) CYCLE doobs
        IF( .NOT.LBIAIS_MASKRS(PTOVS(JO)%VLAT,PTOVS(JO)%VLON) ) 
     &	   CYCLE doobs
        IB=INT(PTOVS(JO)%VLAT/30.000001)+3
	IF(.NOT.LBIAIS_QC_RC(PTOVS(JO),PTB(JO,:,:),ZTMROG,ZTSROG,ZFAC))
     &    CYCLE doobs

        docanal1 : DO JC=1,NBCANOA
	  IC=NTNUMCANO(JC)
          IF ( LBIAIS_QC_0(IC,PTOVS(JO)) ) THEN
            ZRES=PTB(JO,2,JC)
            ZTYMOY(IC)=ZTYMOY(IC) + ZRES
            ZTYCOV(IC)=ZTYCOV(IC) + ZRES*ZRES
            doprede : DO JPE=1,NBPRED
              ZTXMOY(IC,JPE)=ZTXMOY(IC,JPE)+PTOVS(JO)%PREDE(JPE)
              ZTXYCOV(IC,JPE)=ZTXYCOV(IC,JPE)+PTOVS(JO)%PREDE(JPE)*ZRES
              DO JE=1,NBPRED
                ZTXCOV(IC,JPE,JE)=ZTXCOV(IC,JPE,JE)
     &               + PTOVS(JO)%PREDE(JPE)*PTOVS(JO)%PREDE(JE)
              ENDDO
            ENDDO doprede
            ITNB(IC)=ITNB(IC)+1
          ENDIF
        ENDDO docanal1

      ENDDO doobs

!  - 3 - calcul des moyennes

      WRITE(NULOUT,1003)

      docanal2 : DO JC=1,NBCANO
        IF (ITNB(JC) /= 0 ) THEN
          ZNB=FLOAT(ITNB(JC))
          ZTYMOY(JC) = ZTYMOY(JC)/ZNB
          ZTYCOV(JC) = (ZTYCOV(JC)/ZNB) - ZTYMOY(JC)*ZTYMOY(JC)
          DO JE=1,NBPRED
            ZTXMOY(JC,JE) = ZTXMOY(JC,JE)/ZNB
            ZTXYCOV(JC,JE)=ZTXYCOV(JC,JE)/ZNB-ZTXMOY(JC,JE)*ZTYMOY(JC)
          ENDDO
          DO JE=1,NBPRED
            ZTXCOV(JC,JE,1:NBPRED)=ZTXCOV(JC,JE,1:NBPRED)/ZNB
     &             - (ZTXMOY(JC,JE)*ZTXMOY(JC,1:NBPRED))
          ENDDO
        ENDIF
      ENDDO docanal2

!  - 4 - Calcul des coefficients

      docanal4 : DO JC=1,NBCANO
        IF (ITNB(JC) == 0) THEN
          WRITE(NULOUT,9011) JC
          CYCLE docanal4
        ENDIF
        CALL F02ABF(ZTXCOV(JC,:,:),NBPRED,NBPRED,
     &         ZTVAP,ZTVEP,NBPRED,ZTW,IFAIL)
        IF (IFAIL /= 0) THEN
          WRITE(NULOUT,9012) JC
!          CYCLE docanal4
	  STOP 1
        ENDIF
        ZTXYC2 = MATMUL(ZTXYCOV(JC,:),ZTVEP)
        ZTD(1:NBEIG)=ZTXYC2(1:NBEIG)/ZTVAP(1:NBEIG)
        PTCOEF(JC,1:NBPRED) = MATMUL(ZTVEP(:,1:NBEIG),ZTD(1:NBEIG))
! coeff constants 
        PTCOEF(JC,NBPRED+1) = 
     &      ZTYMOY(JC)-SUM(PTCOEF(JC,1:NBPRED)*ZTXMOY(JC,1:NBPRED))
      ENDDO docanal4


!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats
 1001 FORMAT(/,' * Calcul des coefficients de biais ')
 1002 FORMAT('     - calcul des statistiques')
 1003 FORMAT('     - calcul des coefficients')
 9011 FORMAT('   err : biais_coef - pas de valeur - canal ',I2)
 9012 FORMAT('   ERR : biais_coef - Pb vecteurs propres - canal ',I2)


!  - 6 -  Fin du sous-programme

      RETURN
      END SUBROUTINE BIAIS_COEF

!=====================================================================



      SUBROUTINE BIAIS_LECSCAN(PTSCAN,KCRD)

!=====================================================================
!
!  Objet : Lecture du fichier de biais angulaires
!
!  Argument =
!     Sortie  : PTSCAN = biais angulaires 
!               KCRD = 0:ok   1:Pb
!  lecture sur data_scan - sans lignes #
!---------------------------------------------------------------------

!  - 0 -  Declaration et initialisation des variables
      USE YOMBIAIS

      REAL, INTENT(OUT) :: PTSCAN(NBCANO,NBSCAN,NBBAND)
      INTEGER, INTENT(OUT) :: KCRD
      CHARACTER CTLIGNE(8)*100, CLIGNE*200

      KCRD=1

!  - 1 -  Lecture entete fichier

      WRITE(NULOUT,1000)
      OPEN(NULSCAN,FILE='data_scan',STATUS='OLD',ERR=901)
      READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      READ(NULSCAN,'(A100)',ERR=902) CTLIGNE(1)
      READ(CTLIGNE(1),'(7X,I3)',ERR=903) ISAT
      READ(NULSCAN,'(A100)',ERR=902) CTLIGNE(2)
      READ(CTLIGNE(2),'(11X,I10,39X,I2)',ERR=903) ID0,IBR
      READ(NULSCAN,'(A100)',ERR=902) CTLIGNE(3)
      READ(CTLIGNE(3),'(9X,I2,3(15X,I2))',ERR=903) 
     &     ISURF,IBCAN,IBSCAN,IBBAN
      READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      DO IL=4,8
        READ(NULSCAN,'(A100)',ERR=902) CTLIGNE(IL)
      ENDDO

!  - 2 -  Controles de base - erreurs fatales

      ICR=0
      IF ( ISAT /= NUMSAT ) ICR=1
      IF ( (ID0 /= NDATDEB) .OR. (IBR /= NBRESLU) ) ICR=2
      IF ( ISURF /= NSURF ) ICR=3
      IF ( IBCAN /= NBCANO ) ICR=4
      IF ( IBSCAN /= NBSCAN ) ICRD=5
      SELECT CASE (ICR)
      CASE (1)
        WRITE(NULOUT,*) '   ERR : biais_lecscan : Pb num. sat.'
      CASE (2)
        WRITE(NULOUT,*) '   ERR : biais_lecscan : Pb de dates'
      CASE (3)
        WRITE(NULOUT,*) '   ERR : biais_lecscan : Pb NSURF'
      CASE (4)
        WRITE(NULOUT,*) '   ERR : biais_lecscan : Pb nb canaux'
      CASE (5)
        WRITE(NULOUT,*) '   ERR : biais_lecscan : Pb nb angles'
      END SELECT

!  - 3 -  Controles secondaires

      IF (IBBAN /= NBBAND) THEN
        WRITE(NULOUT,*)
     &      '   err : nb bandes differents -> NBBAND =', IBBAN
        NBBAND=IBBAN
      ENDIF

!  - 4 -  Impressions

      WRITE(NULOUT,'(/,'' Caracterisques du fichier'')') 
      DO JL=1,8
        WRITE(NULOUT,*) CTLIGNE(JL)
      ENDDO

!  - 3 -  Lecture des biais angulaires 

      READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      DO JC=1,NBCANO
        READ(NULSCAN,'(A100)',ERR=902) CLIGNE
        READ(NULSCAN,'(A116)',ERR=902) CLIGNE
        DO JB=1,NBBAND
          READ(NULSCAN,101,ERR=904) IC,IB,PTSCAN(IC,:,IB)
        ENDDO
        READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      ENDDO

!  - 5 -  fin sous-programme ok

      KCRD=0
      CLOSE(NULSCAN)
      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 6 -  Formats

 101  FORMAT(1X,I2,1X,I2,2X,18F6.2)
 1000 FORMAT(/,' * Lecture des biais angulaires')
 9001 FORMAT('   ERR : biais_lecscan : Pas de fichier scan',/)
 9002 FORMAT('   ERR : biais_lecscan : Erreur de lecture',/)
 9003 FORMAT('   ERR : biais_lecscan : Erreur de decodage',/)
 9004 FORMAT('   ERR : biais_lecscan : Erreur lecture coeff',/)

!  - 7 -  Erreurs

 901  WRITE(NULOUT,9001)
      RETURN
 902  WRITE(NULOUT,9002)
      RETURN
 903  WRITE(NULOUT,9003)
      RETURN
 904  WRITE(NULOUT,9004)

!  - 8 -  Fin du sous-programme avec PB

      RETURN
      END SUBROUTINE BIAIS_LECSCAN


!=====================================================================

