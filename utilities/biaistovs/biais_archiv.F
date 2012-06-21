!#####################################################################
!
!  Objet : Archivages
!
!  Modules :
!      BIAIS_ARCHIV = module principal  03/97
!      BIAIS_ARCHSCAN    03/97
!      BIAIS_ARCHCOEF    03/97
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!
! ATTENTION
!    BIAIS_ARCHSCAN : dans formats, codage en dur de NBCANO et NBSCAN
!
!---------------------------------------------------------------------
! 06/10/1999 : V08 : modif format nb canaux=47
!
!#####################################################################


      SUBROUTINE BIAIS_ARCHIV(KNBTOT,PTSCAN,KTNBSC,PTCOEF)

!=====================================================================
!
!  Objet : Archivage des donnees 
!
!  Arguments =
!     Entree  : KNBTOT = nb d'obs utiliees
!               PTSCAN = biais angulaires
!               KTNBSC = nb de valeurs
!               PTCOEF = coefficients
!
!  Appels =
!      Interne : BIAIS_ARCHSCAN, BIAIS_ARCHCOEF
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE BIAIS_MODULE
      USE YOMBIAIS

      INTEGER, INTENT(IN) :: KNBTOT
      REAL, INTENT(IN) :: PTSCAN(NBCANO,NBSCAN,NBBAND)
      INTEGER, INTENT(IN) :: KTNBSC(NBCANO,NBSCAN,NBBAND)
      REAL, INTENT(IN) :: PTCOEF(NBCANO,NBPRED+1)

      WRITE(NULOUT,1000)

!  - 1 - preparation des infos

!  - 1 - sauvegardes des biais angulaires

      IF ( LCSCAN .AND. LFSCAN ) 
     &     CALL BIAIS_ARCHSCAN(PTSCAN,KTNBSC,KNBTOT)

!  - 2 - sauvegardes des coeff. de biais

      IF ( LCCOEF .AND. LFCOEF ) 
     &     CALL BIAIS_ARCHCOEF(PTCOEF,KNBTOT)


!------------------ FORMATS et ERREURS -------------------------------

!  - 3 -  Formats
 1000 FORMAT(//,'  ARCHIVAGES ',/,
     &         '==============')

!  - 4 -  Fin du sous-programme

      RETURN
      END SUBROUTINE BIAIS_ARCHIV

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE BIAIS_ARCHSCAN(PTSCAN,KTNBSC,KNBTOT)

!=====================================================================
!
!  Objet : Archivage des donnees 
!
!  Arguments =
!     Entree  : PTSCAN = biais angulaires
!
!  Modifications
!    7a : 08/06/1999 : modif calcul ITNB
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE YOMBIAIS

      REAL, INTENT(IN) :: PTSCAN(NBCANO,NBSCAN,NBBAND)
      INTEGER, INTENT(IN) :: KTNBSC(NBCANO,NBSCAN,NBBAND)
      INTEGER, INTENT(IN) :: KNBTOT

      INTEGER ITNB(NBCANO,NBSCAN)
      CHARACTER*19 CLFIC

      ITNB(:,:)=0
      DO JC=1,NBCANO
      DO JS=1,NBSCAN
        ITNB(JC,JS)=SUM(KTNBSC(JC,JS,:))
      ENDDO
      ENDDO

!  - 1 - ouverture du fichier

      WRITE(CLFIC,1010) NDATFIN,NUMSAT
      WRITE(NULOUT,1000) CLFIC
      OPEN(NULARCH,FILE=CLFIC,STATUS='NEW',ERR=901,IOSTAT=IERR)

!  - 2 - ecriture entete     

      WRITE(NULARCH,'(70A)',ERR=902,IOSTAT=IERR)
     &  '#===============     References du calcul     ==============='
      WRITE(NULARCH,1021,ERR=902,IOSTAT=IERR)
     &   NUMSAT, NVERSION, KNBTOT
      WRITE(NULARCH,1022,ERR=902,IOSTAT=IERR)
     &   NDATDEB,NDATFIN,NBRESLU
      WRITE(NULARCH,1023,ERR=902,IOSTAT=IERR)
     &   NSURF,NBCANO,NBSCAN,NBBAND,NLISBD
      WRITE(NULARCH,'(70A)',ERR=902,IOSTAT=IERR) '# canaux utilises'
      WRITE(NULARCH,1024,ERR=902,IOSTAT=IERR)
     &  ' CL ',(J*NCCL(J),J=1,NBCANO)
      WRITE(NULARCH,1024,ERR=902,IOSTAT=IERR)
     &  ' NU ',(J*NCNU(J),J=1,NBCANO)
      WRITE(NULARCH,1024,ERR=902,IOSTAT=IERR)
     &  ' MER',(J*NCMER(J),J=1,NBCANO)
      WRITE(NULARCH,1024,ERR=902,IOSTAT=IERR)
     &  ' TER',(J*NCTER(J),J=1,NBCANO)
      WRITE(NULARCH,1024,ERR=902,IOSTAT=IERR)
     &  ' ICE',(J*NCICE(J),J=1,NBCANO)

!  - 3 - ecriture des biais angulaires

      WRITE(NULARCH,'(''#'')',ERR=903,IOSTAT=IERR)
      WRITE(NULARCH,'(70A)',ERR=903,IOSTAT=IERR)
     &   '#===============     Coefficients     ==============='
      DO JC=1,NBCANO
        WRITE(NULARCH,1031,ERR=903,IOSTAT=IERR) JC
        WRITE(NULARCH,1033,ERR=903,IOSTAT=IERR) (JS,JS=1,NBSCAN)
        DO JB=1,NBBAND
          WRITE(NULARCH,1034,ERR=903,IOSTAT=IERR) 
     &       JC,JB,PTSCAN(JC,1:NBSCAN,JB)
        ENDDO
        WRITE(NULARCH,1032,ERR=903,IOSTAT=IERR) ITNB(JC,:)
      ENDDO

!  - 4 -  Fin du sous-programme 

      CLOSE(NULARCH)
      RETURN

!  - 5 -  Formats

 1000 FORMAT(' * Archivage sur ',A20)
 1010 FORMAT('scan_',I10.10,'_',I3.3)
 1021 FORMAT('#',/,' sat : ',I3,' - version : ',I2,' - nb obs : ',I8)
 1022 FORMAT(' Dat deb : ',I10,' - Dat fin : ',I10,' - nb reseaux = ',
     &   I2)
 1023 FORMAT(' nsurf : ',I2,' - nb canaux : ',I2,' - nb angles : ',I2,
     &   ' - nb bandes : ',I2,' - nlisbd : ',I2)
 1024 FORMAT(A4,': ',24I3,/,6X,23I3)
 1031 FORMAT('# CANAL ',I2)
 1032 FORMAT('   NB   ',18I6)
 1033 FORMAT('#  scan : ',18(I2,4X))
 1034 FORMAT(1X,I2,1X,I2,2X,18F6.2)
 9001 FORMAT(7X,'ERR : biais_archscan : ouverture ',I5)
 9002 FORMAT(7X,'ERR : biais_archscan : ecriture entete ',I5)
 9003 FORMAT(7X,'ERR : biais_archscan : ecriture biais',I5)

!  - 6 -  Erreurs

 901  WRITE(NULOUT,9001) IERR
      RETURN
 902  WRITE(NULOUT,9002) IERR
      CLOSE(NULARCH)
      RETURN
 903  WRITE(NULOUT,9003) IERR
      CLOSE(NULARCH)
      RETURN

!  - 7 - Fin sous-programme 

      END SUBROUTINE BIAIS_ARCHSCAN


!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE BIAIS_ARCHCOEF(PTCOEF,KNBTOT)

!=====================================================================
!
!  Objet : Archivage des donnees 
!
!  Arguments =
!     Entree  : PTCOEF = coefficients de biais
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS

      REAL, INTENT(IN) :: PTCOEF(NBCANO,NBPRED+1)
      INTEGER, INTENT(IN) :: KNBTOT
      CHARACTER*19 CLFIC, CLUSCAN*5

!  - 1 - ouverture du fichier

      CLUSCAN='FALSE'
      IF (LUSCAN) CLUSCAN='TRUE '


      WRITE(CLFIC,1010) NDATFIN,NUMSAT
      WRITE(NULOUT,1000) CLFIC
      OPEN(NULARCH,FILE=CLFIC,STATUS='NEW',ERR=901,IOSTAT=IERR)

!  - 2 - ecriture entete     

      WRITE(NULARCH,'(70A)',ERR=902,IOSTAT=IERR)
     &  '#===============     References du calcul     ==============='
      WRITE(NULARCH,1021,ERR=902,IOSTAT=IERR)
     &   NUMSAT, NVERSION, KNBTOT
      WRITE(NULARCH,1022,ERR=902,IOSTAT=IERR)
     &   NDATDEB,NDATFIN,NBRESLU
      WRITE(NULARCH,1023,ERR=902,IOSTAT=IERR)
     &   NSURF, NBCANO, NBSCAN, CLUSCAN
      WRITE(NULARCH,1024,ERR=902,IOSTAT=IERR) NBPRED, NBEIG
      WRITE(NULARCH,'(70A)',ERR=902,IOSTAT=IERR) '# canaux utilises'
      WRITE(NULARCH,1025,ERR=902,IOSTAT=IERR)
     &  ' CL ',(J*NCCL(J),J=1,NBCANO)
      WRITE(NULARCH,1025,ERR=902,IOSTAT=IERR)
     &  ' NU ',(J*NCNU(J),J=1,NBCANO)
      WRITE(NULARCH,1025,ERR=902,IOSTAT=IERR)
     &  ' MER',(J*NCMER(J),J=1,NBCANO)
      WRITE(NULARCH,1025,ERR=902,IOSTAT=IERR)
     &  ' TER',(J*NCTER(J),J=1,NBCANO)
      WRITE(NULARCH,1025,ERR=902,IOSTAT=IERR)
     &  ' ICE',(J*NCICE(J),J=1,NBCANO)

!  - 3 - ecriture des biais

      WRITE(NULARCH,'(''#'')',ERR=903,IOSTAT=IERR)
      WRITE(NULARCH,'(70A)',ERR=903,IOSTAT=IERR)
     &   '#==============   Coefficients   co(:)+cst  =============='
      DO JC=1,NBCANO
        WRITE(NULARCH,1031,ERR=903,IOSTAT=IERR) JC,PTCOEF(JC,:)
      ENDDO

      CLOSE(NULARCH)
      RETURN

!  - 5 -  Formats

 1000 FORMAT(' * Archivage sur ',A20)
 1010 FORMAT('coef_',I10.10,'_',I3.3)
 1021 FORMAT('#',/,' sat : ',I3,' - version : ',I2,' - nb obs : ',I8)
 1022 FORMAT(' Dat deb : ',I10,' - Dat fin : ',I10,' - nb reseaux = ',
     &   I2)
 1023 FORMAT(' nsurf : ',I2,' - nb canaux : ',I2,' - nb angles = ',I2,
     &' - luscan : ',A5)
 1024 FORMAT(' nb pred. : ',I2,' - nbeig : ',I2)
 1025 FORMAT(A4,': ',24I3,/,6X,23I3)
 1031 FORMAT(I3,5F16.8)
 9001 FORMAT(7X,'ERR : biais_archcoef : ouverture ',I5)
 9002 FORMAT(7X,'ERR : biais_archcoef : ecriture entete ',I5)
 9003 FORMAT(7X,'ERR : biais_archcoef : ecriture biais',I5)

!  - 6 -  Erreurs

 901  WRITE(NULOUT,9001) IERR
      RETURN
 902  WRITE(NULOUT,9002) IERR
      CLOSE(NULARCH)
      RETURN
 903  WRITE(NULOUT,9003) IERR
      CLOSE(NULARCH)
      RETURN

!  - 7 - Fin sous-programme 

      END SUBROUTINE BIAIS_ARCHCOEF


