
      PROGRAM BIAISCONV

!=====================================================================
!  Objet : mise en forme du fichier bcor_noaa.dat
!
!  Appels : 
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!  Derniere mise a jour : 03/97
!---------------------------------------------------------------------
!  Usage : 
!---------------------------------------------------------------------
!  Compilation :
! 
!=====================================================================

!  - 0 -  Declarations des variables
      USE BIAISCONV_MODULE

      NAMELIST / NAARG / NDATFIN, NBSUBTYPE, NBSAT, NOFFSET

      REAL ZTSCAN(NBCANO,NBSCAN,NBBAND)
      CHARACTER*83 CTCOEF(NBCANO)
      CHARACTER CLIGNE*112,CDATE*10

!  - 1 -  Initialisations generales

      NBSUBTYPE=2
      NBSAT=4
      NOFFSET=10

      WRITE(NULOUT,1000)
      OPEN(NULNAM,FILE='NAMECONV',STATUS='OLD',FORM='FORMATTED'
     &,ERR=801)
      READ(NULNAM,NAARG,ERR=802)
      CLOSE(NULNAM)
 801  CONTINUE

!  - 2 -  Lecture du fichier data_scan

      WRITE(NULOUT,1100)
      OPEN(NULSCAN,FILE='data_scan',ERR=901,IOSTAT=IERR)
      DO LIG=1,3
        READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      END DO
      READ(CLIGNE,2101) ISAT
      READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      READ(CLIGNE,2102) CDATE
      DO LIG=5,13
        READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      END DO
      DO JC=1,NBCANO
        READ(NULSCAN,'(A100)',ERR=902) CLIGNE
        READ(NULSCAN,'(A116)',ERR=902) CLIGNE
        DO JB=1,NBBAND
          READ(NULSCAN,101,ERR=902) IC,IB,ZTSCAN(IC,:,IB)
        END DO
        READ(NULSCAN,'(A100)',ERR=902) CLIGNE
      END DO
      CLOSE(NULSCAN)

!  - 3 -  Lecture du fichier data_coef

      WRITE(NULOUT,1200)
      OPEN(NULCOEF,FILE='data_coef',ERR=901,IOSTAT=IERR)
      DO LIG=1,14
        READ(NULCOEF,'(A100)',ERR=902) CLIGNE
      END DO
      DO JC=1,NBCANO
         READ(NULCOEF,'(A83)',ERR=902) CTCOEF(JC)
      END DO


!  - 4 -  Traitement des donnees

      SELECT CASE(ISAT)
        CASE(203)
          INSAT=11
        CASE(205)
          INSAT=14
        CASE DEFAULT
          INSAT=0
      END SELECT
      IF(INSAT == 0) THEN
        WRITE(NULOUT,9003) ISAT
        STOP 1
      END IF
      READ(CDATE,'(I4,6X)') IYY
      READ(CDATE,'(4X,I2,4X)') IMM
      READ(CDATE,'(6X,I2,2X)') IDD

!  - 4 -  Constitution du fichier bcor_noaa.dat

      WRITE(NULOUT,1300)
      OPEN(NULBCOR,FILE='bcor_noaa.dat',ERR=901,IOSTAT=IERR)
      OPEN(NULBNEW,FILE='bcor_noaa.new',ERR=901,IOSTAT=IERR)

!  - 4-a - lecture et ecriture des donnees precedentes
      READ(NULBCOR,'(A112)') CLIGNE
      WRITE(NULBNEW,'(A112)') CLIGNE
      INBSAT=INSAT-NOFFSET-1
      IF (INSAT /= 0) THEN
        DO IS=1,INBSAT
        DO IL=1,1034
          READ(NULBCOR,'(A112)') CLIGNE
          WRITE(NULBNEW,'(A112)') CLIGNE
        END DO
        END DO
      END IF
!  - 4-b - ecriture du nouvel element      
! ibiasf : cf suadvar.F ??
      DO ITYP=1,NBSUBTYPE
        WRITE(NULBNEW,'('' HEADER'')')
        WRITE(NULBNEW,3301) INSAT,ITYP,NBCANO,IYY,IMM,IDD,1,NBPRED
        WRITE(NULBNEW,'('' BIAS COEFFICIENTS'')')
        DO JC=1,NBCANO
          WRITE(NULBNEW,'(A83)') CTCOEF(JC)
        END DO
        WRITE(NULBNEW,'('' SCAN COEFFICIENTS '',I2)') NBBAND
        DO JC=1,NBCANO
          DO JB=1,NBBAND
            WRITE(NULBNEW,3303) JC,ZTSCAN(JC,:,JB)
          END DO
        END DO
      ENDDO
!  - 4-c - lecture de l'element correspondant
      DO IL=1,1034
        READ(NULBCOR,'(A112)') CLIGNE
      END DO
!  - 4-d - lecture /ecriture des elements restants
      DO IS=1,NBSAT-INSAT+NOFFSET
        DO IL=1,1034
          READ(NULBCOR,'(A112)') CLIGNE
          WRITE(NULBNEW,'(A112)') CLIGNE
        END DO
      END DO

      STOP
!---------------------------------------------------------------------

!  - 9 -  Formats
  101 FORMAT(1X,I2,1X,I2,2X,18F6.2)
  102 FORMAT(I3,5F16.8)
 1000 FORMAT(/,20X,'------------------------------',/,
     &         20X,'|  Execution de biaisconv.f  |',/,
     &         20X,'------------------------------',/)
 1100 FORMAT(' * Lecture des scans ')
 1200 FORMAT(' * Lecture des coefs ')
 1300 FORMAT(' * Constitution du fichier bcor_noaa.dat ')
 2101 FORMAT(7X,I3)
 2102 FORMAT(34X,A10)
 3301 FORMAT(1X,2(I2,','),I3,',',F7.0,',',2(F4.0,','),I3,',',I4)
 3303 FORMAT(1X,I2,18F6.2)
 8002 FORMAT(' ERR : Pb lecture namelist NAARG',/)
 9001 FORMAT(7X,'ERR : Pb ouverture du fichier : ',I5)
 9002 FORMAT(7X,'ERR : Pb lecture du fichier')
 9003 FORMAT(7X,'ERR : Num satellite inconnu ',I3)

!  - 9 -  Erreurs
 802  WRITE(NULOUT,8002)
      STOP 1
 901  WRITE(NULOUT,9001) IERR
      STOP 1
 902  WRITE(NULOUT,9002) IERR
      STOP 1

      END PROGRAM BIAISCONV

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
