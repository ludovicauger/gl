
      PROGRAM CRBCOR 

!=====================================================================
!  Objet : cration d'un fichier bcor_noaa initial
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

      NAMELIST / NAARG / NDATFIN, NBSUBTYPE, NBSAT, NOFFSET, NTNBCANO

      REAL ZTSCAN(NMAXCANO,NBSCAN,NBBAND),ZTCOEF(NMAXCANO,NBPRED+1)
      CHARACTER CLIGNE*200
      CHARACTER CDATE*10

!  - 1 -  Initialisations

      ZTSCAN(:,:,:)=0.
      ZTCOEF(:,:)=0.
      NTNBCANO(1:14) = 27
      NTNBCANO(15) = 47
      NTNBCANO(16) = 47
      NBSUBTYPE=2
      NBSAT=3
      NOFFSET=13

!  - 2 -  Lecture Namelist
 
      OPEN(NULNAM,FILE='NAMECONV',STATUS='OLD',FORM='FORMATTED',
     &	ERR=801)
      READ(NULNAM,NAARG,ERR=802)
      CLOSE(NULNAM)
      WRITE(CDATE,'(I10)') NDATFIN
      READ(CDATE,'(I4,6X)') IYY
      READ(CDATE,'(4X,I2,4X)') IMM
      READ(CDATE,'(6X,I2,2X)') IDD
      
!  - 3 -  Constitution du fichier bcor_noaa.dat

      WRITE(NULOUT,1000)
      OPEN(NULBCOR,FILE='bcor_noaa.dat',ERR=901,IOSTAT=IERR)
      WRITE(NULBCOR,'(1X,I2,2(3X,I3))') 
     &  NBSAT,NOFFSET,NBSUBTYPE

      blsat : DO JSAT=1,NBSAT
	JNUMSAT=JSAT+NOFFSET
	NBCANO=NTNBCANO(JNUMSAT)
	bltype : DO JTYP=1,NBSUBTYPE
          WRITE(NULBCOR,'('' HEADER'')')
          WRITE(NULBCOR,1001) 
     &	    JNUMSAT,JTYP,NBCANO,IYY,IMM,IDD,1,NBPRED
          WRITE(NULBCOR,'('' BIAS COEFFICIENTS'')')
          DO JC=1,NBCANO
            WRITE(NULBCOR,1002) JC,ZTCOEF(JC,:)
          END DO
          WRITE(NULBCOR,'('' SCAN COEFFICIENTS '',I2)') NBBAND
          DO JC=1,NBCANO
            DO JS=1,NBSCAN
              WRITE(NULBCOR,1003) JC,ZTSCAN(JC,JS,:)
            END DO
          END DO
	END DO bltype
      END DO blsat

      STOP
!---------------------------------------------------------------------

!  - 9 -  Formats
  101 FORMAT(1X,I2,1X,I2,2X,18F6.2)
  102 FORMAT(I3,5F16.8)
 1000 FORMAT(/,' * Constitution du fichier bcor_noaa.dat global')
 1001 FORMAT(1X,I2,',',I2,', ',I2,',  ',I4,'.,',2(1X,I2,'.,'),I3,',',I4)
 1002 FORMAT(1X,I2,5F16.8)
 1003 FORMAT(1X,I2,18F6.2)
 8001 FORMAT(' ERR : Pb ouverture namelist NAARG',/)
 8002 FORMAT(' ERR : Pb lecture sur namelist NAARG',/)
 9001 FORMAT(7X,'ERR : Pb ouverture du fichier : ',I5)

!  - 9 -  Erreurs
 801  WRITE(NULOUT,8001)
      STOP
 802  WRITE(NULOUT,8002)
      STOP
 901  WRITE(NULOUT,9001) IERR
      STOP

      END PROGRAM CRBCOR

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
