!------------------------------------------------------------
!  biais_verif.F  
!       verification des fichiers de coeff
!
!    * nouveaux coefs : data_coef.N  data_scan.N
!    * anciens coefs : data_coef.O   data_scan.O
!    * statistiques : statcoef_sat
!
!------------------------------------------------------------

       PROGRAM BIAISVERIF

       USE BIAISVERIF_MODULE

       REAL ZTCOEFN(NMAXCANO,NBPRED+1),ZTCOEFO(NMAXCANO,NBPRED+1)
       REAL ZTSCANN(NMAXCANO,NBSCAN,NBBAND)
       REAL ZTSCANO(NMAXCANO,NBSCAN,NBBAND)
       REAL ZTCOLIM(NMAXCANO,NBPRED+1),ZTSCLIM(NMAXCANO,NBSCAN,NBBAND,3)
       CHARACTER*16 CLFIC, CLIGNE*200, CTIT(3)*3
       INTEGER ITERR(4)

       ISTOP=0

! lecture des coefs
       CALL LECCOEF('O',ZTCOEFO,ZTSCANO,ISAT,NBCANO,KCRD)
       IF (KCRD /= 0) STOP 1
       CALL LECCOEF('N',ZTCOEFN,ZTSCANN,ISAT,NBCANO,CRD)
       IF (KCRD /= 0) STOP 1

! lecture des seuils
       WRITE(CLFIC,'(''statcoef_'',I3.3,''.dat'')') ISAT
       OPEN(NULCOEF,FILE=CLFIC,ERR=901)
       DO JC=1,NBCANO
         READ(NULCOEF,1010,ERR=902) IC,ZTCOLIM(JC,:)
       ENDDO
       DO JJ=1,3
       DO JC=1,NBCANO
       DO JB=1,18
	 READ(NULCOEF,1020,ERR=902) IC,IB,ZTSCLIM(JC,:,JB,JJ)
       ENDDO
       ENDDO
       ENDDO
       CLOSE(NULCOEF)

! verification des coefficients
       WRITE(NULOUT,3000)
       ITERR(:)=0
       DO JC=1,NBCANO
       DO JP=1,NBPRED+1
	 ZDIF=ABS(ZTCOEFN(JC,JP) - ZTCOEFO(JC,JP))
	 IF(ZDIF > ZTCOLIM(JC,JP)+.00000001) THEN
	   IS=SUM(ITERR(:))
	   IF (IS == 0) WRITE(NULOUT,3004)
	   ZR=ZDIF/ZTCOLIM(JC,JP)
	   IREF=1
	   IF(ZDIF > ZTCOLIM(JC,JP)*1.5 ) IREF=2
	   IF(ZDIF > ZTCOLIM(JC,JP)*2 ) IREF=3
	   IF(ZDIF > ZTCOLIM(JC,JP)*4 ) THEN
	     WRITE(NULOUT,3001) JC,JP,ZDIF,ZTCOLIM(JC,JP)
     &      ,ZTCOEFN(JC,JP),ZTCOEFO(JC,JP),ZDIF-ZTCOLIM(JC,JP),ZR
	     IREF=4
	     ISTOP=1
	   ELSE
             WRITE(NULOUT,3002) IREF,JC,JP,ZDIF,ZTCOLIM(JC,JP)
     &        ,ZTCOEFN(JC,JP),ZTCOEFO(JC,JP),ZDIF-ZTCOLIM(JC,JP),ZR
           ENDIF
	   ITERR(IREF)=ITERR(IREF)+1
	 ENDIF
       ENDDO
       ENDDO
       WRITE(NULOUT,3003) ITERR(:)

! verification des biais angulaires
       WRITE(NULOUT,4000)
       ITERR(:)=0
       DO JC=1,NBCANO
       DO JS=3,NBSCAN-2
       DO JB=1,NBBAND
	 ZDIF=ABS(ZTSCANN(JC,JS,JB) - ZTSCANO(JC,JS,JB))
	 ZR=ZDIF/ZTSCLIM(JC,JS,JB,1)
	 ZA=ABS(ZTSCANO(JC,JS,JB))+.05
	 IF( (ZDIF > ZTSCLIM(JC,JS,JB,1)+.05).AND. 
     &    (ABS(ZTSCANN(JC,JS,JB) - ZTSCANO(JC,JS,JB)) > ZA) ) THEN
	   IS=SUM(ITERR(:))
	   IF (IS == 0) WRITE(NULOUT,4004)
	   IREF=1
	   ZMI=MIN(ZTSCANO(JC,JS,JB),ZTSCLIM(JC,JS,JB,2))
	   ZMA=MAX(ZTSCANO(JC,JS,JB),ZTSCLIM(JC,JS,JB,3))
	   IF((ZTSCANN(JC,JS,JB) < ZMI).OR.(ZTSCANN(JC,JS,JB) > ZMA))
     &       IREF=2
	   ZMM=MAX(ABS(ZMI),ZMA)
	   ZASCN=ABS(ZTSCANN(JC,JS,JB))
	   IF(ZASCN > ZMM) IREF=3
	   IF((ZASCN > .25).AND.(ZASCN > ZMM*2.5)) THEN
	     WRITE(NULOUT,4001) JC,JS,JB,ZDIF,ZTSCLIM(JC,JS,JB,1)
     &       ,ZTSCANN(JC,JS,JB),ZTSCANO(JC,JS,JB)
     &       ,ZDIF-ZTSCLIM(JC,JS,JB,1),ZR,ZTSCLIM(JC,JS,JB,2:3)
	     IREF=4
	     ISTOP=1
	   ELSE
	     WRITE(NULOUT,4002) IREF,JC,JS,JB,ZDIF,ZTSCLIM(JC,JS,JB,1)
     &        ,ZTSCANN(JC,JS,JB),ZTSCANO(JC,JS,JB)
     &        ,ZDIF-ZTSCLIM(JC,JS,JB,1),ZR,ZTSCLIM(JC,JS,JB,2:3)
           ENDIF
	 ITERR(IREF)=ITERR(IREF)+1
	 ENDIF
       ENDDO
       ENDDO
       ENDDO
       WRITE(NULOUT,4003) ITERR(:)

 500   continue
       IF(ISTOP == 1) STOP 1
       STOP

! formats
 1010  FORMAT(I3,5F16.8)
 1020  FORMAT(1X,I2,1X,I2,2X,18F6.2)
 1030  FORMAT(2I3,5F16.8)
 1041  FORMAT(A3,2X,6I5,2F16.8)
 3000  FORMAT(/,' Verification des coefficients ',/,
     &		'-------------------------------')
 3001  FORMAT('ERR ',2X,2I3,5F16.8,F10.2)
 3002  FORMAT('war',I1,2X,2I3,5F16.8,F10.2)
 3003  FORMAT('  bilan   war1:',I2,'   war2: ',I2,'   war3: ',I2,
     &	 '   ERR: ',I2)
 3004  FORMAT(7X,'JC JP',9X,'DIF',13X,'LIM',13X,'coefN',11X,'coefO',
     &   11X,'D-L',10X,'D/L')
 4000  FORMAT(/,' Verification des biais angulaires ',/,
     &		'-----------------------------------')
 4001  FORMAT('ERR ',2X,3I3,8F7.2)
 4002  FORMAT('war',I1,2X,3I3,8F7.2)
 4003  FORMAT('  bilan   war1:',I3,'   war2: ',I3,'   war3: ',I3,
     &	 '   ERR: ',I3)
 4004  FORMAT(7X,'JC JS JB',4X,'DIF',4X,'LIM  scanN  scanO   D-L',4X,
     &   'D/L',4X,'Min',4X,'Max')
 9001  FORMAT('Pb ouverture ',A19)
 9002  FORMAT('Pb lecture ',A19)

! erreurs
 901   WRITE(6,9001) CLFIC
       STOP 1
 902   WRITE(6,9002) CLFIC
       STOP 1

       END PROGRAM BIAISVERIF

!=====================================================================
!   leccoef : lectures des coefficients
!      entree : CDREF : "nom" fichier  O ou N
!      sorties : KSAT,NBCANO, ZTCOEF et ZTSCAN
!=====================================================================

       SUBROUTINE LECCOEF(CDREF,PTCOEF,PTSCAN,KSAT,NBCANO,KCRD)

       USE BIAISVERIF_MODULE

       CHARACTER*1, INTENT(IN) :: CDREF
       REAL, INTENT(OUT) :: PTCOEF(NMAXCANO,NBPRED+1)
       REAL, INTENT(OUT) :: PTSCAN(NMAXCANO,NBSCAN,NBBAND)
       INTEGER, INTENT(OUT) :: KCRD
       CHARACTER*12 CLFIC, CLIGNE*200

       KCRD=1
       NTNBCANO(1:14) = 27
       NTNBCANO(15) = 47
       NTNBCANO(16) = 47

! traitement des coefficients
       WRITE(CLFIC,'(''data_coef.'',A1)') CDREF
       OPEN(NULCOEF,FILE=CLFIC,ERR=901)
       DO IL=1,3
         READ(NULCOEF,'(A100)',ERR=902) CLIGNE
       ENDDO
       READ(CLIGNE,'(7X,I3)') KSAT

       SELECT CASE(KSAT)
         CASE(203)
           INSAT=11
         CASE(205)
           INSAT=14
         CASE(206)
           INSAT=15
         CASE(207)
           INSAT=16
         CASE DEFAULT
           INSAT=0
       END SELECT
       IF(INSAT == 0) THEN
         WRITE(NULOUT,9003) KSAT
         STOP 1
       END IF
       NBCANO=NTNBCANO(INSAT)

       READ(NULCOEF,'(A100)',ERR=902) CLIGNE
       READ(CLIGNE,'(34X,I10)') IDAT
       DO IL=5,19
         READ(NULCOEF,'(A100)',ERR=902) CLIGNE
       ENDDO
       DO JC=1,NBCANO
         READ(NULCOEF,1010,ERR=902) IC,PTCOEF(JC,:)
       ENDDO
       CLOSE(NULCOEF)
       IF(CDREF == 'O') THEN
	 WRITE(NULOUT,1001) KSAT,IDAT
       ELSE
	 WRITE(NULOUT,1002) KSAT,IDAT
       ENDIF

! lectures des biais angulaires
       WRITE(CLFIC,'(''data_scan.'',A1)') CDREF
       OPEN(NULCOEF,FILE=CLFIC,ERR=901)
       DO IL=1,18
         READ(NULCOEF,'(A120)',ERR=902) CLIGNE
       ENDDO
       DO JC=1,NBCANO
       READ(NULCOEF,'(A120)',ERR=902) CLIGNE
       READ(NULCOEF,'(A120)',ERR=902) CLIGNE
         DO JB=1,18
           READ(NULCOEF,1020,ERR=902) IC,IB,PTSCAN(JC,:,JB)
         ENDDO
       READ(NULCOEF,'(A120)',ERR=902) CLIGNE
       ENDDO
       CLOSE(NULCOEF)

       KCRD=0
       RETURN

! formats
 1001  FORMAT(/,'Comparaison',/,'  ancien   sat=',I3,'  date=',I10)
 1002  FORMAT('  nouveau  sat=',I3,'  date=',I10,/)
 1010  FORMAT(I3,5F16.8)
 1020  FORMAT(1X,I2,1X,I2,2X,18F6.2)
 9001  FORMAT('ERR : Pb ouverture ',A19)
 9002  FORMAT('ERR : Pb lecture ',A19)
 9003 FORMAT(7X,'ERR : Num satellite inconnu ',I3)

! erreurs
 901   WRITE(NULOUT,9001) CLFIC
       RETURN
 902   WRITE(NULOUT,9002) CLFIC
       RETURN

       END SUBROUTINE LECCOEF

