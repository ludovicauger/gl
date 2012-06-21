      SUBROUTINE VARAN(LPRINT,PROFB,TBM,NDVCH,KDVCH,IRETYP,PPSSAT,
     * KSATID,KSFTYP,XLAT,XLON,PROFN,ICNV,IFAIL,COSTB,COSTM)
C
C ROUTINE.
C --------
C     VARAN  
C
C PURPOSE.
C --------
C     ROUTINE CALLED WITHIN ADVAR TO ITERATIVELY ADJUST 
C     BACKGROUND PROFILE 
C
C INTERFACE.
C ----------
C    CALL VARAN(LPRINT,PROFB,TBM,NDVCH,KDVCH,IRETYP,PPSSAT,KSATID,
C     * KSFTYP,XLAT,XLON,PROFN,ICNV,IFAIL,COSTB,COSTM)
C
C
C INPUT.
C ------
C   LPRINT - diagnostic printing option
C   PROFB  - background profile
C   TBM    - measured brightness temperatures
C   NDVCH  - number of adjusting channels
C   KDVCH  - indices of adjusting channels
C   IRETYP - cloud clearing path
C   PPSSAT - surface pressure (Pa)
C   KSATID - satellite ID
C   KSFTYP - TOVS surface indicator
C   XLAT   - TOVS lat
C   XLON   - TOVS lon
C
C
C OUTPUT.
C -------
C   PROFN  - adjusted profile after n iterations   
C   IFAIL  - failure flag
C   ICNV   - number of iterations required for convergence
C   COSTB  - background cost values                     
C   COSTM  - measurement cost values
C
C
C EXTERNALS.
C ----------
C       CALINC - calculates profile adjustment from TB increment
C       SETC   - set background errors
C       SETE   - set observation errors
C
C
C AUTHOR.
C -------
C Tony McNally (July 95)
C
      PARAMETER (JPTSATS=14)
      PARAMETER (JPTTYPS= 3)
      PARAMETER (JPTCHAN=27)
      PARAMETER (JPFCHAN=27)
      PARAMETER (JPRTLEV=40)
      PARAMETER (JPTLNPF=67)
      PARAMETER (IUTMP=77)
C
C     Array and variable declaration                            
C     ==============================                           
C                                                                  
      DIMENSION
     *CNVLIM(JPTLNPF),PROFB(JPTLNPF),PROFN(JPTLNPF),DPROF(JPTLNPF),
     *C(JPTLNPF,JPTLNPF),CREL(JPTLNPF,JPTLNPF),XKTN(JPTLNPF,NDVCH),
     *KDVCH(NDVCH),TBM(NDVCH),DTB(JPTCHAN),TBN(JPTCHAN),TBSDEV(JPTCHAN),
     *COSTB(JPTLNPF),COSTM(NDVCH),ETB(NDVCH,NDVCH),CSTLIM(JPTCHAN),
     *CSTFAC(0:1),CORT(40,40),CORQ(15,15),PLEVS(40),PKTN(JPTLNPF) 
      LOGICAL CONV,LPRINT,FIRSTP,FIRSTT                                                  
C                                                                    
C     Common statements                                        
C     -----------------                          
      DIMENSION KSURF(1),PANGL(1),PANGS(1)    
      COMMON /COMAUXRT/YEMIS,YNCLD,YPCLD,YOZONE,PANGL,PANGS,KSURF
      COMMON /COMAUXDV/YEMDMP,YNCDMP,YPCDMP,YO3DMP,CSTLIM,ICNVLIM
      COMMON /PLOTDAT/CORT,CORQ,PKTN
CDIR$ TASKCOMMON PLOTDAT
C                                                              
C     Data statements
C     ---------------
      DATA CNVLIM/67*0.4/,ITMAX/5/,CSTFAC/1.5,1.0/
      DATA PLEVS/10.,20.,50.,100.,150.,200.,300.,400.,500.,700.,    
     * 1000.,1500.,2000.,2500.,3000.,5000.,6000.,7000.,8500.,10000.,    
     * 11500.,13500.,15000.,20000.,25000.,30000.,35000.,               
     * 40000.,43000.,47500.,                                          
     * 50000.,57000.,62000.,67000.,70000.,78000.,85000.,92000.,      
     * 95000.,100000./
C
C
C     1.0  Set up forecast error covariance matrices for this profile      
C     ===============================================================     
      CALL SETC(XLAT,XLON,PROFB,KSFTYP,C,CREL)
      IF (LPRINT) THEN
      PRINT*,'SETC COMPLETED:'
      PRINT*,'BACKGROUND ERROR STD DEV:'
      WRITE(6,'(10F7.2)')(SQRT(CREL(I,I)),I=1,JPTLNPF)
      PRINT*,'(Q) BACKGROUND ERROR STD DEV:'
      WRITE(6,'(10F7.2)')(EXP(SQRT(CREL(I,I))),I=41,55     )
      DO I=1,40
      DO J=1,40
      CORT(I,J)=CREL(I,J)/SQRT(CREL(I,I)*CREL(J,J))
      ENDDO
      ENDDO
      PRINT*,'BACKGROUND TEMPERATURE ERROR CORRELATIONS'
      DO I= 2,40,2
      WRITE(6,'(f5.0,20I3)')PLEVS(I)/100.,(NINT(CORT(I,J)*100.),
     *J= 2,40,2)
      ENDDO
      DO I=41,55
      DO J=41,55
      CORQ(I-40,J-40)=CREL(I,J)/SQRT(CREL(I,I)*CREL(J,J))
      ENDDO
      ENDDO
      PRINT*,'BACKGROUND HUMIDITY ERROR CORRELATIONS'
      DO I=1,15
      WRITE(6,'(f5.0,20I4)')PLEVS(I+25)/100.,(NINT(CORQ(I,J)*100.),
     *J=1,15)
      ENDDO
      ENDIF
C                                                               
C                                                                         
C     2.0  Set up TB error covariance
C     ===============================
      CALL SETE(KSATID,PROFB,KSFTYP,IRETYP,NDVCH,KDVCH,TBSDEV,ETB)                                 
      IF (LPRINT) THEN
      PRINT*,'SETE COMPLETED:'
      PRINT*,'SQRT TB ERROR VARIANCES :'
      WRITE(6,'(10F7.2)')(SQRT(ETB(I,I)),I=1,NDVCH)
      ENDIF
C 
C                                                                 
C     3.0  Initialise adjustment of profile                      
C     =====================================                     
      ICNV=999                                                
      DO I=1,JPTLNPF                                       
      DPROF(I)=0.0                                            
      PROFN(I)=PROFB(I)      !initialise iterations with forecast profil   
      COSTB(I)=0.0
      END DO                                                             
      DO I=1,NDVCH                                                  
      DTB(I)=0.0                                                       
      COSTM(I)=0.0                                                   
      END DO   
      FIRSTP=.TRUE.
      FIRSTT=.TRUE.
      IFAILTB = 0   
      IFAILPRF = 0   
C                                                                  
C                                                                    
C     4.0  Begin iterative adjustment of profile                   
C     ==========================================                  
      DO 400 IT=1,ITMAX  
      IF (LPRINT) THEN
      PRINT*,'*** ITERATION ***',IT  
      ENDIF
C
C
C     4.1 Check profile has not violated physical limits
C     --------------------------------------------------
      SATLIM=2.0   
      CALL CHKPRF(PROFN,PPSSAT,SATLIM,IFAILPRF) 
      IF (FIRSTP.AND.IFAILPRF.NE.0) THEN 
      FIRSTP=.FALSE.                 
      PRINT*,'CHKPRF FAIL IN VARAN AT',XLAT,XLON,KSATID,KSFTYP,IFAILPRF
      ENDIF
      IF(IFAILPRF.EQ.888)THEN
       IFAIL = 888
       RETURN
      ENDIF
C                                                             
C                                                             
C     4.1  Perform radiative transfer (and gradient) calculations         
C     ------------------------------------------------------------        
      CALL RTMOD(PROFN,NDVCH,KDVCH,KSATID,TBN,IFAIL) 
      IF(IFAIL.EQ.999)RETURN 
      IF (LPRINT) THEN
      PRINT*,'RTMOD COMPLETE:'
      PRINT*,'TBN='
      WRITE(6,'(10F8.2)')(TBN(JCH),JCH=1,NDVCH)
      ENDIF
      CALL RTMODK(PROFN,NDVCH,KDVCH,KSATID,XKTN,IFAIL)
      IF(IFAIL.EQ.999)RETURN 
C                                                                        
C                                                                       
C     4.2  Calculate TB and corresponding profile increments           
C     ------------------------------------------------------          
      CALL CHKTB(NDVCH,KDVCH,TBM,TBN,PROFB,KSFTYP,IFAIL)
      IF(IFAIL.NE.0) THEN
      PRINT*,'CHKTB FAIL IN VARAN AT ',XLAT,XLON,KSATID,KSFTYP,IFAIL
      RETURN
      ENDIF
      DO I=1,NDVCH                                   
      DTB(I)=TBM(I)-TBN(I)                              
      END DO
C
      IF (LPRINT) THEN
      PKTN(:)=XKTN(:,1)
      PRINT*,'INPUT TB SIGNAL TBM-TBN         ' 
      WRITE(6,'(10I7)')(KDVCH(JCH),JCH=1,NDVCH)  
      WRITE(6,'(10F7.2)')(DTB(JCH),JCH=1,NDVCH) 
      ENDIF 
      CALL CALINC(C,CREL,XKTN,ETB,KDVCH,NDVCH,JPTLNPF,DTB,PROFB,           
     *PROFN,DPROF,IFAILTB)        
      IF(IFAILTB.NE.0.AND.FIRSTT) THEN
      PRINT*,'CHKTB FAIL IN CALINC AT',XLAT,XLON,KSATID,KSFTYP,IFAILTB
      FIRSTT=.FALSE.
      ENDIF
      IF(KSFTYP.EQ.0)IFAILTB=0     ! set back to zero over land and for
      IF(IFAILTB.LE.503.OR.IFAILTB.GE.524)IFAILTB=0 ! chans not used in 3DVAR
      IF (LPRINT) THEN            
       PRINT*,'CALCULATED  PROFILE ADJUSTMENTS:' 
       WRITE(6,'(10F7.2)')DPROF
      ENDIF
C                                                             
C     4.3  Check for convergence and apply increment to profile     
C     ---------------------------------------------------------    
      CONV=.TRUE.                                                 
      DO I=1,59 !JPTLNPF                                         
      IF (ABS(DPROF(I)).GT.CNVLIM(I)*SQRT(C(I,I)) ) THEN        
      CONV=.FALSE.                                             
      ILAST=I                                                 
      ENDIF                                                  
      END DO   
C                                                          
      IF (CONV) THEN 
      IF (LPRINT) THEN
      PRINT*,'CONVERGED- ADDING INCREMENTS AND RETURNING' 
      ENDIF
      ICNV=IT                                       
      DO I=1,JPTLNPF                                  
      PROFN(I)=PROFN(I)+DPROF(I)                         
      END DO   
      DO I=1,59                                       
      COSTB(I)=(PROFN(I)-PROFB(I))/SQRT(C(I,I))                      
      END DO   
      DO I=1,NDVCH
      DTB(I)=TBM(I)-TBN(I)  
      COSTM(I)=DTB(I)/SQRT(ETB(I,I))
      IF (ABS(COSTM(I)).GT.CSTFAC(KSFTYP)*CSTLIM(KDVCH(I))) THEN
      IFAIL=KDVCH(I)
      ENDIF
      END DO   
      IFAIL = MAX(IFAIL,IFAILPRF)
      IFAIL = MAX(IFAIL,IFAILTB)
      RETURN
C
      ELSE
C
      IF (LPRINT) THEN
      PRINT*,'NOT CONVERGED- ADDING INCREMENTS AND ITERATING AGAIN' 
      ENDIF
      DO I=1,JPTLNPF
      PROFN(I)=PROFN(I)+DPROF(I)
      END DO   
      IF(IT.EQ.ITMAX) THEN
      IF (LPRINT) THEN
      PRINT*,'RETURNING- MAXIMUM NUMBER OF ITERATIONS REACHED:',IT
      ENDIF
      ICNV=999
      DO I=1,NDVCH
      DTB(I)=TBM(I)-TBN(I)
      COSTM(I)=DTB(I)/SQRT(ETB(I,I))
      IFAIL=99
      END DO
      IFAIL = MAX(IFAIL,IFAILPRF)
      IFAIL = MAX(IFAIL,IFAILTB)
      RETURN
      ENDIF
C
      ENDIF
C                                                      
C                                                               
400   CONTINUE      !end of iterative loop      
C                                                             
C     6.0  End of routine                                    
C     ===================                                   
      RETURN                                               
      END                                                
