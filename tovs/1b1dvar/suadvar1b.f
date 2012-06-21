       SUBROUTINE SUADVAR1B(NLEV,ZLEVS,NSATID,ID1,ID2,KPPF)
C
C ROUTINE.
C --------
C     SUADVAR1B
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO
C     SETUP COEFFICIENTS AND DATA REQUIRED FOR THE 1DVAR ANALYSIS
C     OF TOVS RADIANCES 
C
C INTERFACE.
C ----------
C     CALL SUADVAR1B(NLEV,ZLEVS,NSATID,NID1,NID2)
C
C INPUT.
C ------
C   NSATID - number of satellites to be processed (always  = 2)
C   NID1   - id of first satellite 
C   NID2   - id of second satellite
C
C OUTPUT.
C -------
C   NLEV   - number of pressure levels in RT model             
C   ZLEVS  - array  of pressure levels in RT model             
C   KPPF   - max no. profiles processed in parallel            
C
C EXTERNALS.
C ----------
C       RTTVI - opens and reads into common RT coeffs
C AUTHOR.
C -------
C Tony McNally (July 95)
C
      PARAMETER (JPTSATS=14)
      PARAMETER (JPTTYPS= 3)
      PARAMETER (JPTLNPF=67)
      PARAMETER (JPTCHAN=27)
      PARAMETER (JPRTLEV=40)
      PARAMETER (IUTMP=77)
C
C     Array and variable declaration
C     ==============================
      DIMENSION ZLEVS(JPRTLEV),PLEVS(JPRTLEV),FCBKERR(JPTLNPF,JPTLNPF),
     * RMTBERR(JPTSATS,JPTTYPS,JPTCHAN),KIDSAT(2), 
     * BCCOEF(JPTCHAN,4,JPTSATS),SCCOEF(JPTCHAN,18,JPTSATS), 
     * CSTLIM(JPTCHAN),KFMCHAN(JPTSATS,JPTCHAN),NFMCHAN(JPTSATS),
     * N1DCHAN(JPTSATS,JPTTYPS),K1DCHAN(JPTSATS,JPTTYPS,JPTCHAN),
     * D(10,18),D0(10),G(10,10) 
      DIMENSION KSURF(1),PANGL(1),PANGS(1)
C 
      COMMON /COMBKER/FCBKERR
      COMMON /COMTBER/RMTBERR
      COMMON /COMFMCH/NFMCHAN,KFMCHAN
      COMMON /COM1DCH/N1DCHAN,K1DCHAN
      COMMON /COMBCOR/IBCYMD,IBCDAT,BCCOEF,SCCOEF
      COMMON /COMAUXRT/YEMIS,YNCLD,YPCLD,YOZONE,KSURF,PANGL,PANGS
      COMMON /COMAUXDV/YEMDMP,YNCDMP,YPCDMP,YO3DMP,ICNVLIM,CSTLIM
      COMMON /COMIDSAT/NID1,NID2                                  
      COMMON /COMEXCOF/D,D0,G                                     
C
      DATA PLEVS/10.,20.,50.,100.,150.,200.,300.,400.,500.,700.,    
     * 1000.,1500.,2000.,2500.,3000.,5000.,6000.,7000.,8500.,10000.,    
     * 11500.,13500.,15000.,20000.,25000.,30000.,35000.,               
     * 40000.,43000.,47500.,                                          
     * 50000.,57000.,62000.,67000.,70000.,78000.,85000.,92000.,      
     * 95000.,100000./
      DATA CSTLIM/8*4.0,100.,3*6.,14*4.0,6.0/          
C                                                                  
C                                                                  
C     1.0 OPEN AND READ INTO COMMON SATELLITE R.T. COEFFICIENTS  
C     =========================================================
      NID1=ID1                                                 
      NID2=ID2                                                 
      KIDSAT(1)=NID1                                                 
      KIDSAT(2)=NID2                                                
      CALL RTTVI(IERR,KIDSAT,NSATID,KPPF)                                    
      IF (IERR.EQ.0) THEN
      PRINT*,'IERR CODE RTTVI=',IERR     
      ELSE
      PRINT*,'PROBLEM WITH R.T. COEFFICIENTS: IERR=',IERR
      STOP
      ENDIF
C
C
C     2.0 RETURN R.T. PRESSURE INFORMATION 
C     ====================================                   
      NLEV=JPRTLEV
      DO IL=1,NLEV                                       
      ZLEVS(IL)=PLEVS(IL)                                 
      END DO                                             
C                                                       
C                                                       
C     3.0 SET UP CLOUD,OZONE AND EMISSIVITY PARAMETERS     
C     ================================================
      YEMIS=1.0              !SURFACE EMISSIVITY
      YNCLD=0.0              !CLOUD AMOUNT     
      YPCLD=500.0            !CLOUD PRESSURE  
      YOZONE=347.0           !TOTAL COLUMN OZONE IN DU
      KSURF(1)=1             !RTTOV SRFACE TYPE (DUMMY)     
      PANGS(1)=0.0             
      PANGL(1)=0.0           !MODIFIED LATER WITH SCAN POS.
      YO3DMP=1.0
      YPCDMP=1.0
      YNCDMP=1.0
      YEMDMP=1.0
C
C
C     4.0 OPEN AND READ BACKGROUND ERROR COVARIANCE MATRIX     
C     ====================================================  
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='fcbkerr.dat')
      DO IL=1,JPTLNPF                                
      READ(IUTMP,1)(FCBKERR(IL,JL), JL=1,JPTLNPF)
      END DO                                          
1     FORMAT(6E13.6)                                 
      CLOSE(IUTMP)                                                   
C
C
C     5.0  OPEN AND READ RANDOM TB ERRORS FOR ALL SATELLITES    
C     ======================================================   
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='rmtberr.dat')
      DO ISAT=1,JPTSATS 
      READ(IUTMP,*)ISATDUM
      IF (ISAT.NE.ISATDUM) THEN
      WRITE(0,*)'rmtberr FILE PROBLEM:ABORTING'
      CALL ABORT
      ENDIF
      DO ITYP=1,JPTTYPS     !CLEAR,P.CLOUDY,CLOUDY
      READ(IUTMP,*)
      READ(IUTMP,2)(RMTBERR(ISAT,ITYP,ICH),ICH=1,JPTCHAN)               
      END DO
      END DO
2     FORMAT(10F7.2)
      CLOSE(IUTMP)                                             
C
C
C     6.0  OPEN AND READ CHANNEL INFORMATION ON ALL SATELLITES    
C     ========================================================
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='chanspec.dat')
      DO ISAT=1,JPTSATS
      READ(IUTMP,*)ISATDUM
      READ(IUTMP,*)
      IF (ISAT.NE.ISATDUM) THEN
      WRITE(0,*)'chanspec FILE PROBLEM:ABORTING'
      CALL ABORT
      ENDIF
      READ(IUTMP,'(I7)')NFMCHAN(ISAT)
      READ(IUTMP,'(10I7)')(KFMCHAN(ISAT,ICH),ICH=1,NFMCHAN(ISAT))
      DO ITYP=1,JPTTYPS     !CLEAR,P.CLOUDY,CLOUDY
      READ(IUTMP,*)
      READ(IUTMP,'(I7)')N1DCHAN(ISAT,ITYP)
      READ(IUTMP,'(10I7)')(K1DCHAN(ISAT,ITYP,ICH),
     *             ICH=1,N1DCHAN(ISAT,ITYP))
      END DO
      END DO
      CLOSE(IUTMP)                
C
C                                                           
C     7.0  SET CONVERGENCE AND QC CRITERIA                  
C     ====================================                    
      ICNVLIM=5
C     *** CSTLIM currently set in data statement ***         
C                                                    
C                                                    
C     8.0 OPEN AND READ TB BIAS CORRECTION COEFFICIENTS
C     =================================================                
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='bcor.dat')
      DO ISAT=1,JPTSATS 
      READ(IUTMP,*)
      READ(IUTMP,*)ZID ,ZYY,ZMM,ZDD             
      IBCYMD=MOD(NINT(ZYY),100)*10000+NINT(ZMM)*100+NINT(ZDD)
      IBCDAT=IYMD2C(IBCYMD)
      IF (ISAT.NE.NINT(ZID)) THEN
      WRITE(0,*)'BIASCOR FILE PROBLEM:ABORTING'
      CALL ABORT
      ENDIF
      READ(IUTMP,*)
      DO I=1,JPTCHAN
      READ(IUTMP,'(I3,4F12.4)')ICH,(BCCOEF(I,J,ISAT),J=1,4)
      ENDDO
      READ(IUTMP,*)
      DO I=1,JPTCHAN
      READ(IUTMP,'(i3,18f6.2)')ICH,(SCCOEF(I,J,ISAT),J=1,18)                                          
      ENDDO
      END DO
      CLOSE(IUTMP)                                             
C                                               
C     9.0 OPEN AND READ OLD EXTRAPOLATION COEFFICIENTS
C     ================================================   
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='excf102p1.dat')
      READ(IUTMP,'(5E13.6)')D
      READ(IUTMP,'(5E13.6)')D0
      READ(IUTMP,'(5E13.6)')G 
      CLOSE(IUTMP)                                             

C     10.0 End of routine                      
C     ===================                     
      RETURN                                 
      END                                   
