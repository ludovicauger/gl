       SUBROUTINE PPADVAR(PROF,TVBAR,THICK,PWC,TVBST)
C ROUTINE.
C --------
C    PPADVAR
C
C PURPOSE.
C --------
C     ROUTINE CALLED AFTER ADVAR TO POST-PROCESS 1DVAR RETRIEVED LEVEL
C     PRODUCT TO MEAN LAYER VIRTUAL TEMPERATURES AND PRECIPITABLE
C     WATER VALUES (EQUIVALENT TO NESDIS RETRIEVED LAYER PRODUCTS)
C     ** Note the units of PWC are Kg/m2 (in PRESAT they are m)
C
C INTERFACE.
C ----------
C     CALL PPADVAR( PROF,TVBAR,THICK,PWC,TVBST) 
C
C INPUT.
C ------
C    PROF  - input profile vector
C
C OUTPUT.
C -------
C   TVBAR  - vector of mean layer virtual temperatures         
C   THICK  - vector of NESDIS layer thicknesses                
C   PWC    - vector of mean layer precipitable water values
C   TVBST  - vector of special mean layer virtual temperatures (for stab check)         
C
C EXTERNALS.
C ----------
C       NONE
C
C AUTHOR.
C -------
C Tony McNally (Jan 96)
C
      PARAMETER (JPRTLEV=40)
      PARAMETER (JPTLNPF=67)
      PARAMETER (JPTNLAY=15)
      PARAMETER (JPTNPWC= 3)
C
C     Array and variable declaration
C     ==============================
      DIMENSION PLEVS(JPRTLEV), PROF(JPTLNPF),TVBAR(JPTNLAY),
     *PWC(JPTNPWC),TV(JPRTLEV),NLEV(JPTNLAY),TVBST(3),
     *NLEVSTAB(3),THICK(JPTNLAY)
      DATA PLEVS/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0,
     * 10.,15.,20.,25.,30.,50.,60.,70.,85.,100.,
     * 115.,135.,150.,200.,250.,300.,350.,
     * 400.,430.,475.,
     * 500.,570.,620.,670.,700.,780.,850.,920.,
     * 950.,1000./
      DATA NLEV/4,3,5,4,3,3,5,3,3,2,5,3,4,3,2/
      DATA NLEVSTAB/6,5,6/
C
C
C     1.0 Convert all temperatures to virtual temperatures
C     ----------------------------------------------------
      DO I=1,40          
      IF (I.LE.25) THEN
      TV(I)= PROF(I)
      ELSE
      TV(I)=MAX(0., PROF(I) / ( 1.0 - 0.6*EXP( PROF(I+15))/1000.))
      ENDIF
      ENDDO        
C
C     2.0 Construct averages for NESDIS thick layers
C     ----------------------------------------------
      IST=40
      DO ILAY=1,15
      SUMTV=0.0
      SUMDP=0.0
C
      DO I=IST,IST-NLEV(ILAY)+2,-1
      DP=ALOG(PLEVS(I))-ALOG(PLEVS(I-1))
      SUMTV=SUMTV+0.5*(TV(I)+TV(I-1))*DP
      SUMDP=SUMDP+DP
      ENDDO    
      TVBAR(ILAY)=SUMTV/SUMDP
C
      PBM=PLEVS(IST)
      PTP=PLEVS(IST-NLEV(ILAY)+1)
      THICK(ILAY)=287.0597*TVBAR(ILAY)/
     * (9.806650)*( ALOG(PBM)-ALOG(PTP) )
C
      IST=IST-NLEV(ILAY)+1
      ENDDO    
C
C     2.1 Special summing for stability departures
C     --------------------------------------------
      IST=40
      DO ILAY=1,3 
      SUMTV=0.0
      SUMDP=0.0
      DO I=IST,IST-NLEVSTAB(ILAY)+2,-1
      DP=ALOG(PLEVS(I))-ALOG(PLEVS(I-1))
      SUMTV=SUMTV+0.5*(TV(I)+TV(I-1))*DP
      SUMDP=SUMDP+DP
      ENDDO    
      TVBST(ILAY)=SUMTV/SUMDP
      IST=IST-NLEVSTAB(ILAY)+1
      ENDDO    
C
C     3.0 Sum up humidity for PWC values
C     ----------------------------------
C     (1000-700mb)
      SUMPW1=0.0
      DO I=40,36,-1
      AQ=0.5*1.0/1000.0*( EXP( PROF(I+15))+EXP( PROF(I-1+15)) )
      DLP= (PLEVS(I)-PLEVS(I-1))*100.
      SUMPW1=SUMPW1+AQ*DLP
      ENDDO   
      PWC(1)=SUMPW1/9.806650
C
C     (700-500mb)
      SUMPW2=0.0
      DO I=35,32,-1
      AQ=0.5*1.0/1000.0*( EXP( PROF(I+15))+EXP( PROF(I-1+15)) )
      DLP= (PLEVS(I)-PLEVS(I-1))*100.
      SUMPW2=SUMPW2+AQ*DLP
      ENDDO   
      PWC(2)=SUMPW2/9.806650
C
C     (500-300mb)
      SUMPW3=0.0
      DO I=31,27,-1
      AQ=0.5*1.0/1000.0*( EXP( PROF(I+15))+EXP( PROF(I-1+15)) )
      DLP= (PLEVS(I)-PLEVS(I-1))*100.
      SUMPW3=SUMPW3+AQ*DLP
      ENDDO
      PWC(3)=SUMPW3/9.806650
C
C     4.0 End of routine
C     ------------------ 
      RETURN
      END
