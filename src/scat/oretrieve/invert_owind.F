      SUBROUTINE INVERT_OWIND(XDAT,WIND,LSPBIAS)

      USE OINVERT
      USE DATSTAT_SCAT
      USE OSCAT_WIND
      USE OSCAT_BUFR

      IMPLICIT NONE

      TYPE (DSTAT) :: XDAT(NWVC,NANT,NVALS)
      TYPE (OWIND) :: WIND(NWVC)

      INTEGER      :: IANT,IWVC,ISEL,IWIND,IMIS,NSIG
      INTEGER      :: SOL, speed_bin
      REAL	   :: APPO_WIND  
      REAL         :: WS,sel_bias,ws_corr
      !INTEGER	   :: nWsolval(NWVC)	
      !REAL	   :: wdir(nWsolval,NWVC)
      ! REAL         :: BIAS(NWVC,SPBIN)
      LOGICAL      :: LSPBIAS
      
      real default
      default = 1.7e38
C   - ---------------------------------------------------------------
   
      DO IWVC=1,NWVC ; DO IANT=1,NANT
         nsig    = xdat(iwvc,iant,jsig)%nd
	 nWsolval= xdat(iwvc,1,jnsol)%nd
	 
	 !WRITE(*,*) 'IWVC IANT NSIG ', IWVC, IANT, nsig
	 
         imis=1 ; if(nsig>0)imis=0
	 
      ENDDO	; ENDDO
      
C   - ---------------------------------------------------------------
C   - For OCEANSAT-2 the wind inversion is not performed in-house. 
C   - Winds are extracted from the KNMI L2B products. 
C   - No wind inversion procedure is needed. 

      !call oscat_invert50
c -   convert oceanographic to meteorological convention
      ! No conversion is needed as data extracted from KNMI files are already 
      !    in meteorological convention

      DO IWVC=1,NWVC
         
         WIND(IWVC)%NSOL=xdat(iwvc,1,jnsol)%nd
	 WIND(IWVC)%ISEL=1
         WIND(IWVC)%IWVC_QCFLAG=0
         
	 !WIND(IWVC)%WSPEED(1:NAMB)= wspd (1:NAMB,IWVC)
         !WIND(IWVC)%DSPEED(1:NAMB)= 0.0
         !WIND(IWVC)%WDIREC(1:NAMB)= wdir (1:NAMB,IWVC)
         !WIND(IWVC)%DDIREC(1:NAMB)= 0.0
         !WIND(IWVC)%XMLE  (1:NAMB)= wdist(1:NAMB,IWVC)*XMLE_SCALE
	 
	 WIND(IWVC)%WSPEED(1:NAMB)= xdat(IWVC,1:NAMB,jwisp)%xm
         WIND(IWVC)%DSPEED(1:NAMB)= 0.0
         WIND(IWVC)%WDIREC(1:NAMB)= xdat(IWVC,1:NAMB,jwidi)%xm
         WIND(IWVC)%DDIREC(1:NAMB)= 0.0
         WIND(IWVC)%XMLE(1:NAMB)= xdat(IWVC,1:NAMB,jxmle)%xm
	 !WRITE(*,*) ' XMLE ', WIND(IWVC)%XMLE(1:NAMB)
         CALL UPDATE_WINDSTAT(WIND(IWVC)%NSOL,IWVC)
      ENDDO
        
C   - ---------------------------------------------------------------
C   - Perform the Wind Speed Bias Correction on the extracted winds

c      write(*,*) 'LSPBIAS ', LSPBIAS
      if (.NOT.LSPBIAS) call read_speed_bias(bias,lspbias)
         DO IWVC=1,NWVC
	    if (WIND(IWVC)%nsol .gt. 0) then 
	    
	    DO SOL=1,NAMB 
	      WS=WIND(IWVC)%WSPEED(SOL)
	    	    
	      if (WS .ne. default .AND. WS > 0.25 ) then
	      	speed_bin=NINT(WS*2)
	      	sel_bias=bias(IWVC,speed_bin)
	      	ws_corr=WS+sel_bias
 
                WIND(IWVC)%WSPEED(SOL)=ws_corr
c                write(*,*) 'N ',IWVC,'WS ',WS,'bin ',speed_bin,
c     + 		'bias ',sel_bias,ws_corr 
c                write(*,*) 'NEW WIND ', WIND(IWVC)%WSPEED(SOL)
 
      
	      endif
	    ENDDO 
	    endif
         ENDDO    
     
      END



