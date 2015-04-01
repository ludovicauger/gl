      SUBROUTINE KWIND_BIASCORR(XDAT,WIND,ISAT,NWVC,BIAS,LSPBIAS)

      USE OINVERT
      USE DATSTAT_SCAT
      USE KSCAT_WIND
      USE OSCAT_BUFR
      USE PARERSCA, ONLY : JPAOCEANSAT2,JPAHY2A,JPAISS
      USE KSCAT_WIND, ONLY : spbin

      IMPLICIT NONE

      TYPE (DSTAT) :: XDAT(MXWVC,NANT,NVALS)
      TYPE (OWIND) :: WIND(MXWVC)
      
      INTEGER      :: IANT,IWVC,ISEL,IWIND,IMIS,NSIG
      INTEGER      :: SOL, speed_bin,ISAT
      INTEGER      :: NWVC,wsbin
      REAL	   :: APPO_WIND  
      REAL         :: WS,sel_bias,ws_corr
      LOGICAL      :: LSPBIAS
      REAL         :: bias(nwvc,spbin)
      
      real default
      default = 1.7e38
      
C   - ---------------------------------------------------------------
      
      DO IWVC=1,NWVC ; DO IANT=1,NANT
         nsig    = xdat(iwvc,iant,jsig)%nd
	 nWsolval= xdat(iwvc,1,jnsol)%nd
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
         
	 WIND(IWVC)%WSPEED(1:NAMB)= xdat(IWVC,1:NAMB,jwisp)%xm
         WIND(IWVC)%DSPEED(1:NAMB)= 0.0
         WIND(IWVC)%WDIREC(1:NAMB)= xdat(IWVC,1:NAMB,jwidi)%xm
         WIND(IWVC)%DDIREC(1:NAMB)= 0.0
         WIND(IWVC)%XMLE(1:NAMB)= xdat(IWVC,1:NAMB,jxmle)%xm
         CALL KUPDATE_WINDSTAT(WIND(IWVC)%NSOL,IWVC)
      ENDDO
        
C   - ---------------------------------------------------------------
C   - Perform the Wind Speed Bias Correction on the extracted winds
      
      if (.NOT.LSPBIAS) then 
          CALL READ_SPEED_BIAS(ISAT,NWVC,spbin,BIAS,LSPBIAS)
      endif
      DO IWVC=1,NWVC 
	if (WIND(IWVC)%nsol .gt. 0) then 
	 DO SOL=1,NAMB 
	   WS=WIND(IWVC)%WSPEED(SOL)
	   if (WS .ne. default .AND. WS > 0.25 ) then
	      speed_bin=NINT(WS*2)
	      sel_bias=bias(IWVC,speed_bin)
	      ws_corr=WS+sel_bias
              WIND(IWVC)%WSPEED(SOL)=ws_corr
C      write(*,*) 'NWsBinBiasWs2 ',IWVC,WS,speed_bin,sel_bias,ws_corr 
           endif
         ENDDO 
        endif
      ENDDO   
     
      END



