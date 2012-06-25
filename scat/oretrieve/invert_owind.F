      SUBROUTINE INVERT_OWIND(XDAT,WIND)

      USE OINVERT
      USE DATSTAT
      USE OSCAT_WIND
      USE OSCAT_BUFR

      IMPLICIT NONE

      TYPE (DSTAT) :: XDAT(NWVC,NANT,NVALS)
      TYPE (OWIND) :: WIND(NWVC)

      INTEGER      :: IANT,IWVC,ISEL,IWIND,IMIS,NSIG
      REAL	   :: APPO_WIND  
      !INTEGER	   :: nWsolval(NWVC)	
      !REAL	   :: wdir(nWsolval,NWVC)
      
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
      !do iwvc=1,nwvc
      !   do iwind=1,nWsolval(iwvc)
      !     ! wdir(iwind,iwvc) = xdat(iwvc,1:iwind,jwidi)%xm
      !	    wdir(iwind,iwvc) = mod(wdir(iwind,iwvc)+900.,360.)
      !        end do
      !    end do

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
        

      END
C   - ---------------------------------------------------------------
