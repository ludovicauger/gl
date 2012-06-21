      SUBROUTINE EMIS_IR(ISENSOR,PANGL,ZANGL,
     &                   PU10,PV10,PLS,PTS,PSN,PWS,PEM)

C     PURPOSE.
C     -------
C     Routine called by TOVCLR to compute IR surface emissivity 
C     for various surface conditions

C     INTERFACE.
C     ---------
C     call emis_ir(ISENSOR,PANGL,PLS,PTS,PSN,PWS,PEM)

C     ARGUMENTS
C     ---------
C     ISENSOR - input satellite sensor indicator
C     PANGL - input satellite nadir angle (deg)
C     ZANGL - input satellite zenith angle (deg)
C     PU10- input model 10m wind U component
C     PV10- input model 10m wind V component
C     PLS - input model land/sea flag
C     PTS - input model skin temperature
C     PSN - input model snow cover
C     PWS - input model soil moisture
C     PEM - output microwave surface emissivity        
 
C     EXTERNALS
C     ---------
C     * none * all routines self contained here

C     AUTHOR
C     ------
C     Tony McNally - March 1998

C     MODIFICATIONS
C     -------------
C     * none *
C
      REAL PANGL,ZANGL,ZANGLD,
     * PU10,PV10,ZWSP,PLS,PTS,PSN,PWS,PEM(47) 
      INTEGER ISENSOR
      INTEGER NCHAN,MCHAN(19)
      REAL EMISS(19)
      DATA NCHAN/19/
      DATA MCHAN/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19/
C
C     0.0 Pre-convert angles to radians      
C     ---------------------------------
      ZANGLD = ZANGL
C
C     0.1 Pre-compute surface wind speed     
C     ----------------------------------
      ZWSP = SQRT( PU10*PU10 + PV10*PV10 ) 
C
      PEM(:)=0.99
 
C     *** VARIOUS CONDITIONS NOW FOLLOW FOR EMISSIVITY ESTIMATION ***
C     ===============================================================
C
C     1.0 Ice free open sea or mixed ice               
C     ==================================
      IF(NINT(PLS).EQ.0.AND.PTS.GE.265.0) THEN

         IF (ISENSOR.EQ.0) THEN !hirs
   
          CALL Comp_Ir_Emiss(ZWSP,ZANGLD,NCHAN,MCHAN,EMISS)
          PEM(1:19)=EMISS(1:19)
    
         ELSE
    
          CALL ABOR1('NO SENSOR TYPE FOR IR EMISSIVITY')
   
         ENDIF
   
         RETURN
   
      ENDIF


C     2.0 Sea ice
C     ===========

C     2.1 Exposed sea ice
C     -------------------
      IF(NINT(PLS).EQ.0.AND.PTS.LT.265.0.AND.PSN.LE.0.0) THEN
C      PRINT*,'FOUND EXPOSED SEA ICE',PLS,PTS,PSN,PWS
       PEM(:)=1.00
       RETURN
      ENDIF

C     2.2 Sea ice with snow cover
C     ---------------------------
      IF(NINT(PLS).EQ.0.AND.PTS.LT.271.0.AND.PSN.GT.0.0) THEN
       PEM(:)=1.00
C      PRINT*,'FOUND SEA ICE WITH SNOW COVER',PLS,PTS,PSN,PWS
       RETURN
      ENDIF


C     3.0 Land
C     ========

C     3.1 Exposed dry land
C     --------------------
      IF(NINT(PLS).EQ.1.AND.PSN.LE.0.0.AND.PWS.LE.10.0) THEN
C      PRINT*,'FOUND EXPOSED DRY LAND',PLS,PTS,PSN,PWS
       PEM(:)=0.93
       RETURN
      ENDIF

C     3.2 Exposed moist land or light snow cover
C     ------------------------------------------
      IF(NINT(PLS).EQ.1.AND.PSN.LE.20.0.AND.PWS.GT.10.0) THEN
C      PRINT*,'FOUND EXPOSED MOIST LAND',PLS,PTS,PSN,PWS
       PEM(:)=1.00
       RETURN
      ENDIF

C     3.3 Land with deep snow cover
C     -----------------------------
      IF(NINT(PLS).EQ.1.AND.PSN.GT.20.0.AND.PSN.LE.80.0) THEN 
       IF(PTS.LE.265.0) THEN
C       PRINT*,'FOUND LAND WITH LIGHT SNOW COVER',PLS,PTS,PSN,PWS
        PEM(:)=1.00
        RETURN
       ELSE
        PEM(:)=1.00 !revert to moist land value 
        RETURN
       ENDIF
      ENDIF

C     3.4 Land with very deep snow cover
C     ----------------------------------
      IF(NINT(PLS).EQ.1.AND.PSN.GT.80.0) THEN
       IF(PTS.LE.265.0) THEN
C       PRINT*,'FOUND LAND WITH DEEP SNOW COVER',PLS,PTS,PSN,PWS
        PEM(:)=1.00
        RETURN
       ELSE
        PEM(:)=1.00 !revert to moist land value 
        RETURN
       ENDIF
      ENDIF


      RETURN
      END
