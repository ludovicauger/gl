      SUBROUTINE EMIS_MW(ISENSOR,PANGL,ZANGL,
     &                   PU10,PV10,PLS,PTS,PSN,PWS,PEM)

C     PURPOSE.
C     -------
C     Routine called by TOVCLR to compute microwave surface emissivity 
C     for various surface conditions

C     INTERFACE.
C     ---------
C     call emis_mw(ISENSOR,PANGL,PLS,PTS,PSN,PWS,PEM)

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
      REAL PANGL,ZANGL,RZANGL,SIN2,COS2,
     * PU10,PV10,ZWSP,PLS,PTS,PSN,PWS,PEM(47) 
      INTEGER ISENSOR
C
C     0.0 Pre-convert angles to radians      
C     ---------------------------------
      RZANGL = ZANGL*3.14/180.00
      COS2=COS(PANGL*3.14/180.00)**2
      SIN2=SIN(PANGL*3.14/180.00)**2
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
      PEM(:)=0.60

      IF (ISENSOR.EQ.1) THEN !msu
C      polarization of msu-1 and msu-3     
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,50.3*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,50.3*1E9,REF,EH)
       PEM(21) = EV*COS2 + EH*SIN2 

       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,55.0*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,55.0*1E9,REF,EH)
       PEM(23) = EV*COS2 + EH*SIN2   
 
C      polarization of msu-2 and msu-4
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,53.7*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,53.7*1E9,REF,EH)
       PEM(22) = EH*COS2 + EV*SIN2    

       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,58.0*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,58.0*1E9,REF,EH)
       PEM(24) = EH*COS2 + EV*SIN2   

      ELSE IF(ISENSOR.EQ.3) THEN !amsu-a

       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,23.8*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,23.8*1E9,REF,EH)
       PEM(28) = EV*COS2 + EH*SIN2

       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,31.4*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,31.4*1E9,REF,EH)
       PEM(29) = EV*COS2 + EH*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,50.3*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,50.3*1E9,REF,EH)
       PEM(30) = EV*COS2 + EH*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,52.8*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,52.8*1E9,REF,EH)
       PEM(31) = EV*COS2 + EH*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,53.6*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,53.6*1E9,REF,EH)
       PEM(32) = EH*COS2 + EV*SIN2

       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,54.4*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,54.4*1E9,REF,EH)
       PEM(33) = EH*COS2 + EV*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,54.9*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,54.9*1E9,REF,EH)
       PEM(34) = EV*COS2 + EH*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,55.5*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,55.5*1E9,REF,EH)
       PEM(35) = EH*COS2 + EV*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,57.3*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,57.3*1E9,REF,EH)
       PEM(36:41) = EH*COS2 + EV*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,89.0*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,89.0*1E9,REF,EH)
       PEM(42) = EV*COS2 + EH*SIN2
 
      ELSE IF(ISENSOR.EQ.4) THEN !amsu-b
      
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,89.0*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,89.0*1E9,REF,EH)
       PEM(43) = EV*COS2 + EH*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,150.0*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,150.0*1E9,REF,EH)
       PEM(44) = EV*COS2 + EH*SIN2
 
       CALL REFL(ZWSP,RZANGL,'V',PTS,36.5,183.3*1E9,REF,EV)
       CALL REFL(ZWSP,RZANGL,'H',PTS,36.5,183.3*1E9,REF,EH)
       PEM(45:47) = EV*COS2 + EH*SIN2
 
      ELSE
 
       CALL ABOR1('NO SENSOR TYPE FOR MW EMISSIVITY')

      ENDIF

      RETURN

      ENDIF


C     2.0 Sea ice
C     ===========

C     2.1 Exposed sea ice
C     -------------------
      IF(NINT(PLS).EQ.0.AND.PTS.LT.273.0) THEN
C      PRINT*,'FOUND EXPOSED SEA ICE',PLS,PTS,PSN,PWS
       PEM(:)=0.97
       RETURN
      ENDIF

C     2.2 Sea ice with snow cover
C     ---------------------------
      IF(NINT(PLS).EQ.0.AND.PTS.LT.271.0.AND.PSN.GT.0.0) THEN
       PEM(:)=0.90
C      PRINT*,'FOUND SEA ICE WITH SNOW COVER',PLS,PTS,PSN,PWS
       RETURN
      ENDIF


C     3.0 Land
C     ========

C     3.1 Exposed dry land
C     --------------------
      IF(NINT(PLS).EQ.1.AND.PSN.LE.0.0.AND.PWS.LE.10.0) THEN
C      PRINT*,'FOUND EXPOSED DRY LAND',PLS,PTS,PSN,PWS
       PEM(:)=0.92
       RETURN
      ENDIF

C     3.2 Exposed moist land or light snow cover
C     ------------------------------------------
      IF(NINT(PLS).EQ.1.AND.PSN.LE.20.0.AND.PWS.GT.10.0) THEN
C      PRINT*,'FOUND EXPOSED MOIST LAND',PLS,PTS,PSN,PWS
       PEM(:)=0.95
       RETURN
      ENDIF

C     3.3 Land with deep snow cover
C     -----------------------------
      IF(NINT(PLS).EQ.1.AND.PSN.GT.20.0.AND.PSN.LE.80.0) THEN 
       IF(PTS.LE.265.0) THEN
C        PRINT*,'FOUND LAND WITH LIGHT SNOW COVER',PLS,PTS,PSN,PWS
         PEM(:)=0.83
         RETURN
       ELSE
         PEM(:)=0.95 !revert to moist land value 
         RETURN
       ENDIF
      ENDIF

C     3.4 Land with very deep snow cover
C     ----------------------------------
      IF(NINT(PLS).EQ.1.AND.PSN.GT.80.0) THEN
       IF(PTS.LE.265.0) THEN
C       PRINT*,'FOUND LAND WITH DEEP SNOW COVER',PLS,PTS,PSN,PWS
        PEM(:)=0.80
        RETURN
       ELSE
        PEM(:)=0.95 !revert to moist land value 
        RETURN
       ENDIF
      ENDIF


      RETURN
      END
