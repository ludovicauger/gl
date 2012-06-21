 SUBROUTINE EMIS_MW_N(ISENSOR,PANGL,ZANGL,PU10,PV10,PLS,PTS,PSN,PWS,PIC, &
          & P23R,P31R,P50R,P89R ,ISUR_M , PEM)
 
!     PURPOSE.
!     -------
!     Routine called by TOVCLR to compute microwave surface emissivity 
!     for various surface conditions

!     INTERFACE.
!     ---------
!     call emis_mw()

!     ARGUMENTS
!     ---------
!     ISENSOR - input satellite sensor indicator
!     PANGL - input satellite nadir angle (deg)
!     ZANGL - input satellite zenith angle (deg)
!     PU10- input model 10m wind U component
!     PV10- input model 10m wind V component
!     PLS - input model land/sea flag
!     PTS - input model skin temperature
!     PSN - input model snow cover
!     PWS - input model soil moisture
!     PIC - input model ice fraction                  
!     P23R - measurement amsua ch 1
!     P31R - measurement amsua ch 2
!     P50R - measurement amsua ch 3
!     P89R - measurement amsua ch 4
!     ISUR_M- surface type              

!     PEM - output microwave surface emissivity        

!     EXTERNALS
!     ---------
!     * amsu_sfc  in tovscode                  

!     AUTHOR
!     ------
!     Tony McNally - March 1998
!     g kelly

!     MODIFICATIONS
!     -------------
!     * add ice/snow model


#include "tsmbkind.h"

USE YOMDIMO   , ONLY : NMXTCH
USE YOMTVRAD  , ONLY : MSENSOR_CHANOFFL,&
                     & MSENSOR_MSU,MSENSOR_AMSUA,MSENSOR_AMSUB

IMPLICIT NONE

REAL_B :: PANGL,ZANGL,RZANGL,SIN2,COS2,&
 &PU10,PV10,ZWSP,PLS,PTS,PSN,PWS,PEM(NMXTCH),PIC ,TB_ERR(4),ZLPW
INTEGER_M :: ISENSOR ,ID_SFC,ISUR_M,IOFF
REAL_B :: ZFREQ(4),ZE_RET(4) , Z_ICE, &
          & P23R,P31R,P50R,P89R 

!     LOCAL REAL SCALARS
REAL_B :: EH, EV, REF, COS1


!     0.0 Pre-convert angles to radians      
!     ---------------------------------
RZANGL = ZANGL*3.14_JPRB/180.00_JPRB
COS1=COS(PANGL*3.14_JPRB/180.00_JPRB)
COS2=COS(PANGL*3.14_JPRB/180.00_JPRB)**2
SIN2=SIN(PANGL*3.14_JPRB/180.00_JPRB)**2

!     0.1 Pre-compute surface wind speed     
!     ----------------------------------
ZWSP = SQRT( PU10*PU10 + PV10*PV10 )
ISUR_M=0
PEM(:)=0.99_JPRB

!     *** VARIOUS CONDITIONS NOW FOLLOW FOR EMISSIVITY ESTIMATION ***
!     ===============================================================

!     1.0 Ice free open sea or mixed ice               
!     ==================================
IOFF=MSENSOR_CHANOFFL(ISENSOR)

IF(NINT(PLS) == 0 .AND. PIC <= .6_JPRB) THEN
  PEM(:)=0.60_JPRB

  IF (ISENSOR == MSENSOR_MSU) THEN
!      polarization of msu-1 and msu-3     
    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,50.3_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,50.3_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+1) = EV*COS2 + EH*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,55.0_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,55.0_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+3) = EV*COS2 + EH*SIN2

!      polarization of msu-2 and msu-4
    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,53.7_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,53.7_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+2) = EH*COS2 + EV*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,58.0_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,58.0_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+4) = EH*COS2 + EV*SIN2

  ELSEIF(ISENSOR == MSENSOR_AMSUA) THEN

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,23.8_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,23.8_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+1) = EV*COS2 + EH*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,31.4_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,31.4_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+2) = EV*COS2 + EH*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,50.3_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,50.3_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+3) = EV*COS2 + EH*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,52.8_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,52.8_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+4) = EV*COS2 + EH*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,53.6_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,53.6_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+5) = EH*COS2 + EV*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,54.4_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,54.4_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+6) = EH*COS2 + EV*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,54.9_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,54.9_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+7) = EV*COS2 + EH*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,55.5_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,55.5_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+8) = EH*COS2 + EV*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,57.3_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,57.3_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+9:IOFF+14) = EH*COS2 + EV*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,89.0_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,89.0_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+15) = EV*COS2 + EH*SIN2

!  call AMSU_SFCX only for rain and cloud check 
 
    ZFREQ(1:4)=(/P23R,P31R,P50R,P89R/)

    CALL AMSU_SFCX (COS1  , NINT(PLS), PTS, ZFREQ , &
&                           ID_SFC, Z_ICE, ZLPW, ZE_RET, TB_ERR )       

    ISUR_M=ID_SFC

  ELSEIF(ISENSOR == MSENSOR_AMSUB) THEN !amsu-b

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,89.0_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,89.0_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+1) = EV*COS2 + EH*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,150.0_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,150.0_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+2) = EV*COS2 + EH*SIN2

    CALL REFL(ZWSP,RZANGL,'V',PTS,36.5_JPRB,183.3_JPRB*1E9_JPRB,REF,EV)
    CALL REFL(ZWSP,RZANGL,'H',PTS,36.5_JPRB,183.3_JPRB*1E9_JPRB,REF,EH)
    PEM(IOFF+3:IOFF+5) = EV*COS2 + EH*SIN2

  ELSE

    CALL ABOR1('NO SENSOR TYPE FOR MW EMISSIVITY')

  ENDIF

  RETURN

ENDIF
! amsua ice/snow/land

IF(ISENSOR == MSENSOR_AMSUA) THEN 
 
  ZFREQ(1:4)=(/P23R,P31R,P50R,P89R/)
  CALL AMSU_SFCX (COS1  , NINT(PLS), PTS, ZFREQ , &
&                           ID_SFC, Z_ICE, ZLPW, ZE_RET, TB_ERR )       

  IF( ZE_RET(1) > .99_JPRB ) ZE_RET(1) = 1.0_JPRB
  IF( ZE_RET(2) > .99_JPRB ) ZE_RET(2) = 1.0_JPRB
  IF( ZE_RET(3) > .99_JPRB ) ZE_RET(3) = 1.0_JPRB
  IF( ZE_RET(4) > .99_JPRB ) ZE_RET(4) = 1.0_JPRB
    PEM(IOFF+1)=ZE_RET(1)
    PEM(IOFF+2)=ZE_RET(2)
    PEM(IOFF+3:IOFF+14)=ZE_RET(3)
    PEM(IOFF+15)=ZE_RET(4)
    ISUR_M=ID_SFC
  RETURN   

ENDIF

!     2.0 Sea ice
!     ===========

!     2.1 Exposed sea ice
!     -------------------
IF(NINT(PLS) == 0 .AND. PIC > .6_JPRB) THEN

!simple regression based on amsa model for msu
  IF(ISENSOR == MSENSOR_MSU) THEN
    IF((PTS-P23R ) < 10._JPRB ) THEN
      PEM(:)=0.95_JPRB 
    ELSEIF((PTS-P23R ) > 40._JPRB ) THEN
      PEM(:)=0.7_JPRB 
    ELSE
      PEM(:)=1.1_JPRB -.01_JPRB*(PTS-P23R)
    ENDIF

    RETURN
  ENDIF
ENDIF


!     3.0 Land
!     ========

!     3.1 Exposed dry land
!     --------------------
IF(NINT(PLS) == 1.AND.PSN <= _ZERO_.AND.PWS <= 10.0_JPRB) THEN
!      PRINT*,'FOUND EXPOSED DRY LAND',PLS,PTS,PSN,PWS
  PEM(:)=0.92_JPRB
  RETURN
ENDIF

!     3.2 Exposed moist land or light snow cover
!     ------------------------------------------
IF(NINT(PLS) == 1.AND.PSN <= 20.0_JPRB.AND.PWS > 10.0_JPRB) THEN
!      PRINT*,'FOUND EXPOSED MOIST LAND',PLS,PTS,PSN,PWS
  PEM(:)=0.95_JPRB
  RETURN
ENDIF

!     3.3 Land with deep snow cover
!     -----------------------------
IF(NINT(PLS) == 1.AND.PSN > 20.0_JPRB.AND.PSN <= 80.0_JPRB) THEN
  IF(PTS <= 265.0_JPRB) THEN
!        PRINT*,'FOUND LAND WITH LIGHT SNOW COVER',PLS,PTS,PSN,PWS
    PEM(:)=0.83_JPRB
    RETURN
  ELSE
    PEM(:)=0.95_JPRB !revert to moist land value
    RETURN
  ENDIF
ENDIF

!     3.4 Land with very deep snow cover
!     ----------------------------------
IF(NINT(PLS) == 1.AND.PSN > 80.0_JPRB) THEN
  IF(PTS <= 265.0_JPRB) THEN
!       PRINT*,'FOUND LAND WITH DEEP SNOW COVER',PLS,PTS,PSN,PWS
    PEM(:)=0.80_JPRB
    RETURN
  ELSE
    PEM(:)=0.95_JPRB !revert to moist land value
    RETURN
  ENDIF
ENDIF


RETURN
END SUBROUTINE EMIS_MW_N
