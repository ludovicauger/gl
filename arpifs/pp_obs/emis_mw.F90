SUBROUTINE EMIS_MW(ISENSOR,PANGL,ZANGL,PU10,PV10,PLS,PTS,PSN,PWS,PEM)

!     PURPOSE.
!     -------
!     Routine called by TOVCLR to compute microwave surface emissivity 
!     for various surface conditions

!     INTERFACE.
!     ---------
!     call emis_mw(ISENSOR,PANGL,PLS,PTS,PSN,PWS,PEM)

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
!     PEM - output microwave surface emissivity        

!     EXTERNALS
!     ---------
!     * none * all routines self contained here

!     AUTHOR
!     ------
!     Tony McNally - March 1998

!     MODIFICATIONS
!     -------------
!     * none *

USE YOMTVRAD  , ONLY : MSENSOR_MSU,MSENSOR_AMSUA,MSENSOR_AMSUB,&
                   &   MSENSOR_CHANOFFL
USE YOMDIMO   , ONLY : NMXTCH

#include "tsmbkind.h"

IMPLICIT NONE
REAL_B :: PANGL,ZANGL,RZANGL,SIN2,COS2,&
 &PU10,PV10,ZWSP,PLS,PTS,PSN,PWS,PEM(NMXTCH) 
INTEGER_M :: ISENSOR,IOFF

!     LOCAL REAL SCALARS
REAL_B :: EH, EV, REF


!     0.0 Pre-convert angles to radians      
!     ---------------------------------
RZANGL = ZANGL*3.14_JPRB/180.00_JPRB
COS2=COS(PANGL*3.14_JPRB/180.00_JPRB)**2
SIN2=SIN(PANGL*3.14_JPRB/180.00_JPRB)**2

!     0.1 Pre-compute surface wind speed     
!     ----------------------------------
ZWSP = SQRT( PU10*PU10 + PV10*PV10 )

PEM(:)=0.99_JPRB

!     *** VARIOUS CONDITIONS NOW FOLLOW FOR EMISSIVITY ESTIMATION ***
!     ===============================================================

!     1.0 Ice free open sea or mixed ice               
!     ==================================
IF(NINT(PLS) == 0.AND.PTS >= 265.0_JPRB) THEN
  PEM(:)=0.60_JPRB
  IOFF=MSENSOR_CHANOFFL(ISENSOR)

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

  ELSEIF(ISENSOR == MSENSOR_AMSUB) THEN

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


!     2.0 Sea ice
!     ===========

!     2.1 Exposed sea ice
!     -------------------
IF(NINT(PLS) == 0.AND.PTS < 273.0_JPRB) THEN
!      PRINT*,'FOUND EXPOSED SEA ICE',PLS,PTS,PSN,PWS
  PEM(:)=0.97_JPRB
  RETURN
ENDIF

!     2.2 Sea ice with snow cover
!     ---------------------------
IF(NINT(PLS) == 0.AND.PTS < 271.0_JPRB.AND.PSN > _ZERO_) THEN
  PEM(:)=0.90_JPRB
!      PRINT*,'FOUND SEA ICE WITH SNOW COVER',PLS,PTS,PSN,PWS
  RETURN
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
END SUBROUTINE EMIS_MW
