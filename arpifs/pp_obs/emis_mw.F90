SUBROUTINE EMIS_MW(ISENSOR,PANGL,PLS,PTS,PSN,PWS,PIC,PEM)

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
!     PLS - input model land/sea flag
!     PTS - input model skin temperature
!     PSN - input model snow cover
!     PWS - input model soil moisture
!     PIC - input model sea-ice cover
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
                   &   MSENSOR_SSMI,MSENSOR_CHANOFFL
USE YOMDIMO   , ONLY : NMXTCH

#include "tsmbkind.h"

IMPLICIT NONE
REAL_B    :: PANGL,PU10,PV10,ZWSP,PLS,PTS,PSN,PWS,PIC,PEM(NMXTCH) 
INTEGER_M :: ISENSOR,IOFF

PEM(:)=0.99_JPRB

!     *** VARIOUS CONDITIONS NOW FOLLOW FOR EMISSIVITY ESTIMATION ***
!     ===============================================================

!     1.0 Ice free open sea or mixed ice               
!     ==================================
IF(NINT(PLS) == 0 .AND. PIC <= 0.6_JPRB) THEN
!IF(NINT(PLS) == 0.AND.PTS >= 265.0_JPRB) THEN 
  PEM(:)=0.60_JPRB
  IOFF=MSENSOR_CHANOFFL(ISENSOR)

  IF (ISENSOR == MSENSOR_MSU) THEN
    PEM (IOFF+1:IOFF+ 4) = -1.0_JPRB   ! activate FASTEM o/ ocean

  ELSEIF(ISENSOR == MSENSOR_AMSUA) THEN
    PEM (IOFF+1:IOFF+15) = -1.0_JPRB   ! activate FASTEM o/ ocean

  ELSEIF(ISENSOR == MSENSOR_AMSUB) THEN
    PEM (IOFF+1:IOFF+ 5) = -1.0_JPRB   ! activate FASTEM o/ ocean

  ELSEIF(ISENSOR == MSENSOR_SSMI) THEN
    PEM (IOFF+1:IOFF+ 7) = -1.0_JPRB   ! activate FASTEM o/ ocean

  ELSE
    write(0,*) 'EMIS_MW: INVALID SENSOR TYPE FOR MW EMISSIVITY: SENSOR=',ISENSOR
    CALL ABOR1('INVALID SENSOR TYPE FOR MW EMISSIVITY')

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
