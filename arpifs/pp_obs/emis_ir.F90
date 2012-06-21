SUBROUTINE EMIS_IR(ISENSOR,PANGL,ZANGL,PU10,PV10,PLS,PTS,PSN,PWS,PEM)

!     PURPOSE.
!     -------
!     Routine called by TOVCLR to compute IR surface emissivity 
!     for various surface conditions

!     INTERFACE.
!     ---------
!     call emis_ir(ISENSOR,PANGL,PLS,PTS,PSN,PWS,PEM)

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


#include "tsmbkind.h"

USE PARCMA    , ONLY : JPSMETSND

IMPLICIT NONE
REAL_B :: PANGL,ZANGL,ZANGLD,PU10,PV10,ZWSP,PLS,PTS,PSN,PWS,PEM(47)
INTEGER_M :: ISENSOR
INTEGER_M :: NCHAN,MCHAN(19)
REAL_B :: EMISS(19)
DATA NCHAN/19/
DATA MCHAN/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19/

!     0.0 Pre-convert angles to radians      
!     ---------------------------------
ZANGLD = ZANGL

!     0.1 Pre-compute surface wind speed     
!     ----------------------------------
ZWSP = SQRT( PU10*PU10 + PV10*PV10 )

PEM(:)=0.99_JPRB

!     *** VARIOUS CONDITIONS NOW FOLLOW FOR EMISSIVITY ESTIMATION ***
!     ===============================================================

!     1.0 Ice free open sea or mixed ice               
!     ==================================
IF(NINT(PLS) == 0.AND.PTS >= 265.0_JPRB) THEN

  IF (ISENSOR == 0) THEN !hirs

    CALL Comp_Ir_Emiss(ZWSP,ZANGLD,NCHAN,MCHAN,EMISS)
    PEM(1:19)=EMISS(1:19)

  ELSEIF (ISENSOR == JPSMETSND) THEN ! Meteosat Sounder

    PEM(1:2)=1.00_JPRB

  ELSE

    CALL ABOR1('NO SENSOR TYPE FOR IR EMISSIVITY')

  ENDIF

  RETURN

ENDIF


!     2.0 Sea ice
!     ===========

!     2.1 Exposed sea ice
!     -------------------
IF(NINT(PLS) == 0.AND.PTS < 265.0_JPRB.AND.PSN <= _ZERO_) THEN
!      PRINT*,'FOUND EXPOSED SEA ICE',PLS,PTS,PSN,PWS
  PEM(:)=1.00_JPRB
  RETURN
ENDIF

!     2.2 Sea ice with snow cover
!     ---------------------------
IF(NINT(PLS) == 0.AND.PTS < 271.0_JPRB.AND.PSN > _ZERO_) THEN
  PEM(:)=1.00_JPRB
!      PRINT*,'FOUND SEA ICE WITH SNOW COVER',PLS,PTS,PSN,PWS
  RETURN
ENDIF


!     3.0 Land
!     ========

!     3.1 Exposed dry land
!     --------------------
IF(NINT(PLS) == 1.AND.PSN <= _ZERO_.AND.PWS <= 10.0_JPRB) THEN
!      PRINT*,'FOUND EXPOSED DRY LAND',PLS,PTS,PSN,PWS
  PEM(:)=0.93_JPRB
  RETURN
ENDIF

!     3.2 Exposed moist land or light snow cover
!     ------------------------------------------
IF(NINT(PLS) == 1.AND.PSN <= 20.0_JPRB.AND.PWS > 10.0_JPRB) THEN
!      PRINT*,'FOUND EXPOSED MOIST LAND',PLS,PTS,PSN,PWS
  PEM(:)=1.00_JPRB
  RETURN
ENDIF

!     3.3 Land with deep snow cover
!     -----------------------------
IF(NINT(PLS) == 1.AND.PSN > 20.0_JPRB.AND.PSN <= 80.0_JPRB) THEN
  IF(PTS <= 265.0_JPRB) THEN
!       PRINT*,'FOUND LAND WITH LIGHT SNOW COVER',PLS,PTS,PSN,PWS
    PEM(:)=1.00_JPRB
    RETURN
  ELSE
    PEM(:)=1.00_JPRB !revert to moist land value
    RETURN
  ENDIF
ENDIF

!     3.4 Land with very deep snow cover
!     ----------------------------------
IF(NINT(PLS) == 1.AND.PSN > 80.0_JPRB) THEN
  IF(PTS <= 265.0_JPRB) THEN
!       PRINT*,'FOUND LAND WITH DEEP SNOW COVER',PLS,PTS,PSN,PWS
    PEM(:)=1.00_JPRB
    RETURN
  ELSE
    PEM(:)=1.00_JPRB !revert to moist land value
    RETURN
  ENDIF
ENDIF


RETURN
END SUBROUTINE EMIS_IR
