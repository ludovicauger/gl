 SUBROUTINE EMIS_MW_N(ISENSOR,PANGL,PLS,PTS,PSN,PWS,PIC, &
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

USE YOMLUN    , ONLY : NULOUT
USE YOMDIMO   , ONLY : NMXTCH
USE YOMTVRAD  , ONLY : MSENSOR_CHANOFFL,&
                     & MSENSOR_MSU,MSENSOR_AMSUA,MSENSOR_AMSUB,MSENSOR_SSMI

IMPLICIT NONE

REAL_B :: PANGL,PLS,PTS,PSN,PWS,PEM(NMXTCH),PIC ,TB_ERR(4),ZLPW,ESEA,ELND
REAL_B :: ZFREQ(4),ZE_RET(4), Z_ICE, P23R, P31R, P50R, P89R, COS1
INTEGER_M :: ISENSOR ,ID_SFC,ISUR_M,IOFF

ZFREQ(1:4)=(/P23R,P31R,P50R,P89R/)
COS1=COS(PANGL*3.14_JPRB/180.00_JPRB)

ISUR_M = 0
PEM(:) = 0.99_JPRB
ESEA   = 0.6_JPRB
ELND   = 0.95_JPRB

!     *** VARIOUS CONDITIONS NOW FOLLOW FOR EMISSIVITY ESTIMATION ***
!     ===============================================================

!     1.0 Ice free open sea or mixed ice               
!     ==================================
IOFF=MSENSOR_CHANOFFL(ISENSOR)

IF(PLS < 0.01_JPRB .AND. PIC < 0.01_JPRB) THEN
  PEM(:)=ESEA

  IF    (ISENSOR == MSENSOR_MSU  ) THEN
    PEM (IOFF+1:IOFF+ 4) = 2.0_JPRB
    
  ELSEIF(ISENSOR == MSENSOR_AMSUA) THEN
    CALL AMSU_SFC (COS1, NINT(PLS), PTS, ZFREQ, ID_SFC, Z_ICE, ZLPW, ZE_RET, TB_ERR)       
    ISUR_M=ID_SFC

    PEM (IOFF+1:IOFF+15) = 2.0_JPRB
    
  ELSEIF(ISENSOR == MSENSOR_AMSUB) THEN !amsu-b
    PEM (IOFF+1:IOFF+ 5) = 2.0_JPRB  
      
  ELSEIF(ISENSOR == MSENSOR_SSMI) THEN
    PEM (IOFF+1:IOFF+ 7) = 2.0_JPRB   
     
  ELSE
    CALL ABOR1('NO SENSOR TYPE FOR MW EMISSIVITY')

  ENDIF

  RETURN
ENDIF

! amsua ice/snow/land

IF(ISENSOR == MSENSOR_AMSUA) THEN 
 
    ZFREQ(1:4)=(/P23R,P31R,P50R,P89R/)
    
    CALL AMSU_SFC (COS1, NINT(PLS), PTS, ZFREQ, ID_SFC, Z_ICE, ZLPW, ZE_RET, TB_ERR)       

    PEM(IOFF+1)=ZE_RET(1)
    PEM(IOFF+2)=ZE_RET(2)
    PEM(IOFF+3:IOFF+14)=ZE_RET(3)
    PEM(IOFF+15)=ZE_RET(4)
    ISUR_M=ID_SFC

    IF (PLS >= 0.01_JPRB .AND. PLS <= 0.5_JPRB) ISUR_M = 12
    
    RETURN   
ENDIF

!     2.0 Sea ice
!     ===========

!     2.1 Exposed sea ice
!     -------------------
IF(PIC >= 0.01_JPRB) THEN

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
IF(PLS >= 0.01_JPRB .AND. PIC < 0.01_JPRB) THEN
   IF(PSN <= _ZERO_ .AND. PWS <= 10.0_JPRB) THEN
!          PRINT*,'FOUND EXPOSED DRY LAND',PLS,PTS,PSN,PWS
      PEM(:)=0.92_JPRB * PLS + (1.0 - PLS) * ESEA
      RETURN
   ENDIF

!     3.2 Exposed moist land or light snow cover
!     ------------------------------------------
   IF(PSN <= 20.0_JPRB .AND. PWS > 10.0_JPRB) THEN
!          PRINT*,'FOUND EXPOSED MOIST LAND',PLS,PTS,PSN,PWS
      PEM(:)=0.95_JPRB * PLS + (1.0 - PLS) * ESEA
      RETURN
   ENDIF

!     3.3 Land with deep snow cover
!     -----------------------------
   IF(PSN > 20.0_JPRB .AND. PSN <= 80.0_JPRB) THEN
      IF(PTS <= 265.0_JPRB) THEN
!            PRINT*,'FOUND LAND WITH LIGHT SNOW COVER',PLS,PTS,PSN,PWS
        PEM(:)=0.83_JPRB * PLS + (1.0 - PLS) * ESEA
        RETURN
      ELSE
        PEM(:)=0.95_JPRB * PLS + (1.0 - PLS) * ESEA   !revert to moist land value
        RETURN
      ENDIF
   ENDIF

!     3.4 Land with very deep snow cover
!     ----------------------------------
   IF(PSN > 80.0_JPRB) THEN
      IF(PTS <= 265.0_JPRB) THEN
!           PRINT*,'FOUND LAND WITH DEEP SNOW COVER',PLS,PTS,PSN,PWS
        PEM(:)=0.80_JPRB * PLS + (1.0 - PLS) * ESEA
        RETURN
      ELSE
        PEM(:)=0.95_JPRB * PLS + (1.0 - PLS) * ESEA   !revert to moist land value
        RETURN
      ENDIF
   ENDIF
ENDIF


RETURN
END SUBROUTINE EMIS_MW_N
