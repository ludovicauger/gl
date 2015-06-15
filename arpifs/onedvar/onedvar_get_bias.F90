SUBROUTINE ONEDVAR_GET_BIAS (KSAT, KFOV, KNCHANNELS, PRED_BIAS, PTB_BIAS) 
      
! TB bias-correction for
! 1D-Var in clouds/precipitation for SSM/I radiances 

! P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

! 1. Polynominal fit with TCWV, SWS, RWP as predictors

! ONEDVAR_GET_BIAS is called from ONEDVAR_SCREEN

! Modifications: 
!   More predictors/separate satellite ID's; P. Bauer, April 2006
!   Slight changes to accomodate generalization to multiple sensors; C. O'Dell, 17 Oct 2006

USE PARKIND1     , ONLY: JPIM, JPRB     
USE YOMHOOK      , ONLY: LHOOK,   DR_HOOK
USE YOMLUN       , ONLY: NULERR

USE PARONEDVAR, ONLY: NPRED_BIAS
USE YOMONEDVAR, ONLY: ONEDVAR_ID, N_SATSENS

IMPLICIT NONE 

INTEGER (KIND=JPIM), INTENT(IN) :: KSAT  ! satellite index number (1,2, etc)
INTEGER (KIND=JPIM), INTENT(IN) :: KFOV  ! sat field of view (not currently used) 
INTEGER (KIND=JPIM), INTENT(IN) :: KNCHANNELS ! number of channels for this satellite

! predictor values like IWV, wind speed, etc:
REAL (KIND=JPRB), INTENT(IN), DIMENSION(NPRED_BIAS) :: PRED_BIAS  

! bias for each channel:
REAL (KIND=JPRB), INTENT (OUT), DIMENSION (KNCHANNELS) :: PTB_BIAS   

INTEGER (KIND=JPIM) :: I_CHAN, IPRED_BIAS
REAL    (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_GET_BIAS',0,ZHOOK_HANDLE)

IF (KSAT < 1 .OR. KSAT > N_SATSENS) THEN 
  WRITE (NULERR,*) '1D-Var Satellite ID incorrect: ', KSAT
  PTB_BIAS (1:KNCHANNELS) = 0.0_JPRB
  IF (LHOOK) CALL DR_HOOK ('ONEDVAR_GET_BIAS',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! predictor dependent term      
DO I_CHAN = 1, KNCHANNELS

  PTB_BIAS (I_CHAN) = ONEDVAR_ID(KSAT) % ROBS_BIAS (I_CHAN,0)

  DO IPRED_BIAS = 1, NPRED_BIAS
    PTB_BIAS (I_CHAN) = PTB_BIAS (I_CHAN) + &
     & ONEDVAR_ID(KSAT) % ROBS_BIAS(I_CHAN,IPRED_BIAS) * PRED_BIAS (IPRED_BIAS)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_GET_BIAS',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_GET_BIAS
