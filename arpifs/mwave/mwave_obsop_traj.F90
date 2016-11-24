SUBROUTINE MWAVE_OBSOP_TRAJ (KOBS, KLEV, KMAXCHANNELS, &  ! in    : dimensions       
                      & yd_mwave_rad )

!     4D-Var in clouds/precipitation for microwave radiances 

!     Observation operator tasks for trajectories only, performed 
!     when bias correction and simulated observation are available

!     Modifications: 
!     12-Aug-2010    Alan Geer  First version (moved from mwave_obsop)  
!     20-Apr-2011    Alan Geer  AMSU-A new error model
!     21-Dec-2012    Alan Geer  Remove "excess-snow" check for high frequencies
!     09-Aug-2013    Alan Geer  MHS; sea-ice
!     02-Jun-2014    Niels Bormann  ATMS all-sky
!     11-Nov-2014    H. Lawrence add mwhs-2
!     16-Dec-2014    A. Geer    More generic treatment of cloud-proxy computation
!     21-Dec-2015    A. Geer    Simpler diagnostic of "hydrometeor affected" obs
!     13-Jan-2015    Alan Geer  "Clear-sky in all-sky" option
!     07-Sep-2016    P. Weston  Add new scatter index for AMSU-A all sky over land

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMMWAVE, ONLY: MWAVE_RAD_TYPE, MWAVE_ID, MWAVE_SERIOUS, MWAVE_ERROR_MODEL,              &
                  & CLDBIT_CLOUD, CLDBIT_RAIN, CLDBIT_HYDRO,                                 &
                  & MWAVE_CHAN_IMAGER, MWAVE_COLD_SECTOR, MWAVE_NEW_COLD_SECTOR, MWAVE_LAND, &
                  & MWAVE_EXCESS_SI, RLIMIT_SI, MWAVE_OBS_SEA_ICE, MWAVE_IFS_SEA_ICE, MWAVE_SEA_ICE_ASSIM, &
                  & MWAVE_SNOW_ASSIM, MWAVE_CLOUD_SCREENING, CPROX_TYPE_P37, CPROX_TYPE_LWP, CPROX_TYPE_SI
USE PARMWAVE, ONLY: NMWAVE_P, IMWAVE_P_OBS, IMWAVE_P_SIM, & 
                  & IMWAVE_TCWV, IMWAVE_TCLW, IMWAVE_TCIW, IMWAVE_SWP, IMWAVE_THETA700, IMWAVE_THETASFC  
USE YOMCT0  , ONLY: LSCREEN
USE YOMANCS,  ONLY: RMDI

IMPLICIT NONE
          
!* Common variables
INTEGER (KIND=JPIM), INTENT    (IN)    :: KOBS, KLEV, KMAXCHANNELS
TYPE (MWAVE_RAD_TYPE) , INTENT (INOUT) :: YD_MWAVE_RAD     (:)

!* OTHER
INTEGER (KIND=JPIM) :: I, INCHAN, ICH, JSAT, I22V, I37V, I37H, I91V, I91H, &
                     & I150H, I183PM11

REAL    (KIND=JPRB), DIMENSION (KMAXCHANNELS)      :: ZSAFE_BIAS
REAL    (KIND=JPRB) :: ZD37_CLR
REAL    (KIND=JPRB) :: ZMCPROX

REAL(KIND=JPRB) :: ZLWP
LOGICAL         :: LLCLOUD, LL37_OBS, LLWP_OBS, LL37_FG, LLWP_FG 
INTEGER (KIND=JPIM) :: ITBCLOUD 
REAL    (KIND=JPRB) :: ZTOTAL_CLOUD, ZCLOUD_WATER_FRACTION
REAL    (KIND=JPRB) :: ZSI_CLEAR
REAL    (KIND=JPRB) :: ZCPROX_GENERIC_CLEAR

LOGICAL :: LLPROCESS

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
REAL(KIND=JPRB), EXTERNAL :: MWAVE_LWP
LOGICAL,         EXTERNAL :: MWAVE_CLOUD

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP_TRAJ',0,ZHOOK_HANDLE)

!* Loop over all data
DO I = 1, KOBS

  JSAT   = YD_MWAVE_RAD (I) % ISAT
  INCHAN = MWAVE_ID (JSAT) % NCHANNELS 

  ! Setup channel indices for clarity
  I22V     = MWAVE_ID(JSAT) % I22V
  I37V     = MWAVE_ID(JSAT) % I37V
  I37H     = MWAVE_ID(JSAT) % I37H
  I91V     = MWAVE_ID(JSAT) % I91V
  I91H     = MWAVE_ID(JSAT) % I91H
  I150H    = MWAVE_ID(JSAT) % I150H
  I183PM11 = MWAVE_ID(JSAT) % I183PM11

  !* Process any profile with at least one channel with no serious errors
  LLPROCESS = .FALSE.
  DO ICH = 1, INCHAN
    IF ( .NOT. MWAVE_SERIOUS(YD_MWAVE_RAD (I) % SCREEN(ICH)) ) THEN 
      LLPROCESS = .TRUE.
      EXIT
    ENDIF
  ENDDO

  IF (LLPROCESS) THEN 

    ! Make bias safe for use in following computations (remove RMDIs)
    ZSAFE_BIAS(1:INCHAN) = YD_MWAVE_RAD (I) % BIAS (1:INCHAN)
    WHERE ( ZSAFE_BIAS(1:INCHAN) == RMDI ) ZSAFE_BIAS(1:INCHAN) = 0.0_JPRB
 
    IF ( .NOT. BTEST(YD_MWAVE_RAD (I) % SCREEN(1), MWAVE_LAND) )  THEN  

      ! Ocean, sea-ice

      ITBCLOUD = 0
      IF ( MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_P37 .OR.  &
         & MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_LWP ) THEN

        ! Perform simple cloud and rain tests on the brightness temperatures
        LLCLOUD = MWAVE_CLOUD(INCHAN, YD_MWAVE_RAD (I) % OBS (1:INCHAN), &
          & YD_MWAVE_RAD (I) % ZENITH (I37V), MWAVE_ID(JSAT) % SENSID, ZLWP, LL37_OBS, LLWP_OBS, .TRUE.) 
        LLCLOUD = MWAVE_CLOUD(INCHAN, YD_MWAVE_RAD (I) % FW  (1:INCHAN) + ZSAFE_BIAS(1:INCHAN), &
          & YD_MWAVE_RAD (I) % ZENITH (I37V), MWAVE_ID(JSAT) % SENSID, ZLWP, LL37_FG,  LLWP_FG,  .TRUE.) 

        ! Pack a bitfield with the test results (see yommwave.F90)
        IF(LLWP_OBS) ITBCLOUD = IBSET(ITBCLOUD,CLDBIT_CLOUD) 
        IF(LLWP_FG ) ITBCLOUD = IBSET(ITBCLOUD,CLDBIT_CLOUD + 1) 
        IF(LL37_OBS) ITBCLOUD = IBSET(ITBCLOUD,CLDBIT_RAIN) 
        IF(LL37_FG ) ITBCLOUD = IBSET(ITBCLOUD,CLDBIT_RAIN + 1) 

      ENDIF
      YD_MWAVE_RAD (I) % TBCLOUD = ITBCLOUD

      ! Derive cloud proxies from TB 
      IF( ANY(BTEST(YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_OBS_SEA_ICE)) .OR. &
        & ANY(BTEST(YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_IFS_SEA_ICE)) .OR. &
        & ANY(BTEST(YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_SEA_ICE_ASSIM)) ) THEN

        ! Sea ice: cloud retrievals and scatter indexes don't make sense. 
        ! We'll use a constant error as if clear-sky - AJGDB
        YD_MWAVE_RAD (I) % CPROX(IMWAVE_P_OBS) = 0.0_JPRB
        YD_MWAVE_RAD (I) % CPROX(IMWAVE_P_SIM) = 0.0_JPRB

      ELSE

        IF( MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_LWP ) THEN 

          ! --- Microwave sounders, e.g. AMSU-A  ---
          ! Use LWP "retrieval" as cloud indicator. 

          IF(LSCREEN) THEN          
            YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) = MWAVE_LWP(INCHAN, &
              & YD_MWAVE_RAD(I) % OBS (1:INCHAN), &
              & YD_MWAVE_RAD(I) % ZENITH (I37V), MWAVE_ID(JSAT) % SENSID, .TRUE., .TRUE. )
            IF(YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) == RMDI) & ! treat failed LWP as cloudy
              & YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) = 10.0_JPRB
          ENDIF

          YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) = MWAVE_LWP(INCHAN, &
            & YD_MWAVE_RAD(I) % FW (1:INCHAN) + ZSAFE_BIAS(1:INCHAN), &
            & YD_MWAVE_RAD(I) % ZENITH (I37V), MWAVE_ID(JSAT) % SENSID, .TRUE., .TRUE. )
          IF(YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) == RMDI) & ! treat failed LWP as cloudy
            & YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) = 10.0_JPRB

        ELSEIF( MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_SI ) THEN 

          IF( (I91H /= -1) .AND. (I150H /= -1) ) THEN

            ! --- MHS, MWHS-2, ATMS etc.: use 91 - 157 GHz difference (SI) but remove the 
            ! simulated clear sky part => "Ocean SI" --- This removes a strong component due to 
            ! water vapour over ocean, which gives unwanted x-scan dependence 

            ZSI_CLEAR = (YD_MWAVE_RAD (I) % CLR (I91H)  + ZSAFE_BIAS(I91H)) &
                    & - (YD_MWAVE_RAD (I) % CLR (I150H) + ZSAFE_BIAS(I150H))

            YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) = &
              &   (YD_MWAVE_RAD (I) % FW (I91H)  + ZSAFE_BIAS(I91H)) &
              & - (YD_MWAVE_RAD (I) % FW (I150H) + ZSAFE_BIAS(I150H)) &
              & - ZSI_CLEAR

            IF (LSCREEN) THEN
              YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) = &
              & YD_MWAVE_RAD (I) % OBS (I91H) - YD_MWAVE_RAD (I) % OBS (I150H) - ZSI_CLEAR
            ENDIF

          ELSEIF( I183PM11 /= -1) THEN

            ! SAPHIR

            YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) = &
              & YD_MWAVE_RAD (I) % CLR (I183PM11) - YD_MWAVE_RAD (I) % FW (I183PM11)

            IF (LSCREEN) YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) = &
              & YD_MWAVE_RAD (I) % CLR (I183PM11) - (YD_MWAVE_RAD (I) % OBS (I183PM11) - ZSAFE_BIAS(I183PM11))

          ELSE
            CALL ABOR1('Channel indices not set up for symmetric SI predictor') 
          ENDIF

        ELSEIF( MWAVE_ID(JSAT) % CPROX_TYPE_OCEAN == CPROX_TYPE_P37 ) THEN 

          ! --- Microwave imagers ---
          ! Calculate normalised polarisation differences (e.g. Petty 1994, Meteor. Atm. Phy.)
          ! Bias correction is to the model in this instance, in case of erroneous offsets 
          ! between channels, but anyway a 2K bias doesn't matter in up to 80K signal.
          ZD37_CLR = YD_MWAVE_RAD (I) % CLR (I37V) - YD_MWAVE_RAD (I) % CLR (I37H)
          IF ( ZD37_CLR > 0.0_JPRB) THEN

            IF(LSCREEN) THEN
              ! First trajectory - can calculate only here when all obs channels available
              YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) = 1.0_JPRB - ( 1.0_JPRB / ZD37_CLR ) * &
                &  ( YD_MWAVE_RAD (I) % OBS (I37V) - YD_MWAVE_RAD (I) % OBS (I37H) )
                
                ! AJGDB for the future - it would be much better to bias correct first, so as to 
                ! be consistent with modelled P37. For example, AMSR-E has big v/h biases.  
                !&   yd_mwave_rad (i) % obs  (i37v) - zsafe_bias (i37v)  &
                !& - yd_mwave_rad (i) % obs  (i37h) + zsafe_bias (i37h) ) 

            ENDIF

            YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) = 1.0_JPRB - ( 1.0_JPRB / ZD37_CLR ) * &
              &  ( YD_MWAVE_RAD (I) % FW (I37V) - YD_MWAVE_RAD (I) % FW (I37H) ) 

          ELSE
            YD_MWAVE_RAD (I) % CPROX (1:NMWAVE_P) = 0.0_JPRB ! Pretend it's clear.
          ENDIF

        ELSE
          YD_MWAVE_RAD (I) % CPROX(IMWAVE_P_OBS) = 0.0_JPRB
          YD_MWAVE_RAD (I) % CPROX(IMWAVE_P_SIM) = 0.0_JPRB
        ENDIF
      ENDIF

      ! Avoid cold sectors in winter - model just can't produce enough liquid cloud
      ! See Tech. Memo. 620, section 2.6
      ! Identified by (i)   TCWV < 15 kg m^-2 (ii) CWF < 0.5 
      !               (iii) Total hydrometeors > 0.01 kg m^-2
      ! Do only in screening, to avoid "contaminating" huge numbers of obs
      IF (.FALSE.) THEN

        ZTOTAL_CLOUD = SUM (YD_MWAVE_RAD (I) % DIAG (IMWAVE_TCLW:IMWAVE_TCIW))
        IF ( ZTOTAL_CLOUD > 1.0E-12_JPRB ) THEN
          ZCLOUD_WATER_FRACTION = YD_MWAVE_RAD (I) % DIAG (IMWAVE_TCLW) / ZTOTAL_CLOUD
        ELSE
          ZCLOUD_WATER_FRACTION = 1.0_JPRB
        ENDIF
        IF ( YD_MWAVE_RAD (I) % DIAG (IMWAVE_TCWV) < 15.0_JPRB &
          & .AND. SUM (YD_MWAVE_RAD (I) % DIAG (IMWAVE_TCLW:IMWAVE_SWP)) > 0.01_JPRB &
          & .AND. (ZCLOUD_WATER_FRACTION < 0.5_JPRB ) ) THEN

          WHERE( MWAVE_ID(JSAT) % CHANTYPE(1:INCHAN) == MWAVE_CHAN_IMAGER) 
            YD_MWAVE_RAD (I) % SCREEN(1:INCHAN) = & 
            & IBSET (YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_COLD_SECTOR)
          ENDWHERE
        ENDIF

      ENDIF

      ! "New cold sector bias" in winter from 37r3: model produces too much liquid cloud
      ! (unfortunately "old cold sector bias" (see above) is still there, in a 
      ! slightly different part of the cold sector!).
      ! The new bias is particularly dangerous where TCWV is very low because the 
      ! increments are negative and tend to go into temperature instead - up to 
      ! 5-10K in some places! Identified rather too broadly by simply TCWV < 8 kg m^-2 
      IF (LSCREEN) THEN

        IF ( YD_MWAVE_RAD (I) % DIAG (IMWAVE_TCWV) < 8.0_JPRB ) THEN

          WHERE( MWAVE_ID(JSAT) % CHANTYPE(1:INCHAN) == MWAVE_CHAN_IMAGER) 
            YD_MWAVE_RAD (I) % SCREEN(1:INCHAN) = & 
            & IBSET (YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_NEW_COLD_SECTOR)
          ENDWHERE
        ENDIF

      ENDIF
      ! New screening of cold sector bias based on the fact that cold air outbreaks are quite unstable
      ! and that the model predicts to less supercooled liquid water there:
      ! LTS (= Theta_700hPa - Theta_Sfc) smaller than 12K and cwp/(cwp+iwp) smaller than 0.5

      IF (LSCREEN) THEN

        ZTOTAL_CLOUD = SUM (YD_MWAVE_RAD (I) % DIAG (IMWAVE_TCLW:IMWAVE_TCIW))
        IF ( ZTOTAL_CLOUD > 1.0E-12_JPRB ) THEN
          ZCLOUD_WATER_FRACTION = YD_MWAVE_RAD (I) % DIAG (IMWAVE_TCLW) / ZTOTAL_CLOUD
        ELSE
          ZCLOUD_WATER_FRACTION = 1.0_JPRB
        ENDIF
        IF ( ( YD_MWAVE_RAD (I) % DIAG (IMWAVE_THETA700) - YD_MWAVE_RAD (I) % DIAG (IMWAVE_THETASFC)) < 12.0_JPRB &
          & .AND. (ZCLOUD_WATER_FRACTION < 0.5_JPRB ) ) THEN

          WHERE( MWAVE_ID(JSAT) % CHANTYPE(1:INCHAN) == MWAVE_CHAN_IMAGER) 
            YD_MWAVE_RAD (I) % SCREEN(1:INCHAN) = & 
            & IBSET (YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_COLD_SECTOR)
          ENDWHERE
        ENDIF

      ENDIF

      IF (LSCREEN) THEN

        ! Calculate observation errors based on symmetric cloud model. These errors
        ! will be set in the FG traj and not changed thereafter, except in the
        ! passive monitoring case (see mwave_obsop)
        ZMCPROX = 0.5_JPRB * ( YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) &
            &                + YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) )

        DO ICH = 1, INCHAN
          ! Estimated obs error. Assume zenith angle of 1st channel is appropriate to all
          YD_MWAVE_RAD (I) % OERR (ICH) = MWAVE_ERROR_MODEL ( &
          & ZMCPROX, JSAT, ICH, YD_MWAVE_RAD (I) % ZENITH (1), LDOBS = .TRUE.)
        ENDDO

      ENDIF

    ELSE

      ! Land 
      IF( (I91H /= -1) .AND. (I150H /= -1) ) THEN

        !* COMPUTE SCATTERING INDEX FROM FG: 91H - 150H
        YD_MWAVE_RAD (I) % LANDSI (IMWAVE_P_SIM) = ( YD_MWAVE_RAD (I) % FW (I91H)  + ZSAFE_BIAS(I91H)  ) - &
                                                 & ( YD_MWAVE_RAD (I) % FW (I150H) + ZSAFE_BIAS(I150H) )
      
        !* COMPUTE SCATTERING INDEX FROM OBSERVATIONS: 91H - 150H
        YD_MWAVE_RAD (I) % LANDSI (IMWAVE_P_OBS) = YD_MWAVE_RAD (I) % OBS (I91H) - YD_MWAVE_RAD (I) % OBS (I150H) 

      ELSEIF( I183PM11 /= -1) THEN

        ! SAPHIR
        YD_MWAVE_RAD (I) % LANDSI (IMWAVE_P_SIM) = &
              & YD_MWAVE_RAD (I) % CLR (I183PM11) - YD_MWAVE_RAD (I) % FW (I183PM11)

        YD_MWAVE_RAD (I) % LANDSI (IMWAVE_P_OBS) = &
              & YD_MWAVE_RAD (I) % CLR (I183PM11) - (YD_MWAVE_RAD (I) % OBS (I183PM11) - ZSAFE_BIAS(I183PM11))

      ELSEIF( (I22V /= -1) .AND. (I91V /= -1) ) THEN

        ! AMSU-A
        YD_MWAVE_RAD (I) % LANDSI (IMWAVE_P_SIM) = ( YD_MWAVE_RAD (I) % FW (I22V)  + ZSAFE_BIAS(I22V)  ) - &
                                                 & ( YD_MWAVE_RAD (I) % FW (I91V) + ZSAFE_BIAS(I91V) )

        YD_MWAVE_RAD (I) % LANDSI (IMWAVE_P_OBS) = YD_MWAVE_RAD (I) % OBS (I22V) - YD_MWAVE_RAD (I) % OBS (I91V) 

      ENDIF

      IF( ANY(BTEST(YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_SNOW_ASSIM)) ) THEN

        ! Possible snow: cloud retrievals and scatter indexes don't make sense. 
        ! We'll use a constant error as if clear-sky - AJGDB
        YD_MWAVE_RAD (I) % CPROX(IMWAVE_P_OBS) = 0.0_JPRB
        YD_MWAVE_RAD (I) % CPROX(IMWAVE_P_SIM) = 0.0_JPRB

      ELSE

        IF( MWAVE_ID(JSAT) % CPROX_TYPE_LAND == CPROX_TYPE_SI ) THEN
          ! Scattering index drives the obs error model
          YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) = YD_MWAVE_RAD (I) % LANDSI (IMWAVE_P_SIM)
          YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) = YD_MWAVE_RAD (I) % LANDSI (IMWAVE_P_OBS)
        ELSE
          YD_MWAVE_RAD (I) % CPROX(IMWAVE_P_OBS) = 0.0_JPRB
          YD_MWAVE_RAD (I) % CPROX(IMWAVE_P_SIM) = 0.0_JPRB
        ENDIF

      ENDIF

      IF (LSCREEN) THEN

        ZMCPROX = 0.5_JPRB * ( YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) &
          &                 + YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) )

        !* SCREENING OUT EXCESSIVE SI
        IF (RLIMIT_SI /= 0.0_JPRB) THEN
          IF ( ZMCPROX > RLIMIT_SI ) THEN
             YD_MWAVE_RAD (I) % SCREEN(1:INCHAN) = IBSET (YD_MWAVE_RAD (I) % SCREEN(1:INCHAN), MWAVE_EXCESS_SI)
          ENDIF
        ENDIF

        ! Calculate observation errors based on symmetric Scattering index. 
        DO ICH = 1, INCHAN
           ! Estimated obs error  
           YD_MWAVE_RAD (I) % OERR (ICH) = MWAVE_ERROR_MODEL ( &
                                         & ZMCPROX, JSAT, ICH, YD_MWAVE_RAD (I) % ZENITH (1), LDOBS = .TRUE., LDLAND = .TRUE.)         
        ENDDO

      ENDIF !lscreen

    ENDIF  ! NOT LAND

    ! A more generic diagnostic test for "hydrometeor-affected" obs and model, so that (for 
    ! example) obstat can reliably find a "clear-sky" population for derived statistics.
    ! It is based on the presence of hydrometeors according to whatever proxy variable is
    ! being used for a particular instrument
    IF ( BTEST(YD_MWAVE_RAD (I) % SCREEN(1), MWAVE_LAND) )  THEN  
      ZCPROX_GENERIC_CLEAR = MWAVE_ID(JSAT)%GENERIC_CPROX_CLR_LAND 
    ELSE
      ZCPROX_GENERIC_CLEAR = MWAVE_ID(JSAT)%GENERIC_CPROX_CLR_SEA 
    ENDIF
    IF( YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) > ZCPROX_GENERIC_CLEAR ) THEN
      YD_MWAVE_RAD(I)%TBCLOUD = IBSET(YD_MWAVE_RAD(I)%TBCLOUD, CLDBIT_HYDRO)
    ENDIF
    IF( YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) > ZCPROX_GENERIC_CLEAR ) THEN
      YD_MWAVE_RAD(I)%TBCLOUD = IBSET(YD_MWAVE_RAD(I)%TBCLOUD, CLDBIT_HYDRO+1)
    ENDIF

    ! Cloud screening for any "clear-sky" channel, which may be useful for testing or mixed instruments like ATMS
    IF (LSCREEN) THEN
      DO ICH = 1, INCHAN
        IF( MWAVE_ID(JSAT) % LCLEAR(ICH) ) THEN
          IF( YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_OBS) > ZCPROX_GENERIC_CLEAR .OR. &
            & YD_MWAVE_RAD (I) % CPROX (IMWAVE_P_SIM) > ZCPROX_GENERIC_CLEAR ) THEN
            YD_MWAVE_RAD (I) % SCREEN(ICH) = IBSET (YD_MWAVE_RAD (I) % SCREEN(ICH), MWAVE_CLOUD_SCREENING)
          ENDIF
        ENDIF
      ENDDO
    ENDIF

  ENDIF   ! llprocess

ENDDO

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP_TRAJ',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_OBSOP_TRAJ
