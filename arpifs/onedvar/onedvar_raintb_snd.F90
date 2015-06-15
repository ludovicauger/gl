SUBROUTINE ONEDVAR_RAINTB_SND( KSTART, KEND, KASSIM_MODE, KCOPROC, KT, &
 &      PT         , &   ! in:  3-d temperature
 &      pq         , &   ! in:  3-d spec. humidity
 &      pten_t     , &   ! in:  3-d temperature tendency 
 &      pten_q     , &   ! in:  3-d spec. humidity tendency         
 &      prain      , &   ! in:  3-d liquid precipitation
 &      psnow      , &   ! in:  3-d solid precipitation       
 &      pclfr      , &   ! in:  3-d cloud fraction    
 &      pcllw      , &   ! in:  3-d cloud liquid water content   
 &      pcliw      , &   ! in:  3-d cloud ice water content              
 &      pt_2m      , &   ! in:  2-d temperature @ 2m
 &      pq_2m      , &   ! in:  2-d spec. humidity @ 2m
 &      ptd_2m     , &   ! in:  2-d dew-point temperature @ 2m
 &      pu_star    , &   ! in:  2-d wind stress, u
 &      pv_star    , &   ! in:  2-d wind stress, v                             
 &      pu_10m     , &   ! in:  2-d wind speed, u @ 10m
 &      pv_10m     , &   ! in:  2-d wind speed, v @ 10m
 &      psh_sfc    , &   ! in:  2-d sensible heat flux @ sfc
 &      plh_sfc    , &   ! in:  2-d latent heat flux @ sfc
 &      psea_ice   , &   ! in:  2-d sea-ice matrix
 &      pland_sea  , &   ! in:  2-d land-sea matrix
 &      p_sfc      , &   ! in:  2-d pressure @ sfc
 &      pt_sfc     , &   ! in:  2-d skin temperature @ sfc   
! Observations:
 &      ptb_obs    , &   ! in:  3-d radiance      
 &      pslat_obs  , &   ! in:  2-d sin latitude
 &      pclon_obs  , &   ! in:  2-d cos longitude
 &      pslon_obs  , &   ! in:  2-d sin longitude
 &      ksat_obs   , &   ! in:  2-d satellite ID 
 &      kfov_obs  , &    ! in:  2-d IFOV number  
 &      pzen_obs     )   ! in:  2-d zenith angle

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMDIM    , ONLY : YRDIM
USE YOMDIMV   , ONLY : YRDIMV
USE PARONEDVAR, ONLY : NMAX_CHANNELS
USE MPL_MODULE, ONLY : MPL_SEND, JP_BLOCKING_STANDARD
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT (IN) :: KSTART, KEND, KASSIM_MODE, KCOPROC, KT
REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIM%NPROMA,YRDIMV%NFLEVG) ::    PT      , &
                                                            &  PQ      , &
                                                            &  PTEN_T  , &
                                                            &  PTEN_Q  , &
                                                            &  PRAIN   , &
                                                            &  PSNOW   , &
                                                            &  PCLFR   , &
                                                            &  PCLLW   , &
                                                            &  PCLIW
REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIM%NPROMA)       ::    PT_2M    , &
                                                            & PQ_2M    , &
                                                            & PTD_2M   , &
                                                            & PU_STAR  , &
                                                            & PV_STAR  , &
                                                            & PU_10M   , &
                                                            & PV_10M   , &
                                                            & PSH_SFC  , &
                                                            & PLH_SFC  , &
                                                            & PSEA_ICE , &
                                                            & PLAND_SEA, &
                                                            & P_SFC    , &
                                                            & PT_SFC
REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIM%NPROMA,NMAX_CHANNELS) :: PTB_OBS
REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIM%NPROMA)       ::    PSLAT_OBS , &
                                                            & PSLON_OBS , & 
                                                            & PCLON_OBS , & 
                                                            & PZEN_OBS 

INTEGER (KIND=JPIM), INTENT (IN), DIMENSION (YRDIM%NPROMA) :: KSAT_OBS, KFOV_OBS

INTEGER (KIND=JPIM) :: ISTJ, IEND, ILEN, ILEV, IOFF, ICH
REAL(KIND=JPRB)     :: ZSBF(4+9*YRDIM%NPROMA*YRDIMV%NFLEVG+19*YRDIM%NPROMA+YRDIM%NPROMA*NMAX_CHANNELS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAINTB_SND',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG)
    ISTJ=KSTART
    IEND=KEND
    ILEN =IEND-ISTJ
    ZSBF(1)=0.0_JPRB
    ZSBF(2)=ISTJ+0.1_JPRB
    ZSBF(3)=IEND+0.1_JPRB
    ZSBF(4)=KASSIM_MODE+0.1_JPRB
    IOFF=5
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PT(ISTJ:IEND,ILEV)  !TEMPERATURE
      IOFF=IOFF+NPROMA
    ENDDO
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PQ(ISTJ:IEND,ILEV)  !HUMIDITY
      IOFF=IOFF+NPROMA
    ENDDO
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PTEN_T(ISTJ:IEND,ILEV)     !TENDENCY BEFORE CONVECTION
      IOFF=IOFF+NPROMA
    ENDDO
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PTEN_Q(ISTJ:IEND,ILEV)     !TENDENCY BEFORE CONVECTION
      IOFF=IOFF+NPROMA
    ENDDO
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PRAIN(ISTJ:IEND,ILEV)  !PRECIPITATION AS RAIN ZFPLCL+ZFPLSL
      IOFF=IOFF+NPROMA
    ENDDO
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PSNOW(ISTJ:IEND,ILEV)  !PRECIPITATION AS SNOW ZFPLCN+ZFPLSN
      IOFF=IOFF+NPROMA
    ENDDO
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PCLFR(ISTJ:IEND,ILEV)  !CLOUD FRACTION 
      IOFF=IOFF+NPROMA
    ENDDO
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PCLLW(ISTJ:IEND,ILEV)  !CLOUD WATER 
      IOFF=IOFF+NPROMA
    ENDDO
    DO ILEV=1,NFLEVG
      ZSBF(IOFF:IOFF+ILEN)=PCLIW(ISTJ:IEND,ILEV)  !CLOUD ICE
      IOFF=IOFF+NPROMA
    ENDDO
    ZSBF(IOFF:IOFF+ILEN)=PT_2M(ISTJ:IEND)     !TEMPERATURE AT 2 METERS
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PQ_2M(ISTJ:IEND)         !SPECIFIC HUMIDITY AT 2 METERS
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PTD_2M(ISTJ:IEND)     !DEW POINT TEMPERATURE AT 2 METERS
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PU_STAR(ISTJ:IEND)        !GRAVITY WAVE DRAG SURFACE U-STRESS
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PV_STAR(ISTJ:IEND)        !GRAVITY WAVE DRAG SURFACE V-STRESS
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PU_10M(ISTJ:IEND) !U-COMPONENT OF WIND AT 10 METERSESS
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PV_10M(ISTJ:IEND)      !V-COMPONENT OF WIND AT 10 METERS
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PSH_SFC(ISTJ:IEND)     !SURFACE SENSIBLE HEAT FLUX
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PLH_SFC(ISTJ:IEND)     !SURFACE MOISTC FLUX
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PSEA_ICE(ISTJ:IEND)    !SEA-ICE MASK
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PLAND_SEA(ISTJ:IEND)   !LAND/SEA MASK
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=P_SFC(ISTJ:IEND)  !PRESSURE AT SURFACE
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PT_SFC(ISTJ:IEND) !SKIN TEMPERATUREACE
    IOFF=IOFF+NPROMA
    DO ICH=1,NMAX_CHANNELS
      ZSBF(IOFF:IOFF+ILEN)=PTB_OBS(ISTJ:IEND,ICH) !OBSERVATIONS
      IOFF=IOFF+NPROMA
    ENDDO
    ZSBF(IOFF:IOFF+ILEN)=PSLAT_OBS(ISTJ:IEND)          !SINE OF LATITUDE
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PCLON_OBS(ISTJ:IEND)         !COSINE OF LONGITUDE
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PSLON_OBS(ISTJ:IEND)         !SINE OF LONGITUDE
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=KSAT_OBS(ISTJ:IEND) 
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=KFOV_OBS(ISTJ:IEND)
    IOFF=IOFF+NPROMA
    ZSBF(IOFF:IOFF+ILEN)=PZEN_OBS(ISTJ:IEND)          !ZENITH ANGLE? 
    
    CALL MPL_SEND(ZSBF,KTAG=KT,KDEST=KCOPROC,&
      &KMP_TYPE=JP_BLOCKING_STANDARD,CDSTRING='ONEDVAR_RAINTB_SND:')
      
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAINTB_SND',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_RAINTB_SND
