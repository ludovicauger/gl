!     #####################################
      MODULE MODI_AVG_ALBEDO_EMIS_GARDEN
!     #####################################
INTERFACE
      SUBROUTINE AVG_ALBEDO_EMIS_GARDEN(HALBEDO,           &
                                PVEG,PZ0,PLAI,PTG1,         &
                                PPATCH,                     &
                                PSW_BANDS,                  &
                                PALBNIR_VEG,PALBVIS_VEG,    &
                                PALBUV_VEG,                 &
                                PALBNIR_SOIL,PALBVIS_SOIL,  &
                                PALBUV_SOIL,                &
                                PEMIS_ECO,                  &
                                TPSNOW,                     &
                                PALBNIR_ECO,PALBVIS_ECO,    &
                                PALBUV_ECO,                 &
                                PDIR_ALB,PSCA_ALB,          &
                                PEMIS,PTSRAD                ) 
!
USE MODD_TYPE_SNOW
!
CHARACTER(LEN=4),       INTENT(IN)   :: HALBEDO     ! albedo type
! Albedo dependance wxith surface soil water content
!   "EVOL" = albedo evolves with soil wetness
!   "DRY " = constant albedo value for dry soil
!   "WET " = constant albedo value for wet soil
!   "MEAN" = constant albedo value for medium soil wetness

REAL, DIMENSION(:,:),   INTENT(IN)   :: PVEG        ! vegetation fraction
REAL, DIMENSION(:,:),   INTENT(IN)   :: PZ0         ! roughness length
REAL, DIMENSION(:,:),   INTENT(IN)   :: PLAI        ! leaf area index
REAL, DIMENSION(:,:),   INTENT(IN)   :: PTG1        ! soil surface temperature
REAL, DIMENSION(:,:),   INTENT(IN)   :: PPATCH      ! tile fraction
REAL, DIMENSION(:),     INTENT(IN)   :: PSW_BANDS   ! middle wavelength of each band 

REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBNIR_VEG ! near-infra-red albedo of vegetation
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBVIS_VEG ! visible albedo of vegetation
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBUV_VEG  ! UV albedo of vegetation
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBNIR_SOIL! near-infra-red albedo of soil
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBVIS_SOIL! visible albedo of soil
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBUV_SOIL ! UV albedo of soil
REAL, DIMENSION(:,:),   INTENT(IN)   :: PEMIS_ECO   ! emissivity (soil+vegetation)
TYPE(SURF_SNOW),        INTENT(IN)   :: TPSNOW      ! prognostic snow cover
!
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PALBNIR_ECO ! near-infra-red albedo (soil+vegetation)
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PALBVIS_ECO ! visible albedo (soil+vegetation)
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PALBUV_ECO  ! UV albedo (soil+vegetation)
!
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PDIR_ALB    ! averaged direct albedo  (per wavelength)
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PSCA_ALB    ! averaged diffuse albedo (per wavelength)
REAL, DIMENSION(:),     INTENT(OUT)  :: PEMIS       ! averaged emissivity
REAL, DIMENSION(:),     INTENT(OUT)  :: PTSRAD      ! averaged radiaitve temp.
!
END SUBROUTINE AVG_ALBEDO_EMIS_GARDEN
END INTERFACE
END MODULE MODI_AVG_ALBEDO_EMIS_GARDEN
!
!     ###################################################
      SUBROUTINE AVG_ALBEDO_EMIS_GARDEN(HALBEDO,          &
                                PVEG,PZ0,PLAI,PTG1,        &
                                PPATCH,                    &
                                PSW_BANDS,                 &
                                PALBNIR_VEG,PALBVIS_VEG,   &
                                PALBUV_VEG,                &
                                PALBNIR_SOIL,PALBVIS_SOIL, &
                                PALBUV_SOIL,               &
                                PEMIS_ECO,                 &
                                TPSNOW,                    &
                                PALBNIR_ECO,PALBVIS_ECO,   &
                                PALBUV_ECO,                &
                                PDIR_ALB,PSCA_ALB,         &
                                PEMIS,PTSRAD               ) 
!     ###################################################
!
!!**** ** computes radiative fields used in GARDEN
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    01/2004
!!     A. Bogatchev 09/2005 EBA snow option
!!     B. Decharme  2008    The fraction of vegetation covered by snow must be
!                            <= to XPSNG
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_PAR,  ONLY : XUNDEF
!
USE MODD_TYPE_SNOW
!
USE MODD_SNOW_PAR,   ONLY : XEMISSN
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODD_TEB_GARDEN_n,    ONLY : TSNOW, XPSN, XPSNV_A, XPSNG, XPSNV
!
USE MODI_ALBEDO
USE MODI_ALBEDO_FROM_NIR_VIS
USE MODI_AVERAGE_RAD
USE MODI_ISBA_SNOW_FRAC
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=4),       INTENT(IN)   :: HALBEDO     ! albedo type
! Albedo dependance with surface soil water content
!   "EVOL" = albedo evolves with soil wetness
!   "DRY " = constant albedo value for dry soil
!   "WET " = constant albedo value for wet soil
!   "MEAN" = constant albedo value for medium soil wetness
!
REAL, DIMENSION(:,:),   INTENT(IN)   :: PVEG        ! vegetation fraction
REAL, DIMENSION(:,:),   INTENT(IN)   :: PZ0         ! roughness length
REAL, DIMENSION(:,:),   INTENT(IN)   :: PLAI        ! leaf area index
REAL, DIMENSION(:,:),   INTENT(IN)   :: PTG1        ! soil surface temperature
REAL, DIMENSION(:,:),   INTENT(IN)   :: PPATCH      ! tile fraction
REAL, DIMENSION(:),     INTENT(IN)   :: PSW_BANDS   ! middle wavelength of each band 

REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBNIR_VEG ! near-infra-red albedo of vegetation
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBVIS_VEG ! visible albedo of vegetation
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBUV_VEG  ! UV albedo of vegetation
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBNIR_SOIL! near-infra-red albedo of soil
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBVIS_SOIL! visible albedo of soil
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBUV_SOIL ! UV albedo of soil
REAL, DIMENSION(:,:),   INTENT(IN)   :: PEMIS_ECO   ! emissivity (soil+vegetation)
TYPE(SURF_SNOW),        INTENT(IN)   :: TPSNOW      ! prognostic snow cover
!
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PALBNIR_ECO ! near-infra-red albedo (soil+vegetation)
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PALBVIS_ECO ! visible albedo (soil+vegetation)
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PALBUV_ECO  ! UV albedo (soil+vegetation)
!
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PDIR_ALB    ! averaged direct albedo  (per wavelength)
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PSCA_ALB    ! averaged diffuse albedo (per wavelength)
REAL, DIMENSION(:),     INTENT(OUT)  :: PEMIS       ! averaged emissivity
REAL, DIMENSION(:),     INTENT(OUT)  :: PTSRAD      ! averaged radiaitve temp.
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!
REAL, DIMENSION(SIZE(PALBNIR_VEG,1)) :: ZALBNIR_PATCH ! near-infra-red albedo with snow
REAL, DIMENSION(SIZE(PALBVIS_VEG,1)) :: ZALBVIS_PATCH ! visible albedo with snow
REAL, DIMENSION(SIZE(PALBUV_VEG, 1)) :: ZALBUV_PATCH  ! UV albedo with snow
REAL, DIMENSION(SIZE(PALBNIR_VEG,1),SIZE(PSW_BANDS),SIZE(PALBVIS_VEG,2)) :: ZDIR_ALB_PATCH 
!                                                     ! direct albedo
REAL, DIMENSION(SIZE(PALBNIR_VEG,1),SIZE(PSW_BANDS),SIZE(PALBVIS_VEG,2)) :: ZSCA_ALB_PATCH 
!                                                     ! diffuse albedo
REAL, DIMENSION(SIZE(PEMIS_ECO,  1),SIZE(PALBVIS_VEG,2)) :: ZEMIS_PATCH   ! emissivity with snow-flood
REAL, DIMENSION(SIZE(PEMIS_ECO,  1),SIZE(PALBVIS_VEG,2)) :: ZTRAD_PATCH   ! Tsrad
REAL, DIMENSION(SIZE(PEMIS_ECO,  1)) :: ZEMIS         ! emissivity with flood
!
INTEGER :: JPATCH ! loop on patches
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
!
!*    1.      averaged albedo on natural continental surfaces (except prognostic snow)
!             -----------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_AVG_ALBEDO_EMIS_GARDEN:AVG_ALBEDO_EMIS_GARDEN',0,ZHOOK_HANDLE)
CALL ALBEDO(HALBEDO,                                    &
             PALBVIS_VEG,PALBNIR_VEG,PALBUV_VEG,PVEG,    &
             PALBVIS_SOIL,PALBNIR_SOIL,PALBUV_SOIL,      &
             PALBVIS_ECO,PALBNIR_ECO,PALBUV_ECO          ) 

!
!*    2.      averaged albedo and emis. on natural continental surfaces (with prognostic snow)
!             ---------------------------------------------------------
!
ZALBNIR_PATCH(:)=0.
ZALBVIS_PATCH(:)=0.
ZALBUV_PATCH (:)=0.
ZDIR_ALB_PATCH(:,:,:)=0.
ZSCA_ALB_PATCH(:,:,:)=0.
ZEMIS_PATCH   (:,:)=0.
ZTRAD_PATCH   (:,:)=0.
!
PDIR_ALB(:,:)=0.
PSCA_ALB(:,:)=0.
PEMIS   (:)  =0.
PTSRAD  (:)  =0.
!   
DO JPATCH=1,SIZE(PALBVIS_VEG,2)
!
  CALL ISBA_SNOW_FRAC(TSNOW%SCHEME,                        &
        TSNOW%WSNOW(:,:,JPATCH), TSNOW%RHO(:,:,JPATCH),     &
        TSNOW%ALB  (:,JPATCH),                              &
        PVEG(:,JPATCH), PLAI(:,JPATCH), PZ0(:,JPATCH),      &
        XPSN(:,JPATCH), XPSNV_A(:,JPATCH),                  &
        XPSNG(:,JPATCH), XPSNV(:,JPATCH) ) 
!
 WHERE (PVEG(:,JPATCH)/=XUNDEF)
!
! albedo on this tile
!
    ZALBNIR_PATCH(:) = (1.-XPSN(:,JPATCH))*PALBNIR_ECO(:,JPATCH) &
                       +    XPSN(:,JPATCH) *TPSNOW%ALB (:,JPATCH) 
      
    ZALBVIS_PATCH(:) = (1.-XPSN(:,JPATCH))*PALBVIS_ECO(:,JPATCH) &
                       +    XPSN(:,JPATCH) *TPSNOW%ALB (:,JPATCH) 
      
    ZALBUV_PATCH(:)  = (1.-XPSN(:,JPATCH))*PALBUV_ECO (:,JPATCH) &
                       +    XPSN(:,JPATCH) *TPSNOW%ALB (:,JPATCH) 
  END WHERE
!
!* albedo for each wavelength
!
  CALL ALBEDO_FROM_NIR_VIS(PSW_BANDS,ZALBNIR_PATCH, ZALBVIS_PATCH, ZALBUV_PATCH,  &
                            ZDIR_ALB_PATCH(:,:,JPATCH), ZSCA_ALB_PATCH(:,:,JPATCH) ) 
!
! emissivity
!
  WHERE (PEMIS_ECO(:,JPATCH)/=XUNDEF)
    ZEMIS_PATCH(:,JPATCH)   = (1.-XPSN(:,JPATCH))*PEMIS_ECO  (:,JPATCH) &
                              +    XPSN(:,JPATCH) *XEMISSN 
  END WHERE
!
!* radiative surface temperature
!
  IF (TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='EBA') THEN
    ZTRAD_PATCH(:,JPATCH) = PTG1(:,JPATCH)
  ELSE IF (TPSNOW%SCHEME=='3-L' .OR. TPSNOW%SCHEME=='CRO') THEN
    WHERE (PEMIS_ECO(:,JPATCH)/=XUNDEF)
      ZTRAD_PATCH(:,JPATCH) =( ( (1.-XPSN(:,JPATCH))*ZEMIS      (:)       *PTG1     (:,JPATCH)**4            &
                                 +    XPSN(:,JPATCH) *TPSNOW%EMIS(:,JPATCH)*TPSNOW%TS(:,JPATCH)**4 ) )**0.25  &
                              / ZEMIS_PATCH(:,JPATCH)**0.25 
    END WHERE
  END IF
END DO
!
!* averaged fields
!
CALL AVERAGE_RAD(PPATCH,                                                   &
                  ZDIR_ALB_PATCH, ZSCA_ALB_PATCH, ZEMIS_PATCH, ZTRAD_PATCH, &
                  PDIR_ALB,       PSCA_ALB,       PEMIS,       PTSRAD       ) 
IF (LHOOK) CALL DR_HOOK('MODI_AVG_ALBEDO_EMIS_GARDEN:AVG_ALBEDO_EMIS_GARDEN',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE AVG_ALBEDO_EMIS_GARDEN
