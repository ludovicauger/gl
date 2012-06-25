!###############################
MODULE MODI_INIT_OUTFN_SEA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###############################
!
INTERFACE
!
   SUBROUTINE INIT_OUTFN_SEA_n
   !
   END SUBROUTINE INIT_OUTFN_SEA_n
!
END INTERFACE
!
END MODULE MODI_INIT_OUTFN_SEA_n
!
!     ###############################
       SUBROUTINE INIT_OUTFN_SEA_n
       USE PARKIND1, ONLY : JPRB
       USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################
!
!!****  *INIT_OUTFN_SEA_n* -  create output files and defines variables
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!      P. LeMoigne   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04-04  P. LeMoigne
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------

USE MODD_IO_SURF_OL,    ONLY: NSTEP_OUTPUT
USE MODD_DIAG_SEAFLUX_n
USE MODD_SEAFLUX_n,     ONLY: LSBL
USE MODD_SEAFLUX_SBL_n, ONLY: NLVL

USE MODI_CREATE_FILE
USE MODI_DEF_VAR_NETCDF
USE MODI_READ_SURF

IMPLICIT NONE
include 'netcdf.inc'

!
!*       0.2   Declarations of local variables
!              -------------------------------
CHARACTER(LEN=100), DIMENSION(2) :: YNAME_DIM
CHARACTER(LEN=100), DIMENSION(1) :: YATT_TITLE, YATT
CHARACTER(LEN=50)                :: YFILE
REAL                             :: ZTSTEP_OUTPUT, ZTSTEP_FORC
INTEGER, DIMENSION(2)            :: JDIM, IDDIM, IDIMS
INTEGER                          :: INI
INTEGER                          :: IFILE_ID
CHARACTER(LEN=3)                 :: YPAS, YLVL
INTEGER                          :: JLAYER

!
!-------------------------------------------------------------------------------

! 1. Compute output lenght dimension
!-----------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_OUTFN_SEA_N',0,ZHOOK_HANDLE)
CALL GET_DIM_FULL_n(INI)
CALL GET_OFFLINE_CONF(ZTSTEP_OUTPUT)

! 2. define dimension length
!---------------------------
IDIMS(1)=INI
IDIMS(2)=NSTEP_OUTPUT

! 3. define dimension name
!---------------------------
YNAME_DIM(1)='Number_of_points'
YNAME_DIM(2)='Number_of_time_step'

! 4. Create output file for fluxes values
!----------------------------------------------------------

YFILE='SEAFLUX_DIAGNOSTICS.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE
YATT_TITLE(1)='Unit'
YATT      (1)='dimensionless'

JDIM(1)=IDDIM(1)
JDIM(2)=IDDIM(2)

IF (LCOEF) THEN
   YATT='W/s2'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CD_SEA'   ,'Drag_Coefficient_For_Momentum   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='W/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CH_SEA'   ,'Drag_Coefficient_For_Heat       '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='W/s/K'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CE_SEA'   ,'Drag_Coefficient_For_Evaporation'   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0_SEA'   ,'Roughness_Length_For_Momentum'   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0H_SEA'  ,'Roughness_Length_For_Heat'   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

IF (LSURF_VARS) THEN
   YATT='kg/kg'
   CALL DEF_VAR_NETCDF(IFILE_ID,'QS_SEA'   ,'Surface_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

IF (N2M>0) THEN
   YATT='K'
   CALL DEF_VAR_NETCDF(IFILE_ID,'T2M_SEA' ,'2m_Temperature         '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='kg/kg'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Q2M_SEA' ,'2m_Specific_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='(-)'
   CALL DEF_VAR_NETCDF(IFILE_ID,'HU2M_SEA','2m_Relative_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'ZON10M_SEA','10m_Zonal_wind       '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'MER10M_SEA','2m_Meridian_Wind     '   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

CALL DEF_VAR_NETCDF(IFILE_ID,'RI_SEA'   ,'Averaged_Richardson_Number'                ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'CD_SEA'   ,'Averaged_Drag_Momentum_Coef'               ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'CDN_SEA'  ,'Averaged_Neutral_Drag_Coef'                ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'CH_SEA'   ,'Averaged_Drag_Thermal_Coef'                ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='W/m2'
CALL DEF_VAR_NETCDF(IFILE_ID,'RN_SEA'   ,'Averaged_Net_Radiation'                    ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'H_SEA'    ,'Averaged_Sensible_Heat_Flux'               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LE_SEA'   ,'Averaged_Latent_Heat_Flux  '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUX_SEA','Averaged_Ground_Heat_Flux  '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'SWD_SEA'  ,'Averaged_Downward_SW       '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'SWU_SEA'  ,'Averaged_Upward_SW         '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LWD_SEA'  ,'Averaged_Downward_LW       '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LWU_SEA'  ,'Averaged_Upward_LW         '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'FMU_SEA'  ,'Averaged_Zonal_Wind_Stress '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'FMV_SEA'  ,'Averaged_Merid_Wind_Stress '               ,JDIM(1:2),YATT_TITLE,YATT)


!YFILE='SEAFLUX_DIAG_CUMUL.OUT.nc'
!CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE
!YATT      (1)='W/m2'

!JDIM(1)=IDDIM(1)
!JDIM(2)=IDDIM(2)


!CALL DEF_VAR_NETCDF(IFILE_ID,'RNC_SEA'  ,'Averaged_Cumulated_Net_Radiation'        ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'HC_SEA'   ,'Averaged_Cumulated_Sensible_Heat_Flux'   ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'LEC_SEA'  ,'Averaged_Cumulated_Latent_Heat_Flux'     ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUXC_SEA','Averaged_Cumulated_Ground_Heat_Flux'    ,JDIM(1:2),YATT_TITLE,YATT)

YFILE='SEAFLUX_PROGNOSTIC.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE

YATT      (1)='K'
CALL DEF_VAR_NETCDF(IFILE_ID,'SST'   ,'Sea_Surface_Temperature'                    ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='m'
CALL DEF_VAR_NETCDF(IFILE_ID,'Z0SEA' ,'Roughness_Length'                           ,JDIM(1:2),YATT_TITLE,YATT)

IF (LSBL) THEN
! 6.1 Heights
  YATT(1) = 'm'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'SEA_SBL_Z'//YLVL,'Height_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

! 6.2 Wind
  YATT(1) = 'm/s'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'SEA_SBL_U'//YLVL,'Wind_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

! 6.3 Temperature
  YATT(1) = 'K'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'SEA_SBL_T'//YLVL,'Temperature_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

! 6.4 Temperature
  YATT(1) = 'kg/m3'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'SEA_SBL_Q'//YLVL,'Humidity_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

! 6.5 Turbulence
  YATT(1) = 'm2/s2'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'SEA_SBL_E'//YLVL,'TKE_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

ENDIF
IF (LHOOK) CALL DR_HOOK('INIT_OUTFN_SEA_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_OUTFN_SEA_n
