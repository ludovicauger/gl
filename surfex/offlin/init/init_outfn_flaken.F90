!###############################
MODULE MODI_INIT_OUTFN_FLAKE_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###############################
!
INTERFACE
!
   SUBROUTINE INIT_OUTFN_FLAKE_n
   !
   END SUBROUTINE INIT_OUTFN_FLAKE_n
!
END INTERFACE
!
END MODULE MODI_INIT_OUTFN_FLAKE_n
!
!     ###############################
       SUBROUTINE INIT_OUTFN_FLAKE_n
       USE PARKIND1, ONLY : JPRB
       USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################
!
!!****  *INIT_OUTFN_FLAKE_n* -  create output files and defines variables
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

USE MODD_IO_SURF_OL,   ONLY : NSTEP_OUTPUT
USE MODD_DIAG_FLAKE_n
USE MODD_FLAKE_n,      ONLY : LSBL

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
CHARACTER(LEN=2)                 :: YLVLV
REAL                             :: ZTSTEP_OUTPUT, ZTSTEP_FORC
INTEGER, DIMENSION(2)            :: JDIM, IDDIM, IDIMS
INTEGER                          :: INI
INTEGER                          :: IFILE_ID
INTEGER                          :: JLAYER, ICANLVL
!
!-------------------------------------------------------------------------------

! 1. Compute output lenght dimension
!-----------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_OUTFN_FLAKE_N',0,ZHOOK_HANDLE)
CALL GET_DIM_FULL_n(INI)
CALL GET_OFFLINE_CONF(ZTSTEP_OUTPUT)

ICANLVL = 6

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

YFILE='WATFLUX_DIAGNOSTICS.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
YATT_TITLE(1)='Unit'
YATT      (1)='dimensionless'

JDIM(1)=IDDIM(1)
JDIM(2)=IDDIM(2)

IF (LCOEF) THEN
   YATT='W/s2'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CD_WAT'   ,'Drag_Coefficient_For_Momentum   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='W/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CH_WAT'   ,'Drag_Coefficient_For_Heat       '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='W/s/K'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CE_WAT'   ,'Drag_Coefficient_For_Evaporation'   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0_WAT'   ,'Roughness_Length_For_Momentum'   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0H_WAT'  ,'Roughness_Length_For_Heat'   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

IF (LSURF_VARS) THEN
   YATT='kg/kg'
   CALL DEF_VAR_NETCDF(IFILE_ID,'QS_WAT'   ,'Surface_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

IF (N2M>0) THEN
   YATT='K'
   CALL DEF_VAR_NETCDF(IFILE_ID,'T2M_WAT' ,'2m_Temperature         '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='kg/kg'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Q2M_WAT' ,'2m_Specific_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='(-)'
   CALL DEF_VAR_NETCDF(IFILE_ID,'HU2M_WAT','2m_Relative_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'ZON10M_WAT','10m_Zonal_wind       '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'MER10M_WAT','2m_Meridian_Wind     '   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF


CALL DEF_VAR_NETCDF(IFILE_ID,'RI_WAT'      ,'Averaged_Richardson_Number'                ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'CD_WAT'      ,'Averaged_Drag_Momentum_Coef'               ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'CDN_WAT'     ,'Averaged_Neutral_Drag_Coef'                ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'CH_WAT'      ,'Averaged_Drag_Thermal_Coef'                ,JDIM(1:2),YATT_TITLE,YATT)
YATT      (1)='W/m2'

CALL DEF_VAR_NETCDF(IFILE_ID,'RN_WAT'      ,'Averaged_Net_Radiation'                    ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'H_WAT'       ,'Averaged_Sensible_Heat_Flux'               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LE_WAT'      ,'Averaged_Latent_Heat_Flux  '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUX_WAT'   ,'Averaged_Ground_Heat_Flux  '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'SWD_WAT'     ,'Averaged_Downward_SW       '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'SWU_WAT'     ,'Averaged_Upward_SW         '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LWD_WAT'     ,'Averaged_Downward_LW       '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LWU_WAT'     ,'Averaged_Upward_LW         '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'FMU_WAT'     ,'Averaged_Zonal_Wind_Stress '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'FMV_WAT'     ,'Averaged_Merid_Wind_Stress '               ,JDIM(1:2),YATT_TITLE,YATT)

!YFILE='WATFLUX_DIAG_CUMUL.OUT.nc'
!CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!YATT_TITLE(1)='Unit'
!YATT      (1)='dimensionless'

!JDIM(1)=IDDIM(1)
!JDIM(2)=IDDIM(2)

!CALL DEF_VAR_NETCDF(IFILE_ID,'RNC_WAT'     ,'Averaged_Cumulated_Net_Radiation'        ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'HC_WAT'      ,'Averaged_Cumulated_Sensible_Heat_Flux'   ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'LEC_WAT'     ,'Averaged_Cumulated_Latent_Heat_Flux'     ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUXC_WAT'   ,'Averaged_Cumulated_Ground_Heat_Flux'    ,JDIM(1:2),YATT_TITLE,YATT)


YFILE='WATFLUX_PROGNOSTIC.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE
YATT_TITLE(1)='Unit'
YATT      (1)='dimensionless'

YATT      (1)='K'
CALL DEF_VAR_NETCDF(IFILE_ID,'TS_WATER'   ,'Averaged_Water_S_Temperature'               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='K'
CALL DEF_VAR_NETCDF(IFILE_ID,'T_MNW'      ,'Averaged_Water_Temperature  '               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='K'
CALL DEF_VAR_NETCDF(IFILE_ID,'T_WML'      ,'Mixed_layer_wat_temperature '               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='K'
CALL DEF_VAR_NETCDF(IFILE_ID,'T_BOT'     ,'Bottom_Water_Temperature    '               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='m'
CALL DEF_VAR_NETCDF(IFILE_ID,'H_ML'   ,'Mixed_Layer_Depth           '               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)=' '
CALL DEF_VAR_NETCDF(IFILE_ID,'CT'    ,'Termocline_Shape_Factor        '               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='K'
CALL DEF_VAR_NETCDF(IFILE_ID,'T_SNOW' ,'Temperature at the air-snow interface'               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='K'
CALL DEF_VAR_NETCDF(IFILE_ID,'T_ICE'  ,'Ice_surface_Temperature  '               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='K'
CALL DEF_VAR_NETCDF(IFILE_ID,'T_B1'   ,'Temperature of the upper layer of sediments  '  ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='m'
CALL DEF_VAR_NETCDF(IFILE_ID,'H_SNOW'      ,'Snow thickness'               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='m'
CALL DEF_VAR_NETCDF(IFILE_ID,'H_ICE'      ,'Ice thickness'               ,JDIM(1:2),YATT_TITLE,YATT)

YATT      (1)='m'
CALL DEF_VAR_NETCDF(IFILE_ID,'H_B1'      ,'Thickness of the upper layer of sediments'     ,JDIM(1:2),YATT_TITLE,YATT)

IF (LSBL) THEN
DO JLAYER=1,ICANLVL
  WRITE(YLVLV,'(i2.2)') JLAYER
  CALL DEF_VAR_NETCDF(IFILE_ID,'WAT_SBL_Z'//YLVLV,'Canopy height',JDIM(1:2),YATT_TITLE,(/'m'/))
  CALL DEF_VAR_NETCDF(IFILE_ID,'WAT_SBL_U'//YLVLV,'Canopy wind',JDIM(1:2),YATT_TITLE,(/'m/s'/))
  CALL DEF_VAR_NETCDF(IFILE_ID,'WAT_SBL_T'//YLVLV,'Canopy temp',JDIM(1:2),YATT_TITLE,(/'K'/))
  CALL DEF_VAR_NETCDF(IFILE_ID,'WAT_SBL_Q'//YLVLV,'Canopy humidity',JDIM(1:2),YATT_TITLE,(/'kg/m3'/))
  CALL DEF_VAR_NETCDF(IFILE_ID,'WAT_SBL_E'//YLVLV,'Canopy TKE',JDIM(1:2),YATT_TITLE,(/'m2/s2'/))
END DO
ENDIF

IF (LHOOK) CALL DR_HOOK('INIT_OUTFN_FLAKE_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_OUTFN_FLAKE_n
