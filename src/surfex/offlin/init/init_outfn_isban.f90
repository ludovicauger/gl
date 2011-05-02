!###############################
MODULE MODI_INIT_OUTFN_ISBA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###############################
!
INTERFACE
!
   SUBROUTINE INIT_OUTFN_ISBA_n
   !
   END SUBROUTINE INIT_OUTFN_ISBA_n
!
END INTERFACE
!
END MODULE MODI_INIT_OUTFN_ISBA_n
!
!     ###############################
       SUBROUTINE INIT_OUTFN_ISBA_n
       USE PARKIND1, ONLY : JPRB
       USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################
!
!
!!****  *INIT_OUTFN_ISBA_n* -  create output files and defines variables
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
!!      F. Habets   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    07-03
!!      modified    11-03, by P. Le Moigne   *Meteo France*
!!      modified    05-04, by P. Le Moigne : surf_atm diagnostics moved at the
!!                                           right place
!!      modified    10-04, by P. Le Moigne : add new diagnostics
!!      modified    10-04, by P. Le Moigne : add Halstead coefficient
!!      modified     2008, by B. Decharme  : limit the number of diag
!!                                           Add floodplains diag
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------

USE MODD_IO_SURF_OL,       ONLY : NSTEP_OUTPUT 
USE MODD_ISBA_n,           ONLY : CPHOTO, CRUNOFF, CRAIN, LCANOPY, TSNOW, LFLOOD
USE MODD_DATA_COVER_PAR,   ONLY : NVEGTYPE
USE MODD_DIAG_ISBA_n,      ONLY : LCOEF, LSURF_VARS, LSURF_BUDGET, N2M, LPGD_FIX
USE MODD_DIAG_EVAP_ISBA_n
USE MODD_DIAG_MISC_ISBA_n ,ONLY : LSURF_MISC_BUDGET
USE MODD_ASSIM ,           ONLY : LASSIM, CASSIM
USE MODD_AGRI  ,           ONLY : LAGRIP

USE MODI_CREATE_FILE
USE MODI_DEF_VAR_NETCDF
USE MODI_READ_SURF

IMPLICIT NONE
include 'netcdf.inc'
!
!*       0.2   Declarations of local variables
!              -------------------------------
INTEGER, DIMENSION(3)            :: JDIM, IDDIM, IDIMS
CHARACTER(LEN=100), DIMENSION(3) :: YNAME_DIM
CHARACTER(LEN=100), DIMENSION(1) :: YATT_TITLE, YATT
CHARACTER(LEN=50)                :: YFILE
CHARACTER(LEN=3)                 :: YPAS, YLVL
CHARACTER(LEN=2)                 :: YLVLV
REAL                             :: ZTSTEP_OUTPUT, ZTSTEP_FORC
INTEGER                          :: IOUTPUT, IRET, INB_FORC, INI
INTEGER                          :: INPATCH, INLVLD, INLVLS, JLAYER, JVEG
INTEGER                          :: IFILE_ID
INTEGER                          :: ICANLVL

!
!-------------------------------------------------------------------------------

! 1. Compute output lenght dimension
!-----------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_OUTFN_ISBA_N',0,ZHOOK_HANDLE)
CALL GET_DIM_FULL_n(INI)
CALL GET_ISBA_CONF_n(INPATCH,INLVLD,INLVLS)
CALL GET_OFFLINE_CONF(ZTSTEP_OUTPUT)
!
!
ICANLVL = 6
!

! 2. define dimension length
!---------------------------
IDIMS(1)=INI
IDIMS(2)=INPATCH
IDIMS(3)=NSTEP_OUTPUT

! 3. define dimension name
!---------------------------
YNAME_DIM(1)='Number_of_points'
YNAME_DIM(2)='Number_of_Tile'
YNAME_DIM(3)='Number_of_time_step'

! 4. Create output file for prognostic variables
!----------------------------------------------------------
YFILE='ISBA_PROGNOSTIC.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE

YATT_TITLE(1)='Unit'
DO JLAYER=1,INLVLD
   WRITE(YPAS,'(i3)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
   CALL DEF_VAR_NETCDF(IFILE_ID,'TG'//YLVL,'Soil_temp_layer_'//YLVL ,IDDIM,YATT_TITLE,(/'Kelvin'/))
   CALL DEF_VAR_NETCDF(IFILE_ID,'WG'//YLVL,'Soil_liquid_layer_'//YLVL ,IDDIM,YATT_TITLE,(/'m3/m3'/))
   CALL DEF_VAR_NETCDF(IFILE_ID,'WGI'//YLVL,'Soil_ice'//YLVL ,IDDIM,YATT_TITLE,(/'m3/m3'/))
ENDDO
CALL DEF_VAR_NETCDF(IFILE_ID,'WR','Interception_reservoir',IDDIM,YATT_TITLE,(/'mm'/))
CALL DEF_VAR_NETCDF(IFILE_ID,'RESA','Aerodynamic_resistance',IDDIM,YATT_TITLE,(/'s/m'/))

DO JLAYER=1,INLVLS
   WRITE(YPAS,'(i3)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
   CALL DEF_VAR_NETCDF(IFILE_ID,'WSNOW_VEG'//YLVL,'Snow_Water_Equivelent_layer_'//YLVL ,IDDIM,YATT_TITLE,(/'Kg/m2'/))
   CALL DEF_VAR_NETCDF(IFILE_ID,'RSNOW_VEG'//YLVL,'Snow_density_layer_'//YLVL ,IDDIM,YATT_TITLE,(/'Kg/m3'/))
  IF (TSNOW%SCHEME=='3-L') THEN   
     CALL DEF_VAR_NETCDF(IFILE_ID,'TSNOW_VEG'//YLVL,'Snow_temperature_layer'//YLVL ,IDDIM,YATT_TITLE,(/'Kelvin'/))
     CALL DEF_VAR_NETCDF(IFILE_ID,'HSNOW_VEG'//YLVL,'Snow_heat_layer'//YLVL ,IDDIM,YATT_TITLE,(/'J/m2'/))
  ENDIF
ENDDO
CALL DEF_VAR_NETCDF(IFILE_ID,'ASNOW_VEG','Snow_albedo',IDDIM,YATT_TITLE,(/'-'/))

IF (CPHOTO /= 'NON') THEN
   CALL DEF_VAR_NETCDF(IFILE_ID,'AN','Net CO2 Assimilation',IDDIM,YATT_TITLE,(/'-'/))
   CALL DEF_VAR_NETCDF(IFILE_ID,'ANFM','Leaf CO2 Assimilation',IDDIM,YATT_TITLE,(/'-'/))
   CALL DEF_VAR_NETCDF(IFILE_ID,'ANDAY','Daily Net CO2 Assimilation',IDDIM,YATT_TITLE,(/'-'/))
ENDIF

IF (LCANOPY) THEN
JDIM(1)=IDDIM(1)
JDIM(2)=IDDIM(3)
DO JLAYER=1,ICANLVL
  WRITE(YLVLV,'(i2.2)') JLAYER
  CALL DEF_VAR_NETCDF(IFILE_ID,'ISBA_CAN_Z'//YLVLV,'Canopy height',JDIM(1:2),YATT_TITLE,(/'m'/))
  CALL DEF_VAR_NETCDF(IFILE_ID,'ISBA_CAN_U'//YLVLV,'Canopy wind',JDIM(1:2),YATT_TITLE,(/'m/s'/))
  CALL DEF_VAR_NETCDF(IFILE_ID,'ISBA_CAN_T'//YLVLV,'Canopy temp',JDIM(1:2),YATT_TITLE,(/'K'/))
  CALL DEF_VAR_NETCDF(IFILE_ID,'ISBA_CAN_Q'//YLVLV,'Canopy humidity',JDIM(1:2),YATT_TITLE,(/'kg/m3'/))
  CALL DEF_VAR_NETCDF(IFILE_ID,'ISBA_CAN_E'//YLVLV,'Canopy TKE',JDIM(1:2),YATT_TITLE,(/'m2/s2'/))
END DO
ENDIF

! 4. Create output file for fluxes values
!----------------------------------------------------------

YFILE='ISBA_DIAGNOSTICS.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE
YATT_TITLE(1)='Unit'
YATT      (1)='dimensionless'

JDIM(1)=IDDIM(1)
JDIM(2)=IDDIM(3)
JDIM(3)=IDDIM(2)

IF (LCOEF) THEN
   YATT='W/s2'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CD_ISBA'   ,'Drag_Coefficient_For_Momentum   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='W/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CH_ISBA'   ,'Drag_Coefficient_For_Heat       '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='W/s/K'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CE_ISBA'   ,'Drag_Coefficient_For_Evaporation'   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0_ISBA'   ,'Roughness_Length_For_Momentum'   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0H_ISBA'  ,'Roughness_Length_For_Heat'   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

IF (LSURF_VARS) THEN
   YATT='kg/kg'
   CALL DEF_VAR_NETCDF(IFILE_ID,'QS_ISBA'   ,'Surface_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

IF (N2M>0) THEN
   YATT='dimensionless'
   CALL DEF_VAR_NETCDF(IFILE_ID,'RI_ISBA'   ,'Averaged_Richardson_Number'     ,JDIM(1:2),YATT_TITLE,YATT) 
   YATT='K'
   CALL DEF_VAR_NETCDF(IFILE_ID,'T2M_ISBA' ,'2m_Temperature         '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='kg/kg'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Q2M_ISBA' ,'2m_Specific_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='(-)'
   CALL DEF_VAR_NETCDF(IFILE_ID,'HU2M_ISBA','2m_Relative_Humidity   '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'ZON10M_ISBA','10m_Zonal_wind       '   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'MER10M_ISBA','2m_Meridian_Wind     '   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

IF (LSURF_BUDGET) THEN
  CALL DEF_VAR_NETCDF(IFILE_ID,'RN_ISBA'     ,'Averaged_Net_Radiation'                                 ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'H_ISBA'      ,'Averaged_Sensible_Heat_Flux'                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LE_ISBA'     ,'Averaged_Latent_Heat_Flux  '                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUX_ISBA'  ,'Averaged_Ground_Heat_Flux  '                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'SWD_ISBA'    ,'Averaged_Downward_SW       '                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'SWU_ISBA'    ,'Averaged_Upward_SW         '                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LWD_ISBA'    ,'Averaged_Downward_LW       '                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LWU_ISBA'    ,'Averaged_Upward_LW         '                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'FMU_ISBA'    ,'Averaged_Zonal_Wind_Stress '                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'FMV_ISBA'    ,'Averaged_Merid_Wind_Stress '                            ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF

IF (LAGRIP .AND. (CPHOTO=='NIT' .OR. CPHOTO=='LAI' .OR. CPHOTO=='LST') ) THEN
  CALL DEF_VAR_NETCDF(IFILE_ID,'IRRISEUIL' ,'Irrigation_Threshold' ,IDDIM,YATT_TITLE,YATT)
  !DO JLAYER=1,INLVLD
  !   WRITE(YPAS,'(I3)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
  !   CALL DEF_VAR_NETCDF(IFILE_ID,'SWI'//YLVL,'Soil_Wetness_Index'//YLVL ,IDDIM,YATT_TITLE,(/'-'/))
  !   CALL DEF_VAR_NETCDF(IFILE_ID,'TSWI'//YLVL,'Total_SWI_(solid+liquid)'//YLVL ,IDDIM,YATT_TITLE,(/'-'/))
  !ENDDO
ENDIF

IF (LSURF_EVAP_BUDGET) THEN

  CALL DEF_VAR_NETCDF(IFILE_ID,'LEG'         ,'Ground_Evaporation_Heat_Flux'                             ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEGI'        ,'Soil_Ice_Sublimation'                                     ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEV'         ,'Vegetation_Evaporation_Heat_Flux'                         ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LES'         ,'Snow_Evaporation_Heat_Flux'                               ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LER'         ,'Canopy_Water_Interception_Evaporation'                    ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LETR'        ,'Vegetation_Evapotranspiration'                            ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'EVAP'        ,'Evapotranspiration'                                       ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'DRAIN'       ,'Soil_Drainage_Flux'                                       ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'RUNOFF'      ,'Supersaturation_Runoff'                                   ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'HORTON'      ,'Horton_Surface_Runoff'                                    ,IDDIM,YATT_TITLE,YATT)  
  CALL DEF_VAR_NETCDF(IFILE_ID,'DRIVEG'      ,'Dripping_from_the_vegetation_reservoir'                  ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'SNOMLT'      ,'Snow_melt_flux'                                          ,IDDIM,YATT_TITLE,YATT)
  IF(LFLOOD)THEN
  CALL DEF_VAR_NETCDF(IFILE_ID,'IFLOOD'      ,'Floodplains_infiltration'                                ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'PFLOOD'      ,'Precipitation_intercepted_by_the_floodplains'            ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEF'         ,'Floodplains_evaporation'                                 ,IDDIM,YATT_TITLE,YATT)
  ENDIF
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEG_ISBA'    ,'Averaged_Ground_Evaporation_Heat_Flux'                    ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEGI_ISBA'   ,'Averaged_Soil_Ice_Sublimation'                            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEV_ISBA'    ,'Averaged_Vegetation_Evaporation_Heat_Flux'                ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LES_ISBA'    ,'Averaged_Snow_Evaporation_Heat_Flux'                      ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LER_ISBA'    ,'Averaged_Canopy_Water_Interception_Evaporation'           ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LETR_ISBA'   ,'Averaged_Vegetation_Evapotranspiration'                   ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'EVAP_ISBA'   ,'Averaged_Evapotranspiration'                              ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'DRAIN_ISBA'  ,'Averaged_Soil_Drainage_Flux'                              ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'RUNOFF_ISBA' ,'Averaged_Supersaturation_Runoff'                          ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'HORTON_ISBA' ,'Averaged_Horton_Surface_Runoff'                           ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'DRIVEG_ISBA'  ,'Averaged_Dripping_from_the_vegetation_reservoir'        ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'SNOMLT_ISBA'  ,'Averaged_Snow_melt_flux'                                ,JDIM(1:2),YATT_TITLE,YATT)
  IF(LFLOOD)THEN
  CALL DEF_VAR_NETCDF(IFILE_ID,'IFLOOD_ISBA'  ,'Averaged_Floodplains_infiltration'                      ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'PFLOOD_ISBA'  ,'Averaged_Precipitation_intercepted_by_the floodplains'  ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEF_ISBA'     ,'Averaged_Floodplains_evaporation'                       ,JDIM(1:2),YATT_TITLE,YATT)
  ENDIF
ENDIF

IF (LSURF_BUDGET) THEN

  CALL DEF_VAR_NETCDF(IFILE_ID,'H_PATCH'         ,'Sensible_Heat_Flux'                          ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LE_PATCH'        ,'Latent_Heat_Flux'                            ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUX_PATCH'     ,'Ground_Heat_Flux'                            ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'RN_PATCH'        ,'Net_Radiation'                               ,IDDIM,YATT_TITLE,YATT)

ENDIF


IF (LSURF_MISC_BUDGET) THEN

  YATT      (1)='-'
  CALL DEF_VAR_NETCDF(IFILE_ID,'HV_ISBA'      ,'Halstead_coefficient                  '                  ,JDIM(1:2),YATT_TITLE,YATT)
  YATT      (1)='m'
  CALL DEF_VAR_NETCDF(IFILE_ID,'Z0REL'        ,'Output_Z0REL'                                            ,JDIM(1:1),YATT_TITLE,YATT)

  DO JLAYER=1,INLVLD
     WRITE(YPAS,'(I3)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'SWI_ISBA'//YLVL,'Soil_Wetness_Index'//YLVL ,JDIM(1:2),YATT_TITLE,(/'-'/))
     CALL DEF_VAR_NETCDF(IFILE_ID,'TSWI_ISBA'//YLVL,'Total_SWI_(liquid+solid)'//YLVL ,JDIM(1:2),YATT_TITLE,(/'-'/))
     CALL DEF_VAR_NETCDF(IFILE_ID,'SWI'//YLVL,'Soil_Wetness_Index'//YLVL ,IDDIM,YATT_TITLE,(/'-'/))
     CALL DEF_VAR_NETCDF(IFILE_ID,'TSWI'//YLVL,'Total_SWI_(liquid+solid)'//YLVL ,IDDIM,YATT_TITLE,(/'-'/))
  ENDDO

  YATT      (1)='-'
  CALL DEF_VAR_NETCDF(IFILE_ID,'PSNG_ISBA'      ,'Snow_frac_over_ground      '                  ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'PSNV_ISBA'      ,'Snow_frac_over_veg         '                  ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'PSN_ISBA '      ,'Snow_fraction              '                  ,JDIM(1:2),YATT_TITLE,YATT)
  
  CALL DEF_VAR_NETCDF(IFILE_ID,'TALB_ISBA'      ,'Surface total albedo       '                  ,JDIM(1:2),YATT_TITLE,YATT)

  DO JVEG=1,NVEGTYPE
     WRITE(YPAS,'(i2)') JVEG 
     YLVLV=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'VEGTYPE_P'//YLVLV,'fraction_of_vegetation_type_'//YLVLV ,IDDIM(1:2),YATT_TITLE,(/'-'/))
  ENDDO

  IF(CRUNOFF=='SGH ')THEN
    YATT (1)='-'
    CALL DEF_VAR_NETCDF(IFILE_ID,'FSAT_ISBA'      ,'Topmodel_saturated_grid-cell_fraction_(SGH)'   ,JDIM(1:2),YATT_TITLE,YATT) 
    CALL DEF_VAR_NETCDF(IFILE_ID,'FWET_ISBA'      ,'Diagnostic_wetland_grid-cell_fraction_(SGH)'   ,JDIM(1:2),YATT_TITLE,YATT)  
    YATT (1)='m'
    CALL DEF_VAR_NETCDF(IFILE_ID,'WATERTABLED'    ,'Diagnostic_water_table_depth_(SGH)'            ,JDIM(1:2),YATT_TITLE,YATT)  
  ENDIF 
  IF(CRAIN=='SGH ')THEN
    YATT (1)='-'
    CALL DEF_VAR_NETCDF(IFILE_ID,'MUF_ISBA'       ,'Fraction_of_rainfall_reaching_the ground_(SGH)',JDIM(1:2),YATT_TITLE,YATT)  
  ENDIF  

  IF (CPHOTO /= 'NON') THEN
    CALL DEF_VAR_NETCDF(IFILE_ID,'GPP','Gross Primary Production',IDDIM,YATT_TITLE,(/'-'/))
    CALL DEF_VAR_NETCDF(IFILE_ID,'RDK','Dark Respiration        ',IDDIM,YATT_TITLE,(/'-'/))
  ENDIF

  IF(LFLOOD)THEN
    YATT      (1)='-'
    CALL DEF_VAR_NETCDF(IFILE_ID,'FFG_ISBA'      ,'flood_frac_over_ground      '                  ,JDIM(1:2),YATT_TITLE,YATT)
    CALL DEF_VAR_NETCDF(IFILE_ID,'FFV_ISBA'      ,'flood_frac_over_veg         '                  ,JDIM(1:2),YATT_TITLE,YATT)
    CALL DEF_VAR_NETCDF(IFILE_ID,'FF_ISBA '      ,'flood_fraction              '                  ,JDIM(1:2),YATT_TITLE,YATT)
    YATT (1)='-'
    CALL DEF_VAR_NETCDF(IFILE_ID,'FFLOOD_ISBA'  ,'Potential_floodplain_grid-cell_fraction'   ,JDIM(1:2),YATT_TITLE,YATT) 
    YATT (1)='m'
    CALL DEF_VAR_NETCDF(IFILE_ID,'HF_ISBA'      ,'Floodplain_height'               ,JDIM(1:2),YATT_TITLE,YATT)
    YATT (1)='kg/m2/s'
    CALL DEF_VAR_NETCDF(IFILE_ID,'IPF_ISBA'     ,'Potential_floodplain_infiltration',JDIM(1:2),YATT_TITLE,YATT) 
  ENDIF
  
ENDIF

IF (LSURF_BUDGETC) THEN

  YFILE='ISBA_DIAG_CUMUL.OUT.nc'
  CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
  !PRINT*,'  CREATING : ',YFILE
  YATT_TITLE(1)='Unit'
  YATT      (1)='dimensionless'

  JDIM(1)=IDDIM(1)
  JDIM(2)=IDDIM(3)
  JDIM(3)=IDDIM(2)



  CALL DEF_VAR_NETCDF(IFILE_ID,'RNC'         ,'Cumulated_Net_Radiation'                                  ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'HC'          ,'Cumulated_Sensible_Heat_Flux'                             ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEC'         ,'Cumulated_Latent_Heat_Flux'                               ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUXC'      ,'Cumulated_Ground_Heat_Flux'                               ,IDDIM,YATT_TITLE,YATT)

  CALL DEF_VAR_NETCDF(IFILE_ID,'LEGC'        ,'Cumulated_Ground_Evaporation_Heat_Flux'                   ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEGIC'       ,'Cumulated_Soil_Ice_Sublimation'                           ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEVC'        ,'Cumulated_Vegetation_Evaporation_Heat_Flux'               ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LESC'        ,'Cumulated_Snow_Evaporation_Heat_Flux'                     ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LERC'        ,'Cumulated_Canopy_Water_Interception_Evaporation'          ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LETRC'       ,'Cumulated_Vegetation_Evapotranspiration'                  ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'EVAPC'       ,'Cumulated_Evapotranspiration'                             ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'DRAINC'      ,'Cumulated_Soil_Drainage_Flux'                             ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'RUNOFFC'     ,'Cumulated_Supersaturation_Runoff'                         ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'HORTONC'     ,'Cumulated_Horton_Runoff'                                  ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'DRIVEGC'     ,'Cumulated_Dripping_from_the_vegetation_reservoir'        ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'SNOMLTC'     ,'Cumulated_Snow_melt_flux'                                ,IDDIM,YATT_TITLE,YATT)
  IF(LFLOOD)THEN
  CALL DEF_VAR_NETCDF(IFILE_ID,'IFLOODC'     ,'Cumulated_Floodplains_infiltration'                      ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'PFLOODC'     ,'Cumulated_Precipitation_intercepted_by_the_floodplains'  ,IDDIM,YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEFC'        ,'Cumulated_Floodplains_evaporation'                       ,IDDIM,YATT_TITLE,YATT)
  ENDIF
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEGC_ISBA'   ,'Averaged_Cumulated_Ground_Evaporation_Heat_Flux'          ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEGIC_ISBA'  ,'Averaged_Cumulated_Soil_Ice_Sublimation'                  ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEVC_ISBA'   ,'Averaged_Cumulated_Vegetation_Evaporation_Heat_Flux'      ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LESC_ISBA'   ,'Averaged_Cumulated_Snow_Evaporation_Heat_Flux'            ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LERC_ISBA'   ,'Averaged_Cumulated_Canopy_Water_Interception_Evaporation' ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LETRC_ISBA'  ,'Averaged_Cumulated_Vegetation_Evapotranspiration'         ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'EVAPC_ISBA'  ,'Averaged_Cumulated_Evapotranspiration'                    ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'DRAINC_ISBA' ,'Averaged_Cumulated_Soil_Drainage_Flux'                    ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'RUNOFFC_ISBA','Averaged_Cumulated_Supersaturation_Runoff'                ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'HORTONC_ISBA','Averaged_Cumulated_Horton_Surface_Runoff'                 ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'DRIVEGC_ISBA','Averaged_Dripping_from_the_vegetation_reservoir'          ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'SNOMLTC_ISBA','Averaged_Cumulated_Snow_melt_flux'                        ,JDIM(1:2),YATT_TITLE,YATT)
  IF(LFLOOD)THEN
  CALL DEF_VAR_NETCDF(IFILE_ID,'IFLOODC_ISBA','Averaged_Cumulated_Floodplains_infiltration'              ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'PFLOODC_ISBA','Averaged_Cumulated_Precip_intercepted_by_the_floodplains' ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEFC_ISBA'   ,'Averaged_Cumulated_Floodplains_evaporation'               ,JDIM(1:2),YATT_TITLE,YATT)
  ENDIF 
  CALL DEF_VAR_NETCDF(IFILE_ID,'RNC_ISBA'    ,'Averaged_Cumulated_Net_Radiation'                         ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'HC_ISBA'     ,'Averaged_Cumulated_Sensible_Heat_Flux'                    ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'LEC_ISBA'    ,'Averaged_Cumulated_Latent_Heat_Flux'                      ,JDIM(1:2),YATT_TITLE,YATT)
  CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUXC_ISBA' ,'Averaged_Cumulated_Ground_Heat_Flux'                      ,JDIM(1:2),YATT_TITLE,YATT)

ENDIF


! 6. Create file for vegetation parameter values
!----------------------------------------------------------

IF(LASSIM) THEN
   IF(CASSIM=='PLUS ') THEN
      YFILE='ISBA_VEG_EVOLUTION_P.OUT.nc'
      CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
      YATT_TITLE(1)='Unit'
      YATT      (1)='dimensionless'
      CALL DEF_VAR_NETCDF(IFILE_ID,'LAIp'   ,'Output_LAI_ISBA' ,IDDIM,YATT_TITLE,YATT)
   ELSEIF(CASSIM=='AVERA') THEN
      YFILE='ISBA_VEG_EVOLUTION_A.OUT.nc'
      CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
      YATT_TITLE(1)='Unit'
      YATT      (1)='dimensionless'
      CALL DEF_VAR_NETCDF(IFILE_ID,'LAIa'   ,'Output_LAI_ISBA' ,IDDIM,YATT_TITLE,YATT)
   ELSEIF(CASSIM=='2DVAR') THEN
      YFILE='ISBA_VEG_EVOLUTION.OUT.nc'
      CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
      YATT_TITLE(1)='Unit'
      YATT      (1)='dimensionless'
      CALL DEF_VAR_NETCDF(IFILE_ID,'LAI'   ,'Output_LAI_ISBA' ,IDDIM,YATT_TITLE,YATT)
   ENDIF
ELSE
   YFILE='ISBA_VEG_EVOLUTION.OUT.nc'
   CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
   !PRINT*,'  CREATING : ',YFILE
   YATT_TITLE(1)='Unit'
   YATT      (1)='dimensionless'
   
   CALL DEF_VAR_NETCDF(IFILE_ID,'VEG'         ,'Output_vegetation_fraction'         ,IDDIM,YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'LAI'         ,'Output_LAI_ISBA'                    ,IDDIM,YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0VEG'       ,'Roughness_Length_Vegetation'        ,IDDIM,YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'PATCH'       ,'Fraction_Of_Patch'                  ,IDDIM(1:2),YATT_TITLE,YATT)

   IF(LPGD_FIX)THEN   
   CALL DEF_VAR_NETCDF(IFILE_ID,'EMIS_ISBA'   ,'Emissivity_Of_Vegetation'           ,IDDIM,YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'RSMIN'       ,'Minimal_Stomatal_Resistance'        ,IDDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'GAMMA'       ,'Coefficient_Computation_Rsmin'      ,IDDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'CV'          ,'Vegetal_Thermal_Inertia'            ,IDDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'RGL'         ,'Max_Solar_Radiation_Photosynthesis' ,IDDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'WRMAX_CF'    ,'Coefficient_Max_Water_Interception' ,IDDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'ALBNIR_SOIL' ,'Output_ALBNIR_SOIL'                 ,IDDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'ALBVIS_SOIL' ,'Output_ALBVIS_SOIL'                 ,IDDIM(1:2),YATT_TITLE,YATT)
   END IF

   IF (LAGRIP .AND. (CPHOTO=='NIT' .OR. CPHOTO=='LAI' .OR. CPHOTO=='LST') ) THEN
      CALL DEF_VAR_NETCDF(IFILE_ID,'WATSUP' ,'Water_Supply_Irrigation' ,IDDIM,YATT_TITLE,YATT)
      CALL DEF_VAR_NETCDF(IFILE_ID,'IRRIG'  ,'Fraction_Of_Irrigated_Vegetation' ,IDDIM,YATT_TITLE,YATT)
      !CALL DEF_VAR_NETCDF(IFILE_ID,'SEED'  ,'Seeding_Date' ,IDDIM,YATT_TITLE,YATT)
      !CALL DEF_VAR_NETCDF(IFILE_ID,'REAP'  ,'Reaping_Date' ,IDDIM,YATT_TITLE,YATT)
   END IF

ENDIF

IF (LHOOK) CALL DR_HOOK('INIT_OUTFN_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_OUTFN_ISBA_n
