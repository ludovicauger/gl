
!###############################
MODULE MODI_INIT_OUTFN_TEB_n
!###############################
!
INTERFACE
!
   SUBROUTINE INIT_OUTFN_TEB_n
   !
   END SUBROUTINE INIT_OUTFN_TEB_n
!
END INTERFACE
!
END MODULE MODI_INIT_OUTFN_TEB_n
!
!     ###############################
       SUBROUTINE INIT_OUTFN_TEB_n
!     ###############################
!
!
!!****  *INIT_OUTFN_TEB_n* -  create output files and defines variables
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
!
USE MODD_DIAG_SURF_ATM_n,ONLY : LSELECT
!
USE MODD_OL_FILEID,       ONLY : XVAR_TO_FILEOUT, XID, XOUT
USE MODD_IO_SURF_OL,      ONLY : NSTEP_OUTPUT
USE MODD_DIAG_TEB_n
USE MODD_TEB_n,           ONLY: NROOF_LAYER, NROAD_LAYER, NWALL_LAYER, XZ0_TOWN, XTI_BLD, TTIME
USE MODD_TEB_CANOPY_n,    ONLY: NLVL
USE MODD_DIAG_MISC_TEB_n ,ONLY : LSURF_MISC_BUDGET, XQF_BLD,      &
                                  XFLX_BLD, XQF_TOWN, XDQS_TOWN,   &
                                  XTI_BLD_EQ,XQF_BLDWFR,XTI_BLDWFR,&
                                  XH_WALL,XH_ROOF,XH_ROAD 

USE MODI_GET_DATE_OL
USE MODI_FILL_ID_OL
USE MODI_CREATE_FILE
USE MODI_DEF_VAR_NETCDF
USE MODI_READ_SURF

USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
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
CHARACTER(LEN=3)                 :: YPAS, YLVL
CHARACTER(LEN=40),DIMENSION(1)   :: HDATE
INTEGER                          :: JLAYER
INTEGER                          :: IFILE_ID
INTEGER                          :: JRET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!
!-------------------------------------------------------------------------------

! 1. Compute output lenght dimension
!-----------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_INIT_OUTFN_TEB_N:INIT_OUTFN_TEB_N',0,ZHOOK_HANDLE)
CALL GET_DIM_FULL_n(INI)
CALL GET_OFFLINE_CONF(ZTSTEP_OUTPUT)

! 2. define dimension length
!---------------------------
IDIMS(1)=INI
IDIMS(2)=NF_UNLIMITED

! 3. define dimension name
!---------------------------
YNAME_DIM(1)='Number_of_points'
YNAME_DIM(2)='time'

CALL GET_DATE_OL(TTIME,HDATE(1))

! 4. Create output file for fluxes values
!----------------------------------------------------------

IF (ALLOCATED(XVAR_TO_FILEOUT)) DEALLOCATE(XVAR_TO_FILEOUT)
IF (ALLOCATED(XID)) DEALLOCATE(XID)
ALLOCATE(XVAR_TO_FILEOUT(0))
ALLOCATE(XID(0))
XOUT=0

YFILE='TEB_DIAGNOSTICS.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE
YATT_TITLE(1)='units'
YATT      (1)='-'

JDIM(1)=IDDIM(1)
JDIM(2)=IDDIM(2)

CALL DEF_VAR_NETCDF(IFILE_ID,'time','',IDDIM(2:2),YATT_TITLE,HDATE)

IF (LSURF_MISC_BUDGET) THEN
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0_TOWN'  ,'Town_Rougness_Length'                      ,JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XQF_BLD'  ,'Domestic_heating',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XQF_BLDWFR'  ,'Domestic_heating',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XFLX_BLD'  ,'Heat flux from bld',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XQF_TOWN' ,'Anthropogenic heat',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XDQS_TOWN'  ,'Storage',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XTI_BLD'  ,'Internal bld T',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XTI_BLD_EQ'  ,'Internal bld T without heating',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XTI_BLDWFR'  ,'Internal bld T without heating',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XH_WALL'  ,'Wall sensible heat flux',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XH_ROOF'  ,'Roof sensible heat flux',JDIM(1:2),YATT_TITLE,YATT)
   CALL DEF_VAR_NETCDF(IFILE_ID,'XH_ROAD'  ,'Road sensible heat flux',JDIM(1:2),YATT_TITLE,YATT)
ENDIF
!
IF (LCOEF)  THEN
   YATT='W/s2'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CD_TEB'   ,'Drag_Coefficient_For_Momentum   '   ,IDDIM,YATT_TITLE,YATT)
   YATT='W/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CH_TEB'   ,'Drag_Coefficient_For_Heat       '   ,IDDIM,YATT_TITLE,YATT)
   YATT='W/s/K'
   CALL DEF_VAR_NETCDF(IFILE_ID,'CE_TEB'   ,'Drag_Coefficient_For_Evaporation'   ,IDDIM,YATT_TITLE,YATT)
   YATT='m'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0_TEB'   ,'Roughness_Length_For_Momentum'   ,JDIM(1:2),YATT_TITLE,YATT)
   YATT='m'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Z0H_TEB'  ,'Roughness_Length_For_Heat'   ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF
!
IF (LSURF_VARS) THEN
   YATT='kg/kg'
   CALL DEF_VAR_NETCDF(IFILE_ID,'QS_TEB'   ,'Surface_Humidity   '   ,IDDIM,YATT_TITLE,YATT)
ENDIF
!
IF (N2M>0) THEN
   YATT='K'
   CALL DEF_VAR_NETCDF(IFILE_ID,'T2M_TEB' ,'2m_Temperature         '   ,IDDIM,YATT_TITLE,YATT)
   YATT='kg/kg'
   CALL DEF_VAR_NETCDF(IFILE_ID,'Q2M_TEB' ,'2m_Specific_Humidity   '   ,IDDIM,YATT_TITLE,YATT)
   YATT='(-)'
   CALL DEF_VAR_NETCDF(IFILE_ID,'HU2M_TEB','2m_Relative_Humidity   '   ,IDDIM,YATT_TITLE,YATT)
   YATT='m/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'ZON10M_TEB','10m_Zonal_wind       '   ,IDDIM,YATT_TITLE,YATT)
   YATT='m/s'
   CALL DEF_VAR_NETCDF(IFILE_ID,'MER10M_TEB','2m_Meridian_Wind     '   ,IDDIM,YATT_TITLE,YATT)
ENDIF

IF (N2M>0) THEN
   YATT='-'
  CALL DEF_VAR_NETCDF(IFILE_ID,'RI_TEB'   ,'Averaged_Richardson_Number'                ,JDIM(1:2),YATT_TITLE,YATT)
ENDIF
!
YATT      (1)='W/m2'
CALL DEF_VAR_NETCDF(IFILE_ID,'RN_TEB'   ,'Averaged_Net_Radiation'                    ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'H_TEB'    ,'Averaged_Sensible_Heat_Flux'               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LE_TEB'   ,'Averaged_Latent_Heat_Flux  '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUX_TEB','Averaged_Ground_Heat_Flux  '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'SWD_TEB'  ,'Averaged_Downward_SW       '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'SWU_TEB'  ,'Averaged_Upward_SW         '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LWD_TEB'  ,'Averaged_Downward_LW       '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'LWU_TEB'  ,'Averaged_Upward_LW         '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'FMU_TEB'  ,'Averaged_Zonal_Wind_Stress '               ,JDIM(1:2),YATT_TITLE,YATT)
CALL DEF_VAR_NETCDF(IFILE_ID,'FMV_TEB'  ,'Averaged_Merid_Wind_Stress '               ,JDIM(1:2),YATT_TITLE,YATT)
!
JRET=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
CALL FILL_ID_OL(IFILE_ID)

!YFILE='TEB_DIAG_CUMUL.OUT.nc'
!CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE
!YATT_TITLE(1)='units'
!YATT      (1)='dimensionless'

!JDIM(1)=IDDIM(1)
!JDIM(2)=IDDIM(2)

!CALL DEF_VAR_NETCDF(IFILE_ID,'time','',IDDIM(2:2),YATT_TITLE,HDATE)

!CALL DEF_VAR_NETCDF(IFILE_ID,'RNC_TEB'  ,'Averaged_Cumulated_Net_Radiation'        ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'HC_TEB'   ,'Averaged_Cumulated_Sensible_Heat_Flux'   ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'LEC_TEB'  ,'Averaged_Cumulated_Latent_Heat_Flux'     ,JDIM(1:2),YATT_TITLE,YATT)
!CALL DEF_VAR_NETCDF(IFILE_ID,'GFLUXC_TEB','Averaged_Cumulated_Ground_Heat_Flux'    ,JDIM(1:2),YATT_TITLE,YATT)
!
!JRET=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
!CALL FILL_ID_OL(IFILE_ID)

! 5. Create output file for prognostic and semi-pronostic variable in teb
!------------------------------------------------------------------------

YFILE='TEB_PROGNOSTIC.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE
YATT_TITLE(1)='units'

! 5.1 Temperatures
  YATT(1) = 'K'

  CALL DEF_VAR_NETCDF(IFILE_ID,'time','',IDDIM(2:2),YATT_TITLE,HDATE)

! Roof temperatures
  DO JLAYER=1,NROOF_LAYER
     WRITE(YPAS,'(I3)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'T_ROOF'//YLVL,'Roof_Temperature_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO
! Road temperatures
  DO JLAYER=1,NROAD_LAYER
     WRITE(YPAS,'(I3)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'T_ROAD'//YLVL,'Road_Temperature_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO
! Wall temperatures
  DO JLAYER=1,NWALL_LAYER
     WRITE(YPAS,'(I3)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'T_WALL'//YLVL,'Wall_Temperature_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO
! Internal building temperature
  CALL DEF_VAR_NETCDF(IFILE_ID,'TI_BLD','Internal_Building_Temperature',IDDIM,YATT_TITLE,YATT)

! Deep road temperature
  CALL DEF_VAR_NETCDF(IFILE_ID,'TI_ROAD','Deep_Road_Temperature',IDDIM,YATT_TITLE,YATT)

! 5.2 Water contents
  YATT(1) = 'kg/m2'

! Roof water content
   CALL DEF_VAR_NETCDF(IFILE_ID,'WS_ROOF','Roof_Water_Content_Layer' ,IDDIM,YATT_TITLE,YATT)

! Road water content
   CALL DEF_VAR_NETCDF(IFILE_ID,'WS_ROAD','Road_Water_Content_Layer' ,IDDIM,YATT_TITLE,YATT)

! 5.3 semi pronostic variables

! temperature of canyon air
  YATT(1) = 'K'
  CALL DEF_VAR_NETCDF(IFILE_ID,'T_CANYON','Canyon_Air_Temperature',IDDIM,YATT_TITLE,YATT)

! humidity of canyon air
  YATT(1) = 'kg/kg'
  CALL DEF_VAR_NETCDF(IFILE_ID,'Q_CANYON','Canyon_Air_Humidity',IDDIM,YATT_TITLE,YATT)

  JRET=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
  CALL FILL_ID_OL(IFILE_ID)


! 6. Create output file for prognostic variables in teb canopy
!------------------------------------------------------------------------

YFILE='TEB_CANOPY.OUT.nc'
CALL CREATE_FILE(YFILE,IDIMS,YNAME_DIM,IFILE_ID,IDDIM)
!PRINT*,'  CREATING : ',YFILE
YATT_TITLE(1)='units'

! 6.1 Heights
  YATT(1) = 'm'

  CALL DEF_VAR_NETCDF(IFILE_ID,'time','',IDDIM(2:2),YATT_TITLE,HDATE)

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'TEB_CAN_Z'//YLVL,'Height_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

  ! 6.2 Wind
  YATT(1) = 'm/s'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'TEB_CAN_U'//YLVL,'Wind_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

  ! 6.3 Temperature
  YATT(1) = 'K'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'TEB_CAN_T'//YLVL,'Temperature_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

  ! 6.4 Temperature
  YATT(1) = 'kg/m3'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'TEB_CAN_Q'//YLVL,'Humidity_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

  ! 6.5 Turbulence
  YATT(1) = 'm2/s2'

  DO JLAYER=1,NLVL
     WRITE(YPAS,'(I2.2,1X)') JLAYER ; YLVL=ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
     CALL DEF_VAR_NETCDF(IFILE_ID,'TEB_CAN_E'//YLVL,'TKE_of_canopy_Layer_'//YLVL ,IDDIM,YATT_TITLE,YATT)
  END DO

  JRET=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
  CALL FILL_ID_OL(IFILE_ID)
  IF (LHOOK) CALL DR_HOOK('MODI_INIT_OUTFN_TEB_N:INIT_OUTFN_TEB_N',1,ZHOOK_HANDLE)


END SUBROUTINE INIT_OUTFN_TEB_n
