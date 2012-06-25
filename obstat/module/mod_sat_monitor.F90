! Module for reading satellite feedback, extracting monitoring info into files
!-------------------------------------------------------------------------------

MODULE mod_sat_monitor

!-------------------------------------------------------------------------------
!
!
! Description:
!    The module contains the subroutines for the satellite data monitoring 
!    sat_monitor, including setup routines, cracking/reading feedback or ODB
!    quality control of different types of data at different levels,
!    computing statistics and output of statistics to netCDF files.
!    
!    Satellites/instruments/satellite products treated :
!      NOAA  : HIRS
!              (MSU)
!              AMSU
!              SSU
!      DMSP  : SSMI
!      GEOS  : METEOSAT, GOES
!      OZONE : TOMS, GOME, SBUV, MIPAS, GOMOS, SCIAMACHY, MSG-8/9
!      AMVs  : MET-5/7,GOES-8/10,GMS-5,MODIS-winds, all comp_methods
!      AQUA  : AMSU-A, AIRS (324 channel subset)
!
!    Subroutines :
!      init_var           : initialize variables and set defaults for namelist
!      init_sat_info_files: determine satellite and file names
!      alloc_init         : allocate fields
!      set_lev_boundaries : set default values for output layers for O3, TEMP, PWC, AMV and GPSRO
!      uv2df_switch       : convert between (u,v) and (ff,dd)
!
!      fbdatin_radiance : input of METEOSAT, HIRS, AMSU radiances from cracked fb
!      fbdatin_o3       : input of O3 data from fb files
!      fbdatin_pwc      : input of Water vapour data from fb files
!      fbdatin_temp     : input of temp data from fb files
!      odb_datin_amv    : input of AMVs from cracked ODB
!      odb_datin_scatt  : input of SCATs from cracked ODB
!      odb_datin_hsris  : input of AIRS/IASI radiances from ODB 
!      odb_datin_tcwv   : input of Total Column Water Vapour from ODB
!      odb_datin_slmoist : input of Soil Moisture from ODB
!      odb_datin_dmsprainy: input of rain affected radiances
!      odb_datin_gpsro  : input of GPS Radio Occulation data from cracked ODB
!      read_bcor_ext    : subroutine to read external bias correction : not fully tested
!                         for satellites other than GEOS, use at your own risk...
!
!      qc1_rad_ir       : basic qc (nonsense values?) for IR radiances
!      qc1_rad_mw       : basic qc (nonsense values?) for (rain affected) MW radiances
!      qc1_o3           : basic qc (nonsense values?) for O3 data  
!      qc1_pwc          : basic qc (nonsense values?) for water vapour data
!      qc1_temp         : basic qc (nonsense values?) for temp data
!      qc1_tcwv		: basic qc (nonsense values?) for Total Column Water Vapour data
!      qc1_gpsro	: basic qc (nonsense values?) for GPS Radio Occultation data
!      satqc_hirs       : cloud check for HIRS data (check using all HIRS LW as in IFS)
!      satqc_hirs_win   : cloud check for HIRS data (HIRS-8 channel check)
!      satqc_amsu       : rain check for AMSU-A/B data
!      satqc_csr        : additional quality checks for clear sky radiances
!      satqc_amv        : additional quality checks for AMVs
!      satqc_scatt      : additional quality checks for SCATs
!      satqc_hsris      : additional quality checks for high spectral resolution infrared sounding instruments (AIRS/IASI) 
!      satqc_o3         : additional quality checks for O3
!      satqc_pwc        : additional quality checks for water vapour
!      satqc_temp       : additional quality checks for temp
!      satqc_ssmi       : additional quality checks for SSM/I
!      satqc_tcwv	: additional quality checks for rain affected microwave data (radiances and TCWV)
!      satqc_slmois	: additional quality checks for soil moisture data 
!      satqc_gpsro	: additional quality checks for GPS Radio Occultation data
!
!      add_alldata_flag : sum up the alldata_flags (regardless of qc)
!      add_hist         : bin data into areas for history file output
!      add_geo          : add up/average data onto gridded fields
!      add_hov          : calculate zonal mean fields for hovmoeller plots
!
!      out_scatter      : write fields to ASCII file for scatter plots 
!      out_geo_nc       : output of geo fields to netCDF file
!      out_hov_nc       : output of hovmoeller fields to netCDF file
!      out_hist_nc      : output of flags to history file netCDF file
!    
! Authors : Christina Ko"pken, stc@ecmwf.int
!           Antje Dethof, std@ecmwf.int
!           Niels Bormann, str@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001007   Christina Ko"pken
!            200010??   Antje Dethof
!            20010625   Niels Bormann: Introduced "mode" to replace "l_o3.." 
!                         switches, introduced AMVs and "obs_data" structure
!                         with nobs, made pres_t/b user-defined for AMVs,
!                         new routines odb_datin_amv, uv2df_switch
!            20010712   Christina K"opken: introduction of l_bcor_ext to use 
!                         bias correction not from FB but from external source
!            20010901   Christina K"opken: introduction of NOAA, HIRS, AMSU
!            20010903   Christina K"opken: introduction of option for selection
!                          of quality control levels in sat_monitor (sat_qc)
!            20011108   Niels Bormann: Altered time things, allowing more 
!                          flexible control of monitoring interval through
!                          lgeo_tslot & tslot_h. Adjusted all reading & output
!                          routines accordingly.
!            20011119   Christina K"opken: introduction of GOES data
!            20011120   Antje Dethof: Introduced call to ECLIB routines HOURDIFF and HOURINCR
!            20011214   Christina K"opken: change variable name class to class_sat
!                           to avoid confusion
!            20020201   Niels Bormann: Port to IMB/rs6000, ODB static linking
!            20020408   Antje Dethof: Remove time check for time increment in 
!                                                       out_hist_nc and out_hov_nc
!            20020413   Christina Koepken: apply basic rain check for AMSU-A
!                           to channels 9-14 only 
!            20020418   Niels Bormann: Binary scat files for AMVs (for pvwave)
!
!            20020520   Niels Bormann: New binary files from ODB for AMVs 
!                           (routine odb_datin_amv2)
!            20020715   Christina Koepken: introduce NOAA-17, MSG
!                           new HIRS cloud detection, new GOES-satqc-flag 5
!                           (both cloud checks similar to IFS treatments)
!            20020820   Christina Koepken: change cloud check AMSU-B     
!                           introduce possibility for external scan&bias
!                           correction for NOAA (HIRS, AMSU-A,-B)
!            20020704   Antje Dethof: Included mode PWC and TEMP, to account for
!                       satellite retrievals of integrated water vapour and
!                       temperature from ENVISAT (GOMOS,MIPAS) and UARS (MLS).
!                       New reading routines and qc routines.
!            20030205   Pauline Butterworth: Include satqc_ssmi.
!            20030613   Jonathan Smith  Add in AIRS types
!            20030724   Gerald v/d Grijn: Introduced AMSU-A onboard Aqua (mode=NOAA)
!            20031104   Matthew Szyndel: Revise MSG setup
!            20040722	Gerald van der Grijn: expver, class_sat, file_in, mode LEN=80 --> LEN=120
!            20040728   Gerald van der Grijn: Add mode EARS
!            20040729   Antje Dethof: Add new mode 'o3knmi'
!            20041102   Antje Dethof: Introduce layers for MLS (Aura) data
!            20050127   Gerald van der Grijn: added flag dimension in hov and geo netCDF file.
!            200503	Gerald van der Grijn: Added mode 'tcwv' (Total Column Water Vapour)
!            200504     Gerald van der Grijn: Added mode 'dmsprainy' (rain affected radiances from DMSP)
!            200508     Vanda Costa Bechtold: Add new mode 'o3msg' for total ozone from MSG
!            200602     Niels Bormann: METOP
!            200604     Gerald van der Grijn: Add new mode gpsro for GPS Radio Occultation
!            200604     Niels Bormann           Added new modes 'amsre','tmi','ssmis'
!            20060605   Claire Delsol: add FY-2C, Met-9, GOES-11 AMVs
!            200702     Gerald van der Grijn: added mode 'iasi'
!            20070107   Rossana Dragani: add OMI on AURA
!            20080327   Rossana Dragani: update AURA MLS implementation to comply with WMO definition
!            20070107   Rossana Dragani: add GOME2 on METOPA
!            20080225   Mohamed DAHOUI: add GRAS on METOP
!            20080424   Mohamed DAHOUI: add AMSRE, TMI and SSMIS rain affected data
!            20080704   Mohamed DAHOUI: add MERIS TCWV
!            20081104   Mohamed DAHOUI: add data selection flags for almost modes (Obs passed FG check, VarBc Obs
!                                                      and scan dependent stat for ATOVS data)
!                                       move sat_qc delclaration to mod_sat_common
!                                       add the monitoring of "ALL SKY" Microwave data 
!            20090500   Mohamed DAHOUI: add new modes for scatterometer data
!                                       add odb_datin_scatt to read scatterometer data 
!                                       add satqc_scatt to define additional flags
!                                       add new mode for windsat data
!            20090708   Mohamed DAHOUI: add new modes for soil moisture data
!
! Code Description:
! Language: Fortran 90.
! Software Standards: "European Standards for Writing and
! Documenting Exchangeable Fortran 90 Code".
!===============================================================================
!
! Declarations:
!
! Modules used: RAD_BIAS_1C for reading *.d files (until replacement by ODB)
!===============================================================================

USE mod_rad_bias_1c
USE mod_netcdf
USE mod_sat_common

!-------------------------------------------------------------------------------
! Local declarations     ( variables needed by several module procedures )
!===============================================================================

IMPLICIT NONE

!-------------------------------------------------------------------------------
! Parameters, scalars, fields for data input subroutines
!-------------------------------------------------------------------------------
! Local parameters:
!--------------

  INTEGER, PARAMETER  :: iundef=-9999
  REAL, PARAMETER     :: rundef=-9999.
  REAL(8), PARAMETER  :: badval=2147483647.D0
  REAL, PARAMETER     :: pi=3.141592653589793
  REAL, PARAMETER     :: pi180=pi/180.

! 0. General variables characterizing the current satellite/instrument
!---------------------------------------------------------------------
  INTEGER   ::   &
    nobs      ,&! maximal number of channels/levels in a set of measurements
    nchan     ,&! maximal number of channels/levels to be monitored
                ! (remark: for satellite radiances nobs=nchan)
    nchan_in    ! maximal number of input channels/levels in a set of measurements

  CHARACTER (LEN=24)   :: &
    cname_sat      ,&! name of satellite
    cname_instr      ! name of satellite instrument


! 1. Structure for additional info on radiance data
!--------------------------------------------------
  TYPE info_tovs
    INTEGER   :: iscan_pos     ! scan position (or scan angle)
!                iproc_flag  ,&! clear/cloudy flag from TOVS BUFR raw data
    REAL      :: zangle        ! clear/cloudy flag from TOVS BUFR raw data
  END TYPE info_tovs
  TYPE(info_tovs) :: data_tovs ! additional info on radiance data treated

  TYPE(BIAS) :: tovs           ! structure defined in mod_rad_bias_1c.f90
                               ! data input from *.d files

  TYPE obs_geos_qi
    REAL     :: qitot       ,&! overall quality indicator
                qi1         ,&! quality indicator 1
                qi2         ,&! quality indicator 2
                stdv        ,&! standard deviation of TBs of clear pixels in CSR
                pclear      ,&! percent clear (pixels in data average)
                pcloud        ! percent cloudy (pixels in data average)
  END TYPE obs_geos_qi

! 2. Structure for input of external bias correction
!--------------------------------------------------
! Long also declared in module mod_rad_bias_1c.f90
  INTEGER, PARAMETER   :: maxcoeffchan=27   ! maximal number of channels for bcor
  INTEGER, PARAMETER   :: maxpreds=8        ! maximal number of predictors
  INTEGER, PARAMETER   :: maxscanpos=30     ! max number of scan positions used in scan corr.
  INTEGER, PARAMETER   :: maxbands=18       ! max number of lat bands for scan corr.
  ! If the above parameters get changed, they need to get changed below, too.
  TYPE bcor 
    INTEGER  :: ncoeffchan     ! maximal number of channels in bcor files
    INTEGER  :: npred          ! number of predictors
    LOGICAL  :: l_scan_cor     ! switch for doing scan correction
    INTEGER  :: nscanpos       ! number of scan positions (for scan corr.)
    INTEGER  :: nbands         ! number of latitude bands (for scan corr.)
    REAL     :: band_div       ! divider for calculating lat band (for scan corr.)
    INTEGER  :: band_off       ! offset for calculating lat band (for scan corr.)
    REAL(KIND=JPIL) :: coef0(maxcoeffchan)       ! offset in each channel
    REAL(KIND=JPIL) :: coef(maxcoeffchan,maxpreds)! coefficient for each predictor
    REAL(KIND=JPIL) :: scancoef(maxcoeffchan,maxscanpos,maxbands)! scan corr. coefficients
  END TYPE bcor

  TYPE(bcor) :: bcor_ext       ! structure for external bias correction

! 3. Structure for additional input data information Ozone
!---------------------------------------------------------
  TYPE info_o3
    INTEGER  :: ipt            ! product type        
    REAL     :: sol_elev       ! solar elevation
    INTEGER  :: fov            ! field of view number
    INTEGER  :: cc             ! cloud cover
    INTEGER  :: cloud_top_pres ! cloud cover
    INTEGER  :: iqc            ! poduction qc flag
  END TYPE info_o3
  TYPE(info_o3) :: data_o3

! 4. Structure for additional input data AMVs and SCATs
!---------------------------------------------------------
  TYPE info_amv      
    REAL     :: qi             ! Quality indicator
    REAL     :: p              ! Pressure
    REAL     :: u              ! AMV u
    REAL     :: v              ! AMV v
    REAL     :: ff             ! AMV ff
    REAL     :: dd             ! AMV dd
    REAL     :: mod_u          ! FG u
    REAL     :: mod_v          ! FG v
    REAL     :: mod_ff         ! FG ff
    REAL     :: mod_dd         ! FG dd
    REAL     :: tb
  END TYPE info_amv

  TYPE info_scatt      
    REAL     :: u              ! AMV u
    REAL     :: v              ! AMV v
    REAL     :: ff             ! AMV ff
    REAL     :: dd             ! AMV dd
    REAL     :: mod_u          ! FG u
    REAL     :: mod_v          ! FG v
    REAL     :: mod_ff         ! FG ff
    REAL     :: mod_dd         ! FG dd
  END TYPE info_scatt

! 5. Structure for additional input data for AIRS/IASI 

! 5. Structure for additional input data for AIRS/IASI 
!--------------------------------------------------
  TYPE info_hsris      
    INTEGER           :: scan_pos                   ! position across scan, "fov" in ODB
    REAL              :: solar_zenith  
    REAL              :: trip_level                 ! => where sensitive to cloud, "lores[1]" in ODB
    REAL              :: ctoper                     ! => where the cloudy route treatment has been applied for used hsris data
  END TYPE info_hsris


! 6. Structure for additional input data for TCWV 
!-------------------------------------------------------
  TYPE info_tcwv
    INTEGER  :: ifail_1dvar                ! Failure flag of 1DVAR
    INTEGER  :: iiter                      ! number of 1DVAR iterations
  END TYPE info_tcwv

! 7. Structure for additional input data for GPSRO 
!-------------------------------------------------------
  TYPE info_gpsro
    INTEGER  :: retrtype                   ! Retrieval type
  END TYPE info_gpsro

!------------------------------------------------------------
  TYPE info_flag     
    INTEGER   :: active      ,&! active data          
                 used        ,&! used data
                 varqc       ,&! var qc flagged data
                 varqc_num   ,&! var qc number (1=suspect, 2=wrong, 3=rejected)
                 blacklisted ,&! blacklisted data
                 fgrej       ,&! fg rejected data
                 rdbrej      ,&! rdb rejected data
                 redundant   ,&! redundant data
                 passive     ,&! passive data
                 nodata        ! no data
  END TYPE info_flag     

  TYPE info_alldata_flag     
    INTEGER   :: all         ,&! all data
                 active      ,&! active data
                 used        ,&! used data
                 varqc       ,&! var qc flagged data
                 blacklisted ,&! blacklisted data
                 fgrej       ,&! fg rejected data
                 rdbrej      ,&! rdb rejected data
                 redundant   ,&! redundant data
                 passive     ,&! passive data          
                 missing       ! missing
  END TYPE info_alldata_flag     
  TYPE(info_alldata_flag), ALLOCATABLE :: alldata_flag(:,:) ! accumulated alldata_flag information

! 9. Structures for observational data                       
!-------------------------------------
  TYPE obs_data
    REAL    :: obs_dat       ,&! Obs value
               fg_dep        ,&! FG departure
               an_dep        ,&! Analysis departure
               bias_cor        !
    INTEGER :: level           ! Level/channel number
    TYPE(info_flag) :: flag    ! Usage flag
    LOGICAL :: l_qc          ,&! Quality check flag
               l_qc1         ,&! Quality check flag : gross errors
               l_qc2           ! Quality check flag : additional check
    INTEGER :: nflag_qc1     ,&! Number of data flagged by QC1 
               nflag_qc2       ! Number of data flagged by QC2
  END TYPE obs_data 

! 10 Structure for additional input data for slmoist 
!-------------------------------------------------------
  TYPE info_slmoist
    INTEGER  :: cellno                   ! Retrieval type
  END TYPE info_slmoist

! 8. Structures for flag information on data usage (from IFS)

! 11. File names for the input and different statistical output files
!-------------------------------------------------------------------------------
  CHARACTER (LEN=80):: &
    file_nc_hist ,&! history netcdf file template
    file_nc_hov  ,&! hovmueller netcdf file template
    file_nc_geo_w,&! geographical means netcdf file template : weekly mean
    file_nc_geo_m,&! geographical means netcdf file template : monthly mean
    file_nc_histo  ! histogram netcdf file template

  CHARACTER (LEN=80), ALLOCATABLE:: &
    file_asc_scat(:) ! ascii file for scatter plot output

!-------------------------------------------------------------------------------
! Parameters, scalars, fields for averaging subroutines
!-------------------------------------------------------------------------------
! 1. Variables for subroutines treating geo (gridded) means
!-------------------------------------------------------------------------------
  INTEGER   :: &
    nlat        ,&! number of latitude lines in grid
    nlon          ! number of longitude lines in grid

  REAL      :: &
    dlat        ,&! grid resolution in latitude
    dlon        ,&! grid resolution in longitude
    rwest       ,&! western edge of grid
    rnorth        ! northern edge of grid

  REAL, ALLOCATABLE, DIMENSION(:,:,:,:)   ::  &
    g_number    ,&! grid with number of data in each grid square
    g_obs       ,&! gridded observations (summed up, NOT normalized with g_number)
    g_fg_dep    ,&! gridded first guess departures (summed up)
    g_an_dep    ,&! gridded analysis departures (summed up)
    g_bcor      ,&! gridded bias corrections (summed up)
    g_obs_rms   ,&! gridded rms**2 of observations (summed up)
    g_fg_dep_rms,&! gridded rms**2 of first guess departures (summed up)
    g_an_dep_rms,&! gridded rms**2 of analysis departures (summed up)
    g_bcor_rms    ! gridded rms**2 of bias corrections (summed up)

  INTEGER, ALLOCATABLE      :: &
    ngeo(:,:)       ! total number of obs on grid for channel/flag

!-------------------------------------------------------------------------------
! 2. Variables for subroutines treating Hovmoeller lat-time calculations
!-------------------------------------------------------------------------------
  REAL      :: &
    dlat_h        ! grid resolution in latitude for Hovmoeller plots

  REAL, ALLOCATABLE, DIMENSION(:,:,:)   ::  &
    h_obs       ,&! gridded observations (summed up, NOT normalized with h_number)
    h_fg_dep    ,&! gridded first guess departures (summed up)
    h_an_dep    ,&! gridded analysis departures (summed up)
    h_bcor      ,&! gridded bias corrections (summed up)
    h_obs_rms   ,&! gridded rms**2 of observations (summed up)
    h_fg_dep_rms,&! gridded rms**2 of first guess departures (summed up)
    h_an_dep_rms,&! gridded rms**2 of analysis departures (summed up)
    h_bcor_rms    ! gridded rms**2 of bias corrections (summed up)

  INTEGER, ALLOCATABLE, DIMENSION(:,:,:)   ::  &
    h_number      ! grid with number of data for each grid square

  INTEGER, ALLOCATABLE      :: &
    nhov(:,:)     ! total number of obs on grid for channel/flag

!-------------------------------------------------------------------------------
! 3. Variables for subroutines treating history files
!-------------------------------------------------------------------------------
  INTEGER, ALLOCATABLE, DIMENSION(:,:,:,:)   ::  &
    hist_number      ! grid with number of data in each grid square

  REAL, ALLOCATABLE, DIMENSION(:,:,:,:)   ::  &
    hist_obs       ,&! gridded observations (summed up, NOT normalized with g_number)
    hist_fg_dep    ,&! gridded first guess departures (summed up)
    hist_an_dep    ,&! gridded analysis departures (summed up)
    hist_fg_dep_cor,&! gridded first guess departures (summed up)
    hist_an_dep_cor,&! gridded analysis departures (summed up)
    hist_bcor      ,&! gridded bias corrections (summed up)
    hist_obs_rms   ,&! gridded rms**2 of observations (summed up)
    hist_fg_dep_cor_rms,&! gridded rms**2 of first guess departures (summed up)
    hist_an_dep_cor_rms,&! gridded rms**2 of analysis departures (summed up)
    hist_bcor_rms    ! gridded rms**2 of bias corrections (summed up)

!-------------------------------------------------------------------------------
! End of declarations.    Public and private subroutines :
!-------------------------------------------------------------------------------

CONTAINS


SUBROUTINE   set_hsris_channels( sensor, hsris_channels, hsris_wavelengths,  hsris_chan_num, chan_io_unit )
!-------------------------------------------------------------------------------
!
! Description:
!   Read in the numbers of channels of high spectral resolution infrared sounding instruments (HSRIS)
!   and like AIRS and IASI. At the same time store the wavelength for each.
!   Output as two arrays 
!   Required by odb_datin_hsris to assign data to correct slots. 
!                                       
! Author : Jonathan Smith 
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! initial    20030403   sts / Jonathan Smith 
!            200702     Gerald van der Grijn	: Make more general so that it can be used for other
!                                                 instruments as well.
!===============================================================================

! Declarations:
IMPLICIT NONE
!===============================================================================
  INTEGER, INTENT(IN)     :: sensor,hsris_chan_num,   & ! number of channels to be read in 
                             chan_io_unit  
  INTEGER, INTENT(INOUT)  :: hsris_channels(:)          ! channel numbers  
  REAL,    INTENT(INOUT)  :: hsris_wavelengths(:)       !    "    wavelengths (microns) 

! internal variables 
  REAL :: x2
  INTEGER                 :: chanall, chan_count,  x1,& ! loop counter
                             number324,               & ! leading index out of 324 (not required)
                             io_err
  CHARACTER (LEN=40)      :: channel_file

! Begin Subroutine set_hsris_channels
!-------------------------------------------------------------------------------
    IF (sensor==7) THEN
      channel_file='airs_ch'
    ELSE IF (sensor==16) THEN
      channel_file='iasi_ch'
    ELSE
      PRINT *,'SAT_MONITOR: No channel file for this HSRIS sensor available !'
     CALL EXIT(1)
    END IF
    
    PRINT *, 'Opening channel data file : unit=', chan_io_unit, '##', channel_file, '##' 
    OPEN( chan_io_unit, file=channel_file, form='formatted', status='old', action='read', iostat=io_err )
    DO chan_count=1,hsris_chan_num
      READ( chan_io_unit, FMT='(2I8,F16.4)' ) number324, x1, x2 
      hsris_channels(chan_count) =  x1 
      hsris_wavelengths(chan_count) =  x2   
    END DO
    CLOSE( chan_io_unit )
    IF (io_err /= 0) THEN 
      FORALL (chanall=1:hsris_chan_num)
        hsris_channels(chanall) = -9999
        hsris_wavelengths(chanall) = -9999.
      END FORALL 
      PRINT *, 'I/O error for HSRIS channel data in', channel_file, ' and unit ', chan_io_unit 
    ELSE 
      PRINT *, 'HSRIS channel data read in and closed unit ', chan_io_unit     
    END IF
  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE set_hsris_channels


! Module procedure for initializing global variables
!-------------------------------------------------------------------------------
SUBROUTINE  init_var(satellite,sensor,codetype,mode         ,&!NAMELIST input
       file_in,l_odb,expver,class_sat,l_bcor_ext,l_allsky   ,&!NAMELIST input
       maxsurf,maxchan,maxarea,maxflag                      ,&
       nsurf,isel_surf                                      ,&!NAMELIST surface_type
       l_history,l_hov,l_geomean,l_histo,l_scatter          ,&!NAMELIST output_type
       narea,lon_west,lon_east,lat_north,lat_south          ,&!NAMELIST history_area
       lh_fg_dep,lh_an_dep                                  ,&!NAMELIST history_type
       lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor           ,&
       lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms   ,&!NAMELIST geo_means
       lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor           ,&!NAMELIST hov_lat
       lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms   ,&!NAMELIST hov_lat
       nselect,isel_chan,l_inter,pres_t,pres_b              ,&!NAMELIST sel_lev
       nflaghist,isel_flaghist                              ,&!NAMELIST sel_flaghist
       nflaggeo,isel_flaggeo                                ,&!NAMELIST sel_flaggeo
       nflaghov,isel_flaghov                                ,&!NAMELIST sel_flaghov       
       lgeo_weekly,lgeo_monthly,lgeo_tslot,midtime,tslot_h)   !NAMELIST time_average

!-------------------------------------------------------------------------------
!
! Description:
!   Definition of values for global variables, setting of defaults.
!
! Author : Christina K"opken
!          Antje Dethof
!
! History:
! Version      Date       Name
! ----------   ---------- ----
! Initial      20002226   Christina K"opken
!              20010625   Niels Bormann: Added "mode" switch, pres_t/b
!              20011108   Niels Bormann: lgeo_tslot,midtime,tslot_h instead of
!                            l_hourly,date, etc    
!
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
  INTEGER, INTENT(IN) :: &
    maxchan    ,&! maximal number of channels/levels for one single measurement
                 ! at a certain lat/lon/time
    maxsurf    ,&! maximal number of surface types for one single measurement
    maxarea    ,&! maximal number of bands/areas for history file output
    maxflag      ! maximal number of flag types for output

  INTEGER :: &
    satellite             ,&! satellite to treat
    sensor                ,&! instrument to treat
    codetype              ,&! subtype of data
    nsurf                 ,&! number of surface types to treat (1=all,2=land,3=sea,4=sea-ice)
    isel_surf(maxsurf)    ,&! list of surface types to trea
    nselect               ,&! number of channels/levels to treat
    isel_chan(maxchan)    ,&! list of channels/levels to treat
    narea                 ,&! number of bands/areas to treat
    isel_area(maxarea)    ,&! list of bands/areas to treat
    midtime               ,&! Mid time of monitoring interval (yyyymmddhh), shifted 
                            ! towards later time for odd interval hours
    tslot_h               ,&! Length [h] of the monitoring interval
    begintime             ,&! Begin time of monitoring interval (to be deleted)
    endtime               ,&! End time of monitoring interval (to be deleted)
    nflaghist             ,&! number of bands/areas to treat
    isel_flaghist(maxflag),&! list of bands/areas to treat for history output
                            ! 1=active, 2=all, 3=not active, 4=fg rej, 5=used,
                            ! 6=varqc rej, 7=blacklisted, 8=failed
    nflaggeo              ,&! number of bands/areas to treat for geographical output
    isel_flaggeo(maxflag) ,&! list of bands/areas to treat for geographical output
                            ! 1=active, 2=all, 3=not active, 4=fg rej, 5=used,
                            ! 6=varqc rej, 7=blacklisted, 8=failed
    nflaghov              ,&! number of bands/areas to treat for hovmoeller output    
    isel_flaghov(maxflag)   ! list of bands/areas to treat for hovmoeller output
                            ! 1=active, 2=all, 3=not active, 4=fg rej, 5=used,
                            ! 6=varqc rej, 7=blacklisted, 8=failed
			    
  LOGICAL         :: &
    l_inter      ,&! switch for intepolation of output to 'standard' pressure levels
    l_odb        ,&! switch for ODB or not ODB
    l_history    ,&! switch for update of history file
    l_hov        ,&! hovmoeller lat-time file
    l_geomean    ,&! geomean file
    l_histo      ,&! histogram file
    l_scatter    ,&! scatterplot file
    lgeo_weekly  ,&! weekly file of geographical means
    lgeo_monthly ,&! monthly file of geographical means
    lgeo_tslot   ,&! weekly/monthly file of geo means for each
                   ! hour of the day separately
    l_bcor_ext   ,&! switch to use external bias correction in monitoring
    l_allsky     ,&! switch to monitor all sky microwave observations
    lh_fg_dep    ,&! statistics using first guess departues in history files
    lh_an_dep    ,&! statistics using analysis departues in history files
    lgeo_obs     ,&! output of mean observations on geo plot
    lgeo_fg_dep  ,&! output of mean first-guess departures on geo plot
    lgeo_an_dep  ,&! output of mean departures on geo plot
    lgeo_bcor    ,&! output of mean bias correction on geo plot
    lgeo_obs_rms ,&! output of obs. rms on geo plot
    lgeo_fg_rms  ,&! output of fg-dep rms on geo plot
    lgeo_an_rms  ,&! output of an-dep rms on geo plot
    lgeo_bcor_rms,&! output of bcor rms on geo plot
    lhov_obs     ,&! output of observations for hovmoeller time-lat plot
    lhov_fg_dep  ,&! output of first guess dep. for hovmoeller time-lat plot
    lhov_an_dep  ,&! output of analysis dep. for hovmoeller time-lat plot
    lhov_bcor    ,&! output of bias correction for hovmoeller time-lat plot
    lhov_obs_rms ,&! output of obs. rms for hovmoeller time-lat plot
    lhov_fg_rms  ,&! output of fg-dep rms for hovmoeller time-lat plot
    lhov_an_rms  ,&! output of an-dep rms for hovmoeller time-lat plot
    lhov_bcor_rms  ! output of bcor rms for hovmoeller time-lat plot

  CHARACTER (LEN=120):: &
    expver        ,&! experiment ID
    class_sat         ,&! experiment class_sat (e4,od,rd)
    file_in       ,&! input file
    mode            ! Monitoring mode

  REAL  ::&
    pres_t(:)          ,&! Top pressure of layers to monitor
    pres_b(:)          ,&! Bottom pressure of layers to monitor
    lon_west(maxarea)  ,&! western longitude of area/band for history file output
    lon_east(maxarea)  ,&! eastern longitude of area/band for history file output
    lat_north(maxarea) ,&! northern latitude of area/band for history file output
    lat_south(maxarea)   ! southern latitude of area/band for history file output

  INTEGER ::  i,n        

!-------------------------------------------------------------------------------
! Begin Subroutine init_var
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1. variables defining the grid for template_geo, add_geo, out_geo_nc,
!                        add_hov,out_hov
!-------------------------------------------------------------------------------
    nlat=180      ! number of latitude lines in grid
    nlon=360      ! number of longitude lines in grid

    dlat=-1.      ! grid resolution in latitude
    dlon=1.       ! grid resolution in longitude
    rwest=0.      ! western edge of grid
    rnorth=90.    ! northern edge of grid

    dlat_h=2.5    ! grid resolution in latitude for Hovmoeller plots
!-------------------------------------------------------------------------------
! Section 2. Set up defaults for namelists
!-------------------------------------------------------------------------------

! namelist input
!---------------
  satellite=iundef
  sensor=iundef
  codetype=iundef
  mode='none'
  file_in='dummy'
  expver='0001'
  expver='od'
  l_odb=.FALSE.
  l_bcor_ext=.false.
  l_allsky=.false.

! namelist surface_type
!-------------------
  nsurf=1
  isel_surf=1

! namelist output_type
!---------------------
  l_history=.true.
  l_hov=.false.
  l_geomean=.false.
  l_histo=.false.
  l_scatter=.false.

! namelist history_type
!----------------------
  lh_fg_dep=.true.
  lh_an_dep=.false.

! namelist history_area
!----------------------
 narea=1
 lon_west(:) = 0.
 lon_east(:) = 0.
 lat_north(:)= 0.
 lat_south(:)= 0.

! namelist geo_means   
!---------------------
  lgeo_obs=.true.
  lgeo_fg_dep=.true.
  lgeo_an_dep=.false.
  lgeo_bcor=.false.
  lgeo_obs_rms=.true.
  lgeo_fg_rms=.true.
  lgeo_an_rms=.false.
  lgeo_bcor_rms=.false.

!namelist hov_lat
!---------------------
  lhov_obs=.true.
  lhov_fg_dep=.true.
  lhov_an_dep=.false.
  lhov_bcor=.false.
  lhov_obs_rms=.true.
  lhov_fg_rms=.true.
  lhov_an_rms=.false.
  lhov_bcor_rms=.false.

! namelist sel_lev
!---------------------
  nselect=1
  isel_chan(:)=iundef
  pres_t(:)=rundef
  pres_b(:)=rundef    

! namelist sel_flaghist
!---------------------
  nflaghist=1
  isel_flaghist(:)=iundef    
  l_inter=.false.

! namelist sel_flaggeo
!---------------------
  nflaggeo=1
  isel_flaggeo(:)=iundef
  
! namelist sel_flaghov
!---------------------
  nflaghov=1
  isel_flaghov(:)=iundef   

! namelist time_average
!---------------------
  lgeo_weekly=.false.
  lgeo_monthly=.true.
  lgeo_tslot=.false.
  midtime=iundef 
  begintime=iundef
  endtime=iundef
  tslot_h=6
     
!-------------------------------------------------------------------------------
END SUBROUTINE init_var

SUBROUTINE  init_sat_info_files(mode,satellite,sensor,codetype,class_sat,l_inter,&
              pres_t,pres_b,l_allsky,n_sat_qc,c_sat_qc)
!-------------------------------------------------------------------------------
!
! Description:
!   Define special variables needed in many subroutines, that depend on the
!   namelist input, like satellite and instrument name, type of satellite/data.
!
!   Define explanatory strings for QC-flags set within sat-monitor 
!   (written to hist-file)
!
!   Define output file names.
!
! Author : Christina K"opken, stc@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial      20001125  Christina K"opken
!              20010625  Niels Bormann:    Introduced "mode" switch + AMVs
!              20030227  Lueder v. Bremen  Allow MODIS AQUA Satid (=784) for AMVs
!                                          cname_sat, cname_instr LEN=8-->LEN=16
!              20030401  Jonathan Smith    Add in AIRS
!              20030724  Gerald v/d Grijn  Added AMSU-A onboard AQUA
!              20050210  Elias Holm        Add MLS on AURA
!              200503    Gerald v/d Grijn  Add in TCWV
!              200701    Rossana Dragani   Add OMI on AURA
!              200712    Rossana Dragani   Add GOME2 on METOPA
!
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  CHARACTER (LEN=*), INTENT(INOUT)  :: &
    mode             ,& ! Switch for different monitoring options 
    c_sat_qc(:)         ! Comment describing additional sat_qc

  INTEGER, INTENT(IN)  :: &
    satellite    ,&     ! Satellite ID
    sensor       ,&     ! Sensor ID
    codetype            ! subtype of data

  INTEGER, INTENT(INOUT) :: &
    n_sat_qc            ! Number of additional sat_qcs supposingly implemented

  CHARACTER (LEN=*), INTENT(IN)  :: &
    class_sat               ! class_sat to determine satellite names

  LOGICAL, INTENT(IN) :: &
    l_inter             ! Layer interpolations on/off (o3 only)

  LOGICAL, INTENT(IN) :: l_allsky

  REAL, INTENT(IN)  :: &!
    pres_t(:), pres_b(:)! Layer boundaries for o3 or AMVs


  INTEGER, PARAMETER  :: mxcomp_method = 5! Number of AMV computational methods
  CHARACTER(LEN=8), DIMENSION(0:mxcomp_method), PARAMETER :: &
    amv_comp_method =      & ! Sensible names for AMV computational methods
    (/'WVCL    ','IR      ','VIS     ','WVMIX   ','COM_CHAN','WVMV    ' /)

  INTEGER:: IDCHANNEL_PER_METHOD, IMETHOD
  CHARACTER(LEN=8)::CHIDCHANNEL_PER_METHOD

! lists of satellite series names and 'real-life' satellite numbers
!------------------------------------------------------------------
  INTEGER      :: &
    i,index          

  CHARACTER(LEN=10)    :: &
    csat_num(2,1000) 

!               Real - life name                 IFS/BUFR number
!               OD/RD          E4
!---------------------------------------------------------------
  DATA csat_num/'ERS-1'        ,'ERS-1'     ,& ! 1       ERS-1
                'ERS-2'        ,'ERS-2'     ,& ! 2       ERS-2
                'METOP-B'      ,'METOP-B'   ,& ! 3       METOP
                'METOP-A'      ,'METOP-A'   ,& ! 4       METOP
                'METOP-C'      ,'METOP-C'   ,& ! 5       METOP
                34*'-9'        ,34*'-9'     ,& ! 6-39
                'OERSTED'      ,'OERSTED'   ,& ! 40      OERSTED
                'CHAMP'        ,'CHAMP'     ,& ! 41      CHAMP
                'terraSARX'    ,'terraSARX' ,& ! 42      terra-SAR-X
                7*'-9'         ,7*'-9'      ,& ! 43-49
                'MET-3'        ,'MET-3'     ,& ! 50      METEOSAT
                'MET-4'        ,'MET-4'     ,& ! 51      METEOSAT
                'MET-5'        ,'MET-5'     ,& ! 52      METEOSAT
                'MET-6'        ,'MET-6'     ,& ! 53      METEOSAT
                'MET-7'        ,'MET-7'     ,& ! 54      METEOSAT
                'MET-8'        ,'MET-8'     ,& ! 55      METEOSAT
                'MET-9'        ,'MET-9'     ,& ! 56      METEOSAT
                'MET-10'       ,'MET-10'    ,& ! 57      METEOSAT
                'MET-11'       ,'MET-11'    ,& ! 58      METEOSAT
                'MET-2'        ,'MET-2'     ,& ! 59      METEOSAT
                'ENVISAT'      ,'ENVISAT'   ,& ! 60      ENVISAT
                10*'-9'        ,10*'-9'     ,& ! 61-70
                'MSG-1'        ,'MSG-1'     ,& ! 71      MSG
                'MSG-2'        ,'MSG-2'     ,& ! 72      MSG
                'MSG-3'        ,'MSG-3'     ,& ! 73      MSG
                'MSG-4'        ,'MSG-4'     ,& ! 74      MSG
                45*'-9'        ,45*'-9'     ,& ! 75-119
                'ADEOS-1'      ,'ADEOS-1'   ,& ! 120     ADEOS
                31*'-9'        ,31*'-9'     ,& ! 121-151
                'GMS-5'        ,'GMS-5'     ,& ! 152     GMS
                18*'-9'        , 18*'-9'    ,& ! 153-170
                'MTSAT-1R'     ,'MTSAT-1R'  ,& ! 171     MTSAT
                'MTSAT-2'      ,'MTSAT-2'   ,& ! 172     MTSAT-2
                27*'-9'        , 27*'-9'    ,& ! 173-199     		
                '-9'           ,'NOAA-8'    ,& ! 200     NOAA
                'NOAA-11'      ,'NOAA-9'    ,& ! 201     NOAA
                '-9'           ,'NOAA-10'   ,& ! 202     NOAA
                '-9'           ,'NOAA-11'   ,& ! 203     NOAA
                '-9'           ,'NOAA-12'   ,& ! 204     NOAA
                'NOAA-14'      ,'NOAA-14'   ,& ! 205     NOAA
                'NOAA-15'      ,'NOAA-15'   ,& ! 206     NOAA
                'NOAA-16'      ,'NOAA-16'   ,& ! 207     NOAA
                'NOAA-17'      ,'NOAA-17'   ,& ! 208     NOAA
                'NOAA-18'      ,'NOAA-18'   ,& ! 209     NOAA
                12*'-9'        ,12*'-9'     ,& ! 210-221
                'AQUA'         ,'AQUA'      ,& ! 222     AQUA
                'NOAA-19'      ,'NOAA-19'   ,& ! 223     NOAA
                17*'-9'        ,17*'-9'     ,& ! 224-240
                '-9'           ,'DMSP-8'    ,& ! 241     DMSP
                '-9'           ,'-9'        ,& ! 242     DMSP
                '-9'           ,'DMSP-10'   ,& ! 243     DMSP
                'DMSP-11'      ,'DMSP-11'   ,& ! 244     DMSP
                '-9'           ,'-9'        ,& ! 245     DMSP
                'DMSP-13'      ,'DMSP-13'   ,& ! 246     DMSP
                'DMSP-14'      ,'DMSP-14'   ,& ! 247
                'DMSP-15'      ,'DMSP-15'   ,& ! 248
                'DMSP-16'      ,'DMSP-16'   ,& ! 249
                'GOES-6'       ,'GOES-6'    ,& ! 250     GOES
                'GOES-7'       ,'GOES-7'    ,& ! 251     GOES
                'GOES-8'       ,'GOES-8'    ,& ! 252     GOES
                'GOES-9'       ,'GOES-9'    ,& ! 253     GOES
                'GOES-10'      ,'GOES-10'   ,& ! 254     GOES
                'GOES-11'      ,'GOES-11'   ,& ! 255     GOES
                'GOES-12'      ,'GOES-12'   ,& ! 256     GOES
                'GOES-13'      ,'GOES-13'   ,& ! 257     GOES
                'GOES-14'      ,'GOES-14'   ,& ! 258     GOES
                'GOES-15'      ,'GOES-15'   ,& ! 259     GOES
                21*'-9'        ,21*'-9'     ,& ! 260-280
                'QuikSCAT'     ,'QuikSCAT'  ,& ! 281     QuikSCAT
                'TRMM'         ,'TRMM'      ,& ! 282     TRMM
                'CORIOLIS'     ,'CORIOLIS'  ,& ! 283     CORIOLIS
                1*'-9'         ,1*'-9'      ,& ! 284
                'DMSP-17'      ,'DMSP-17'   ,& ! 285
                'DMSP-18'      ,'DMSP-18'   ,& ! 286
                14*'-9'        ,14*'-9'     ,& ! 287-300
                20*'-9'        ,20*'-9'     ,& ! 301-320
                'METEOR-3'     ,'METEOR-3'  ,& ! 321
                79*'-9'        ,79*'-9'     ,& ! 322-400
                112*'-9'       ,112*'-9'    ,& ! 401-512
                'FY-2C'        ,'FY-2C'     ,& ! 513
                'FY-2D'        ,'FY-2D'     ,& ! 514
                'FY-2E'        ,'FY-2E'     ,& ! 515
                4*'-9'         ,4*'-9'      ,& ! 516-519
                'FY-3A'        ,'FY-3A'     ,& ! 520
                181*'-9'       ,181*'-9'    ,& ! 521-701
                '-9'           ,'NOAA-2'    ,& ! 702    NOAA
                '-9'           ,'NOAA-3'    ,& ! 703    NOAA
                '-9'           ,'NOAA-4'    ,& ! 704    NOAA
                '-9'           ,'NOAA-5'    ,& ! 705    NOAA
                '-9'           ,'NOAA-6'    ,& ! 706    NOAA
                '-9'           ,'NOAA-7'    ,& ! 707    NOAA
                '-9'           ,'TIROS-N'   ,& ! 708    TIROS-N
                13*'-9'        ,13*'-9'     ,& ! 709-721
                'GRACE-A'      ,'GRACE-A'   ,& ! 722    GRACE-A
                'GRACE-B'      ,'GRACE-B'   ,& ! 723    GRACE-B
                16*'-9'        ,16*'-9'     ,& ! 724-739
                'COSMIC-1'     ,'COSMIC-1'  ,& ! 740    COSMIC
                'COSMIC-2'     ,'COSMIC-2'  ,& ! 741    COSMIC
                'COSMIC-3'     ,'COSMIC-3'  ,& ! 742    COSMIC
                'COSMIC-4'     ,'COSMIC-4'  ,& ! 743    COSMIC
                'COSMIC-5'     ,'COSMIC-5'  ,& ! 744    COSMIC
                'COSMIC-6'     ,'COSMIC-6'  ,& ! 745    COSMIC
                17*'-9'        ,17*'-9'     ,& ! 746-762
                'NIMBUS-3'     ,'NIMBUS-3'  ,& ! 763
                'NIMBUS-4'     ,'NIMBUS-4'  ,& ! 764
                'NIMBUS-5'     ,'NIMBUS-5'  ,& ! 765
                'NIMBUS-6'     ,'NIMBUS-6'  ,& ! 766
                'NIMBUS-7'     ,'NIMBUS-7'  ,& ! 767
                13*'-9'        ,13*'-9'     ,& ! 768-780
                'UARS'         ,'UARS'      ,& ! 781    UARS
                'EARTHPR'      ,'EARTHPR'   ,& ! 782    Earthprobe
                'TERRA'        ,'TERRA'     ,& ! 783 
                'AQUA'         ,'AQUA'      ,& ! 784
                'AURA'         ,'AURA'      ,& ! 785    AURA
                14*'-9'        ,14*'-9'     ,&! 786-799
                'SUNSAT'       ,'SUNSAT'    ,&! 800    SUNSAT
                19*'-9'        ,19*'-9'     ,&! 801-819
                'SAC-C'        ,'SAC-C'     ,&! 820    SAC-C
                180*'-9'       ,180*'-9'/   ! 821-1000               

!-------------------------------------------------------------------------------
! Begin Subroutine init_sat_info_files
!-------------------------------------------------------------------------------
  PRINT*,'Begin of init_sat_info_files.f90'

!-------------------------------------------------------------------------------
! Section 1: Set variables characterizing the current satellite/instrument
!-------------------------------------------------------------------------------

  IF(class_sat == 'e4') index=2
  IF(class_sat == 'rd') index=1
  IF(class_sat == 'od') index=1

! default text for QC-flags within sat-monitor
  DO i=1,n_sat_qc
    WRITE(c_sat_qc(i),'(a6,i1)') 'sat_qc',i
  ENDDO

!-------------------------------------------------------------------------------
! Section 1.1: Set number of levels/channels as given by instrument
!-------------------------------------------------------------------------------

  cname_sat = '-9'

!-------------------------------------------------------------------------------
! Section 1.1.1: AMVs
!-------------------------------------------------------------------------------
  IF(      TRIM(mode) == 'amv_speed' .OR. TRIM(mode) == 'amv_dir'  &
      .OR. TRIM(mode) == 'amv_u'     .OR. TRIM(mode) == 'amv_v'    &
      .OR. TRIM(mode) == 'amv_vd'                                  &
      .OR. TRIM(mode) == 'dbamv_speed' .OR. TRIM(mode) == 'dbamv_dir'  &
      .OR. TRIM(mode) == 'dbamv_u'     .OR. TRIM(mode) == 'dbamv_v'    &
      .OR. TRIM(mode) == 'dbamv_vd' ) THEN
      nobs=1
      n_sat_qc=7
      c_sat_qc(1) = 'All non QI'    ! Currently defined sat_qcs (see satqc_amv)
      c_sat_qc(2) = 'All with QI'
      c_sat_qc(3) = 'QI.GE.65'
      c_sat_qc(4) = 'QI.GE.80'
      c_sat_qc(5) = 'QI.GE.90'
      c_sat_qc(6) = 'Obs passed FG check'
      c_sat_qc(7) = 'VarBC passie data'

      ! Set number of layers; if not defined in namelist, set up for default=3
      IF ( ALL(pres_t == rundef) .OR. ALL(pres_b == rundef) ) THEN
        nchan = 3
      ELSE
        nchan = COUNT( pres_t /= rundef .AND. pres_b /= rundef )
      ENDIF
      SELECT CASE (satellite)
      CASE (105,125,145)                              ! IFS-invented satids
        cname_sat = 'GMS-5'
      CASE (101,103) 
        cname_sat = 'GMS-3'
      CASE (200)
        cname_sat = 'GOES'
      CASE (272,292)
        cname_sat = 'GOES-8'
      CASE (273,293)
        cname_sat = 'GOES-9'
      CASE (274,294)
        cname_sat = 'GOES-10'
      CASE (276,296)
        cname_sat = 'GOES-12'
      CASE (1)
        cname_sat = 'MET-2old'
      CASE (59)
        cname_sat = 'MET-2new'
      CASE (783)
        cname_sat = 'MODIS (TERRA)'
      CASE (784)
        cname_sat = 'MODIS (AQUA)'
      CASE (773)
        cname_sat = 'MODISTERRA CIMSS'
      CASE (774)
        cname_sat = 'MODISAQUA CIMSS'
      CASE (793)
        cname_sat = 'MODISTERRA NOAA'
      CASE (794)
        cname_sat = 'MODISAQUA NOAA'
      CASE DEFAULT
        cname_sat = TRIM(csat_num(index,satellite))
      END SELECT

      IDCHANNEL_PER_METHOD=sensor/100
      IMETHOD=MOD(sensor,100)

      IF (IMETHOD >=0 .AND. IMETHOD <= mxcomp_method) THEN
         CHIDCHANNEL_PER_METHOD=''
         IF(IDCHANNEL_PER_METHOD == 0) THEN
            cname_instr=TRIM(amv_comp_method(IMETHOD))
         ELSEIF(IDCHANNEL_PER_METHOD > 0 .AND. IDCHANNEL_PER_METHOD <= 9) THEN
            WRITE(CHIDCHANNEL_PER_METHOD,'(I1)') IDCHANNEL_PER_METHOD
            cname_instr=TRIM(amv_comp_method(IMETHOD))//' ch.'//TRIM(CHIDCHANNEL_PER_METHOD)
         ELSE
            PRINT*, 'init_sat_info_files: Unimplemented channel identifier (',&
            IDCHANNEL_PER_METHOD,') given by computational method (',&
            sensor,') for '//TRIM(mode)
            CALL EXIT(1)
         ENDIF
      ELSE
        PRINT*, 'init_sat_info_files: Unimplemented computational method for '//TRIM(mode)
        CALL EXIT(1)
      END IF

!-------------------------------------------------------------------------------
! Section 1.1.2: CSR from geostationary sats
!-------------------------------------------------------------------------------
  ELSEIF (TRIM(mode) == 'geos') THEN
    cname_sat = TRIM(csat_num(index,satellite))
    cname_instr='CSR'
    SELECT CASE (sensor)
    CASE(20)    ! METEOSAT (diff. sat_qc per channel, therefore default c_sat_qc kept)
      nchan=2
      nobs=2
      n_sat_qc=7                         ! currently defined QCs in subroutine satqc_csr
      c_sat_qc(1) = 'clear < 70%/80%'
      c_sat_qc(2) = 'clear>= 70%/80%'
      c_sat_qc(3) = ' clearIR = 100%'
      c_sat_qc(4) = '      used data'
      c_sat_qc(5) = '    FG+VaQC rej'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
    CASE(21)    ! METEOSAT (diff. sat_qc per channel, therefore default c_sat_qc kept)
      nchan=8
      nobs=8
      n_sat_qc=7                         ! currently defined QCs in subroutine satqc_csr
      c_sat_qc(1) = 'clear < 70%/80%'
      c_sat_qc(2) = 'clear>= 70%/80%'
      c_sat_qc(3) = ' clearIR = 100%'
      c_sat_qc(4) = '      used data'
      c_sat_qc(5) = '    FG+VaQC rej'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
    CASE(22)    ! GOES
      nchan=4
      nobs=4
      n_sat_qc=7
      c_sat_qc(1) = 'clear>= 40%'
      c_sat_qc(2) = 'clear>= 70%'
      c_sat_qc(3) = 'clear =100%'
      c_sat_qc(4) = '  used data'
      c_sat_qc(5) = 'WV_notblack'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
    CASE(24)    ! MTSAT
      nchan=4
      nobs=4
      n_sat_qc=7                         ! currently defined QCs in subroutine satqc_csr
      c_sat_qc(1) = 'clear>= 40%' 
      c_sat_qc(2) = 'clear>= 70%'
      c_sat_qc(3) = 'clear =100%'
      c_sat_qc(4) = '      used data'
      c_sat_qc(5) = 'WV_notblack'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT

!-------------------------------------------------------------------------------
! Section 1.1.3: NOAA data
!-------------------------------------------------------------------------------
  ELSEIF (TRIM(mode) == 'noaa' .OR. TRIM(mode) == 'ears' &
   & .OR. TRIM(mode) == 'pacrars' ) THEN
    cname_sat = TRIM(csat_num(index,satellite))
    SELECT CASE (sensor)
    CASE(0)
      cname_instr='HIRS'
      nchan=20
      nobs=20
      n_sat_qc=16                         ! currently defined QCs in subroutine satqc_hirs
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
      c_sat_qc(8) = 'Scan pos 2-7'
      c_sat_qc(9) = 'Scan pos 8-13'
      c_sat_qc(10) = 'Scan pos 14-19'
      c_sat_qc(11) = 'Scan pos 20-25'
      c_sat_qc(12) = 'Scan pos 26-31'
      c_sat_qc(13) = 'Scan pos 32-37'
      c_sat_qc(14) = 'Scan pos 38-43'
      c_sat_qc(15) = 'Scan pos 44-49'
      c_sat_qc(16) = 'Scan pos 50-55'
    CASE(1)
      cname_instr='MSU'
      nchan=4
      nobs=4
      n_sat_qc=7                         ! currently defined QCs in subroutine satqc_amsu
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
    CASE(2)
      cname_instr='SSU'
      nchan=3
      nobs=3
      ! no sat-specific QC for SSU, since not active and no cloud-clearing necessary
    CASE(3)
      cname_instr='AMSU-A'
      nchan=15
      nobs=15
      n_sat_qc=15                         ! currently defined QCs in subroutine satqc_amsu
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
      c_sat_qc(8) = 'Scan pos 1-4'
      c_sat_qc(9) = 'Scan pos 5-8'
      c_sat_qc(10) = 'Scan pos 9-12'
      c_sat_qc(11) = 'Scan pos 13-16'
      c_sat_qc(12) = 'Scan pos 17-20'
      c_sat_qc(13) = 'Scan pos 21-24'
      c_sat_qc(14) = 'Scan pos 25-28'
      c_sat_qc(15) = 'Scan pos 29-30'
    CASE(4)
      IF(satellite == 209) THEN
        cname_instr='MHS'   ! NOAA-18
      ELSE
        cname_instr='AMSU-B'
      ENDIF
      nchan=5
      nobs=5
      n_sat_qc=15                    ! currently defined QCs in subroutine satqc_amsu
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
      c_sat_qc(8) = 'Scan pos 1-12'
      c_sat_qc(9) = 'Scan pos 13-24'
      c_sat_qc(10) = 'Scan pos 25-36'
      c_sat_qc(11) = 'Scan pos 37-48'
      c_sat_qc(12) = 'Scan pos 49-60'
      c_sat_qc(13) = 'Scan pos 61-72'
      c_sat_qc(14) = 'Scan pos 73-84'
      c_sat_qc(15) = 'Scan pos 85-90'
    CASE(15)
      cname_instr='MHS'   
      nchan=5
      nobs=5
      n_sat_qc=15                    ! currently defined QCs in subroutine satqc_amsu
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
      c_sat_qc(8) = 'Scan pos 1-12'
      c_sat_qc(9) = 'Scan pos 13-24'
      c_sat_qc(10) = 'Scan pos 25-36'
      c_sat_qc(11) = 'Scan pos 37-48'
      c_sat_qc(12) = 'Scan pos 49-60'
      c_sat_qc(13) = 'Scan pos 61-72'
      c_sat_qc(14) = 'Scan pos 73-84'
      c_sat_qc(15) = 'Scan pos 85-90'
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT

!-------------------------------------------------------------------------------
! Section 1.1.4: DMSP data
!-------------------------------------------------------------------------------
  ELSEIF (     TRIM(mode) == 'dmsp'  .OR. TRIM(mode) == 'ssmis' .OR. TRIM(mode) == 'windsat' &
          .OR. TRIM(mode) == 'amsre' .OR. TRIM(mode) == 'tmi' .OR. TRIM(mode) == 'ssmi') THEN
    cname_sat = TRIM(csat_num(index,satellite))
    SELECT CASE (sensor)
    CASE(6)
      cname_instr='SSM/I'
      nchan=7
      nobs=7
      n_sat_qc=8                    ! currently defined QCs in subroutine satqc_ssmi
      c_sat_qc(1) = 'clear-all'
      c_sat_qc(2) = 'used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'clear-used'
      c_sat_qc(8) = 'cloudy-used'
    CASE(9)
      cname_instr='TMI'
      nchan=9
      nobs=9
      n_sat_qc=8                    ! currently defined QCs in subroutine satqc_mwimg
      c_sat_qc(1) = 'clear-all'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'clear-used'
      c_sat_qc(8) = 'cloudy-used'
    CASE(10)
      cname_instr='SSMIS'
      nchan=24
      nobs=24
      n_sat_qc=8                    ! currently defined QCs in subroutine satqc_mwimg
      c_sat_qc(1) = 'clear-all'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'clear-used'
      c_sat_qc(8) = 'cloudy-used'
    CASE(17)
      cname_instr='AMSRE'
      nchan=12
      nobs=12
      n_sat_qc=8                    ! currently defined QCs in subroutine satqc_mwimg
      c_sat_qc(1) = 'clear-all'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'clear-used'
      c_sat_qc(8) = 'cloudy-used'
    CASE(30)
      cname_instr='WINDSAT'
      nchan=16
      nobs=16
      n_sat_qc=8                    ! currently defined QCs in subroutine satqc_mwimg
      c_sat_qc(1) = 'clear-all'
      c_sat_qc(2) = 'used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'clear-used'
      c_sat_qc(8) = 'cloudy-used'

    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT

!-------------------------------------------------------------------------------
! Section 1.1.5: dmsprainy data
!-------------------------------------------------------------------------------
  ELSEIF (TRIM(mode) == 'dmsprainy' .OR. TRIM(mode) == 'rainyamsre' &
            .OR. TRIM(mode) == 'rainytmi' .OR. TRIM(mode) == 'rainyssmis') THEN
    cname_sat = TRIM(csat_num(index,satellite))
    SELECT CASE (sensor)
    CASE(6)
      cname_instr='SSM/I'
      nchan=7
      nobs=7
      n_sat_qc=5                    ! currently defined QCs in subroutine satqc_dmsprainy
      c_sat_qc(1) = ' iter <= 5'
      c_sat_qc(2) = 'iter <= 10'
      c_sat_qc(3) = 'iter <= 15'
      c_sat_qc(4) = ' iter > 15'
      c_sat_qc(5) = 'good 1dvar' 
    CASE(17)
      cname_instr='AMSRE'
      nchan=12
      nobs=12
      n_sat_qc=5                    ! currently defined QCs in subroutine satqc_dmsprainy
      c_sat_qc(1) = ' iter <= 5'
      c_sat_qc(2) = 'iter <= 10'
      c_sat_qc(3) = 'iter <= 15'
      c_sat_qc(4) = ' iter > 15'
      c_sat_qc(5) = 'good 1dvar'
    CASE(9)
      cname_instr='TMI'
      nchan=9
      nobs=9
      n_sat_qc=5                    ! currently defined QCs in subroutine satqc_dmsprainy
      c_sat_qc(1) = ' iter <= 5'
      c_sat_qc(2) = 'iter <= 10'
      c_sat_qc(3) = 'iter <= 15'
      c_sat_qc(4) = ' iter > 15'
      c_sat_qc(5) = 'good 1dvar'
   CASE(10)
      cname_instr='SSMIS'
      nchan=24
      nobs=24
      n_sat_qc=5                    ! currently defined QCs in subroutine satqc_dmsprainy
      c_sat_qc(1) = ' iter <= 5'
      c_sat_qc(2) = 'iter <= 10'
      c_sat_qc(3) = 'iter <= 15'
      c_sat_qc(4) = ' iter > 15'
      c_sat_qc(5) = 'good 1dvar'
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT
!-------------------------------------------------------------------------------
! Section 1.1.6: TCWV data
!-------------------------------------------------------------------------------
  ELSEIF (TRIM(mode) == 'tcwv' .OR. TRIM(mode) == 'tcwvamsre' &
           .OR. TRIM(mode) == 'tcwvtmi' .OR. TRIM(mode) == 'tcwvssmis' .OR. TRIM(mode) == 'meris') THEN
    cname_sat = TRIM(csat_num(index,satellite))
    SELECT CASE (sensor)
    CASE(6)
      cname_instr='SSM/I'
      nchan=1
      nobs=1
      n_sat_qc=5                    ! currently defined QCs in subroutine satqc_tcwv
      c_sat_qc(1) = ' iter <= 5'
      c_sat_qc(2) = 'iter <= 10'
      c_sat_qc(3) = 'iter <= 15'
      c_sat_qc(4) = ' iter > 15'
      c_sat_qc(5) = 'good 1dvar' 
    CASE(17)
      cname_instr='AMSRE'
      nchan=1
      nobs=1
      n_sat_qc=5                    ! currently defined QCs in subroutine satqc_tcwv
      c_sat_qc(1) = ' iter <= 5'
      c_sat_qc(2) = 'iter <= 10'
      c_sat_qc(3) = 'iter <= 15'
      c_sat_qc(4) = ' iter > 15'
      c_sat_qc(5) = 'good 1dvar'
    CASE(10)
      cname_instr='SSMIS'
      nchan=1
      nobs=1
      n_sat_qc=5                    ! currently defined QCs in subroutine satqc_tcwv
      c_sat_qc(1) = ' iter <= 5'
      c_sat_qc(2) = 'iter <= 10'
      c_sat_qc(3) = 'iter <= 15'
      c_sat_qc(4) = ' iter > 15'
      c_sat_qc(5) = 'good 1dvar'
    CASE(9)
      cname_instr='TMI'
      nchan=1
      nobs=1
      n_sat_qc=5                    ! currently defined QCs in subroutine satqc_tcwv
      c_sat_qc(1) = ' iter <= 5'
      c_sat_qc(2) = 'iter <= 10'
      c_sat_qc(3) = 'iter <= 15'
      c_sat_qc(4) = ' iter > 15'
      c_sat_qc(5) = 'good 1dvar'
    CASE(174)
      cname_instr='MERIS'
      nchan=1
      nobs=1
      n_sat_qc=7                   
      c_sat_qc(1) = '  all'        ! currently defined QCs in subroutine satqc_mw_tcwv
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT

!-------------------------------------------------------------------------------
! Section 1.1.7: Ozone
!-------------------------------------------------------------------------------
  ELSEIF (TRIM(mode) == 'o3' .OR. TRIM(mode) == 'o3knmi' .OR. TRIM(mode) == 'o3msg') THEN
    n_sat_qc=6
    c_sat_qc(1) = '    used'  ! Currently defined sat_qcs for o3 (see satqc_o3)
    c_sat_qc(2) = '   black'  ! Have leading blanks to get same length as 'Basic QC'
    c_sat_qc(3) = '  QC = 0'
    c_sat_qc(4) = '  SOE<10'
    c_sat_qc(5) = '   CC>80'
    c_sat_qc(6) = 'Obs passed FG Check'

    cname_sat = TRIM(csat_num(index,satellite))

    SELECT CASE(sensor)
    CASE(161)
      cname_instr='MIPAS'
      nchan=16
      nobs=16
    CASE(170)
      cname_instr='GOME'
      nchan=1
      nobs=1
    CASE(172)
      cname_instr='GOMOS'
      nchan=80
      nobs=80
    CASE(175)
      cname_instr='SCIAMACHY'
      nchan=1
      nobs=1
    CASE(394)
      cname_instr='OMI'
      nchan=1
      nobs=1
    CASE(220)
      cname_instr='GOME2'
      nchan=1
      nobs=1
    CASE(207)
      cname_instr='SEVIRI'
      nchan=1
      nobs=1
    CASE(386)
      cname_instr='MLS'
      nchan=13
      nobs=13
    CASE(387) !AURA-MLS
      cname_instr='MLS'
      nchan=17
      nobs=17
    CASE(431)
      cname_instr='TOMS'
      nchan=1
      nobs=1
    CASE(624)
      cname_instr='SBUV'
      nchan=6
      nobs=6
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT
  ELSEIF (TRIM(mode) == 'temp') THEN
    n_sat_qc=6
    c_sat_qc(1) = '    used'  ! Currently defined sat_qcs for temp (see satqc_temp)
    c_sat_qc(2) = '   black'  ! Have leading blanks to get same length as 'Basic QC'
    c_sat_qc(3) = '  QC = 0'
    c_sat_qc(4) = '  SOE<10'
    c_sat_qc(5) = '   CC>80'
    c_sat_qc(6) = 'Obs passed FG Check'

    cname_sat = TRIM(csat_num(index,satellite))

    SELECT CASE(sensor)
    CASE(161)
      cname_instr='MIPAS'
      nchan=16
      nobs=16
    CASE(172)
      cname_instr='GOMOS'
      nchan=80
      nobs=80
    CASE(394)
      cname_instr='OMI'
      nchan=1
      nobs=1
    CASE(220)
      cname_instr='GOME2'
      nchan=1
      nobs=1
    CASE(175)
      cname_instr='SCIAMACHY'
      nchan=1
      nobs=1
    CASE(386)
      cname_instr='MLS'
      nchan=13
      nobs=13
    CASE(387) !AURA - MLS
      nchan=17
      nobs=17
      cname_instr='MLS'
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT
  ELSEIF (TRIM(mode) == 'pwc') THEN
    n_sat_qc=6
    c_sat_qc(1) = '    used'  ! Currently defined sat_qcs for pwc (see satqc_pwc)
    c_sat_qc(2) = '   black'  ! Have leading blanks to get same length as 'Basic QC'
    c_sat_qc(3) = '  QC = 0'
    c_sat_qc(4) = '  SOE<10'
    c_sat_qc(5) = '   CC>80'

    cname_sat = TRIM(csat_num(index,satellite))

    SELECT CASE(sensor)
    CASE(161)
      cname_instr='MIPAS'
      nchan=16
      nobs=16
    CASE(172)
      cname_instr='GOMOS'
      nchan=80
      nobs=80
    CASE(175)
      cname_instr='SCIAMACHY'
      nchan=1
      nobs=1
    CASE(394)
      cname_instr='OMI'
      nchan=1
      nobs=1
    CASE(220)
      cname_instr='GOME2'
      nchan=1
      nobs=1
    CASE(386)
      cname_instr='MLS'    ! UARS
      nchan=13
      nobs=13
    CASE(387)
      cname_instr='MLS'    ! AURA
      nchan=17
      nobs=17
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT
  
!-------------------------------------------------------------------------------
! Section 1.1.8: AIRS data
!-------------------------------------------------------------------------------
  ELSEIF (TRIM(mode) == 'airs') THEN
    WRITE(cname_sat,'(a4)') 'Aqua'
    SELECT CASE (sensor)
    CASE(7)
      cname_instr='AIRS' 
      nchan= airs_chan_num     
      nobs = nchan 
      n_sat_qc=7                    ! currently defined QCs in subroutine satqc_hsris
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT

!-------------------------------------------------------------------------------
! Section 1.1.9: IASI data
!-------------------------------------------------------------------------------
  ELSEIF (TRIM(mode) == 'iasi') THEN
    cname_sat = TRIM(csat_num(index,satellite))
    SELECT CASE (sensor)
    CASE(16)
      cname_instr='IASI' 
      nchan= iasi_chan_num     
      nobs = nchan 
      n_sat_qc=7                    ! currently defined QCs in subroutine satqc_hsris
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT

!-------------------------------------------------------------------------------
! Section 1.1.9: GPSRO data
!-------------------------------------------------------------------------------
  ELSEIF (TRIM(mode) == 'gpsro') THEN
    cname_sat=csat_num(index,satellite)
    
    SELECT CASE (sensor)
    CASE(102,103,202)
      cname_instr='GPS Radio Occultation'

      n_sat_qc=7                    ! Currently defined QCs in subroutine satqc_gpsro
                                    ! For the time being these are just dummy thresholds
                                    ! with no particular meaning.
      c_sat_qc(1) = 'retrtype <= 10000'
      c_sat_qc(2) = 'retrtype <= 20000'
      c_sat_qc(3) = 'retrtype <= 30000'
      c_sat_qc(4) = 'retrtype <= 40000'
      c_sat_qc(5) = 'retrtype > 40000' 
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passive data'

      ! Set number of layers; if not defined in namelist, set up for default=50
      IF ( ALL(pres_t == rundef) .OR. ALL(pres_b == rundef) ) THEN
        nchan = 50
      ELSE
        nchan = COUNT( pres_t /= rundef .AND. pres_b /= rundef )
      ENDIF 
      
      nobs = nchan
      
    CASE DEFAULT
      PRINT*, 'init_sat_info_files: Unimplemented sensor for mode '//TRIM(mode)
      CALL EXIT(1)
    END SELECT
!-------------------------------------------------------------------------------
! Section 1.1.10: AMVs
!-------------------------------------------------------------------------------
  ELSEIF( TRIM(mode) == 'scatt_speed' .OR. TRIM(mode) == 'scatt_dir'  &
      .OR. TRIM(mode) == 'scatt_u'     .OR. TRIM(mode) == 'scatt_v'    &
      .OR. TRIM(mode) == 'scatt_vd' ) THEN                                 
      nobs=1
      n_sat_qc=1
      c_sat_qc(1) = 'Active'

      nchan = 1

      SELECT CASE (satellite)
      CASE (2)                              ! IFS-invented satids
        cname_sat = 'ERS-2'
        cname_instr='' 
      CASE (4) 
        cname_sat = 'METOP-A'
        cname_instr='ASCAT' 
      CASE (281)
        cname_sat = 'QuikSCAT'
        cname_instr='' 
      CASE DEFAULT
        cname_sat = TRIM(csat_num(index,satellite))
      END SELECT
  ELSEIF( TRIM(mode) == 'slmoist') THEN                                 
      nobs=1
      n_sat_qc=2
      c_sat_qc(1) = 'fgrej'
      c_sat_qc(2) = 'VarQC' 

      nchan = 1

      SELECT CASE (satellite)
      CASE (2)                              ! IFS-invented satids
        cname_sat = 'ERS-2'
        cname_instr='' 
      CASE (4) 
        cname_sat = 'METOP-A'
        cname_instr='ASCAT' 
      CASE (281)
        cname_sat = 'QuikSCAT'
        cname_instr='' 
      CASE DEFAULT
        cname_sat = TRIM(csat_num(index,satellite))
      END SELECT
  ELSEIF( TRIM(mode) == 'iras') THEN                                 
      cname_sat=csat_num(index,satellite)
      cname_instr='IRAS'
      nchan=20
      nobs=20
      n_sat_qc=7                         ! currently defined QCs in subroutine satqc_hirs
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
  ELSEIF( TRIM(mode) == 'mwhs') THEN                                 
      cname_sat=csat_num(index,satellite)
      cname_instr='MWHS'   
      nchan=5
      nobs=5
      n_sat_qc=7                    ! currently defined QCs in subroutine satqc_amsu
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
  ELSEIF( TRIM(mode) == 'mwts') THEN                                 
      cname_sat=csat_num(index,satellite)
      cname_instr='MWTS'
      nchan=4
      nobs=4
      n_sat_qc=7                         ! currently defined QCs in subroutine satqc_amsu
      c_sat_qc(1) = 'clear'
      c_sat_qc(2) = ' used'
      c_sat_qc(3) = 'black'
      c_sat_qc(4) = 'fgrej'
      c_sat_qc(5) = 'VarQC'
      c_sat_qc(6) = 'Obs passed FG Check'
      c_sat_qc(7) = 'VarBC passie data'
  ELSE
    PRINT*, 'init_sat_info_files: Unimplemented mode '//TRIM(mode)
    CALL EXIT(1)
  ENDIF  ! for "IF ( TRIM(mode)" - see "Section 1.1.10: SCATs"  

  IF (cname_sat == '-9') THEN
     PRINT*, 'init_sat_info_files: Unimplemented satellite :',satellite
     CALL EXIT(1)
  ENDIF

  PRINT*,'INIT_SAT_INFO: cname_sat ',cname_sat
  PRINT*,'INIT_SAT_INFO: cname_instr ',cname_instr

!-------------------------------------------------------------------------------
! Section 1.2: Set number of levels/channels for output to standard levels
!-------------------------------------------------------------------------------
  nchan_in=nchan

  IF(TRIM(mode)=='o3'.and.l_inter) THEN
     nchan=nchan_in
     IF ( sensor == 624)                       nchan=7           !SBUV
     IF ( satellite == 60 .and. sensor == 161) nchan=16          !MIPAS on ENVISAT
     IF ( satellite == 60 .and. sensor == 172) nchan=16          !GOMOS on ENVISAT 
     IF ( satellite ==785 .and. sensor == 387) nchan=17          !MLS on AURA
    nobs=nchan
  ENDIF

  IF(TRIM(mode)=='o3knmi'.and.l_inter) THEN
     nchan=nchan_in
     IF ( sensor == 624)                       nchan=7           !SBUV
     IF ( satellite == 60 .and. sensor == 161) nchan=16          !MIPAS on ENVISAT
     IF ( satellite == 60 .and. sensor == 172) nchan=16          !GOMOS on ENVISAT
     nobs=nchan
  ENDIF

  IF(TRIM(mode)=='o3msg'.and.l_inter) THEN
     nchan=nchan_in
     nobs=nchan
  ENDIF

  IF(TRIM(mode)=='pwc'.and.l_inter) THEN
     nchan=nchan_in
     IF ( satellite == 60 .and. sensor == 161) nchan=16          !MIPAS on ENVISAT
     IF ( satellite == 60 .and. sensor == 172) nchan=16          !GOMOS on ENVISAT
     nobs=nchan
  ENDIF

  IF(TRIM(mode)=='temp'.and.l_inter) THEN
     nchan=nchan_in
     IF ( satellite == 60 .and. sensor == 161) nchan=16          !MIPAS on ENVISAT
     IF ( satellite == 60 .and. sensor == 172) nchan=16          !GOMOS on ENVISAT
     IF ( satellite ==785 .and. sensor == 387) nchan=17          !MLS on AURA
     nobs=nchan
  ENDIF

!-------------------------------------------------------------------------------
! Section 2: Set output file names
!-------------------------------------------------------------------------------

! NetCDF files
!-------------------------------------------------------------------------------
  WRITE(file_nc_hist,'(a5,a,a1,i3.3,a1,i3.3,a3)') 'hist_',TRIM(mode),'_',satellite,'_',sensor,'.nc'
  WRITE(file_nc_geo_w,'(a9,a,a1,i3.3,a1,i3.3,a3)')  &
                      'geo_week_',TRIM(mode),'_',satellite,'_',sensor,'.nc'
  WRITE(file_nc_geo_m,'(a10,a,a1,i3.3,a1,i3.3,a3)')  &
                      'geo_month_',TRIM(mode),'_',satellite,'_',sensor,'.nc'
  WRITE(file_nc_hov,'(a4,a,a1,i3.3,a1,i3.3,a3)') 'hov_',TRIM(mode),'_',satellite,'_',sensor,'.nc'
  WRITE(file_nc_histo,'(a6,a,a1,i3.3,a1,i3.3,a3)') 'histo_',TRIM(mode),'_',satellite,'_',sensor,'.nc'

!-------------------------------------------------------------------------------
END SUBROUTINE  init_sat_info_files

SUBROUTINE  alloc_init(l_history,l_hov,l_geomean,l_histo     ,&
                       nchan,nselect,narea,maxsurf,maxflag,ierr)
!-------------------------------------------------------------------------------
!
! Description:
!   Allocation of arrays needed in the averaging and output routines of this
!   module. Initialization of arrays (with 0).
!   Arrays are allocated depending on the subroutines specified
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! initial    20001010   stc / Ch. Ko"pken
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
  LOGICAL, INTENT(IN)   :: &
    l_history,l_hov,l_geomean,l_histo  ! switches for the different output types

  INTEGER, INTENT(IN)   :: &
    nchan    ,&!  
    nselect  ,&!
    narea    ,&!
    maxsurf  ,&!
    maxflag

  INTEGER, INTENT(OUT)  :: &
    ierr

  INTEGER               :: &
    iallo,nlat_h

  INTEGER  :: final_nb_flags

!-------------------------------------------------------------------------------
! Begin Subroutine alloc_init
!-------------------------------------------------------------------------------
  nlat_h=INT(180/dlat_h)  ! number of latitude lines in grid (=180/dlat_h)

!-------------------------------------------------------------------------------
! Section 1: allocate fields of ...
!-------------------------------------------------------------------------------

final_nb_flags=max_satqc+10

! Section 1.1: allcate fields for averages on grographical grid
!--------------------------------------------------------------------------------
! allocate fields for subroutine add_geo
  IF (l_geomean) THEN
     ALLOCATE ( g_number(final_nb_flags,nselect,nlat,nlon), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( g_obs(final_nb_flags,nselect,nlat,nlon), STAT=iallo )        ; ierr=ierr+iallo
     ALLOCATE ( g_fg_dep(final_nb_flags,nselect,nlat,nlon), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( g_an_dep(final_nb_flags,nselect,nlat,nlon), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( g_bcor(final_nb_flags,nselect,nlat,nlon), STAT=iallo )       ; ierr=ierr+iallo
     ALLOCATE ( g_obs_rms(final_nb_flags,nselect,nlat,nlon), STAT=iallo )    ; ierr=ierr+iallo
     ALLOCATE ( g_fg_dep_rms(final_nb_flags,nselect,nlat,nlon), STAT=iallo ) ; ierr=ierr+iallo
     ALLOCATE ( g_an_dep_rms(final_nb_flags,nselect,nlat,nlon), STAT=iallo ) ; ierr=ierr+iallo
     ALLOCATE ( g_bcor_rms(final_nb_flags,nselect,nlat,nlon), STAT=iallo )   ; ierr=ierr+iallo
     ALLOCATE ( ngeo(final_nb_flags,nselect), STAT=iallo) ; ierr=ierr+iallo
     g_number=0
     g_obs   =0.        ; g_obs_rms=0.
     g_fg_dep=0.        ; g_fg_dep_rms=0.
     g_an_dep=0.        ; g_an_dep_rms=0.
     g_bcor=0.          ; g_bcor_rms=0.
     ngeo=0
  ENDIF

!-------------------------------------------------------------------------------
! Section 1.2: allocate fields for lat-time Hovmoeller
!--------------------------------------------------------------------------------
! allocate fields for subroutine add_hov
  IF (l_hov) THEN
     ALLOCATE ( h_number(nlat_h,nselect,final_nb_flags), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( h_obs(nlat_h,nselect,final_nb_flags), STAT=iallo )        ; ierr=ierr+iallo
     ALLOCATE ( h_fg_dep(nlat_h,nselect,final_nb_flags), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( h_an_dep(nlat_h,nselect,final_nb_flags), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( h_bcor(nlat_h,nselect,final_nb_flags), STAT=iallo )       ; ierr=ierr+iallo
     ALLOCATE ( h_obs_rms(nlat_h,nselect,final_nb_flags), STAT=iallo )        ; ierr=ierr+iallo
     ALLOCATE ( h_fg_dep_rms(nlat_h,nselect,final_nb_flags), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( h_an_dep_rms(nlat_h,nselect,final_nb_flags), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( h_bcor_rms(nlat_h,nselect,final_nb_flags), STAT=iallo )       ; ierr=ierr+iallo
     ALLOCATE ( nhov(nselect,final_nb_flags), STAT=iallo) ; ierr=ierr+iallo
     h_number=0
     h_obs   =0.	; h_obs_rms=0.        
     h_fg_dep=0.	; h_fg_dep_rms=0.
     h_an_dep=0.	; h_an_dep_rms=0.
     h_bcor=0.		; h_bcor_rms=0.
     nhov=0
  ENDIF

!-------------------------------------------------------------------------------
! Section 1.3: allocate fields for story files
!--------------------------------------------------------------------------------
! allocate fields for subroutine add_hist
  IF (l_history) THEN
     ALLOCATE ( hist_number(nselect,narea,maxsurf,final_nb_flags), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( hist_obs(nselect,narea,maxsurf,final_nb_flags), STAT=iallo )        ; ierr=ierr+iallo
     ALLOCATE ( hist_fg_dep(nselect,narea,maxsurf,final_nb_flags), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( hist_an_dep(nselect,narea,maxsurf,final_nb_flags), STAT=iallo )     ; ierr=ierr+iallo
     ALLOCATE ( hist_fg_dep_cor(nselect,narea,maxsurf,final_nb_flags), STAT=iallo ) ; ierr=ierr+iallo
     ALLOCATE ( hist_an_dep_cor(nselect,narea,maxsurf,final_nb_flags), STAT=iallo ) ; ierr=ierr+iallo
     ALLOCATE ( hist_bcor(nselect,narea,maxsurf,final_nb_flags), STAT=iallo )       ; ierr=ierr+iallo
     ALLOCATE ( hist_obs_rms(nselect,narea,maxsurf,final_nb_flags), STAT=iallo )    ; ierr=ierr+iallo
     ALLOCATE ( hist_fg_dep_cor_rms(nselect,narea,maxsurf,final_nb_flags), STAT=iallo ) ; ierr=ierr+iallo
     ALLOCATE ( hist_an_dep_cor_rms(nselect,narea,maxsurf,final_nb_flags), STAT=iallo ) ; ierr=ierr+iallo
     ALLOCATE ( hist_bcor_rms(nselect,narea,maxsurf,final_nb_flags), STAT=iallo )   ; ierr=ierr+iallo
     hist_number=0
     hist_obs   =0.        ; hist_obs_rms=0.
     hist_fg_dep=0.        ; hist_fg_dep_cor=0.
     hist_an_dep=0.        ; hist_an_dep_cor=0.
     hist_fg_dep_cor_rms=0.; hist_fg_dep_cor_rms=0.
     hist_bcor=0.          ; hist_bcor_rms=0.
  ENDIF

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE alloc_init

SUBROUTINE fbdatin_o3(iunit,satellite,sensor,begintime,endtime,l_inter,nchan_in ,&! input
                      rlat,rlon,pres_t,pres_b,obs,surf_typ,zheight              ,&! output
                      isub,nsub                                                 ,&! input/output
                      ierr,lend)
!-------------------------------------------------------------------------------
!
! Description:
! Reads ozone information from reo3 feedback file. All layers are read. If l_inter=.false.
! the output layers are the same as the input layers. If l_inter=.true. the ozone
! values are interpolated onto the output layers.
!
!   Namelist parameters used:
!
! Method: Read feedback file (record by record) and extract data usage information.
!
! Author : Antje Dethof
!          M. DRAGOSAVAC    *ECMWF*       15/09/87. (BUFR bits)
!          E. ANDERSSON     *ECMWF*       1996-97   (Feedback)
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   200010??   Antje Dethof
!            20010626   Niels Bormann: "obs_data" structure
!            20011108   Niels Bormann: Revised selection by (begintime,endtime]
!            20020221   Antje Dethof: Prepared for GOMOS BUFR files
!            20080331   Mohamed DAHOUI: Redefine "used" flag to remove VarBC Passive data
!
!===============================================================================
!
!     EXTERNALS.
!     ----------
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUBOX  
!         CALL PBBUFR 
!         CALL BUS012 
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
  INTEGER, INTENT(IN)  :: &
    iunit      ,&! unit number
    satellite  ,&! satellite id
    sensor     ,&! sensor id
    begintime  ,&! Begin (yyyymmddhh) of monitoring interval (exclusive)
    endtime    ,&! End time (yyyymmddhh) of monitoing interval (inclusive)
    nchan_in     ! number of satellite channels/layers
    
  LOGICAL, INTENT(IN) ::  &
    l_inter     !switch for intepolation of output to 'standard' pressure levels

  INTEGER, INTENT(OUT) :: &
    surf_typ  ,&! surface type
    ierr        ! error flag 0/1=ok/error

  INTEGER, INTENT(INOUT) :: &
    isub,nsub   ! indix to count subsets

  REAL, INTENT(IN)    :: &
    pres_t(:) ,&! Top pressure of layers to monitor
    pres_b(:)   ! Bottom pressure of layers to monitor

  TYPE(obs_data), INTENT(OUT) :: obs(:) ! out data for all output layers

  REAL, INTENT(OUT)    :: &
    rlat,rlon ,&! location of data
    zheight(:)  ! height of o3 measurement

  LOGICAL, INTENT(OUT) ::  &
    lend        ! .false.=end of file


! BUFR  parameters, scalars, arrays:
!-----------------------------------
  INTEGER, PARAMETER :: &  
    maxchan_in=500  ,&!
    NVIND=2147483647 ,&!
    NQI = 3          ,&!
    NBYTPW=4         ,&!
    nmax_o3=426        !

  INTEGER, PARAMETER :: & !BUFR  integer parameters
    JSUP   = 9     ,&!
    JSEC0  = 3     ,&!
    JSEC1  = 40    ,&!
    JSEC2  = 4096    ,&!
    JSEC3  = 4     ,&!
    JSEC4  = 2     ,&!
    JELEM  = 160000 ,&!
    JSUBS  = 400   ,&!
    JCVAL  = 150   ,&!
    JBUFL  = 8192  ,&!
    JBPW   = 32    ,&!
    JTAB   = 3000   ,&!
    JCTAB  = 120   ,&!
    JCTST  = 1800  ,&!
    JCTEXT = 1200  ,&!
    JWORK  = 4096000,&!
    JKEY   = 46    ,&!
    JBYTE  = 350000,&!
    JVALS  = 350000,&!
    JOTP   = 10      !

  INTEGER :: &    !BUFR integer arrays
    KBUFF(JBUFL) ,&!
    KSUP(JSUP)   ,&!
    KSEC0(JSEC0) ,&!
    KSEC1(JSEC1) ,&!
    KSEC2(JSEC2) ,&!
    KSEC3(JSEC3) ,&!
    KSEC4(JSEC4) ,&!
    KEY(JKEY)    ,&!
    KREQ(2)      ,&!
    KTDLST(JELEM),&!
    KTDEXP(JELEM),&!
    KDATA(200)   ,&!
    KBOXR(JWORK)

! Pointers to entries in BUFR feedback file  
!------------------------------------------
  INTEGER    :: &
    IPSTID=iundef  ,&! Pointer to satellite/station id          001007
    IPLAT=iundef   ,&! Pointer to latitude                                      005001
    IPLON=iundef   ,&! Pointer to longitude                                     006001
    IPYEAR=iundef  ,&! Pointer to year                                          004001
    IPANREV=iundef ,&! Analysis report event flags                      033220
    IPANRSTF=iundef,&! Analysis report satus flags                      033233
    IPSSIOB=iundef ,&! Instrument specification for RAD-1C      002019
    ippt=iundef    ,&! product type                         002172
    ipsol=iundef   ,&! Solar elevaton                       007022
    ipfov=iundef   ,&! Field of view number                 005043
    ipcc=iundef    ,&! cloud cover                          020010
    ipctp=iundef   ,&! cloud top pressure                   020016
    ipqc=iundef    ,&! Data qc flag                         033003
    IPNLEV=iundef    ! Number of O3 layers to follow            010040

! Other parameters, scalars, arrays:
!-----------------------------------
  TYPE(info_flag), ALLOCATABLE :: &
    flag_in(:) ! flag information for individual obs

  INTEGER    :: &
    nchan_in_good  ,&! number of not missing data layers found in fb file
    isat,isensor   ,&! satellite and sensor in a record read
    irerr          ,&!reading error
    iallo          ,&!reading error
    yy,mm,dd,hh,mi,sec ,&! date, time from record read
    nlev           ,&!number of layers in ozone fb file  
    ilev_b,ilev_t  ,&
    irow_o3(nmax_o3),&!
    i,ilev,j,je,jt,k,kl,kn,kerr,iret,iread,&
    iadd,ke,ja,jj,ist,iend        ,&
    ioffo3         ,&!
    iobtype        ,&!
    ibobtyp        ,&!
    ibcdtyp        ,&!
    kel            ,&!
    kbox           ,&!
    kapp           ,&!
    klen           ,&!
    ktdlen         ,&!
    ktdexl         ,&!
    kbufl=0        ,&!
    IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL        ,&!
    IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST               ,&!
    IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP                   ,&!
    IA3VLRANDEP,IA3VHRANDEP,IA3VPGE                     ,&!
    IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER        ,&!
    I3VDTEV,IANDSTF,IANRSTF,IANREV,IFGQCFL,IANQCFL   

   INTEGER :: ii

  REAL, PARAMETER :: &
    RVIND=1.7E38    ,&!
    eps=10.E-10 

  REAL(KIND=8) :: in_time   ! Time of input data record (yyyymmddhh.{mi/60})

  REAL  :: &
    obs_dat_in(maxchan_in)  ,&! obs values read from fb file
    fg_dep_in(maxchan_in)   ,&! fg_dep read from fb file
    an_dep_in(maxchan_in)   ,&! an_dep read from fb file
    bias_cor_in(maxchan_in) ,&! bias corr. read from fb file
    p_top_in(maxchan_in)    ,&! pressure at top of o3 input layer read from fb file
    p_bot_in(maxchan_in)    ,&! pressure at bot of o3 input layer read from fb file
    zheight_in(maxchan_in)  ,&! height of o3 measurement read from fb file
    p_b,p_t               ,&! place holders for p_top,p_bot
    dp ,&
    VALUES(JVALS),&!
    VALS(JVALS)

  INTEGER, DIMENSION(maxchan_in) :: sat_qc_o3
  
  REAL*8 VALUES64(JVALS)
  REAL*8 VALS64(JVALS)

  INTEGER :: kapp_old, klen_old , kbox_old

  CHARACTER (LEN=64) :: CNAMES(JELEM), CBOXN(JELEM*4)  
  CHARACTER (LEN=24) :: CUNITS(JELEM), CBOXU(JELEM*4)
  CHARACTER (LEN=80) :: CVALS(JVALS), fb_fileo3
  CHARACTER (LEN=8)  :: CDSTID, CDCLMO, CQCTEXT, CSCAT(4)

  LOGICAL :: &
    LLMISSING      ,&!
    LLPASSIVE      ,&!
    LLBLACKLISTED  ,&!
    LLRDBREJ       ,&!
    LLFGREJECTED   ,&!
    LLREDUNDANT    ,&!
    LLVARQC_FLAGGED,&!
    LLUSED         ,&!
    LLACTIVE       ,&!
    LLREJECTED     ,&!
    LLVERCO        ,&!
    LLPADDY=.FALSE.,&!
    LLSATEM        ,&!
    LLFAIL         ,&!
    LL4DVAR          !

!-------------------------------------------------------------------------------
! Begin Subroutine fbdatin_o3    
!-------------------------------------------------------------------------------

  LLPADDY=.FALSE.

  data_o3%ipt           =iundef
  data_o3%sol_elev      =rundef
  data_o3%fov           =iundef
  data_o3%cc            =iundef
  data_o3%cloud_top_pres=iundef
  data_o3%iqc           =iundef

  obs%obs_dat  = rundef  ; obs%fg_dep = rundef ; obs%an_dep = rundef  
  obs%bias_cor = rundef
  obs_dat_in   = rundef   ; fg_dep_in = rundef  ; an_dep_in = rundef ; bias_cor_in = rundef
  p_top_in     = rundef   ; p_bot_in  = rundef

  iallo=0
  ierr=0
  ALLOCATE ( flag_in(maxchan_in) , STAT=iallo ) ; ierr = ierr + iallo
  IF (ierr /= 0) THEN
     PRINT *,'FBDATIN_O3: Error in allocating data arrays !'
     CALL EXIT(1)
  ENDIF

  flag_in%active = 0    ; flag_in%used = 0 ; flag_in%varqc = 0 ; flag_in%varqc_num = 0
  flag_in%blacklisted=0 ; flag_in%fgrej = 0; flag_in%rdbrej=0  ; flag_in%redundant = 0
  flag_in%passive = 0   ; flag_in%nodata = 0

!-------------------------------------------------------------------------------
! Section 1a:  READ BUFR RECORD
!-------------------------------------------------------------------------------
  IF (isub == 0) THEN

      DO J=1,JVALS
        VALS64(J)=RVIND
        KBOXR(J)=NVIND
      ENDDO
      KAPP_OLD=0
      KLEN_OLD=0
      KBOX_OLD=0
      DO ja=1,KAPP_OLD
        IADD=(ja-1)*KLEN_OLD
        DO JE=KBOX_OLD,1,-1
          VALS64(JE+IADD)=RVIND
          KBOXR(JE+IADD)=NVIND
        ENDDO
      ENDDO

      IERR=0
      IRET=0
!
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
      IF(iret == -1) THEN
        ierr=1
        lend=.true.
        RETURN  
      ENDIF
      IF(iret == -2 .or. iret == -3) THEN
        ierr=1 ; RETURN
      ENDIF
      IREAD=IREAD+1
!
      KBUFL=KBUFL/nbytpw+1
!
!-------------------------------------------------------------------------------
! Section 1b:  EXPAND BUFR MESSAGE.
!-------------------------------------------------------------------------------
      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)
      IBOBTYP=KSEC1(6)
      IBCDTYP=KSEC1(7)
      IF(KERR.NE.0) THEN
        PRINT*,'Error in BUS012: ',KERR
        PRINT*,' BUFR MESSAGE CORRUPTED'
        ierr=1 ; RETURN
      ENDIF
!
      IF(KSUP(6).GT.1) THEN
        KEL=MIN(JVALS/KSUP(6),JELEM)
      ELSE
        KEL=JELEM
      END IF
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
                  KEL,CNAMES,CUNITS,JVALS,VALUES64,CVALS,IERR)
!
!
      IF(ierr /= 0) THEN
        IF(ierr == 45) THEN
          ierr=0 ; RETURN
        ELSE
          ierr=1 ; RETURN
        ENDIF
      ENDIF
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(kerr /= 0) THEN
        ierr=1 ; RETURN
      ENDIF

      isub = 1       ! next subset to read
      nsub = ksec3(3) ! number of subsets in bufr record
  ENDIF
!-------------------------------------------------------------------------------
! Section 2:  Read first subset of BUFR record
!-------------------------------------------------------------------------------
    IF (isub > 0 .and. isub <= nsub) THEN

!-------------------------------------------------------------------------------
! Section 2a: USE MILAN'S BOX-TECHNIQUE TO GET A MATRIX OF FB-DATA
!             IF IT FAILS, USE PADDY'S FIX.
!-------------------------------------------------------------------------------
      IERR=0
      CALL BUBOX(isub,KSUP,KEL,KTDEXP,CNAMES,CUNITS,JVALS,VALUES64, &
                 KBOX,KAPP,KLEN,KBOXR,VALS64,CBOXN,CBOXU,IERR)
!               *ksub*    -  subset number
!               *KEL*   -  expected number of expanded table B elements
!               *KTDEXP*    -  array containing Bufr table B reference numbers
!               *cnames*  -  array containing element names
!               *cunits*  -  array containing element units
!               *jvals*   -  dimension of values array
!               *values*  -  array containing unpacked values
!
!        OUTPUT :
!
!               *kbox*    -  number of rows
!               *kapp*    -  number of columns
!               *klen*    -  offset fOR start of next column
!               *kboxr*   -  array containing Bufr table B reference numbers
!               *vals*    -  array containing unpacked values
!               *iERR*    -  returned errOR code

      VALUES=VALUES64
      VALS=VALS64

      KBOX_OLD=KBOX
      KAPP_OLD=KAPP
      KLEN_OLD=KLEN
      IF(IERR.EQ.0) THEN
        LLPADDY=.FALSE.
      ELSE
        ierr=1 ; RETURN
      ENDIF

! Un-comment the followin lines to PRINT SECTION 4 IN A BOX-MATRIX LAY-OUT.
!--------------------------------------------------------------------------

!        DO JJ=1,(KAPP-1)/8+1
!          IST=(JJ-1)*8+1
!          IEND=JJ*8
!          DO JE=1,KBOX
!            WRITE(6,'(1X,A,1X,I5,8(I7,F8.2))') ' BOX: ',JE &
!                                 ,(KBOXR(JE+(JA-1)*KLEN)   &
!                                 ,VALS (JE+(JA-1)*KLEN)    &
!                                 ,JA=IST,MIN(KAPP,IEND))
!          ENDDO
!       ENDDO

!-------------------------------------------------------------------------------
! Section 2b: FIND POINTERS TO LAT, LONG, DATE, STATION ID, etc
!-------------------------------------------------------------------------------
      IPSTID=NVIND      ! Pointer to satellite/station id               001007
      IPLAT=NVIND       ! Pointer to latitude                                   005001
      IPLON=NVIND       ! Pointer to longitude                                  006001
      IPYEAR=NVIND      ! Pointer to year                                               004001
      IPANREV=NVIND     ! Analysis report event flags                   033220
      IPANRSTF=NVIND    ! Analysis report satus flags                   033233
      IPSSIOB=NVIND     ! Instrument specification              002019
      ippt=NVIND        ! product type                          002172
      ipsol=NVIND       ! Solar elevaton                        007022
      ipfov=NVIND       ! Field of view number                  005043
      ipcc=NVIND        ! cloud cover                           020010
      ipctp=NVIND       ! cloud_top_pressure                    020016
      ipqc=NVIND        ! Data qc flag                          033003
      IPNLEV=NVIND      ! Number of O3 layers to follow                 010040

      DO JE=1,KTDEXL
        IF(KTDEXP(JE).EQ.001007) IPSTID=JE
        IF(IPLAT.EQ.NVIND .AND.            &
          (KTDEXP(JE).EQ.005001)) IPLAT=JE
        IF(IPLON.EQ.NVIND .AND.            &
          (KTDEXP(JE).EQ.006001)) IPLON=JE
        IF(KTDEXP(JE).EQ.004001 .AND. IPYEAR.EQ.NVIND) IPYEAR=JE
        IF(KTDEXP(JE).EQ.033220) IPANREV=JE
        IF(KTDEXP(JE).EQ.033233) IPANRSTF=JE
        IF(KTDEXP(JE).EQ.002019) IPSSIOB=JE
        IF(KTDEXP(JE).EQ.002172) ippt=JE
        IF(KTDEXP(JE).EQ.007022) ipsol=JE
        IF(KTDEXP(JE).EQ.005043) ipfov=JE
        IF(KTDEXP(JE).EQ.020010) ipcc=JE
        IF(KTDEXP(JE).EQ.020016) ipctp=JE
        IF(KTDEXP(JE).EQ.033003) ipqc=JE
        IF(KTDEXP(JE).EQ.010040) IPNLEV=JE
      ENDDO
      IF(IPLAT.EQ.NVIND .OR.    &
         IPLON.EQ.NVIND .OR.    &
         IPYEAR.EQ.NVIND .OR.   &
         IPANREV.EQ.NVIND .OR.  &
         IPANRSTF.EQ.NVIND .OR. &
         IPSTID.EQ.NVIND         ) THEN
         write(6,*) ' Missing from obs nb: ',IBOBTYP,IBCDTYP
         ierr=1 ; RETURN
      ENDIF
!
!-------------------------------------------------------------------------------
! Section 2c: FIND CMA-LIKE STATION ID AND OBSERVATION TYPE.
!-------------------------------------------------------------------------------
      IF(IBOBTYP.EQ.3) IOBTYPE=7                 !SATELLITE SOUNDING/O3 layers

      IF(IOBTYPE.LT.1 .or. IOBTYPE.GT.JOTP) THEN
        WRITE(6,*) ' IOBTYPE: ',IBOBTYP,IBCDTYP,IOBTYPE
        ierr=1 ; RETURN
      ENDIF
      LLSATEM=IOBTYPE.EQ.7 .AND. IBCDTYP.NE.127
      IF(.NOT.LLSATEM) THEN
        WRITE(6,*) ' LLSATEM: NO SATELLITE DATA ',LLSATEM
        ierr=1 ; RETURN
      ENDIF
      rlat=VALUES(IPLAT+(isub-1)*KEL)
      rlon=VALUES(IPLON+(isub-1)*KEL)
!
!-------------------------------------------------------------------------------
! Section 2d: FIND WHAT IS IN WHAT COLUMS OF THE BOX MATRIX.
!             SECOND CALL DOES 4D-Var
!-------------------------------------------------------------------------------
      LLFAIL=.FALSE.
      LL4DVAR=.FALSE.
      CALL APP3V(LL4DVAR,NVIND,RVIND                          &
                ,JELEM,JVALS,KAPP,KBOX,KLEN,KBOXR,VALS        &
                ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
                ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST        &
                ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP            &
                ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE              &
                ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL)
      LL4DVAR=.TRUE.
      IF(LLFAIL) CALL APP3V(LL4DVAR,NVIND,RVIND               &
                ,JELEM,JVALS,KAPP,KBOX,KLEN,KBOXR,VALS        &
                ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
                ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST        &
                ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP            &
                ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE              &
                ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL)

      IF(LLFAIL) THEN
!        WRITE(6,*) ' No feedback in report '
        ierr = 1
        isub = isub +1 
        IF (isub >= nsub) isub=0     
        RETURN
      ENDIF

!-------------------------------------------------------------------------------
! Section 3: Extract output informatin
!-------------------------------------------------------------------------------
! Section 3a: Common information for all layers
!-------------------------------------------------------------------------------
! no information about surface type at the moment
!------------------------------------------------
     surf_typ = iundef

! Date and time of observation.
!------------------------------
      yy  =  NINT(VALUES(IPYEAR))
      mm  =  NINT(VALUES(IPYEAR+1))
      dd  =  NINT(VALUES(IPYEAR+2))
      hh  =  NINT(VALUES(IPYEAR+3))
      mi   = NINT (VALUES(IPYEAR+4))
      sec  = NINT (VALUES(IPYEAR+5))

! Check that obs is in the right time slot
!-----------------------------------------
      in_time = DBLE(yy)*1000000. + DBLE(mm)*10000. + DBLE(dd)*100. &
                + DBLE(hh) + DBLE(mi)/60. + DBLE(sec)/3600.
      IF (begintime >= in_time .OR. endtime < in_time) THEN
        ierr=1
        isub = isub + 1
        IF(isub >= nsub) isub=0
        RETURN
      ENDIF

! Satellite and instr. ID
!------------------------
      isat=INT(VALUES(IPSTID))
      isensor=INT(VALUES(IPSSIOB))

! Check satellite and instr. ID
!------------------------------
     IF (isat /= satellite .or. isensor /= sensor ) THEN
        ierr=1
        isub = isub +1 
        IF (isub >= nsub) isub=0     
        RETURN
      ENDIF

! Data product type, solar elevation, fov, no. of layers
!-------------------------------------------------------
      IF (ABS(VALUES(ippt+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%ipt=VALUES(ippt+(isub-1)*KEL)
      IF (ABS(VALUES(ipsol+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%sol_elev=VALUES(ipsol+(isub-1)*KEL)
      IF (ABS(VALUES(ipfov+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%fov=VALUES(ipfov+(isub-1)*KEL)
      IF (ABS(VALUES(ipcc+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%cc=VALUES(ipcc+(isub-1)*KEL)
      IF (ABS(VALUES(ipctp+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%cloud_top_pres=VALUES(ipctp+(isub-1)*KEL)
      IF (ABS(VALUES(ipqc+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%iqc=VALUES(ipqc+(isub-1)*KEL)
      NLEV=VALUES(IPNLEV+(isub-1)*KEL)
      IF(NLEV > maxchan_in) THEN
         PRINT *,'FBDATIN_O3: WARNING!!! Too many layers in fb report, nlev= ',NLEV
         PRINT *,'FBDATIN_O3: WARNING!!! Report not used !'
         PRINT *,'FBDATIN_O3: Increase maxchan_in if necessary. Currently maxchan_in= ',maxchan_in
      ENDIF
!
!-------------------------------------------------------------------------------
! Section 3b:  LOOP ALL ENTRIES IN THE EXPANDED FB-BOX to extract
!              specific information for each individual layers
!-------------------------------------------------------------------------------
! Un-comment the following lines to get print out
!-------------------------------------------------
!      kn=0
!      irow_o3(:)= 0 
!      DO je=7,kbox
!        IF(KBOXR(JE) == 15020) THEN
!          kn = kn + 1
!          irow_o3(kn)= je
!          print*,'15020',kn,irow_o3(kn)
!        ENDIF
!      ENDDO


      ilev=0
      flag_in%passive = 0; flag_in%blacklisted = 0 ; flag_in%rdbrej = 0
      flag_in%fgrej = 0; flag_in%redundant = 0 ; flag_in%varqc = 0
      flag_in%used = 0; flag_in%active = 0 ; flag_in%varqc_num = 0 
      flag_in%nodata =0

      nchan_in_good = 0
      je=7
      box_loop: DO WHILE(je < kbox) 
! search for pressure levels    
!-----------------------------
        if (kboxr(je) /= 7004) THEN
           je = je +1
           CYCLE box_loop
        endif
        p_t = vals(je)        !found p_top
        je = je + 1
        if (kboxr(je) /= 7004) THEN
           PRINT *,'FBDATIN_O3: Error with feedback record. No bottom pressure !'
           EXIT box_loop
        ENDIF
        p_b = vals(je)       ! found p_bot
        je = je + 1
        read_one_level: DO WHILE(kboxr(je) /= 7004 .and. je <= kbox)
! search for ozone entry  
!-----------------------------
           IF(kboxr(je) /= 15020) THEN
             je = je + 1
             CYCLE read_one_level
           ELSE
 
! Found ozone entry. Skip if something is missing.
!-------------------------------------------------
             LLMISSING= &
                    ABS( VALS(JE+(IA3VBLFL-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VDTEV-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VDTST-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VHRANDEP-1)*KLEN) - RVIND ).LT.EPS
             IF(LLMISSING) THEN
                je = je + 1
                CYCLE box_loop
             ENDIF

! Next level, increase level counter
!-----------------------------------
             ilev=ilev+1
!
! blacklisted data.
!--------------------
              IANRSTF=NINT(VALUES(IPANRSTF+(isub-1)*KEL))
              IANDSTF=NINT(VALS(JE+(IA3VDTST-1)*KLEN))
              LLBLACKLISTED=IBITS(IANDSTF,4,1).EQ.1 .OR. &
                            IBITS(IANRSTF,4,1).EQ.1
! RDB-rejected data.
!--------------------
              I3VDTEV=NINT(VALS(JE+(IA3VDTEV-1)*KLEN))
              LLRDBREJ=IBITS(I3VDTEV,04,1).EQ.1

! redundant data.
!--------------------
              IANREV=NINT(VALUES(IPANREV+(isub-1)*KEL))
              LLREDUNDANT=IBITS(I3VDTEV,13,1).EQ.1 &
                   .OR.   IBITS(I3VDTEV,14,1).EQ.1 &
                   .OR.   IBITS(I3VDTEV,18,1).EQ.1 &
                   .OR.   IBITS(IANREV,10,1).EQ.1 

! passive data.
!--------------------
              LLPASSIVE=IBITS(IANDSTF,2,1).EQ.1

! Analysis and fg check flags.
!------------------------------
              IFGQCFL=NINT(VALS(JE+(IA3VFGFL-1)*KLEN))
              IANQCFL=NINT(VALS(JE+(IA3VQCFL-1)*KLEN))

! VarQC check done if datum event 27 set. Skip if not.
!------------------------------------------------------
              LLREJECTED=IBITS(IANDSTF,3,1).EQ.1
              LLVERCO=LLREJECTED .AND. IBITS(I3VDTEV,22,1).EQ.1
              LLFGREJECTED=(LLREJECTED .AND. (IFGQCFL.EQ.2 .OR. IFGQCFL.EQ.3)) &
                   .OR.   LLVERCO
!
! Count data by VarQC rejection flags.
!------------------------------------------------------
              LLVARQC_FLAGGED=IANQCFL.NE.0
!
! Active?
!---------
              LLACTIVE=.false.     !ADE
              IF(.NOT.LLFGREJECTED) THEN
                LLACTIVE=IBITS(IANDSTF,1,1).EQ.1
              ENDIF
!
! Used?
!---------
              LLUSED=LLACTIVE .AND. .NOT.LLREJECTED .AND. .NOT.LLPASSIVE

! obs that passed fg check
             IF (.NOT.LLFGREJECTED) THEN
                  sat_qc_o3(ilev)=1
             ELSE
                  sat_qc_o3(ilev)=0
             ENDIF
!
! Set missing intermediate layers  to missing values
!----------------------------------------------------
              IF(ilev > 1 .and. (p_t /= p_bot_in(ilev-1))) THEN
                 obs_dat_in(ilev) = rundef
                 p_top_in(ilev)=p_bot_in(ilev-1)
                 p_bot_in(ilev)=p_t
                 fg_dep_in(ilev) = rundef
                 an_dep_in(ilev) = rundef 
                 zheight_in(ilev) = rundef
                 ilev=ilev+1
              ENDIF
                
!-------------------------------------------------------------------------------
! Section 3c: assign O3 density, top and bottom pressure of layer 
!-------------------------------------------------------------------------------
              obs_dat_in(ilev)=vals(je)
              p_top_in(ilev)=p_t
              p_bot_in(ilev)=p_b
              fg_dep_in(ilev)=VALS(JE+(IA3VFC1DEP-1)*KLEN)
              an_dep_in(ilev)=VALS(JE+(IA3VHRANDEP-1)*KLEN)
              zheight_in(ilev)=rvind      

              IF(ABS(obs_dat_in(ilev) - RVIND) .lt. eps) obs_dat_in(ilev) = rundef
              IF(ABS(p_top_in(ilev) - RVIND) .lt. eps) p_top_in(ilev) = rundef
              IF(ABS(p_bot_in(ilev) - RVIND) .lt. eps) p_bot_in(ilev) = rundef
              IF(ABS(fg_dep_in(ilev) - RVIND) .lt. eps) fg_dep_in(ilev) = rundef
              IF(ABS(an_dep_in(ilev) - RVIND) .lt. eps) an_dep_in(ilev) = rundef
              IF(ABS(zheight_in(ilev) - RVIND) .lt. eps) zheight_in(ilev) = rundef

!-------------------------------------------------------------------------------
! no bias correction done at the moment
!-------------------------------------------------------------------------------
              bias_cor_in(ilev) = 0.

!-------------------------------------------------------------------------------
! Section 3d: Calculate overall QC flag
!-------------------------------------------------------------------------------
              IF(llpassive) flag_in(ilev)%passive = 1
              IF(llblacklisted) flag_in(ilev)%blacklisted = 1
              IF(llrdbrej) flag_in(ilev)%rdbrej = 1
              IF(llfgrejected) flag_in(ilev)%fgrej = 1
              IF(llredundant) flag_in(ilev)%redundant = 1
              IF(llvarqc_flagged) THEN
                flag_in(ilev)%varqc = 1
                flag_in(ilev)%varqc_num = IANQCFL
              ENDIF
              IF(llused) flag_in(ilev)%used = 1
              IF(llactive) flag_in(ilev)%active = 1

              je = je + 1
              nchan_in_good = nchan_in_good + 1
              CYCLE box_loop
           ENDIF
           je = je - 1
        ENDDO read_one_level
      ENDDO box_loop 

      isub = isub+1  !increase counter by 1 for reading next subset
  ELSE

      isub = 0       !reset counter to read next BUFR record 
      ierr = 1
  ENDIF  

!-------------------------------------------------------------------------------
! Section 3e: Return if no good data
!-------------------------------------------------------------------------------
  IF(MAXVAL(obs_dat_in) == rundef .or. &
     MAXVAL(fg_dep_in) == rundef .or. MAXVAL(an_dep_in) == rundef) THEN
     ierr=1
     RETURN
  ENDIF
!-------------------------------------------------------------------------------
! Section 4: Determine values for output layers
!-------------------------------------------------------------------------------
! Section 4a: No interpolation necessary if input layers = output layers
!-------------------------------------------------------------------------------
  IF(.not.l_inter) THEN
     IF(nchan_in == 1) THEN
        obs%obs_dat  = obs_dat_in(1)
        zheight      = zheight_in(1)
        obs%fg_dep   = fg_dep_in(1)
        obs%an_dep   = an_dep_in(1)
        obs%bias_cor = bias_cor_in(1)

        obs%flag%passive     = flag_in(1)%passive
        obs%flag%blacklisted = flag_in(1)%blacklisted
        obs%flag%rdbrej      = flag_in(1)%rdbrej
        obs%flag%fgrej       = flag_in(1)%fgrej
        obs%flag%redundant   = flag_in(1)%redundant
        obs%flag%varqc       = flag_in(1)%varqc
        obs%flag%varqc_num   = flag_in(1)%varqc_num
        obs%flag%used        = flag_in(1)%used
        obs%flag%active      = flag_in(1)%active
        if ( sat_qc_o3(1) == 1 ) then
          sat_qc(1)%l_qc(6) = .true.
          sat_qc(1)%nflag_qc(6)=sat_qc(1)%nflag_qc(6)+1
        else
          sat_qc(1)%l_qc(6) = .false.
        endif
     ELSE
        Do jj=1,ilev
! Loop over found layers and put them into the right place of the output array
           WHERE(pres_t == p_top_in(jj) )
              obs%obs_dat = obs_dat_in(jj)
              zheight     = zheight_in(jj)
              obs%fg_dep  = fg_dep_in(jj)
              obs%an_dep  = an_dep_in(jj)
              obs%bias_cor= bias_cor_in(jj)

              obs%flag%passive     = flag_in(jj)%passive
              obs%flag%blacklisted = flag_in(jj)%blacklisted
              obs%flag%rdbrej      = flag_in(jj)%rdbrej
              obs%flag%fgrej       = flag_in(jj)%fgrej
              obs%flag%redundant   = flag_in(jj)%redundant
              obs%flag%varqc       = flag_in(jj)%varqc
              obs%flag%varqc_num   = flag_in(jj)%varqc_num
              obs%flag%used        = flag_in(jj)%used
              obs%flag%active      = flag_in(jj)%active
           ENDWHERE
           if ( sat_qc_o3(jj) == 1 ) then
              sat_qc(jj)%l_qc(6) = .true.
              sat_qc(jj)%nflag_qc(6)=sat_qc(jj)%nflag_qc(6)+1
           else
              sat_qc(jj)%l_qc(6) = .false.
           endif
        ENDDO
     ENDIF
!-------------------------------------------------------------------------------
! Section 4b: Interpolation necessary if input layers /= output layers
!-------------------------------------------------------------------------------
  ELSEIF(l_inter) THEN
     obs%obs_dat = 0.
     obs%fg_dep  = 0.
     obs%an_dep  = 0.
     obs%flag%passive = 0; obs%flag%blacklisted = 0 ; obs%flag%rdbrej = 0
     obs%flag%fgrej = 0; obs%flag%redundant = 0 ; obs%flag%varqc = 0
     obs%flag%used = 0; obs%flag%active = 0 ; obs%flag%varqc_num = 0 
     obs%flag%nodata =0

 level_loop: DO j=1,SIZE(obs)         !Loop over output layers
!-------------------------------------------------------------------------------
! Section 4b.1: Determine top and bottom input layer needed 
!-------------------------------------------------------------------------------
       ilev = 1
       DO WHILE(pres_t(j) >= p_top_in(ilev) .and. ilev <= nchan_in_good)
          ilev = ilev +1
       ENDDO
       ilev_t = ilev - 1

       ilev=ilev_t
       DO WHILE(pres_b(j) > p_bot_in(ilev) .and. ilev <= nchan_in_good)
          ilev = ilev +1
       ENDDO
       ilev_b = ilev

! Interpolate beyond top and bottom of original layers
!-----------------------------------------------------
!       IF(ilev_t == 0) ilev_t=1
!       IF(ilev_b == 0) ilev_b=1
!       IF(ilev_t == nchan_in_good+1) ilev_t=ilev_b-1
!       IF(ilev_b == nchan_in_good+1) ilev_b=ilev_b-1
! Set layers copletely or partially above or below original input layers to missing 
!-----------------------------------------------------
       IF(ilev_t == 0 .or. ilev_b == 0 .or. &
          ilev_t == nchan_in_good+1 .or. ilev_b == nchan_in_good+1) THEN
             obs(j)%obs_dat = rundef
             obs(j)%fg_dep  =  rundef
             obs(j)%an_dep  = rundef
             obs(j)%bias_cor= 0.
             CYCLE level_loop
       ENDIF

! Deal with missing values (set to missing if 1 of the columns is missing)
!-------------------------------------------------------------------------
       DO ilev=ilev_t,ilev_b
          IF(obs_dat_in(ilev) == rundef .or. fg_dep_in(ilev) == rundef &
             .or. an_dep_in(ilev)== rundef) THEN
             obs(j)%obs_dat = rundef 
             obs(j)%fg_dep  =  rundef
             obs(j)%an_dep  = rundef
             obs(j)%bias_cor= 0.    
             CYCLE level_loop
          ENDIF
       ENDDO

!-------------------------------------------------------------------------------
! Section 4b.2: Output values if only 1 input layer involved
!-------------------------------------------------------------------------------
       IF(ilev_t == ilev_b) THEN
          dp = (pres_b(j)-pres_t(j))/(p_bot_in(ilev_b)-p_top_in(ilev_b))
          obs(j)%obs_dat  = obs(j)%obs_dat + obs_dat_in(ilev_b)*dp
          obs(j)%fg_dep   = obs(j)%fg_dep  + fg_dep_in(ilev_b)*dp
          obs(j)%an_dep   = obs(j)%an_dep  + an_dep_in(ilev_b)*dp
          obs(j)%bias_cor = 0.    

          obs(j)%flag%passive = flag_in(ilev_b)%passive 
          obs(j)%flag%blacklisted = flag_in(ilev_b)%blacklisted 
          obs(j)%flag%rdbrej = flag_in(ilev_b)%rdbrej
          obs(j)%flag%fgrej = flag_in(ilev_b)%fgrej
          obs(j)%flag%redundant = flag_in(ilev_b)%redundant
          obs(j)%flag%varqc = flag_in(ilev_b)%varqc
          obs(j)%flag%varqc_num = flag_in(ilev_b)%varqc_num
          obs(j)%flag%used = flag_in(ilev_b)%used
          obs(j)%flag%active = flag_in(ilev_b)%active 
          if ( sat_qc_o3(ilev_b) == 1 ) then
              sat_qc(j)%l_qc(6) = .true.
              sat_qc(j)%nflag_qc(6)=sat_qc(j)%nflag_qc(6)+1
          else
              sat_qc(j)%l_qc(6) = .false.
          endif

          CYCLE level_loop
       ENDIF
         
!-------------------------------------------------------------------------------
! Section 4b.3: Output values if several input layers involved
!-------------------------------------------------------------------------------
! Contribution from top column (partial column)
!----------------------------------------------
       dp = (p_bot_in(ilev_t)-pres_t(j))/(p_bot_in(ilev_t)-p_top_in(ilev_t))
       obs(j)%obs_dat = obs(j)%obs_dat + obs_dat_in(ilev_t)*dp
       obs(j)%fg_dep  = obs(j)%fg_dep  + fg_dep_in(ilev_t)*dp
       obs(j)%an_dep  = obs(j)%an_dep  + an_dep_in(ilev_t)*dp
       obs(j)%bias_cor = 0.    

! Contribution from bottom column (partial column)
!-------------------------------------------------
       dp = (pres_b(j)-p_top_in(ilev_b))/(p_bot_in(ilev_b)-p_top_in(ilev_b))
       obs(j)%obs_dat = obs(j)%obs_dat + obs_dat_in(ilev_b)*dp
       obs(j)%fg_dep  = obs(j)%fg_dep  + fg_dep_in(ilev_b)*dp
       obs(j)%an_dep  = obs(j)%an_dep  + an_dep_in(ilev_b)*dp
       obs(j)%bias_cor = 0.    

! Contribution from columns in between (complete columns)
!--------------------------------------------------------
       DO ilev=ilev_t+1,ilev_b-1
          obs(j)%obs_dat = obs(j)%obs_dat + obs_dat_in(ilev)
          obs(j)%fg_dep  = obs(j)%fg_dep  + fg_dep_in(ilev)
          obs(j)%an_dep  = obs(j)%an_dep  + an_dep_in(ilev)
       ENDDO

! Set output flags = 1 if one of the input layers has flag=1
! Set output used/active flags = 0 if one of the input layers has flag=0
!-----------------------------------------------------------
       obs(j)%flag%varqc_num =0
       obs(j)%flag%used = 1
       obs(j)%flag%active = 1
       DO ilev=ilev_t,ilev_b
          IF(flag_in(ilev)%passive == 1)     obs(j)%flag%passive = 1
          IF(flag_in(ilev)%blacklisted == 1) obs(j)%flag%blacklisted = 1
          IF(flag_in(ilev)%rdbrej == 1)      obs(j)%flag%rdbrej = 1
          IF(flag_in(ilev)%fgrej == 1)       obs(j)%flag%fgrej = 1
          IF(flag_in(ilev)%redundant == 1)   obs(j)%flag%redundant = 1
          IF(flag_in(ilev)%varqc == 1)       obs(j)%flag%varqc = 1
          IF(flag_in(ilev)%varqc_num >= 1)   obs(j)%flag%varqc_num =   &
                                             MAX(obs(j)%flag%varqc_num,flag_in(ilev)%varqc_num)
          IF(flag_in(ilev)%used == 0)        obs(j)%flag%used = 0
          IF(flag_in(ilev)%active == 0)      obs(j)%flag%active = 0
          if ( sat_qc_o3(ilev) == 1 ) then
              sat_qc(j)%l_qc(6) = .true.
              sat_qc(j)%nflag_qc(6)=sat_qc(j)%nflag_qc(6)+1
          else
              sat_qc(j)%l_qc(6) = .false.
          endif
       ENDDO
    ENDDO level_loop
  ENDIF

  DEALLOCATE(flag_in)

!-------------------------------------------------------------------------------
! Section 5: Set level index and return
!-------------------------------------------------------------------------------
  index_loop: DO j=1,SIZE(obs)         !Loop over output layers
    obs(j)%level = j
  END DO index_loop

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE fbdatin_o3   

SUBROUTINE fbdatin_pwc(iunit,satellite,sensor,begintime,endtime,l_inter,nchan_in ,&! input
                      rlat,rlon,pres_t,pres_b,obs,surf_typ,zheight              ,&! output
                      isub,nsub                                                 ,&! input/output
                      ierr,lend)
!-------------------------------------------------------------------------------
!
! Description:
! Reads water vapour information from O3 feedback file. All layers are read. If l_inter=.false.
! the output layers are the same as the input layers. If l_inter=.true. the ozone
! values are interpolated onto the output layers.
!
!   Namelist parameters used:
!
! Method: Read feedback file (record by record) and extract data usage information.
!
! Author : Antje Dethof
!          M. DRAGOSAVAC    *ECMWF*       15/09/87. (BUFR bits)
!          E. ANDERSSON     *ECMWF*       1996-97   (Feedback)
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   20020121   Antje Dethof
!            20080331   Mohamed DAHOUI: Redefine "used" flag to remove VarBC Passive data
!
!===============================================================================
!
!     EXTERNALS.
!     ----------
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUBOX  
!         CALL PBBUFR 
!         CALL BUS012 
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
  INTEGER, INTENT(IN)  :: &
    iunit      ,&! unit number
    satellite  ,&! satellite id
    sensor     ,&! sensor id
    begintime  ,&! Begin (yyyymmddhh) of monitoring interval (exclusive)
    endtime    ,&! End time (yyyymmddhh) of monitoing interval (inclusive)
    nchan_in     ! number of satellite channels/layers
    
  LOGICAL, INTENT(IN) ::  &
    l_inter     !switch for intepolation of output to 'standard' pressure levels

  INTEGER, INTENT(OUT) :: &
    surf_typ  ,&! surface type
    ierr        ! error flag 0/1=ok/error

  INTEGER, INTENT(INOUT) :: &
    isub,nsub   ! indix to count subsets

  REAL, INTENT(IN)    :: &
    pres_t(:) ,&! Top pressure of layers to monitor
    pres_b(:)   ! Bottom pressure of layers to monitor

  TYPE(obs_data), INTENT(OUT) :: obs(:) ! out data for all output layers

  REAL, INTENT(OUT)    :: &
    rlat,rlon ,&! location of data
    zheight(:)  ! height of o3 measurement

  LOGICAL, INTENT(OUT) ::  &
    lend        ! .false.=end of file

! BUFR  parameters, scalars, arrays:
!-----------------------------------
  INTEGER, PARAMETER :: &  
    maxchan_in=500  ,&!
    NVIND=2147483647 ,&!
    NQI = 3          ,&!
    NBYTPW=4         ,&!
    nmax_o3=426        !

  INTEGER, PARAMETER :: & !BUFR  integer parameters
    JSUP   = 9     ,&!
    JSEC0  = 3     ,&!
    JSEC1  = 40    ,&!
    JSEC2  = 4096    ,&!
    JSEC3  = 4     ,&!
    JSEC4  = 2     ,&!
    JELEM  = 160000 ,&!
    JSUBS  = 400   ,&!
    JCVAL  = 150   ,&!
    JBUFL  = 8192  ,&!
    JBPW   = 32    ,&!
    JTAB   = 3000   ,&!
    JCTAB  = 120   ,&!
    JCTST  = 1800  ,&!
    JCTEXT = 1200  ,&!
    JWORK  = 4096000,&!
    JKEY   = 46    ,&!
    JBYTE  = 350000,&!
    JVALS  = 350000,&!
    JOTP   = 10      !

  INTEGER :: &    !BUFR integer arrays
    KBUFF(JBUFL) ,&!
    KSUP(JSUP)   ,&!
    KSEC0(JSEC0) ,&!
    KSEC1(JSEC1) ,&!
    KSEC2(JSEC2) ,&!
    KSEC3(JSEC3) ,&!
    KSEC4(JSEC4) ,&!
    KEY(JKEY)    ,&!
    KREQ(2)      ,&!
    KTDLST(JELEM),&!
    KTDEXP(JELEM),&!
    KDATA(200)   ,&!
    KBOXR(JWORK)

! Pointers to entries in BUFR feedback file  
!------------------------------------------
  INTEGER    :: &
    IPSTID=iundef  ,&! Pointer to satellite/station id          001007
    IPLAT=iundef   ,&! Pointer to latitude                                      005001
    IPLON=iundef   ,&! Pointer to longitude                                     006001
    IPYEAR=iundef  ,&! Pointer to year                                          004001
    IPANREV=iundef ,&! Analysis report event flags                      033220
    IPANRSTF=iundef,&! Analysis report satus flags                      033233
    IPSSIOB=iundef ,&! Instrument specification for RAD-1C      002019
    ippt=iundef    ,&! product type                         002172
    ipsol=iundef   ,&! Solar elevaton                       007022
    ipfov=iundef   ,&! Field of view number                 005043
    ipcc=iundef    ,&! cloud cover                          020010
    ipctp=iundef   ,&! cloud top pressure                   020016
    ipqc=iundef    ,&! Data qc flag                         033003
    IPNLEV=iundef    ! Number of O3 layers to follow            010040

! Other parameters, scalars, arrays:
!-----------------------------------
  TYPE(info_flag), ALLOCATABLE :: &
    flag_in(:) ! flag information for individual obs

  INTEGER    :: &
    nchan_in_good  ,&! number of not missing data layers found in fb file
    isat,isensor   ,&! satellite and sensor in a record read
    irerr          ,&!reading error
    iallo          ,&!reading error
    yy,mm,dd,hh,mi,sec ,&! date, time from record read
    nlev           ,&!number of layers in ozone fb file  
    ilev_b,ilev_t  ,&
    irow_o3(nmax_o3),&!
    i,ilev,j,je,jt,k,kl,kn,kerr,iret,iread,&
    iadd,ke,ja,jj,ist,iend        ,&
    ioffo3         ,&!
    iobtype        ,&!
    ibobtyp        ,&!
    ibcdtyp        ,&!
    kel            ,&!
    kbox           ,&!
    kapp           ,&!
    klen           ,&!
    ktdlen         ,&!
    ktdexl         ,&!
    kbufl=0        ,&!
    IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL        ,&!
    IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST               ,&!
    IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP                   ,&!
    IA3VLRANDEP,IA3VHRANDEP,IA3VPGE                     ,&!
    IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER        ,&!
    I3VDTEV,IANDSTF,IANRSTF,IANREV,IFGQCFL,IANQCFL   

   INTEGER :: ii

  REAL, PARAMETER :: &
    RVIND=1.7E38    ,&!
    eps=10.E-10 

  REAL(KIND=8) :: in_time   ! Time of input data record (yyyymmddhh.{mi/60})

  REAL  :: &
    obs_dat_in(maxchan_in)  ,&! obs values read from fb file
    fg_dep_in(maxchan_in)   ,&! fg_dep read from fb file
    an_dep_in(maxchan_in)   ,&! an_dep read from fb file
    bias_cor_in(maxchan_in) ,&! bias corr. read from fb file
    p_top_in(maxchan_in)    ,&! pressure at top of o3 input layer read from fb file
    p_bot_in(maxchan_in)    ,&! pressure at bot of o3 input layer read from fb file
    zheight_in(maxchan_in)  ,&! height of o3 measurement read from fb file
    p_b,p_t               ,&! place holders for p_top,p_bot
    dp ,&
    VALUES(JVALS),&!
    VALS(JVALS)  

  REAL*8 VALUES64(JVALS)
  REAL*8 VALS64(JVALS)

  INTEGER :: kapp_old, klen_old , kbox_old

  INTEGER, DIMENSION(maxchan_in) :: sat_qc_pwc

  CHARACTER (LEN=64) :: CNAMES(JELEM), CBOXN(JELEM*4)  
  CHARACTER (LEN=24) :: CUNITS(JELEM), CBOXU(JELEM*4)
  CHARACTER (LEN=80) :: CVALS(JVALS), fb_fileo3
  CHARACTER (LEN=8)  :: CDSTID, CDCLMO, CQCTEXT, CSCAT(4)

  LOGICAL :: &
    LLMISSING      ,&!
    LLPASSIVE      ,&!
    LLBLACKLISTED  ,&!
    LLRDBREJ       ,&!
    LLFGREJECTED   ,&!
    LLREDUNDANT    ,&!
    LLVARQC_FLAGGED,&!
    LLUSED         ,&!
    LLACTIVE       ,&!
    LLREJECTED     ,&!
    LLVERCO        ,&!
    LLPADDY=.FALSE.,&!
    LLSATEM        ,&!
    LLFAIL         ,&!
    LL4DVAR          !

!-------------------------------------------------------------------------------
! Begin Subroutine fbdatin_pwc   
!-------------------------------------------------------------------------------

  LLPADDY=.FALSE.

  data_o3%ipt           =iundef
  data_o3%sol_elev      =rundef
  data_o3%fov           =iundef
  data_o3%cc            =iundef
  data_o3%cloud_top_pres=iundef
  data_o3%iqc           =iundef

  obs%obs_dat  = rundef  ; obs%fg_dep = rundef ; obs%an_dep = rundef  
  obs%bias_cor = rundef
  obs_dat_in   = rundef   ; fg_dep_in = rundef  ; an_dep_in = rundef ; bias_cor_in = rundef
  iallo=0
  ierr=0
  ALLOCATE ( flag_in(maxchan_in) , STAT=iallo ) ; ierr = ierr + iallo
  IF (ierr /= 0) THEN
     PRINT *,'FBDATIN_PWC: Error in allocating data arrays !'
     CALL EXIT(1)
  ENDIF

  flag_in%active = 0    ; flag_in%used = 0 ; flag_in%varqc = 0 ; flag_in%varqc_num = 0
  flag_in%blacklisted=0 ; flag_in%fgrej = 0; flag_in%rdbrej=0  ; flag_in%redundant = 0
  flag_in%passive = 0   ; flag_in%nodata = 0

!-------------------------------------------------------------------------------
! Section 1a:  READ BUFR RECORD
!-------------------------------------------------------------------------------
  IF (isub == 0) THEN

      DO J=1,JVALS
        VALS64(J)=RVIND
        KBOXR(J)=NVIND
      ENDDO
      KAPP_OLD=0
      KLEN_OLD=0
      KBOX_OLD=0
      DO ja=1,KAPP_OLD
        IADD=(ja-1)*KLEN_OLD
        DO JE=KBOX_OLD,1,-1
          VALS64(JE+IADD)=RVIND
          KBOXR(JE+IADD)=NVIND
        ENDDO
      ENDDO

      IERR=0
      IRET=0
!
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
      IF(iret == -1) THEN
        ierr=1
        lend=.true.
        RETURN  
      ENDIF
      IF(iret == -2 .or. iret == -3) THEN
        ierr=1 ; RETURN
      ENDIF
      IREAD=IREAD+1
!
      KBUFL=KBUFL/nbytpw+1
!
!-------------------------------------------------------------------------------
! Section 1b:  EXPAND BUFR MESSAGE.
!-------------------------------------------------------------------------------
      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)
      IBOBTYP=KSEC1(6)
      IBCDTYP=KSEC1(7)
      IBOBTYP=KSEC1(6)
      IBCDTYP=KSEC1(7)
      IF(KERR.NE.0) THEN
        PRINT*,'Error in BUS012: ',KERR
        PRINT*,' BUFR MESSAGE CORRUPTED'
        ierr=1 ; RETURN
      ENDIF
!
      IF(KSUP(6).GT.1) THEN
        KEL=MIN(JVALS/KSUP(6),JELEM)
      ELSE
        KEL=JELEM
      END IF
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
                  KEL,CNAMES,CUNITS,JVALS,VALUES64,CVALS,IERR)
!
!
      IF(ierr /= 0) THEN
        IF(ierr == 45) THEN
          ierr=0 ; RETURN
        ELSE
          ierr=1 ; RETURN
        ENDIF
      ENDIF
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(kerr /= 0) THEN
        ierr=1 ; RETURN
      ENDIF

      isub = 1       ! next subset to read
      nsub = ksec3(3) ! number of subsets in bufr record
  ENDIF
!-------------------------------------------------------------------------------
! Section 2:  Read first subset of BUFR record
!-------------------------------------------------------------------------------
    IF (isub > 0 .and. isub <= nsub) THEN

!-------------------------------------------------------------------------------
! Section 2a: USE MILAN'S BOX-TECHNIQUE TO GET A MATRIX OF FB-DATA
!             IF IT FAILS, USE PADDY'S FIX.
!-------------------------------------------------------------------------------
      IERR=0
      CALL BUBOX(isub,KSUP,KEL,KTDEXP,CNAMES,CUNITS,JVALS,VALUES64, &
                 KBOX,KAPP,KLEN,KBOXR,VALS64,CBOXN,CBOXU,IERR)
!               *ksub*    -  subset number
!               *KEL*   -  expected number of expanded table B elements
!               *KTDEXP*    -  array containing Bufr table B reference numbers
!               *cnames*  -  array containing element names
!               *cunits*  -  array containing element units
!               *jvals*   -  dimension of values array
!               *values*  -  array containing unpacked values
!
!        OUTPUT :
!
!               *kbox*    -  number of rows
!               *kapp*    -  number of columns
!               *klen*    -  offset fOR start of next column
!               *kboxr*   -  array containing Bufr table B reference numbers
!               *vals*    -  array containing unpacked values
!               *iERR*    -  returned errOR code

      VALS=VALS64
      VALUES=VALUES64

      KBOX_OLD=KBOX
      KAPP_OLD=KAPP
      KLEN_OLD=KLEN
      IF(IERR.EQ.0) THEN
        LLPADDY=.FALSE.
      ELSE
        ierr=1 ; RETURN
      ENDIF

! Un-comment the followin lines to PRINT SECTION 4 IN A BOX-MATRIX LAY-OUT.
!--------------------------------------------------------------------------

!        DO JJ=1,(KAPP-1)/8+1
!          IST=(JJ-1)*8+1
!          IEND=JJ*8
!          DO JE=1,KBOX
!            WRITE(6,'(1X,A,1X,I5,8(I7,F8.2))') ' BOX: ',JE &
!                                 ,(KBOXR(JE+(JA-1)*KLEN)   &
!                                 ,VALS (JE+(JA-1)*KLEN)    &
!                                 ,JA=IST,MIN(KAPP,IEND))
!          ENDDO
!       ENDDO

!-------------------------------------------------------------------------------
! Section 2b: FIND POINTERS TO LAT, LONG, DATE, STATION ID, etc
!-------------------------------------------------------------------------------
      IPSTID=NVIND      ! Pointer to satellite/station id               001007
      IPLAT=NVIND       ! Pointer to latitude                                   005001
      IPLON=NVIND       ! Pointer to longitude                                  006001
      IPYEAR=NVIND      ! Pointer to year                                               004001
      IPANREV=NVIND     ! Analysis report event flags                   033220
      IPANRSTF=NVIND    ! Analysis report satus flags                   033233
      IPSSIOB=NVIND     ! Instrument specification              002019
      ippt=NVIND        ! product type                          002172
      ipsol=NVIND       ! Solar elevaton                        007022
      ipfov=NVIND       ! Field of view number                  005043
      ipcc=NVIND        ! cloud cover                           020010
      ipctp=NVIND       ! cloud_top_pressure                    020016
      ipqc=NVIND        ! Data qc flag                          033003
      IPNLEV=NVIND      ! Number of O3 layers to follow                 010040

      DO JE=1,KTDEXL
        IF(KTDEXP(JE).EQ.001007) IPSTID=JE
        IF(IPLAT.EQ.NVIND .AND.            &
          (KTDEXP(JE).EQ.005001)) IPLAT=JE
        IF(IPLON.EQ.NVIND .AND.            &
          (KTDEXP(JE).EQ.006001)) IPLON=JE
        IF(KTDEXP(JE).EQ.004001 .AND. IPYEAR.EQ.NVIND) IPYEAR=JE
        IF(KTDEXP(JE).EQ.033220) IPANREV=JE
        IF(KTDEXP(JE).EQ.033233) IPANRSTF=JE
        IF(KTDEXP(JE).EQ.002019) IPSSIOB=JE
        IF(KTDEXP(JE).EQ.002172) ippt=JE
        IF(KTDEXP(JE).EQ.007022) ipsol=JE
        IF(KTDEXP(JE).EQ.005043) ipfov=JE
        IF(KTDEXP(JE).EQ.020010) ipcc=JE
        IF(KTDEXP(JE).EQ.020016) ipctp=JE
        IF(KTDEXP(JE).EQ.033003) ipqc=JE
        IF(KTDEXP(JE).EQ.010040) IPNLEV=JE
      ENDDO
      IF(IPLAT.EQ.NVIND .OR.    &
         IPLON.EQ.NVIND .OR.    &
         IPYEAR.EQ.NVIND .OR.   &
         IPANREV.EQ.NVIND .OR.  &
         IPANRSTF.EQ.NVIND .OR. &
         IPSTID.EQ.NVIND         ) THEN
         write(6,*) ' Missing from obs nb: ',IBOBTYP,IBCDTYP
         ierr=1 ; RETURN
      ENDIF
!
!-------------------------------------------------------------------------------
! Section 2c: FIND CMA-LIKE STATION ID AND OBSERVATION TYPE.
!-------------------------------------------------------------------------------
      IF(IBOBTYP.EQ.3) IOBTYPE=7                 !SATELLITE SOUNDING/O3 layers

      IF(IOBTYPE.LT.1 .or. IOBTYPE.GT.JOTP) THEN
        WRITE(6,*) ' IOBTYPE: ',IBOBTYP,IBCDTYP,IOBTYPE
        ierr=1 ; RETURN
      ENDIF
      LLSATEM=IOBTYPE.EQ.7 .AND. IBCDTYP.NE.127
      IF(.NOT.LLSATEM) THEN
        WRITE(6,*) ' LLSATEM: NO SATELLITE DATA ',LLSATEM
        ierr=1 ; RETURN
      ENDIF
      rlat=VALUES(IPLAT+(isub-1)*KEL)
      rlon=VALUES(IPLON+(isub-1)*KEL)
!
!-------------------------------------------------------------------------------
! Section 2d: FIND WHAT IS IN WHAT COLUMS OF THE BOX MATRIX.
!             SECOND CALL DOES 4D-Var
!-------------------------------------------------------------------------------
      LLFAIL=.FALSE.
      LL4DVAR=.FALSE.
      CALL APP3V(LL4DVAR,NVIND,RVIND                          &
                ,JELEM,JVALS,KAPP,KBOX,KLEN,KBOXR,VALS        &
                ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
                ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST        &
                ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP            &
                ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE              &
                ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL)
      LL4DVAR=.TRUE.
      IF(LLFAIL) CALL APP3V(LL4DVAR,NVIND,RVIND               &
                ,JELEM,JVALS,KAPP,KBOX,KLEN,KBOXR,VALS        &
                ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
                ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST        &
                ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP            &
                ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE              &
                ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL)

      IF(LLFAIL) THEN
!        WRITE(6,*) ' No feedback in report '
        ierr = 1
        isub = isub +1 
        IF (isub >= nsub) isub=0     
        RETURN
      ENDIF

!-------------------------------------------------------------------------------
! Section 3: Extract output informatin
!-------------------------------------------------------------------------------
! Section 3a: Common information for all layers
!-------------------------------------------------------------------------------
! no information about surface type at the moment
!------------------------------------------------
     surf_typ = iundef

! Date and time of observation.
!------------------------------
      yy  =  NINT(VALUES(IPYEAR))
      mm  =  NINT(VALUES(IPYEAR+1))
      dd  =  NINT(VALUES(IPYEAR+2))
      hh  =  NINT(VALUES(IPYEAR+3))
      mi   = NINT (VALUES(IPYEAR+4))
      sec  = NINT (VALUES(IPYEAR+5))

! Check that obs is in the right time slot
!-----------------------------------------
      in_time = DBLE(yy)*1000000. + DBLE(mm)*10000. + DBLE(dd)*100. &
                + DBLE(hh) + DBLE(mi)/60. + DBLE(sec)/3600.
      IF (begintime >= in_time .OR. endtime < in_time) THEN
        ierr=1
        isub = isub + 1
        IF(isub >= nsub) isub=0
        RETURN
      ENDIF

! Satellite and instr. ID
!------------------------
      isat=INT(VALUES(IPSTID))
      isensor=INT(VALUES(IPSSIOB))

! Check satellite and instr. ID
!------------------------------
     IF (isat /= satellite .or. isensor /= sensor ) THEN
        ierr=1
        isub = isub +1 
        IF (isub >= nsub) isub=0     
        RETURN
      ENDIF

! Data product type, solar elevation, fov, no. of layers
!-------------------------------------------------------
      IF (ABS(VALUES(ippt+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%ipt=VALUES(ippt+(isub-1)*KEL)
      IF (ABS(VALUES(ipsol+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%sol_elev=VALUES(ipsol+(isub-1)*KEL)
      IF (ABS(VALUES(ipfov+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%fov=VALUES(ipfov+(isub-1)*KEL)
      IF (ABS(VALUES(ipcc+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%cc=VALUES(ipcc+(isub-1)*KEL)
      IF (ABS(VALUES(ipctp+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%cloud_top_pres=VALUES(ipctp+(isub-1)*KEL)
      IF (ABS(VALUES(ipqc+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%iqc=VALUES(ipqc+(isub-1)*KEL)
      NLEV=VALUES(IPNLEV+(isub-1)*KEL)
      IF(NLEV > maxchan_in) THEN
         PRINT *,'FBDATIN_PWC: WARNING!!! Too many layers in fb report, nlev= ',NLEV
         PRINT *,'FBDATIN_PWC: WARNING!!! Report not used !'
         PRINT *,'FBDATIN_PWC: Increase maxchan_in if necessary. Currently maxchan_in= ',maxchan_in
      ENDIF
!
!-------------------------------------------------------------------------------
! Section 3b:  LOOP ALL ENTRIES IN THE EXPANDED FB-BOX to extract
!              specific information for each individual layers
!-------------------------------------------------------------------------------
! Un-comment the following lines to get print out
!-------------------------------------------------
!      kn=0
!      irow_o3(:)= 0 
!      DO je=7,kbox
!        IF(KBOXR(JE) == 15020) THEN
!          kn = kn + 1
!          irow_o3(kn)= je
!          print*,'15020',kn,irow_o3(kn)
!        ENDIF
!      ENDDO


      ilev=0
      flag_in%passive = 0; flag_in%blacklisted = 0 ; flag_in%rdbrej = 0
      flag_in%fgrej = 0; flag_in%redundant = 0 ; flag_in%varqc = 0
      flag_in%used = 0; flag_in%active = 0 ; flag_in%varqc_num = 0 
      flag_in%nodata =0

      nchan_in_good=0
      je=7
      box_loop: DO WHILE(je < kbox) 
! search for pressure levels    
!-----------------------------
        if (kboxr(je) /= 7004) THEN
           je = je +1
           CYCLE box_loop
        endif
        p_t = vals(je)        !found p_top
        je = je + 1
        if (kboxr(je) /= 7004) THEN
           PRINT *,'FBDATIN_PWC: Error with feedback record. No bottom pressure !'
           EXIT box_loop
        ENDIF
        p_b = vals(je)       ! found p_bot
        je = je + 1
        read_one_level: DO WHILE(kboxr(je) /= 7004 .and. je <= kbox)
! search for pwc entry  
!-----------------------------
           IF(kboxr(je) /= 13098) THEN
             je = je + 1
             CYCLE read_one_level
           ELSE
 
! Found pwc entry. Skip if something is missing.
!-----------------------------------------------
             LLMISSING= &
                    ABS( VALS(JE+(IA3VBLFL-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VDTEV-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VDTST-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VHRANDEP-1)*KLEN) - RVIND ).LT.EPS
             IF(LLMISSING) THEN
                je = je + 1
                CYCLE box_loop
             ENDIF

! Next level, increase level counter
!-----------------------------------
             ilev=ilev+1
!
! blacklisted data.
!--------------------
              IANRSTF=NINT(VALUES(IPANRSTF+(isub-1)*KEL))
              IANDSTF=NINT(VALS(JE+(IA3VDTST-1)*KLEN))
              LLBLACKLISTED=IBITS(IANDSTF,4,1).EQ.1 .OR. &
                            IBITS(IANRSTF,4,1).EQ.1
! RDB-rejected data.
!--------------------
              I3VDTEV=NINT(VALS(JE+(IA3VDTEV-1)*KLEN))
              LLRDBREJ=IBITS(I3VDTEV,04,1).EQ.1

! redundant data.
!--------------------
              IANREV=NINT(VALUES(IPANREV+(isub-1)*KEL))
              LLREDUNDANT=IBITS(I3VDTEV,13,1).EQ.1 &
                   .OR.   IBITS(I3VDTEV,14,1).EQ.1 &
                   .OR.   IBITS(I3VDTEV,18,1).EQ.1 &
                   .OR.   IBITS(IANREV,10,1).EQ.1 

! passive data.
!--------------------
              LLPASSIVE=IBITS(IANDSTF,2,1).EQ.1

! Analysis and fg check flags.
!------------------------------
              IFGQCFL=NINT(VALS(JE+(IA3VFGFL-1)*KLEN))
              IANQCFL=NINT(VALS(JE+(IA3VQCFL-1)*KLEN))

! VarQC check done if datum event 27 set. Skip if not.
!------------------------------------------------------
              LLREJECTED=IBITS(IANDSTF,3,1).EQ.1
              LLVERCO=LLREJECTED .AND. IBITS(I3VDTEV,22,1).EQ.1
              LLFGREJECTED=(LLREJECTED .AND. (IFGQCFL.EQ.2 .OR. IFGQCFL.EQ.3)) &
                   .OR.   LLVERCO
!
! Count data by VarQC rejection flags.
!------------------------------------------------------
              LLVARQC_FLAGGED=IANQCFL.NE.0
!
! Active?
!---------
              LLACTIVE=.false.     !ADE
              IF(.NOT.LLFGREJECTED) THEN
                LLACTIVE=IBITS(IANDSTF,1,1).EQ.1
              ENDIF
!
! Used?
!---------
              LLUSED=LLACTIVE .AND. .NOT.LLREJECTED .AND. .NOT.LLPASSIVE

! obs that passed fg check
             IF (.NOT.LLFGREJECTED) THEN
                  sat_qc_pwc(ilev)=1
             ELSE
                  sat_qc_pwc(ilev)=0
             ENDIF

!
! Set missing intermediate layers  to missing values
!----------------------------------------------------
              IF(ilev > 1 .and. (p_t /= p_bot_in(ilev-1))) THEN
                 obs_dat_in(ilev) = rundef
                 p_top_in(ilev)=p_bot_in(ilev-1)
                 p_bot_in(ilev)=p_t
                 fg_dep_in(ilev) = rundef
                 an_dep_in(ilev) = rundef 
                 zheight_in(ilev) = rundef
                 ilev=ilev+1
              ENDIF
                
!-------------------------------------------------------------------------------
! Section 3c: get PWC density, top and bottom pressure of layer, 
!             get height if available
!-------------------------------------------------------------------------------
              obs_dat_in(ilev)=vals(je)
              p_top_in(ilev)=p_t
              p_bot_in(ilev)=p_b
              fg_dep_in(ilev)=VALS(JE+(IA3VFC1DEP-1)*KLEN)
              an_dep_in(ilev)=VALS(JE+(IA3VHRANDEP-1)*KLEN)
              zheight_in(ilev)=RVIND      

              IF(ABS(obs_dat_in(ilev) - RVIND) .lt. eps) obs_dat_in(ilev) = rundef
              IF(ABS(p_top_in(ilev) - RVIND) .lt. eps) p_top_in(ilev) = rundef
              IF(ABS(p_bot_in(ilev) - RVIND) .lt. eps) p_bot_in(ilev) = rundef
              IF(ABS(fg_dep_in(ilev) - RVIND) .lt. eps) fg_dep_in(ilev) = rundef
              IF(ABS(an_dep_in(ilev) - RVIND) .lt. eps) an_dep_in(ilev) = rundef
              IF(ABS(zheight_in(ilev) - RVIND) .lt. eps) zheight_in(ilev) = rundef

!-------------------------------------------------------------------------------
! no bias correction done at the moment
!-------------------------------------------------------------------------------
              bias_cor_in(ilev) = 0.

!-------------------------------------------------------------------------------
! Section 3d: Calculate overall QC flag
!-------------------------------------------------------------------------------
              IF(llpassive) flag_in(ilev)%passive = 1
              IF(llblacklisted) flag_in(ilev)%blacklisted = 1
              IF(llrdbrej) flag_in(ilev)%rdbrej = 1
              IF(llfgrejected) flag_in(ilev)%fgrej = 1
              IF(llredundant) flag_in(ilev)%redundant = 1
              IF(llvarqc_flagged) THEN
                flag_in(ilev)%varqc = 1
                flag_in(ilev)%varqc_num = IANQCFL
              ENDIF
              IF(llused) flag_in(ilev)%used = 1
              IF(llactive) flag_in(ilev)%active = 1

              je = je + 1
              nchan_in_good = nchan_in_good + 1
              CYCLE box_loop
           ENDIF
           je = je - 1
        ENDDO read_one_level
      ENDDO box_loop 

      isub = isub+1  !increase counter by 1 for reading next subset
  ELSE

      isub = 0       !reset counter to read next BUFR record 
      ierr = 1
  ENDIF  

!-------------------------------------------------------------------------------
! Section 3e: Return if no good data
!-------------------------------------------------------------------------------
  IF(MAXVAL(obs_dat_in) == rundef .or. &
     MAXVAL(fg_dep_in) == rundef .or. MAXVAL(an_dep_in) == rundef) THEN
     ierr=1
     RETURN
  ENDIF
!-------------------------------------------------------------------------------
! Section 4: Determine values for output layers
!-------------------------------------------------------------------------------
! Section 4a: No interpolation necessary if input layers = output layers
!-------------------------------------------------------------------------------
  IF(.not.l_inter) THEN

     IF(nchan_in == 1) THEN
        obs%obs_dat  = obs_dat_in(1)
        zheight      = zheight_in(1)
        obs%fg_dep   = fg_dep_in(1)
        obs%an_dep   = an_dep_in(1)
        obs%bias_cor = bias_cor_in(1)

        obs%flag%passive     = flag_in(1)%passive
        obs%flag%blacklisted = flag_in(1)%blacklisted
        obs%flag%rdbrej      = flag_in(1)%rdbrej
        obs%flag%fgrej       = flag_in(1)%fgrej
        obs%flag%redundant   = flag_in(1)%redundant
        obs%flag%varqc       = flag_in(1)%varqc
        obs%flag%varqc_num   = flag_in(1)%varqc_num
        obs%flag%used        = flag_in(1)%used
        obs%flag%active      = flag_in(1)%active
        if ( sat_qc_pwc(1) == 1 ) then
          sat_qc(1)%l_qc(6) = .true.
          sat_qc(1)%nflag_qc(6)=sat_qc(1)%nflag_qc(6)+1
        else
          sat_qc(1)%l_qc(6) = .false.
        endif
     ELSE
        Do jj=1,ilev    
! Loop over found layers and put them into the right place of the output array
           do ii=1, size(pres_t)
             if (pres_t(ii) == p_top_in(jj) ) then
              obs%obs_dat = obs_dat_in(jj)
              zheight     = zheight_in(jj)
              obs%fg_dep  = fg_dep_in(jj)
              obs%an_dep  = an_dep_in(jj)
              obs%bias_cor= bias_cor_in(jj)

              obs%flag%passive     = flag_in(jj)%passive
              obs%flag%blacklisted = flag_in(jj)%blacklisted
              obs%flag%rdbrej      = flag_in(jj)%rdbrej
              obs%flag%fgrej       = flag_in(jj)%fgrej
              obs%flag%redundant   = flag_in(jj)%redundant
              obs%flag%varqc       = flag_in(jj)%varqc
              obs%flag%varqc_num   = flag_in(jj)%varqc_num
              obs%flag%used        = flag_in(jj)%used
              obs%flag%active      = flag_in(jj)%active
              if ( sat_qc_pwc(1) == 1 ) then
                sat_qc(1)%l_qc(6) = .true.
                sat_qc(1)%nflag_qc(6)=sat_qc(1)%nflag_qc(6)+1
              else
                sat_qc(1)%l_qc(6) = .false.
              endif
             endif
           enddo
        ENDDO
     ENDIF
!-------------------------------------------------------------------------------
! Section 4b: Interpolation necessary if input layers /= output layers
!-------------------------------------------------------------------------------
  ELSEIF(l_inter) THEN
     obs%obs_dat = 0.
     obs%fg_dep  = 0.
     obs%an_dep  = 0.
     obs%flag%passive = 0; obs%flag%blacklisted = 0 ; obs%flag%rdbrej = 0
     obs%flag%fgrej = 0; obs%flag%redundant = 0 ; obs%flag%varqc = 0
     obs%flag%used = 0; obs%flag%active = 0 ; obs%flag%varqc_num = 0 
     obs%flag%nodata =0

 level_loop: DO j=1,SIZE(obs)         !Loop over output layers
!-------------------------------------------------------------------------------
! Section 4b.1: Determine top and bottom input layer needed 
!-------------------------------------------------------------------------------
       ilev = 1
       DO WHILE(pres_t(j) >= p_top_in(ilev) .and. ilev <= nchan_in_good)
          ilev = ilev +1
       ENDDO
       ilev_t = ilev - 1

       ilev=ilev_t
       DO WHILE(pres_b(j) > p_bot_in(ilev) .and. ilev <= nchan_in_good)
          ilev = ilev +1
       ENDDO
       ilev_b = ilev

! Interpolate beyond top and bottom of original layers
!-----------------------------------------------------
!       IF(ilev_t == 0) ilev_t=1
!       IF(ilev_b == 0) ilev_b=1
!       IF(ilev_t == nchan_in_good+1) ilev_t=ilev_b-1
!       IF(ilev_b == nchan_in_good+1) ilev_b=ilev_b-1
! Set layers copletely or partially above or below original input layers to missing 
!-----------------------------------------------------
       IF(ilev_t == 0 .or. ilev_b == 0 .or. &
          ilev_t == nchan_in_good+1 .or. ilev_b == nchan_in_good+1) THEN
             obs(j)%obs_dat = rundef
             obs(j)%fg_dep  =  rundef
             obs(j)%an_dep  = rundef
             obs(j)%bias_cor= 0.
             CYCLE level_loop
       ENDIF

! Deal with missing values
!-------------------------
       DO ilev=ilev_t,ilev_b
          IF(obs_dat_in(ilev) == rundef .or. fg_dep_in(ilev) == rundef &
             .or. an_dep_in(ilev)== rundef) THEN
             obs(j)%obs_dat = rundef 
             obs(j)%fg_dep  =  rundef
             obs(j)%an_dep  = rundef
             obs(j)%bias_cor= 0.    
             CYCLE level_loop
          ENDIF
       ENDDO

!-------------------------------------------------------------------------------
! Section 4b.2: Output values if only 1 input layer involved
!-------------------------------------------------------------------------------
       IF(ilev_t == ilev_b) THEN
          dp = (pres_b(j)-pres_t(j))/(p_bot_in(ilev_b)-p_top_in(ilev_b))
          obs(j)%obs_dat  = obs(j)%obs_dat + obs_dat_in(ilev_b)*dp
          obs(j)%fg_dep   = obs(j)%fg_dep  + fg_dep_in(ilev_b)*dp
          obs(j)%an_dep   = obs(j)%an_dep  + an_dep_in(ilev_b)*dp
          obs(j)%bias_cor = 0.    

          obs(j)%flag%passive = flag_in(ilev_b)%passive 
          obs(j)%flag%blacklisted = flag_in(ilev_b)%blacklisted 
          obs(j)%flag%rdbrej = flag_in(ilev_b)%rdbrej
          obs(j)%flag%fgrej = flag_in(ilev_b)%fgrej
          obs(j)%flag%redundant = flag_in(ilev_b)%redundant
          obs(j)%flag%varqc = flag_in(ilev_b)%varqc
          obs(j)%flag%varqc_num = flag_in(ilev_b)%varqc_num
          obs(j)%flag%used = flag_in(ilev_b)%used
          obs(j)%flag%active = flag_in(ilev_b)%active 
          if ( sat_qc_pwc(ilev_b) == 1 ) then
              sat_qc(j)%l_qc(6) = .true.
              sat_qc(j)%nflag_qc(6)=sat_qc(j)%nflag_qc(6)+1
          else
              sat_qc(j)%l_qc(6) = .false.
          endif

          CYCLE level_loop
       ENDIF
         
!-------------------------------------------------------------------------------
! Section 4b.3: Output values if several input layers involved
!-------------------------------------------------------------------------------
! Contribution from top column (partial column)
!----------------------------------------------
       dp = (p_bot_in(ilev_t)-pres_t(j))/(p_bot_in(ilev_t)-p_top_in(ilev_t))
       obs(j)%obs_dat = obs(j)%obs_dat + obs_dat_in(ilev_t)*dp
       obs(j)%fg_dep  = obs(j)%fg_dep  + fg_dep_in(ilev_t)*dp
       obs(j)%an_dep  = obs(j)%an_dep  + an_dep_in(ilev_t)*dp
       obs(j)%bias_cor = 0.    

! Contribution from bottom column (partial column)
!-------------------------------------------------
       dp = (pres_b(j)-p_top_in(ilev_b))/(p_bot_in(ilev_b)-p_top_in(ilev_b))
       obs(j)%obs_dat = obs(j)%obs_dat + obs_dat_in(ilev_b)*dp
       obs(j)%fg_dep  = obs(j)%fg_dep  + fg_dep_in(ilev_b)*dp
       obs(j)%an_dep  = obs(j)%an_dep  + an_dep_in(ilev_b)*dp
       obs(j)%bias_cor = 0.    

! Contribution from columns in between (complete columns)
!--------------------------------------------------------
       DO ilev=ilev_t+1,ilev_b-1
          obs(j)%obs_dat = obs(j)%obs_dat + obs_dat_in(ilev)
          obs(j)%fg_dep  = obs(j)%fg_dep  + fg_dep_in(ilev)
          obs(j)%an_dep  = obs(j)%an_dep  + an_dep_in(ilev)
       ENDDO

! Set output flags = 1 if one of the input layers has flag=1
! Set output used/active flags = 0 if one of the input layers has flag=0
!-----------------------------------------------------------
       obs(j)%flag%varqc_num = 0
       obs(j)%flag%used = 1
       obs(j)%flag%active = 1
       DO ilev=ilev_t,ilev_b
          IF(flag_in(ilev)%passive == 1)     obs(j)%flag%passive = 1
          IF(flag_in(ilev)%blacklisted == 1) obs(j)%flag%blacklisted = 1
          IF(flag_in(ilev)%rdbrej == 1)      obs(j)%flag%rdbrej = 1
          IF(flag_in(ilev)%fgrej == 1)       obs(j)%flag%fgrej = 1
          IF(flag_in(ilev)%redundant == 1)   obs(j)%flag%redundant = 1
          IF(flag_in(ilev)%varqc == 1)       obs(j)%flag%varqc = 1
          IF(flag_in(ilev)%varqc_num >= 1)   obs(j)%flag%varqc_num =   &
                                             MAX(obs(j)%flag%varqc_num,flag_in(ilev)%varqc_num)
          IF(flag_in(ilev)%used == 0)        obs(j)%flag%used = 0
          IF(flag_in(ilev)%active == 0)      obs(j)%flag%active = 0
          if ( sat_qc_pwc(ilev) == 1 ) then
              sat_qc(j)%l_qc(6) = .true.
              sat_qc(j)%nflag_qc(6)=sat_qc(j)%nflag_qc(6)+1
          else
              sat_qc(j)%l_qc(6) = .false.
          endif
       ENDDO
    ENDDO level_loop
  ENDIF

  DEALLOCATE(flag_in)

!-------------------------------------------------------------------------------
! Section 5: Set level index and return
!-------------------------------------------------------------------------------
  index_loop: DO j=1,SIZE(obs)         !Loop over output layers
    obs(j)%level = j
  END DO index_loop

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE fbdatin_pwc  

SUBROUTINE fbdatin_temp(iunit,satellite,sensor,begintime,endtime,l_inter,nchan_in ,&! input
                      rlat,rlon,pres_t,pres_b,obs,surf_typ,zheight              ,&! output
                      isub,nsub                                                 ,&! input/output
                      ierr,lend)
!-------------------------------------------------------------------------------
!
! Description:
! Reads temperature information from O3 feedback file. All layers are read. If l_inter=.false.
! the output layers are the same as the input layers. If l_inter=.true. the ozone
! values are interpolated onto the output layers.
!
!   Namelist parameters used:
!
! Method: Read feedback file (record by record) and extract data usage information.
!
! Author : Antje Dethof
!          M. DRAGOSAVAC    *ECMWF*       15/09/87. (BUFR bits)
!          E. ANDERSSON     *ECMWF*       1996-97   (Feedback)
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   20020221   Antje Dethof
!            20080331   Mohamed DAHOUI: Redefine "used" flag to remove VarBC Passive data
!
!===============================================================================
!
!     EXTERNALS.
!     ----------
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUBOX  
!         CALL PBBUFR 
!         CALL BUS012 
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
  INTEGER, INTENT(IN)  :: &
    iunit      ,&! unit number
    satellite  ,&! satellite id
    sensor     ,&! sensor id
    begintime  ,&! Begin (yyyymmddhh) of monitoring interval (exclusive)
    endtime    ,&! End time (yyyymmddhh) of monitoing interval (inclusive)
    nchan_in     ! number of satellite channels/layers
    
  LOGICAL, INTENT(IN) ::  &
    l_inter     !switch for intepolation of output to 'standard' pressure levels

  INTEGER, INTENT(OUT) :: &
    surf_typ  ,&! surface type
    ierr        ! error flag 0/1=ok/error

  INTEGER, INTENT(INOUT) :: &
    isub,nsub   ! indix to count subsets

  REAL, INTENT(IN)    :: &
    pres_t(:) ,&! Top pressure of layers to monitor
    pres_b(:)   ! Bottom pressure of layers to monitor

  TYPE(obs_data), INTENT(OUT) :: obs(:) ! out data for all output layers

  REAL, INTENT(OUT)    :: &
    rlat,rlon ,&! location of data
    zheight(:)  ! height of o3 measurement

  LOGICAL, INTENT(OUT) ::  &
    lend        ! .false.=end of file

! BUFR  parameters, scalars, arrays:
!-----------------------------------
  INTEGER, PARAMETER :: &  
    maxchan_in=500  ,&!
    NVIND=2147483647 ,&!
    NQI = 3          ,&!
    NBYTPW=4         ,&!
    nmax_o3=426        !

  INTEGER, PARAMETER :: & !BUFR  integer parameters
    JSUP   = 9     ,&!
    JSEC0  = 3     ,&!
    JSEC1  = 40    ,&!
    JSEC2  = 4096    ,&!
    JSEC3  = 4     ,&!
    JSEC4  = 2     ,&!
    JELEM  = 160000 ,&!
    JSUBS  = 400   ,&!
    JCVAL  = 150   ,&!
    JBUFL  = 8192  ,&!
    JBPW   = 32    ,&!
    JTAB   = 3000   ,&!
    JCTAB  = 120   ,&!
    JCTST  = 1800  ,&!
    JCTEXT = 1200  ,&!
    JWORK  = 4096000,&!
    JKEY   = 46    ,&!
    JBYTE  = 350000,&!
    JVALS  = 350000,&!
    JOTP   = 10      !

  INTEGER :: &    !BUFR integer arrays
    KBUFF(JBUFL) ,&!
    KSUP(JSUP)   ,&!
    KSEC0(JSEC0) ,&!
    KSEC1(JSEC1) ,&!
    KSEC2(JSEC2) ,&!
    KSEC3(JSEC3) ,&!
    KSEC4(JSEC4) ,&!
    KEY(JKEY)    ,&!
    KREQ(2)      ,&!
    KTDLST(JELEM),&!
    KTDEXP(JELEM),&!
    KDATA(200)   ,&!
    KBOXR(JWORK)

! Pointers to entries in BUFR feedback file  
!------------------------------------------
  INTEGER    :: &
    IPSTID=iundef  ,&! Pointer to satellite/station id          001007
    IPLAT=iundef   ,&! Pointer to latitude                                      005001
    IPLON=iundef   ,&! Pointer to longitude                                     006001
    IPYEAR=iundef  ,&! Pointer to year                                          004001
    IPANREV=iundef ,&! Analysis report event flags                      033220
    IPANRSTF=iundef,&! Analysis report satus flags                      033233
    IPSSIOB=iundef ,&! Instrument specification for RAD-1C      002019
    ippt=iundef    ,&! product type                         002172
    ipsol=iundef   ,&! Solar elevaton                       007022
    ipfov=iundef   ,&! Field of view number                 005043
    ipcc=iundef    ,&! cloud cover                          020010
    ipctp=iundef   ,&! cloud top pressure                   020016
    ipqc=iundef    ,&! Data qc flag                         033003
    IPNLEV=iundef    ! Number of O3 layers to follow            010040

! Other parameters, scalars, arrays:
!-----------------------------------
  TYPE(info_flag), ALLOCATABLE :: &
    flag_in(:) ! flag information for individual obs

  INTEGER    :: &
    nchan_in_good  ,&! number of not missing data layers found in fb file
    isat,isensor   ,&! satellite and sensor in a record read
    irerr          ,&!reading error
    iallo          ,&!reading error
    yy,mm,dd,hh,mi,sec ,&! date, time from record read
    nlev           ,&!number of layers in ozone fb file  
    ilev_b,ilev_t  ,&
    irow_o3(nmax_o3),&!
    i,ilev,j,je,jt,k,kl,kn,kerr,iret,iread,&
    ileva,ilevb    ,&!
    iadd,ke,ja,jj,ist,iend        ,&
    ioffo3         ,&!
    iobtype        ,&!
    ibobtyp        ,&!
    ibcdtyp        ,&!
    kel            ,&!
    kbox           ,&!
    kapp           ,&!
    klen           ,&!
    ktdlen         ,&!
    ktdexl         ,&!
    kbufl=0        ,&!
    IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL        ,&!
    IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST               ,&!
    IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP                   ,&!
    IA3VLRANDEP,IA3VHRANDEP,IA3VPGE                     ,&!
    IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER        ,&!
    I3VDTEV,IANDSTF,IANRSTF,IANREV,IFGQCFL,IANQCFL   

  INTEGER :: ii

  REAL, PARAMETER :: &
    RVIND=1.7E38    ,&!
    eps=10.E-10 

  REAL(KIND=8) :: in_time   ! Time of input data record (yyyymmddhh.{mi/60})

  REAL  :: &
    obs_dat_in(maxchan_in)  ,&! obs values read from fb file
    fg_dep_in(maxchan_in)   ,&! fg_dep read from fb file
    an_dep_in(maxchan_in)   ,&! an_dep read from fb file
    bias_cor_in(maxchan_in) ,&! bias corr. read from fb file
    p_top_in(maxchan_in)    ,&! pressure at top of o3 input layer read from fb file
    p_bot_in(maxchan_in)    ,&! pressure at bot of o3 input layer read from fb file
    zheight_in(maxchan_in)  ,&! height of o3 measurement read from fb file
    pres_in(maxchan_in)    ,&! pressure at top of o3 input layer read from fb file
    pres_out(nchan)    ,&! pressure at top of o3 input layer read from fb file
    p_b,p_t               ,&! place holders for p_top,p_bot
    dp ,&
    VALUES(JVALS),&!
    VALS(JVALS)  
  REAL*8 VALUES64(JVALS)
  REAL*8 VALS64(JVALS)

  INTEGER :: kapp_old, klen_old , kbox_old

  INTEGER, DIMENSION(maxchan_in) :: sat_qc_temp

  CHARACTER (LEN=64) :: CNAMES(JELEM), CBOXN(JELEM*4)  
  CHARACTER (LEN=24) :: CUNITS(JELEM), CBOXU(JELEM*4)
  CHARACTER (LEN=80) :: CVALS(JVALS), fb_fileo3
  CHARACTER (LEN=8)  :: CDSTID, CDCLMO, CQCTEXT, CSCAT(4)

  LOGICAL :: &
    LLMISSING      ,&!
    LLPASSIVE      ,&!
    LLBLACKLISTED  ,&!
    LLRDBREJ       ,&!
    LLFGREJECTED   ,&!
    LLREDUNDANT    ,&!
    LLVARQC_FLAGGED,&!
    LLUSED         ,&!
    LLACTIVE       ,&!
    LLREJECTED     ,&!
    LLVERCO        ,&!
    LLPADDY=.FALSE.,&!
    LLSATEM        ,&!
    LLFAIL         ,&!
    LL4DVAR          !

!-------------------------------------------------------------------------------
! Begin Subroutine fbdatin_temp
!-------------------------------------------------------------------------------

  LLPADDY=.FALSE.

  data_o3%ipt           =iundef
  data_o3%sol_elev      =rundef
  data_o3%fov           =iundef
  data_o3%cc            =iundef
  data_o3%cloud_top_pres=iundef
  data_o3%iqc           =iundef

  obs%obs_dat  = rundef  ; obs%fg_dep = rundef ; obs%an_dep = rundef  
  obs%bias_cor = rundef
  obs_dat_in   = rundef   ; fg_dep_in = rundef  ; an_dep_in = rundef ; bias_cor_in = rundef
  iallo=0
  ierr=0
  ALLOCATE ( flag_in(maxchan_in) , STAT=iallo ) ; ierr = ierr + iallo
  IF (ierr /= 0) THEN
     PRINT *,'FBDATIN_TEMP: Error in allocating data arrays !'
     CALL EXIT(1)
  ENDIF

  flag_in%active = 0    ; flag_in%used = 0 ; flag_in%varqc = 0 ; flag_in%varqc_num = 0
  flag_in%blacklisted=0 ; flag_in%fgrej = 0; flag_in%rdbrej=0  ; flag_in%redundant = 0
  flag_in%passive = 0   ; flag_in%nodata = 0

!-------------------------------------------------------------------------------
! Section 1a:  READ BUFR RECORD
!-------------------------------------------------------------------------------
  IF (isub == 0) THEN

      DO J=1,JVALS
        VALS64(J)=RVIND
        KBOXR(J)=NVIND
      ENDDO
      KAPP_OLD=0
      KLEN_OLD=0
      KBOX_OLD=0
      DO ja=1,KAPP_OLD
        IADD=(ja-1)*KLEN_OLD
        DO JE=KBOX_OLD,1,-1
          VALS64(JE+IADD)=RVIND
          KBOXR(JE+IADD)=NVIND
        ENDDO
      ENDDO

      IERR=0
      IRET=0
!
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
      IF(iret == -1) THEN
        ierr=1
        lend=.true.
        RETURN  
      ENDIF
      IF(iret == -2 .or. iret == -3) THEN
        ierr=1 ; RETURN
      ENDIF
      IREAD=IREAD+1
!
      KBUFL=KBUFL/nbytpw+1
!
!-------------------------------------------------------------------------------
! Section 1b:  EXPAND BUFR MESSAGE.
!-------------------------------------------------------------------------------
      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)
      IBOBTYP=KSEC1(6)
      IBCDTYP=KSEC1(7)
      IBOBTYP=KSEC1(6)
      IBCDTYP=KSEC1(7)
      IF(KERR.NE.0) THEN
        PRINT*,'Error in BUS012: ',KERR
        PRINT*,' BUFR MESSAGE CORRUPTED'
        ierr=1 ; RETURN
      ENDIF
!
      IF(KSUP(6).GT.1) THEN
        KEL=MIN(JVALS/KSUP(6),JELEM)
      ELSE
        KEL=JELEM
      END IF
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
                  KEL,CNAMES,CUNITS,JVALS,VALUES64,CVALS,IERR)
!
!
      IF(ierr /= 0) THEN
        IF(ierr == 45) THEN
          ierr=0 ; RETURN
        ELSE
          ierr=1 ; RETURN
        ENDIF
      ENDIF
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(kerr /= 0) THEN
        ierr=1 ; RETURN
      ENDIF

      isub = 1       ! next subset to read
      nsub = ksec3(3) ! number of subsets in bufr record
  ENDIF
!-------------------------------------------------------------------------------
! Section 2:  Read first subset of BUFR record
!-------------------------------------------------------------------------------
    IF (isub > 0 .and. isub <= nsub) THEN

!-------------------------------------------------------------------------------
! Section 2a: USE MILAN'S BOX-TECHNIQUE TO GET A MATRIX OF FB-DATA
!             IF IT FAILS, USE PADDY'S FIX.
!-------------------------------------------------------------------------------
      IERR=0
      CALL BUBOX(isub,KSUP,KEL,KTDEXP,CNAMES,CUNITS,JVALS,VALUES64, &
                 KBOX,KAPP,KLEN,KBOXR,VALS64,CBOXN,CBOXU,IERR)
!               *ksub*    -  subset number
!               *KEL*   -  expected number of expanded table B elements
!               *KTDEXP*    -  array containing Bufr table B reference numbers
!               *cnames*  -  array containing element names
!               *cunits*  -  array containing element units
!               *jvals*   -  dimension of values array
!               *values*  -  array containing unpacked values
!
!        OUTPUT :
!
!               *kbox*    -  number of rows
!               *kapp*    -  number of columns
!               *klen*    -  offset fOR start of next column
!               *kboxr*   -  array containing Bufr table B reference numbers
!               *vals*    -  array containing unpacked values
!               *iERR*    -  returned errOR code

      VALS=VALS64
      VALUES=VALUES64
      
      KBOX_OLD=KBOX
      KAPP_OLD=KAPP
      KLEN_OLD=KLEN
      IF(IERR.EQ.0) THEN
        LLPADDY=.FALSE.
      ELSE
        ierr=1 ; RETURN
      ENDIF

! Un-comment the followin lines to PRINT SECTION 4 IN A BOX-MATRIX LAY-OUT.
!--------------------------------------------------------------------------

!        DO JJ=1,(KAPP-1)/8+1
!          IST=(JJ-1)*8+1
!          IEND=JJ*8
!          DO JE=1,KBOX
!            WRITE(6,'(1X,A,1X,I5,8(I7,F8.2))') ' BOX: ',JE &
!                                 ,(KBOXR(JE+(JA-1)*KLEN)   &
!                                 ,VALS (JE+(JA-1)*KLEN)    &
!                                 ,JA=IST,MIN(KAPP,IEND))
!          ENDDO
!       ENDDO

!-------------------------------------------------------------------------------
! Section 2b: FIND POINTERS TO LAT, LONG, DATE, STATION ID, etc
!-------------------------------------------------------------------------------
      IPSTID=NVIND      ! Pointer to satellite/station id               001007
      IPLAT=NVIND       ! Pointer to latitude                                   005001
      IPLON=NVIND       ! Pointer to longitude                                  006001
      IPYEAR=NVIND      ! Pointer to year                                               004001
      IPANREV=NVIND     ! Analysis report event flags                   033220
      IPANRSTF=NVIND    ! Analysis report satus flags                   033233
      IPSSIOB=NVIND     ! Instrument specification              002019
      ippt=NVIND        ! product type                          002172
      ipsol=NVIND       ! Solar elevaton                        007022
      ipfov=NVIND       ! Field of view number                  005043
      ipcc=NVIND        ! cloud cover                           020010
      ipctp=NVIND       ! cloud_top_pressure                    020016
      ipqc=NVIND        ! Data qc flag                          033003
      IPNLEV=NVIND      ! Number of O3 layers to follow                 010040

      DO JE=1,KTDEXL
        IF(KTDEXP(JE).EQ.001007) IPSTID=JE
        IF(IPLAT.EQ.NVIND .AND.            &
          (KTDEXP(JE).EQ.005001)) IPLAT=JE
        IF(IPLON.EQ.NVIND .AND.            &
          (KTDEXP(JE).EQ.006001)) IPLON=JE
        IF(KTDEXP(JE).EQ.004001 .AND. IPYEAR.EQ.NVIND) IPYEAR=JE
        IF(KTDEXP(JE).EQ.033220) IPANREV=JE
        IF(KTDEXP(JE).EQ.033233) IPANRSTF=JE
        IF(KTDEXP(JE).EQ.002019) IPSSIOB=JE
        IF(KTDEXP(JE).EQ.002172) ippt=JE
        IF(KTDEXP(JE).EQ.007022) ipsol=JE
        IF(KTDEXP(JE).EQ.005043) ipfov=JE
        IF(KTDEXP(JE).EQ.020010) ipcc=JE
        IF(KTDEXP(JE).EQ.020016) ipctp=JE
        IF(KTDEXP(JE).EQ.033003) ipqc=JE
        IF(KTDEXP(JE).EQ.010040) IPNLEV=JE
      ENDDO
      IF(IPLAT.EQ.NVIND .OR.    &
         IPLON.EQ.NVIND .OR.    &
         IPYEAR.EQ.NVIND .OR.   &
         IPANREV.EQ.NVIND .OR.  &
         IPANRSTF.EQ.NVIND .OR. &
         IPSTID.EQ.NVIND         ) THEN
         write(6,*) ' Missing from obs nb: ',IBOBTYP,IBCDTYP
         ierr=1 ; RETURN
      ENDIF
!
!-------------------------------------------------------------------------------
! Section 2c: FIND CMA-LIKE STATION ID AND OBSERVATION TYPE.
!-------------------------------------------------------------------------------
      IF(IBOBTYP.EQ.3) IOBTYPE=7                 !SATELLITE SOUNDING/O3 layers

      IF(IOBTYPE.LT.1 .or. IOBTYPE.GT.JOTP) THEN
        WRITE(6,*) ' IOBTYPE: ',IBOBTYP,IBCDTYP,IOBTYPE
        ierr=1 ; RETURN
      ENDIF
      LLSATEM=IOBTYPE.EQ.7 .AND. IBCDTYP.NE.127
      IF(.NOT.LLSATEM) THEN
        WRITE(6,*) ' LLSATEM: NO SATELLITE DATA ',LLSATEM
        ierr=1 ; RETURN
      ENDIF
      rlat=VALUES(IPLAT+(isub-1)*KEL)
      rlon=VALUES(IPLON+(isub-1)*KEL)
!
!-------------------------------------------------------------------------------
! Section 2d: FIND WHAT IS IN WHAT COLUMS OF THE BOX MATRIX.
!             SECOND CALL DOES 4D-Var
!-------------------------------------------------------------------------------
      LLFAIL=.FALSE.
      LL4DVAR=.FALSE.
      CALL APP3V(LL4DVAR,NVIND,RVIND                          &
                ,JELEM,JVALS,KAPP,KBOX,KLEN,KBOXR,VALS        &
                ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
                ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST        &
                ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP            &
                ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE              &
                ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL)
      LL4DVAR=.TRUE.
      IF(LLFAIL) CALL APP3V(LL4DVAR,NVIND,RVIND               &
                ,JELEM,JVALS,KAPP,KBOX,KLEN,KBOXR,VALS        &
                ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
                ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST        &
                ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP            &
                ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE              &
                ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL)

      IF(LLFAIL) THEN
!        WRITE(6,*) ' No feedback in report '
        ierr = 1
        isub = isub +1 
        IF (isub >= nsub) isub=0     
        RETURN
      ENDIF

!-------------------------------------------------------------------------------
! Section 3: Extract output informatin
!-------------------------------------------------------------------------------
! Section 3a: Common information for all layers
!-------------------------------------------------------------------------------
! no information about surface type at the moment
!------------------------------------------------
     surf_typ = iundef

! Date and time of observation.
!------------------------------
      yy  =  NINT(VALUES(IPYEAR))
      mm  =  NINT(VALUES(IPYEAR+1))
      dd  =  NINT(VALUES(IPYEAR+2))
      hh  =  NINT(VALUES(IPYEAR+3))
      mi   = NINT (VALUES(IPYEAR+4))
      sec  = NINT (VALUES(IPYEAR+5))

! Check that obs is in the right time slot
!-----------------------------------------
      in_time = DBLE(yy)*1000000. + DBLE(mm)*10000. + DBLE(dd)*100. &
                + DBLE(hh) + DBLE(mi)/60. + DBLE(sec)/3600.
      IF (begintime >= in_time .OR. endtime < in_time) THEN
        ierr=1
        isub = isub + 1
        IF(isub >= nsub) isub=0
        RETURN
      ENDIF

! Satellite and instr. ID
!------------------------
      isat=INT(VALUES(IPSTID))
      isensor=INT(VALUES(IPSSIOB))

! Check satellite and instr. ID
!------------------------------
     IF (isat /= satellite .or. isensor /= sensor ) THEN
        ierr=1
        isub = isub +1 
        IF (isub >= nsub) isub=0     
        RETURN
      ENDIF

! Data product type, solar elevation, fov, no. of layers
!-------------------------------------------------------
      IF (ABS(VALUES(ippt+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%ipt=VALUES(ippt+(isub-1)*KEL)
      IF (ABS(VALUES(ipsol+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%sol_elev=VALUES(ipsol+(isub-1)*KEL)
      IF (ABS(VALUES(ipfov+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%fov=VALUES(ipfov+(isub-1)*KEL)
      IF (ABS(VALUES(ipcc+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%cc=VALUES(ipcc+(isub-1)*KEL)
      IF (ABS(VALUES(ipctp+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%cloud_top_pres=VALUES(ipctp+(isub-1)*KEL)
      IF (ABS(VALUES(ipqc+(isub-1)*KEL) - RVIND ).GT.EPS) &
        data_o3%iqc=VALUES(ipqc+(isub-1)*KEL)
      NLEV=VALUES(IPNLEV+(isub-1)*KEL)
      IF(NLEV > maxchan_in) THEN
         PRINT *,'FBDATIN_TEMP: WARNING!!! Too many layers in fb report, nlev= ',NLEV
         PRINT *,'FBDATIN_TEMP: WARNING!!! Report not used !'
         PRINT *,'FBDATIN_TEMP: Increase maxchan_in if necessary. Currently maxchan_in= ',maxchan_in
      ENDIF
!
!-------------------------------------------------------------------------------
! Section 3b:  LOOP ALL ENTRIES IN THE EXPANDED FB-BOX to extract
!              specific information for each individual layers
!-------------------------------------------------------------------------------
! Un-comment the following lines to get print out
!-------------------------------------------------
!      kn=0
!      irow_o3(:)= 0 
!      DO je=7,kbox
!        IF(KBOXR(JE) == 15020) THEN
!          kn = kn + 1
!          irow_o3(kn)= je
!          print*,'15020',kn,irow_o3(kn)
!        ENDIF
!      ENDDO


      ilev=0
      flag_in%passive = 0; flag_in%blacklisted = 0 ; flag_in%rdbrej = 0
      flag_in%fgrej = 0; flag_in%redundant = 0 ; flag_in%varqc = 0
      flag_in%used = 0; flag_in%active = 0 ; flag_in%varqc_num = 0 
      flag_in%nodata =0

      nchan_in_good = 0
      je=7
      box_loop: DO WHILE(je < kbox) 
! search for pressure levels    
!-----------------------------
        if (kboxr(je) /= 7004) THEN
           je = je +1
           CYCLE box_loop
        endif
        p_t = vals(je)        !found p_top
        je = je + 1
        if (kboxr(je) /= 7004) THEN
           PRINT *,'FBDATIN_TEMP: Error with feedback record. No bottom pressure !'
           EXIT box_loop
        ENDIF
        p_b = vals(je)       ! found p_bot
        je = je + 1
        read_one_level: DO WHILE(kboxr(je) /= 7004 .and. je <= kbox)
! search for temperature entry  
!-----------------------------
           IF(kboxr(je) /= 12101) THEN
             je = je + 1
             CYCLE read_one_level
           ELSE
 
! Found temperature entry. Skip if something is missing.
!------------------------------------------------------
             LLMISSING= &
                    ABS( VALS(JE+(IA3VBLFL-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VDTEV-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VDTST-1)*KLEN) - RVIND ).LT.EPS &
               .OR. ABS( VALS(JE+(IA3VHRANDEP-1)*KLEN) - RVIND ).LT.EPS

             IF(LLMISSING) THEN
                je = je + 1
                CYCLE box_loop
             ENDIF

! Next level, increase level counter
!-----------------------------------
             ilev=ilev+1
!
! blacklisted data.
!--------------------
              IANRSTF=NINT(VALUES(IPANRSTF+(isub-1)*KEL))
              IANDSTF=NINT(VALS(JE+(IA3VDTST-1)*KLEN))
              LLBLACKLISTED=IBITS(IANDSTF,4,1).EQ.1 .OR. &
                            IBITS(IANRSTF,4,1).EQ.1
! RDB-rejected data.
!--------------------
              I3VDTEV=NINT(VALS(JE+(IA3VDTEV-1)*KLEN))
              LLRDBREJ=IBITS(I3VDTEV,04,1).EQ.1

! redundant data.
!--------------------
              IANREV=NINT(VALUES(IPANREV+(isub-1)*KEL))
              LLREDUNDANT=IBITS(I3VDTEV,13,1).EQ.1 &
                   .OR.   IBITS(I3VDTEV,14,1).EQ.1 &
                   .OR.   IBITS(I3VDTEV,18,1).EQ.1 &
                   .OR.   IBITS(IANREV,10,1).EQ.1 

! passive data.
!--------------------
              LLPASSIVE=IBITS(IANDSTF,2,1).EQ.1

! Analysis and fg check flags.
!------------------------------
              IFGQCFL=NINT(VALS(JE+(IA3VFGFL-1)*KLEN))
              IANQCFL=NINT(VALS(JE+(IA3VQCFL-1)*KLEN))

! VarQC check done if datum event 27 set. Skip if not.
!------------------------------------------------------
              LLREJECTED=IBITS(IANDSTF,3,1).EQ.1
              LLVERCO=LLREJECTED .AND. IBITS(I3VDTEV,22,1).EQ.1
              LLFGREJECTED=(LLREJECTED .AND. (IFGQCFL.EQ.2 .OR. IFGQCFL.EQ.3)) &
                   .OR.   LLVERCO
!
! Count data by VarQC rejection flags.
!------------------------------------------------------
              LLVARQC_FLAGGED=IANQCFL.NE.0
!
! Active?
!---------
              LLACTIVE=.false.     !ADE
              IF(.NOT.LLFGREJECTED) THEN
                LLACTIVE=IBITS(IANDSTF,1,1).EQ.1
              ENDIF
!
! Used?
!---------
              LLUSED=LLACTIVE .AND. .NOT.LLREJECTED .AND. .NOT.LLPASSIVE

! obs that passed fg check
             IF (.NOT.LLFGREJECTED) THEN
                  sat_qc_temp(ilev)=1
             ELSE
                  sat_qc_temp(ilev)=0
             ENDIF

!
! Set missing intermediate layers  to missing values
!----------------------------------------------------
              IF(ilev > 1 .and. (p_t /= p_bot_in(ilev-1))) THEN
                 obs_dat_in(ilev) = rundef
                 p_top_in(ilev)=p_bot_in(ilev-1)
                 p_bot_in(ilev)=p_t
                 fg_dep_in(ilev) = rundef
                 an_dep_in(ilev) = rundef 
                 zheight_in(ilev) = rundef
                 ilev=ilev+1
              ENDIF
!-------------------------------------------------------------------------------
! Section 3c: get temp, top and bottom pressure of layer, 
!             get height if available
!-------------------------------------------------------------------------------
              obs_dat_in(ilev)=vals(je)
              p_top_in(ilev)=p_t
              p_bot_in(ilev)=p_b
              fg_dep_in(ilev)=VALS(JE+(IA3VFC1DEP-1)*KLEN)
              an_dep_in(ilev)=VALS(JE+(IA3VHRANDEP-1)*KLEN)
              zheight_in(ilev)=RVIND      

              IF(ABS(obs_dat_in(ilev) - RVIND) .lt. eps) obs_dat_in(ilev) = rundef
              IF(ABS(p_top_in(ilev) - RVIND) .lt. eps) p_top_in(ilev) = rundef
              IF(ABS(p_bot_in(ilev) - RVIND) .lt. eps) p_bot_in(ilev) = rundef
              IF(ABS(fg_dep_in(ilev) - RVIND) .lt. eps) fg_dep_in(ilev) = rundef
              IF(ABS(an_dep_in(ilev) - RVIND) .lt. eps) an_dep_in(ilev) = rundef
              IF(ABS(zheight_in(ilev) - RVIND) .lt. eps) zheight_in(ilev) = rundef

!-------------------------------------------------------------------------------
! no bias correction done at the moment
!-------------------------------------------------------------------------------
              bias_cor_in(ilev) = 0.

!-------------------------------------------------------------------------------
! Section 3d: Calculate overall QC flag
!-------------------------------------------------------------------------------
              IF(llpassive) flag_in(ilev)%passive = 1
              IF(llblacklisted) flag_in(ilev)%blacklisted = 1
              IF(llrdbrej) flag_in(ilev)%rdbrej = 1
              IF(llfgrejected) flag_in(ilev)%fgrej = 1
              IF(llredundant) flag_in(ilev)%redundant = 1
              IF(llvarqc_flagged) THEN
                flag_in(ilev)%varqc = 1
                flag_in(ilev)%varqc_num = IANQCFL
              ENDIF
              IF(llused) flag_in(ilev)%used = 1
              IF(llactive) flag_in(ilev)%active = 1

              je = je + 1
              nchan_in_good = nchan_in_good + 1
              CYCLE box_loop
           ENDIF
           je = je - 1
        ENDDO read_one_level
      ENDDO box_loop 

      isub = isub+1  !increase counter by 1 for reading next subset
  ELSE

      isub = 0       !reset counter to read next BUFR record 
      ierr = 1
  ENDIF  

!-------------------------------------------------------------------------------
! Section 3e: Return if no good data
!-------------------------------------------------------------------------------
  IF(MAXVAL(obs_dat_in) == rundef .or. &
     MAXVAL(fg_dep_in) == rundef .or. MAXVAL(an_dep_in) == rundef) THEN
     ierr=1
     RETURN
  ENDIF
!-------------------------------------------------------------------------------
! Section 4: Determine values for output layers
!-------------------------------------------------------------------------------
! Section 4a: No interpolation necessary if input layers = output layers
!-------------------------------------------------------------------------------
  IF(.not.l_inter) THEN
     
     IF(nchan_in == 1) THEN
        obs%obs_dat  = obs_dat_in(1)
        zheight      = zheight_in(1)
        obs%fg_dep   = fg_dep_in(1)
        obs%an_dep   = an_dep_in(1)
        obs%bias_cor = bias_cor_in(1)

        obs%flag%passive     = flag_in(1)%passive
        obs%flag%blacklisted = flag_in(1)%blacklisted
        obs%flag%rdbrej      = flag_in(1)%rdbrej
        obs%flag%fgrej       = flag_in(1)%fgrej
        obs%flag%redundant   = flag_in(1)%redundant
        obs%flag%varqc       = flag_in(1)%varqc
        obs%flag%varqc_num   = flag_in(1)%varqc_num
        obs%flag%used        = flag_in(1)%used
        obs%flag%active      = flag_in(1)%active
        if ( sat_qc_temp(1) == 1 ) then
          sat_qc(1)%l_qc(6) = .true.
          sat_qc(1)%nflag_qc(6)=sat_qc(1)%nflag_qc(6)+1
        else
          sat_qc(1)%l_qc(6) = .false.
        endif
     ELSE
        Do jj=1,ilev    
! Loop over found layers and put them into the right place of the output array
         do ii=1, size(pres_t)
           if (pres_t(ii) == p_top_in(jj) ) then
              obs%obs_dat = obs_dat_in(jj)
              zheight     = zheight_in(jj)
              obs%fg_dep  = fg_dep_in(jj)
              obs%an_dep  = an_dep_in(jj)
              obs%bias_cor= bias_cor_in(jj)

              obs%flag%passive     = flag_in(jj)%passive
              obs%flag%blacklisted = flag_in(jj)%blacklisted
              obs%flag%rdbrej      = flag_in(jj)%rdbrej
              obs%flag%fgrej       = flag_in(jj)%fgrej
              obs%flag%redundant   = flag_in(jj)%redundant
              obs%flag%varqc       = flag_in(jj)%varqc
              obs%flag%varqc_num   = flag_in(jj)%varqc_num
              obs%flag%used        = flag_in(jj)%used
              obs%flag%active      = flag_in(jj)%active
              if ( sat_qc_temp(1) == 1 ) then
                sat_qc(1)%l_qc(6) = .true.
                sat_qc(1)%nflag_qc(6)=sat_qc(1)%nflag_qc(6)+1
              else
                sat_qc(1)%l_qc(6) = .false.
              endif
           endif
         enddo
        ENDDO
     ENDIF
!-------------------------------------------------------------------------------
! Section 4b: Interpolation necessary if input layers /= output layers
!-------------------------------------------------------------------------------
  ELSEIF(l_inter) THEN
     obs%obs_dat = 0.
     obs%fg_dep  = 0.
     obs%an_dep  = 0.
     obs%flag%passive = 0; obs%flag%blacklisted = 0 ; obs%flag%rdbrej = 0
     obs%flag%fgrej = 0; obs%flag%redundant = 0 ; obs%flag%varqc = 0
     obs%flag%used = 0; obs%flag%active = 0 ; obs%flag%varqc_num = 0 
     obs%flag%nodata =0

! input pressure value is top pressure value of input layer for temp.
     DO ilev=1,nchan_in_good
           pres_in(ilev)=p_top_in(ilev)
     ENDDO

! output pressure value is top pressure layer of output layer for temp.
     DO j=1,nchan
           pres_out(j)=pres_t(j)
     ENDDO

 level_loop: DO j=1,SIZE(obs)         !Loop over output layers
!-------------------------------------------------------------------------------
! Section 4b.1: Determine top and bottom input layer needed 
!-------------------------------------------------------------------------------
    ilev=1
100 CONTINUE
!    IF( pres_out(j) >= pres_in(ilev) .and. ilev <= nchan_in_good-1) THEN
    IF( pres_out(j) >= pres_in(ilev) .and. ilev <= nchan_in_good) THEN
      ilev=ilev+1
      goto 100
    ENDIF
    ileva=ilev-1
    ilevb=ilev
! extrapolate below lowest and above highest input layer
!--------------------------------------------------------
!    IF(ilevb == 1) THEN
!      ileva=1
!      ilevb=2
!    ENDIF
! Don't use output levels that are above or below input levels
!-------------------------------------------------------------
    IF(ilevb <= 1) CYCLE
    IF(ilevb > nchan_in_good) CYCLE

    IF(ilevb <= 1 .or. ilevb > nchan_in_good) THEN
       obs(j)%obs_dat = rundef
       obs(j)%fg_dep  =  rundef
       obs(j)%an_dep  = rundef
       obs(j)%bias_cor= 0.
       CYCLE level_loop
    ENDIF

! If output layer above top input layer set to missing
!------------------------------------------------------
    IF (pres_out(j) < pres_in(ileva)) THEN
          obs(j)%obs_dat = rundef
          obs(j)%fg_dep  =  rundef
          obs(j)%an_dep  = rundef
          obs(j)%bias_cor= 0.
          CYCLE level_loop
    ENDIF

! Deal with missing values (set to missing if 1 of the columns is missing)
!-------------------------
    IF(obs_dat_in(ileva) == rundef .or. fg_dep_in(ileva)  == rundef .or. &
       an_dep_in(ileva)  == rundef .or. obs_dat_in(ileva) == rundef .or. &
       fg_dep_in(ileva) == rundef  .or. an_dep_in(ileva)  == rundef .or. &
       obs_dat_in(ilevb) == rundef .or. fg_dep_in(ilevb)  == rundef .or. &
       an_dep_in(ilevb)  == rundef .or. obs_dat_in(ilevb) == rundef .or. &
       fg_dep_in(ilevb) == rundef  .or. an_dep_in(ilevb)  == rundef ) THEN
             obs(j)%obs_dat = rundef 
             obs(j)%fg_dep  =  rundef 
             obs(j)%an_dep  = rundef
             obs(j)%bias_cor= 0.    
    ELSE
       obs(j)%obs_dat=obs_dat_in(ileva)+(obs_dat_in(ilevb)-obs_dat_in(ileva))* &
                           (pres_out(j)-pres_in(ileva))/(pres_in(ilevb)-pres_in(ileva))
       obs(j)%fg_dep=fg_dep_in(ileva)+(fg_dep_in(ilevb)-fg_dep_in(ileva))* &
                           (pres_out(j)-pres_in(ileva))/(pres_in(ilevb)-pres_in(ileva))
       obs(j)%an_dep=an_dep_in(ileva)+(an_dep_in(ilevb)-an_dep_in(ileva))* &
                           (pres_out(j)-pres_in(ileva))/(pres_in(ilevb)-pres_in(ileva))
       obs(j)%bias_cor= 0.    
    ENDIF

! Set output flags = 1 if one of the input layers has flag=1
! Set output used/active flags = 0 if one of the input layers has flag=0
!-----------------------------------------------------------
       obs(j)%flag%varqc_num = 0
       obs(j)%flag%used = 1
       obs(j)%flag%active = 1
       DO ilev=ileva,ilevb
          IF(flag_in(ilev)%passive == 1)     obs(j)%flag%passive = 1
          IF(flag_in(ilev)%blacklisted == 1) obs(j)%flag%blacklisted = 1
          IF(flag_in(ilev)%rdbrej == 1)      obs(j)%flag%rdbrej = 1
          IF(flag_in(ilev)%fgrej == 1)       obs(j)%flag%fgrej = 1
          IF(flag_in(ilev)%redundant == 1)   obs(j)%flag%redundant = 1
          IF(flag_in(ilev)%varqc == 1)       obs(j)%flag%varqc = 1
          IF(flag_in(ilev)%varqc_num >= 1)   obs(j)%flag%varqc_num =   &
                                             MAX(obs(j)%flag%varqc_num,flag_in(ilev)%varqc_num)
          IF(flag_in(ilev)%used == 0)        obs(j)%flag%used = 0
          IF(flag_in(ilev)%active == 0)      obs(j)%flag%active = 0
          if ( sat_qc_temp(ilev) == 1 ) then
              sat_qc(j)%l_qc(6) = .true.
              sat_qc(j)%nflag_qc(6)=sat_qc(j)%nflag_qc(6)+1
          else
              sat_qc(j)%l_qc(6) = .false.
          endif
       ENDDO
    ENDDO level_loop
  ENDIF

  DEALLOCATE(flag_in)

!-------------------------------------------------------------------------------
! Section 5: Set level index and return
!-------------------------------------------------------------------------------
  index_loop: DO j=1,SIZE(obs)         !Loop over output layers
    obs(j)%level = j
  END DO index_loop

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE fbdatin_temp

! Module procedure for  finding feedback information in BURF file
!-------------------------------------------------------------------------------
SUBROUTINE APP3V(LD4V,KVIND,RVIND &
     &                ,KELEM,KVALS,KAPP,KBOX,KLEN,KBOXR,VALS &
     &                ,KA3VFIFL,KA3VFGFL,KA3VDPFL,KA3VQCFL,KA3VBLFL &
     &                ,KA3VDTEV,KA3VBLEV,KA3VSYDTEV,KA3VDTST &
     &                ,KA3VHRFGDEP,KA3VFC1DEP,KA3VFC2DEP &
     &                ,KA3VLRANDEP,KA3VHRANDEP,KA3VPGE &
     &                ,KA3VFGER,KA3VOBER,KA3VPEER,KA3VFIER,KA3VREER &
     &                ,LDFAIL)
IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
! Local scalars:
  INTEGER   :: &
    IPGENAPP,IPSTATCD,IPUPDNO,IPSIMNO   ,&!
    kvind,iboxr,iboxr1,iadd,ja,je                    ,&!
    KELEM,KVALS,KAPP,KBOX,KLEN


  INTEGER   :: &
      KA3VFIFL                   ,&! Final QC Flag
      KA3VFGFL                   ,&! Fg QC flag
      KA3VDPFL                   ,&! Departure flag
      KA3VQCFL                   ,&! VarQC flag
      KA3VBLFL                   ,&! Blacklist flag
      KA3VDTEV                   ,&! Datum event flags
      KA3VBLEV                   ,&! Blacklist event
      KA3VSYDTEV                 ,&! SYNOP datum status event
      KA3VDTST                   ,&! Datum status
      KA3VHRFGDEP                ,&! High resolution FG departure  (Before Ts and Tstratosphere replaced)
      KA3VFC1DEP                 ,&! High resolution FG departure  (After ..)
      KA3VFC2DEP                 ,&! Low resolution Obs-FG
      KA3VLRANDEP                ,&! Low resolution Obs-AN
      KA3VHRANDEP                ,&! High resolution Obs-AN
      KA3VPGE                    ,&! Probability of Gross error (VarQC output)
      KA3VFGER                   ,&! FG error
      KA3VOBER                   ,&! Observation error
      KA3VPEER                   ,&! Persistance error
      KA3VFIER                   ,&! Final observation error
      KA3VREER                     ! Representativeness error

  INTEGER   :: &
    KBOXR(*)  !

  REAL      :: &
      RVIND            ,&!
      ROMF             ,&!
      ROMA             ,&!
      RSIMFC1          ,&!
      RSIMFC2          ,&!
      RSIMLAST         ,&!
      RUPDFIRST        ,&!
      RUPDLAST         ,&!
      R3VFLAG          ,&!
      R3VEVENT         ,&!
      R3VDEPAR         ,&!
      RFGER            ,&!
      ROBER            ,&!
      RPEER            ,&!
      RFIER            ,&!
      RREER              !

  REAL, PARAMETER :: &
    eps=10.E-10 

  REAL      :: &
    VALS(KVALS)       !

  LOGICAL   :: &
    ldfail,ld4v
!
      ROMF     =32.
      ROMA     =33.
      RSIMFC1  =1001.
      RSIMFC2  =1002.
      RSIMLAST =999.
      RUPDFIRST=1.
      RUPDLAST =9.
      IPGENAPP =3
      IPSTATCD =4
      IPUPDNO  =5
      IPSIMNO  =6
      IF(LD4V) THEN
        R3VFLAG =66.
        R3VEVENT=67.
        R3VDEPAR=65.
      ELSE
        R3VFLAG  =62.
        R3VEVENT =63.
        R3VDEPAR =61.
      ENDIF
      RFGER=32.
      ROBER=33.
      RPEER=34.
      RFIER=35.
      RREER=36.
!
      KA3VFIFL=KVIND               ! Final QC Flag
      KA3VFGFL=KVIND               ! Fg QC flag
      KA3VDPFL=KVIND               ! Departure flag
      KA3VQCFL=KVIND               ! VarQC flag
      KA3VBLFL=KVIND               ! Blacklist flag
      KA3VDTEV=KVIND               ! Datum event flags
      KA3VBLEV=KVIND               ! Blacklist event
      KA3VSYDTEV=KVIND             ! SYNOP datum status event
      KA3VDTST=KVIND               ! Datum status
      KA3VHRFGDEP=KVIND            ! High resolution FG departure  (Before Ts and Tstratosphere replaced)
      KA3VFC1DEP=KVIND             ! High resolution FG departure  (After ..)
      KA3VFC2DEP=KVIND             ! Low resolution Obs-FG
      KA3VLRANDEP=KVIND            ! Low resolution Obs-AN
      KA3VHRANDEP=KVIND            ! High resolution Obs-AN
      KA3VPGE=KVIND                ! Probability of Gross error (VarQC output)
      KA3VFGER=KVIND               ! FG error
      KA3VOBER=KVIND               ! Observation error
      KA3VPEER=KVIND               ! Persistance error
      KA3VFIER=KVIND               ! Final observation error
      KA3VREER=KVIND               ! Representativeness error
!
      DO ja=1,KAPP
        iboxr=KVIND
        IADD=(ja-1)*KLEN
        DO JE=KBOX,1,-1
          IF(KBOXR(JE+IADD).NE.KVIND  .AND. &
     &       KBOXR(JE+IADD).NE.     0 .AND. &
     &       KBOXR(JE+IADD).NE.222000 .AND. &
     &       KBOXR(JE+IADD).NE.  1031 .AND. &
     &       KBOXR(JE+IADD).NE.  1032 .AND. &
     &       KBOXR(JE+IADD).NE.  1201 .AND. &
     &       KBOXR(JE+IADD).NE.  8024 .AND. &
     &       KBOXR(JE+IADD).NE. 33210 .AND. &
     &       KBOXR(JE+IADD).NE. 33211      ) THEN
            iboxr=KBOXR(JE+IADD)
            iboxr1=KBOXR(JE)
            GOTO 222
          ENDIF
        ENDDO
 222    continue
        IF(VALS(IPGENAPP+IADD).EQ.R3VFLAG) THEN
          IF(IBOXR.EQ.33209) KA3VFIFL=ja
          IF(IBOXR.EQ.33208) KA3VFGFL=ja
          IF(IBOXR.EQ.33207) KA3VDPFL=ja
          IF(IBOXR.EQ.33206) KA3VQCFL=ja
          IF(IBOXR.EQ.33205) KA3VBLFL=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VEVENT) THEN
          IF(IBOXR.EQ.33236) KA3VDTEV=ja
          IF(IBOXR.EQ.33249) KA3VBLEV=ja
          IF(IBOXR.EQ.33237) KA3VSYDTEV=ja
          IF(IBOXR.EQ.33234) KA3VDTST=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
     &         IBOXR.EQ.33250) THEN
          KA3VPGE=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
               IBOXR.EQ.IBOXR1.AND.KBOXR(4+IADD).EQ.008023) THEN
          IF(VALS(IPSTATCD+IADD).EQ.RFGER) THEN
            KA3VFGER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.ROBER) THEN
            KA3VOBER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RPEER) THEN
            KA3VPEER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RFIER) THEN
            KA3VFIER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RREER) THEN
            KA3VREER=ja
!-- Special case for Paddies... RFGER etc not given!
          ELSE
            KA3VFGER=ja
            KA3VREER=ja-1
            KA3VPEER=ja-2
            KA3VOBER=ja-3
            KA3VFIER=ja-4
          ENDIF
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
               IBOXR.EQ.IBOXR1.AND.KBOXR(4+IADD).EQ.008024) THEN
          IF(VALS(IPSTATCD+IADD).EQ.ROMF) THEN
            KA3VHRFGDEP=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.ROMA) THEN
            IF(VALS(IPUPDNO+IADD).EQ.RUPDFIRST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC1) KA3VFC1DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC2) KA3VFC2DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ELSEIF(VALS(IPUPDNO+IADD).EQ.RUPDLAST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VHRANDEP=ja
            ELSE
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ENDIF
!-- Special case for Paddies... ROMA and ROMF not given!
          ELSE
            IF(VALS(IPUPDNO+IADD).EQ.RUPDFIRST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC1) KA3VFC1DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC2) KA3VFC2DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ELSEIF(VALS(IPUPDNO+IADD).EQ.RUPDLAST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VHRANDEP=ja
            ELSEIF(ABS( VALS(IPUPDNO+IADD)-RVIND).LT.EPS ) THEN
              IF(ABS( VALS(IPSIMNO+IADD)-RVIND).LT.EPS ) KA3VHRFGDEP=ja
            ELSE
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ENDIF
          ENDIF
        ENDIF
      ENDDO
!
      LDFAIL=KA3VFIFL   .EQ.KVIND .OR. &
     &       KA3VFGFL   .EQ.KVIND .OR. &
     &       KA3VDPFL   .EQ.KVIND .OR. &
     &       KA3VQCFL   .EQ.KVIND .OR. &
     &       KA3VBLFL   .EQ.KVIND .OR. &
     &       KA3VDTEV   .EQ.KVIND .OR. &
     &       KA3VBLEV   .EQ.KVIND .OR. &
!    &       KA3VSYDTEV .EQ.KVIND .OR. &
     &       KA3VDTST   .EQ.KVIND .OR. &
     &       KA3VHRFGDEP.EQ.KVIND .OR. &
     &       KA3VFC1DEP .EQ.KVIND .OR. &
     &       KA3VFC2DEP .EQ.KVIND .OR. &
     &       KA3VLRANDEP.EQ.KVIND .OR. &
     &       KA3VHRANDEP.EQ.KVIND .OR. &
     &       KA3VPGE    .EQ.KVIND .OR. &
     &       KA3VFGER   .EQ.KVIND .OR. &
     &       KA3VOBER   .EQ.KVIND .OR. &
     &       KA3VPEER   .EQ.KVIND .OR. &
     &       KA3VFIER   .EQ.KVIND .OR. &
     &       KA3VREER   .EQ.KVIND
!
      RETURN
!-------------------------------------------------------------------------------
      END SUBROUTINE app3v

SUBROUTINE fbdatin_radiance(iunit,mode,satellite,sensor,begintime,endtime,&! input
                            l_bcor_ext,bcor_ext                       ,&! input
                            rlat,rlon,in_time,surf_typ,obs,csr_qi     ,&! output
                            ierr,lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads information from binary input file created by cycle_biasprep_meteo or
!   cycle_biasprep_1c from the feedback file.
!
! Note: GOES data: time (in_time) is adjusted so that imags are assigned
!      to hour closest to observation.
!      This ensures that images are not split to lie in different monitoring
!      intervals. It causes though, that at the edge (start) of the time interval
!      of a feedback file, a part of GOES-08 data are lost.
!      See more detailed comments in README.goes
!
!   Format of binary input file (cracked feedback):
!         see module mod_rad_bias_1c.f90 and cycle_biasprep_?????.f90 programs
!
!   Namelist parameters used: 
!
! Method:
!
! Author : Ch. K"opken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   ????????   Christina K"opken
!            20010626   Niels Bormann: "obs_data" structure
!            20010711   Christina K"opken: generalized for MET, HIRS, AMSU
!            20011108   Niels Bormann: Revised selection by (begintime,endtime]
!            20011120   Christina K"opken: updated for GOES radiances
!            20030205   Pauline Butterworth: test for sea-ice added
!            20040209   Matthew Szyndel : Updated for MSG radiances
!            20040721	Gerald van der Grijn: Updated for mode EARS
!            20080331   Mohamed DAHOUI: Redefine "used" flag to remove VarBC Passive data
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    None
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  CHARACTER (LEN=*), INTENT(IN)  :: &
    mode         ! monitoring mode, here it can have values: geos,noaa,dmsp,ears,pacrars

  INTEGER, INTENT(IN)  :: &
    iunit      ,&! unit number
    satellite  ,&! satellite id
    sensor     ,&! sensor id
    begintime  ,&! Begin (yyyymmddhh) of monitoring interval (exclusive)
    endtime      ! End time (yyyymmddhh) of monitoing interval (inclusive)

  LOGICAL, INTENT(IN) ::  &
    l_bcor_ext   ! .false.=use bcor from input file,.true.=use external bcor

  TYPE(bcor), INTENT(IN)   ::    &
    bcor_ext         ! structure with values for external bias correction
    
  INTEGER, INTENT(OUT) :: &
    surf_typ       ,&! surface type (2=land,3=sea,4=sea-ice)
    ierr             ! error flag 0/1=ok/error

  REAL, INTENT(OUT)    :: &
    rlat,rlon        ! location of data

  REAL(KIND=8), INTENT(OUT)   :: &
    in_time           !Time of input data (yyyymmddhh.{min/60})
                      ! for GOES : assignment to closest hour
  TYPE(obs_data),      INTENT(OUT) :: obs(:)      ! data for all channels
  TYPE(obs_geos_qi),   INTENT(OUT) :: csr_qi(:)   ! quality info for clear sky radiances

  LOGICAL, INTENT(OUT) ::  &
    lend               ! .false.=end of file

! Local scalars:
!---------------
  INTEGER    :: &
    ifsflags(SIZE(obs))  ,&! summarized analysis flags (per channel)
    ifsflag              ,&! summarized analysis flag (one channel)
    iflag                ,&! flag for single checks/statuses
    ichan                ,&! channel index in loop
    ipos                 ,&! rescaled scan position index
    irerr                ,&! reading error
    hour_adj             ,&! adjusted hour (used for GOES data)
    i,j                  ,&! Index loop variable
    mchan                  ! Number of channels

  INTEGER,SAVE    ::    icall=0   ! number of calls to routine

  REAL       :: &
    scan_cor(SIZE(obs))   ,&  ! scan correction per channel
    pred(1:bcor_ext%npred)    ! predictors from feedback file

  integer :: iscstep, nbscan, isc

!-------------------------------------------------------------------------------
! Begin Subroutine fbdatin_radiance
!-------------------------------------------------------------------------------
  icall=icall+1
  ierr=0  ; lend=.false.
  mchan = SIZE(obs)

!-------------------------------------------------------------------------------
! Section 1: read a record and check satellite, sensor, hour
!-------------------------------------------------------------------------------
  CALL read_bias(UNIT=iunit,RADS=tovs,IERR=irerr)
! CALL print_bias(RADS=tovs)
  IF (irerr /= 0) THEN
      lend=.true.
      ierr=1
      RETURN
  ENDIF

! check for data of correct satellite, sensor
  SELECT CASE (TRIM(mode))
  CASE('geos')
!   special treatment since for GEOS sensor=0 reset in cracked FB (sensor=20,22 in ODB)
!   therefore don't use sensor here for check, but fixed value 0
!   IF (tovs%sat_no /= satellite .or. tovs%sensor /= sensor) THEN
    IF (tovs%sat_no /= satellite .or. tovs%sensor /= 0 ) THEN
      ierr=1
      RETURN
    ENDIF
  CASE('noaa','dmsp','ears','pacrars')
    IF (tovs%sat_no /= satellite .or. tovs%sensor /= sensor ) THEN
      ierr=1
      RETURN
    ENDIF
  END SELECT

! check time of data
  in_time = DBLE(tovs%year)*1000000. + DBLE(tovs%month)*10000. &
            + DBLE(tovs%day)*100. + DBLE(tovs%hour) + DBLE(tovs%min)/60.
! GOES-08 data: adjust time so that images are assigned to hour closest to obs
  IF (tovs%sat_no == 252) THEN
     hour_adj=NINT (DBLE(tovs%hour) + DBLE(tovs%min)/60.)
     in_time =DBLE(tovs%year)*1000000. + DBLE(tovs%month)*10000. &
            + DBLE(tovs%day)*100. + DBLE(hour_adj)
  ENDIF

  IF (begintime >= in_time .OR. endtime < in_time) THEN
      ierr=1
      RETURN
  ENDIF

!-------------------------------------------------------------------------------
! Section 2: extract necessary information
!-------------------------------------------------------------------------------
! Section 2a: position, surface, obs and FG, AN departures
!-------------------------------------------------------------------------------

  rlat=tovs%lat
  rlon=tovs%long

  IF (tovs%land == 1) THEN     ! sea surface

     IF (tovs%bias_section(3) >= 271. ) THEN  ! check on model sfc temp
        surf_typ = 3            ! sea
     ELSE 
        surf_typ = 4            ! sea-ice if temp<-2 deg C
     ENDIF

  ELSE IF( tovs%land == 0) THEN 
     surf_typ = 2               ! land
  ENDIF

  obs%obs_dat  = tovs%brig_temp(1:mchan)
  obs%fg_dep   = tovs%deviation(1:mchan)
  obs%an_dep   = tovs%an_deviation(1:mchan)

!-------------------------------------------------------------------------------
! Section 2b: extract additional information specific to radiance feedback
!-------------------------------------------------------------------------------
  SELECT CASE (TRIM(mode))
  CASE('geos')
    data_tovs%iscan_pos=tovs%scan_pos
    data_tovs%zangle   =tovs%P_surf
!     csr_qi%qitot=            ! QI for CSR data
!     csr_qi%qi1  =
!     csr_qi%qi2  =

    !MSG
    IF (((tovs%sat_no >= 55) .AND. (tovs%sat_no <= 58)) .OR. &
        ((tovs%sat_no >= 71) .AND. (tovs%sat_no <= 74))) THEN
      csr_qi(1)%pclear=tovs%mod_hum(1)
      csr_qi(1)%pcloud=tovs%mod_hum(2)
      ! Channel 2 has less cloud than other channels
      csr_qi(2)%pclear=tovs%mod_dry(1)
      csr_qi(2)%pcloud=tovs%mod_dry(2)
      DO I=3,8
        csr_qi(I)%pclear=tovs%mod_hum(1)
        csr_qi(I)%pcloud=tovs%mod_hum(2)
      END DO
      csr_qi(1)%stdv  =tovs%mod_hum(3)
      csr_qi(2)%stdv  =tovs%mod_dry(3)
    ENDIF

   ! MET-7
   IF (tovs%sat_no == 54) THEN        
      csr_qi(1)%pclear=tovs%mod_hum(1)
      csr_qi(1)%pcloud=tovs%mod_hum(2)
      csr_qi(1)%stdv  =tovs%mod_hum(3)
      csr_qi(2)%pclear=tovs%mod_dry(1)
      csr_qi(2)%pcloud=tovs%mod_dry(2)
      csr_qi(2)%stdv  =tovs%mod_dry(3)
   ENDIF

   ! GOES
   IF ((tovs%sat_no >= 250) .AND. (tovs%sat_no <= 260)) THEN        
      csr_qi(1)%pclear=tovs%mod_hum(1)
      csr_qi(1)%pcloud=tovs%mod_hum(2)
      csr_qi(1)%stdv  =tovs%mod_hum(3)
      csr_qi(2)%pclear=tovs%mod_dry(1)
      csr_qi(2)%pcloud=tovs%mod_dry(2)
      csr_qi(2)%stdv  =tovs%mod_dry(3)
   ENDIF

   ! MTSAT
   IF (tovs%sat_no == 171 .or. tovs%sat_no == 172) THEN        
      csr_qi(3)%pclear=tovs%mod_hum(1)
      csr_qi(3)%pcloud=tovs%mod_hum(2)
      csr_qi(3)%stdv  =tovs%mod_hum(3)
   ENDIF

  CASE('noaa','ears','pacrars')
    data_tovs%iscan_pos=tovs%scan_pos
  CASE('dmsp')
    data_tovs%iscan_pos=tovs%scan_pos
  END SELECT

!-------------------------------------------------------------------------------
! Section 2c: Bias correction : either from input
!                                   or recomputed with external regression
!                                     (scan corr : needs data_tovs%iscan_pos)
!-------------------------------------------------------------------------------
  IF (l_bcor_ext) THEN
  ! compute bias (and scan) corrections

     pred(1:bcor_ext%npred) = tovs%bias_section(9:9+bcor_ext%npred)
     obs(1:mchan)%bias_cor = bcor_ext%coef0(1:mchan)  &
                    + MATMUL(bcor_ext%coef(1:mchan,1:bcor_ext%npred),pred(1:bcor_ext%npred))

     IF (icall < 5) THEN
         DO i=1,mchan
           PRINT *,'bcor_ext ',i,obs(i)%bias_cor,bcor_ext%coef0(i),    &
                              (bcor_ext%coef(i,j),pred(j),j=1,bcor_ext%npred)
         ENDDO
     ENDIF

     IF (bcor_ext%l_scan_cor) THEN
        ! rescale scan position for HIRS, AMSUB, and MHS
        ipos = def_scanpos(sensor,data_tovs%iscan_pos)
        ! compute scan correction
        CALL get_scancorr(SIZE(obs),bcor_ext%nscanpos,bcor_ext%nbands,rlat,ipos            ,&
                          bcor_ext%scancoef(1:SIZE(obs),1:bcor_ext%nscanpos,1:bcor_ext%nbands) ,&
                          bcor_ext%band_div,bcor_ext%band_off , &
                          scan_cor)
        ! add to bias correction
        IF (icall < 5) THEN
            DO i=1,mchan
               PRINT *,'bcor_ext scan_cor :',i, ipos, scan_cor(i)
            ENDDO
        ENDIF
!       IF( ANY(ABS(scan_cor) > 2.) ) THEN
!           DO i=1,mchan
!              PRINT *,'bcor_ext BIG scan_cor :',icall, rlat, ipos, i, scan_cor(i)
!           ENDDO
!       ENDIF
        obs(1:mchan)%bias_cor = obs(1:mchan)%bias_cor + scan_cor(1:mchan)
     ENDIF

  ELSE
  ! take bias corr from feedback
     obs%bias_cor = tovs%bias_corr(1:mchan)
  ENDIF

!-------------------------------------------------------------------------------
! Section 2d: get analysis flags
!-------------------------------------------------------------------------------
  ifsflags(1:mchan) = INT(tovs%header(21+1:21+mchan))

  obs%flag%nodata=0
  obs%flag%used=0
  obs%flag%active=0
  obs%flag%passive=0
  obs%flag%blacklisted=0
  obs%flag%rdbrej=0
  obs%flag%redundant=0
  obs%flag%fgrej=0
  obs%flag%varqc=0
  obs%flag%varqc_num=0


  DO ichan=1,mchan

     ifsflag=ifsflags(ichan)

! no data (occurs for METEOSAT)
     IF (ifsflag == 1111090) THEN
        obs(ichan)%flag%nodata=1
        CYCLE
     ENDIF

! used/active :
     iflag=ifsflag - INT(ifsflag/10.)*10
     IF (iflag == 1) THEN
         obs(ichan)%flag%used=1
         obs(ichan)%flag%active=1
     ELSEIF (iflag == 2) THEN
         obs(ichan)%flag%active=1
     ENDIF
     ifsflag=INT(ifsflag/10.)
! VarQC-Flag
     iflag=ifsflag - INT(ifsflag/10.)*10
     IF (iflag > 0) THEN
        obs(ichan)%flag%varqc=1
        obs(ichan)%flag%varqc_num=iflag
     ENDIF
     ifsflag=INT(ifsflag/10.)
! redundancy
     iflag=ifsflag - INT(ifsflag/10.)*10
     obs(ichan)%flag%redundant=iflag
     ifsflag=INT(ifsflag/10.)
! FG-rejection
     iflag=ifsflag - INT(ifsflag/10.)*10
     obs(ichan)%flag%fgrej=iflag
     ifsflag=INT(ifsflag/10.)
! RDB-rejection
     iflag=ifsflag - INT(ifsflag/10.)*10
     obs(ichan)%flag%rdbrej=iflag
     ifsflag=INT(ifsflag/10.)
! blacklisted
     iflag=ifsflag - INT(ifsflag/10.)*10
     obs(ichan)%flag%blacklisted=iflag
     ifsflag=INT(ifsflag/10.)
! passive
     iflag=ifsflag - INT(ifsflag/10.)*10
     obs(ichan)%flag%passive=iflag

    ! obs that passed fg check
     if ( obs(ichan)%flag%fgrej == 1 ) then
        sat_qc(ichan)%l_qc(6) = .false.
     else
        sat_qc(ichan)%l_qc(6) = .true.
        sat_qc(ichan)%nflag_qc(6)=sat_qc(ichan)%nflag_qc(6)+1
     endif

    ! VarBc passive data
     if (obs(ichan)%flag%used == 1 .and. obs(ichan)%flag%passive == 1) then
        sat_qc(ichan)%l_qc(7) = .true.
        sat_qc(ichan)%nflag_qc(7)=sat_qc(ichan)%nflag_qc(7)+1
     else
        sat_qc(ichan)%l_qc(7) = .false.
     endif

! Redefine used
     if (obs(ichan)%flag%used == 1 .and. obs(ichan)%flag%passive == 1) then
        obs(ichan)%flag%used = 0
     endif



    ! scan position dependent statistics

     if ( sensor == 4 .or. sensor == 15 .or. sensor == 3 .or. sensor == 0 ) then
        if ( sensor == 4 .or. sensor == 15 ) then
             nbscan=8
             iscstep=4
        elseif ( sensor == 3) then
             nbscan=8
             iscstep=4
        elseif ( sensor == 0) then
             nbscan=9
             iscstep=2
        endif
        do isc=1, nbscan
           if ( (data_tovs%iscan_pos .ge. (isc-1)*iscstep+1) .and. &
                 (data_tovs%iscan_pos .le. isc*iscstep) .and. (obs(ichan)%flag%used .eq. 1) ) then
               sat_qc(ichan)%l_qc(isc+7) = .true.
               sat_qc(ichan)%nflag_qc(isc+7)=sat_qc(ichan)%nflag_qc(isc+7)+1
           else
               sat_qc(ichan)%l_qc(isc+7) = .false.
           endif 
        enddo
     endif

!PRINT *,obs(ichan)%obs_dat
!PRINT *,obs(ichan)%fg_dep
!PRINT *,obs(ichan)%an_dep
!PRINT *,obs(ichan)%bias_cor
!PRINT *,obs(ichan)%flag
  ENDDO

!-------------------------------------------------------------------------------
! Section 3: Set channel index
!-------------------------------------------------------------------------------
  
  index_loop: DO j=1,SIZE(obs)         !Loop over output channels
    obs(j)%level = j
  END DO index_loop

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE fbdatin_radiance

!------------------------------------------------------------------------------
SUBROUTINE odb_datin_amv(unit_in,mode,satellite,sensor,begintime,endtime,& ! input
                         pres_t,pres_b,                             & ! 
                         rlat,rlon,surf_typ,obs,obs_amv,            & ! output
                         ierr,lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads AMV information from binary files extracted from the ODB. 
! Author : Niels Bormann
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20020514  Niels Bormann
!            200804    Mohamed DAHOUI (remove VarBc passive data from "used" data)
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)  :: &
    unit_in    ,&! Input file unit
    satellite  ,&! Satellite ID
    sensor     ,&! Computational method
    begintime  ,&! End time (yyyymmddhh) of monitoing interval (inclusive)
    endtime      ! End time (yyyymmddhh) of monitoing interval (inclusive)

  CHARACTER (LEN=*), INTENT(IN)  :: &
    mode         ! Monitoring mode (amv_speed, amv_dir etc)
  
  REAL, INTENT(IN)    :: &
    pres_b(:)     ,&! Pressure at bottom of moitoring levels
    pres_t(:)       ! Pressure at top of monitoring levels

  INTEGER, INTENT(OUT) :: &
    surf_typ       ,&! surface type (2=land,3=sea); not implemented
    ierr             ! error flag 0/1=ok/error

  REAL, INTENT(OUT)    :: &
    rlat,rlon         ! location of data

  TYPE(obs_data), INTENT(OUT) :: obs(:)      ! Data for all levels
  TYPE(info_amv), INTENT(OUT) :: obs_amv(:)  ! Additional AMV specific data

  LOGICAL, INTENT(OUT) ::  &
    lend         ! .false.=end of file

! Parameters:
!-----------------

  INTEGER, PARAMETER    ::        &
    idate          = 1              ,&
    itime          = 2              ,&  ! Self-explanatory index pointers for 
    ilat           = 3              ,&  ! items retrieved from binary file
    ilon           = 4              ,&
    icomp_method   = 5              ,&
    iqi1           = 6              ,&  ! FIRST GUESS QI
    ip             = 7              ,&
    iu             = 8              ,&  ! u in odd rows
    iv             = 9              ,&  ! v in even rows
    ifg_dep_u      = 10             ,&  ! u in odd rows
    ifg_dep_v      = 11             ,&  ! v in even rows
    ian_dep_u      = 12             ,&  ! u in odd rows
    ian_dep_v      = 13             ,&  ! v in even rows
    iu_old         = 14             ,&  ! uncorrected FG u 
    iv_old         = 15             ,&  ! uncorrected FG v
    iqi3           = 16             ,&  ! NO FIRST GUESS QI
    iactive        = 1              ,&
    ipassive       = 2              ,&
    irejected      = 3              ,&
    iblacklisted   = 4              ,&
    irdb_rejected  = 5              ,&
    idat_redundant = 6              ,&
    ilev_redundant = 7              ,&
    iduplicate     = 8              ,&
    iredundant     = 9              ,&
    ivarqc         = 10             ,&
    ifg            = 11             ,&
    ivertco        = 12               

  ! Local variables:
  !-----------------

  REAL(8) :: data8(16)     ! Data array
  INTEGER :: data_flag(12) ! ODB-array for flag info

  REAL(KIND=8)   :: &
    in_time                    ! Time of input data (yyyymmddhh.{min/60})
  
  INTEGER irerr
  INTEGER j,iqi


!-------------------------------------------------------------------------------
! Begin Subroutine odb_datin_amv
!-------------------------------------------------------------------------------

!  Section 1: Read one record from binary file
!------------------------------------
  ierr = 0
  lend = .FALSE.
  READ(unit_in, IOSTAT=irerr) data8, data_flag

  IF (irerr /= 0) THEN
      lend=.true.
      ierr=1
      RETURN
  ENDIF

! Check sensor (ie comp_method); assume IR if missing
  IF ( .NOT. ( data8(icomp_method)    == sensor &
          .OR. (sensor == 1 .AND. ABS(data8(icomp_method)) == badval) ) ) THEN
      ierr=1
      RETURN
  ENDIF

  
! Check time
  in_time = data8(idate)*100.+DBLE(data8(itime))/10000
  IF (begintime >= in_time .OR. endtime < in_time) THEN
      ierr=1
      RETURN
  ENDIF

!-------------------------------------------------------------------------------
! Section 2: extract necessary information
! 2a) mode-dependent part
!-------------------------------------------------------------------------------

  SELECT CASE (TRIM(mode))
    CASE ('amv_u','dbamv_u')
      obs%obs_dat = REAL(data8(iu),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = REAL(data8(iu) - data8(iu_old),KIND=KIND(obs%fg_dep))
      obs%bias_cor= obs%fg_dep - REAL(data8(ifg_dep_u),KIND=KIND(obs%bias_cor))
      obs%an_dep  = REAL(data8(ian_dep_u),KIND=KIND(obs%an_dep)) + obs%bias_cor
    CASE ('amv_v','dbamv_v')
      obs%obs_dat = REAL(data8(iv),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = REAL(data8(iv) - data8(iv_old),KIND=KIND(obs%fg_dep))
      obs%bias_cor= obs%fg_dep - REAL(data8(ifg_dep_v),KIND=KIND(obs%bias_cor))
      obs%an_dep  = REAL(data8(ian_dep_v),KIND=KIND(obs%an_dep)) + obs%bias_cor
    CASE ('amv_speed','dbamv_speed')   
      obs%obs_dat = REAL(SQRT(data8(iu)**2 + data8(iv)**2),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = obs%obs_dat -    &
                      REAL(SQRT(data8(iu_old)**2 + data8(iv_old)**2),KIND=KIND(obs%fg_dep))
      obs%bias_cor=  REAL(SQRT(   (data8(iu)-data8(ifg_dep_u))**2     &
                                + (data8(iv)-data8(ifg_dep_v))**2)    &
                        - SQRT(data8(iu_old)**2 + data8(iv_old)**2),KIND=KIND(obs%bias_cor))
      obs%an_dep  = obs%obs_dat        &
                      - REAL(SQRT(   (data8(iu)-data8(ian_dep_u))**2     &
                                   + (data8(iv)-data8(ian_dep_v))**2),KIND=KIND(obs%an_dep))  &
                    + obs%bias_cor
    CASE ('amv_dir','dbamv_dir')  
      obs%obs_dat = REAL(direction(data8(iu),data8(iv)),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = REAL(MODULO(obs%obs_dat     &
                          - direction(data8(iu_old),data8(iv_old))+180.D0,360.D0)-180.,  &
                          KIND=KIND(obs%fg_dep))
      obs%bias_cor= REAL(MODULO(direction( data8(iu)-data8(ifg_dep_u),     &
                                           data8(iv)-data8(ifg_dep_v))     &
                              - direction(data8(iu_old),data8(iv_old))     &
                         +180.D0,360.D0)-180.,KIND=KIND(obs%bias_cor))
      obs%an_dep  = REAL(MODULO(obs%obs_dat + obs%bias_cor  &
                         - direction( data8(iu)-data8(ian_dep_u), &
                                      data8(iv)-data8(ian_dep_v))+180.D0,360.D0)-180.,  &
                         KIND=KIND(obs%an_dep))
    CASE ('amv_vd','dbamv_vd')     ! Vector difference tricky: the next lines should
                        ! give the required results for bcor FG dep 
      obs%obs_dat = REAL(SQRT(data8(iu)**2 + data8(iv)**2),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = REAL(SQRT(   (data8(iu) - data8(iu_old))**2   &
                               + (data8(iv) - data8(iv_old))**2),KIND=KIND(obs%fg_dep))
      obs%bias_cor= obs%fg_dep -   &
                        REAL(SQRT(   data8(ifg_dep_u)**2   &
                                   + data8(ifg_dep_v)**2  ),KIND=KIND(obs%bias_cor))
      obs%an_dep  = REAL(SQRT(    data8(ian_dep_u)**2   &
                               +  data8(ian_dep_v)**2  ),KIND=KIND(obs%an_dep)) + obs%bias_cor
    END SELECT  

!-------------------------------------------------------------------------------
! 2b: mode-independent part
!-------------------------------------------------------------------------------

  rlat     = REAL(data8(ilat),KIND=KIND(rlat))
  rlon     = REAL(data8(ilon),KIND=KIND(rlon))
  IF(rlat > 90. .OR. rlat < -90. .OR. rlon > 360. .OR. rlon < -360.)THEN
    PRINT*, 'WARNING: rejecting AMV with unrealistic lat/lon'
    ierr = 1
    RETURN
  ENDIF

  surf_typ = iundef
  iqi=iqi1
  obs_amv%qi  = REAL(data8(iqi),KIND=KIND(obs_amv%qi))
  obs_amv%p   = REAL(data8(ip),KIND=KIND(obs_amv%p))
  obs_amv%u   = REAL(data8(iu),KIND=KIND(obs_amv%u))
  obs_amv%v   = REAL(data8(iv),KIND=KIND(obs_amv%v))
  obs_amv%ff  = REAL(SQRT(data8(iu)**2 + data8(iv)**2),KIND=KIND(obs_amv%ff))
  obs_amv%dd  = REAL(direction(data8(iu),data8(iv)),KIND=KIND(obs_amv%dd))
  obs_amv%mod_u  = REAL(data8(iu)- data8(ifg_dep_u),KIND=KIND(obs_amv%mod_u))
  obs_amv%mod_v  = REAL(data8(iv)- data8(ifg_dep_v),KIND=KIND(obs_amv%mod_v))
  obs_amv%mod_ff = REAL(SQRT((data8(iu)- data8(ifg_dep_u))**2 + &
                             (data8(iv)- data8(ifg_dep_v))**2 ),&
                        KIND=KIND(obs_amv%mod_ff))
  obs_amv%mod_dd = REAL(direction((data8(iu)- data8(ifg_dep_u)), &
                                  (data8(iv)- data8(ifg_dep_v))), &
                        KIND=KIND(obs_amv%mod_dd))
  obs_amv%tb = rundef

!-------------------------------------------------------------------------------
! 2c: analysis flags
!-------------------------------------------------------------------------------

  obs%flag%nodata=0
  obs%flag%used=0
  obs%flag%active=0
  obs%flag%passive=0
  obs%flag%blacklisted=0
  obs%flag%rdbrej=0
  obs%flag%redundant=0
  obs%flag%fgrej=0
  obs%flag%varqc=0
  obs%flag%varqc_num=0

! used/active :
  obs%flag%active = data_flag(iactive)
  IF (       data_flag(irejected) == 0  .AND. data_flag(iactive) == 1  &
       .AND. data_flag(ipassive)  == 0) obs%flag%used = 1


! VarQC-Flag
  IF ( data_flag(ivarqc) > 0 ) THEN
    obs%flag%varqc     = 1
    obs%flag%varqc_num = data_flag(ivarqc)
  ENDIF
! redundancy
  obs%flag%redundant =   data_flag(iredundant)          &
                       + data_flag(idat_redundant)      &
                       + data_flag(ilev_redundant)      &
                       + data_flag(iduplicate)
! FG-rejection
  obs%flag%fgrej     =   data_flag(ivertco)

  IF (  (data_flag(irejected) == 1) .AND.  &
      ( data_flag(ifg) == 2 .OR. data_flag(ifg) == 3) ) THEN
    obs%flag%fgrej   =  1 
  ENDIF
! RDB-rejection
  obs%flag%rdbrej      = data_flag(irdb_rejected)
! blacklisted
  obs%flag%blacklisted = data_flag(iblacklisted)
! blacklisted
  obs%flag%passive     = data_flag(ipassive)

! obs that passed fg check
  IF (  (data_flag(irejected) == 1) .AND.  &
      ( data_flag(ifg) == 2 .OR. data_flag(ifg) == 3) ) THEN
     sat_qc(1)%l_qc(6) = .false.
  ELSE
     sat_qc(1)%l_qc(6) = .true.
     sat_qc(1)%nflag_qc(6)=sat_qc(1)%nflag_qc(6)+1
  ENDIF

! VarBc passive data :
  IF (       data_flag(irejected) == 0  .AND. data_flag(iactive) == 0  &
       .AND. data_flag(ipassive)  == 1) THEN
     sat_qc(1)%l_qc(7) = .true.
     sat_qc(1)%nflag_qc(7)=sat_qc(1)%nflag_qc(7)+1
  ELSE
     sat_qc(1)%l_qc(7) = .false.
  ENDIF

! (no land/sea mask yet for AMVs)
!  IF (data_flag(iland) == 1) surf_typ=2       ! land
!  IF (data_flag(isea) == 1) surf_typ=3        ! sea

!-------------------------------------------------------------------------------
! Section 3: Set level index
!-------------------------------------------------------------------------------
  obs%level = 0
  
  index_loop: DO j=1,SIZE(pres_t)                   !Loop over output layers
    IF (       data8(ip) >  pres_t(j)          &!
         .AND. data8(ip) <= pres_b(j) ) THEN
      obs%level = j
      EXIT
    ENDIF
  END DO index_loop

  RETURN

END SUBROUTINE odb_datin_amv 
!-------------------------------------------------------------------------------
SUBROUTINE odb_datin_scatt(unit_in,mode,satellite,sensor,begintime,endtime,& ! input
                         rlat,rlon,surf_typ,obs,obs_scatt,                          & ! output
                         ierr,lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads SCATT information from binary files extracted from the ODB. 
! Author : Mohamed DAHOUI (based on odb_datin_amv by Niels Bormann)
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20090511  Mohamed DAHOUI
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)  :: &
    unit_in    ,&! Input file unit
    satellite  ,&! Satellite ID
    sensor     ,&! Computational method
    begintime  ,&! End time (yyyymmddhh) of monitoing interval (inclusive)
    endtime      ! End time (yyyymmddhh) of monitoing interval (inclusive)

  CHARACTER (LEN=*), INTENT(IN)  :: &
    mode         ! Monitoring mode (scatt_speed, scatt_dir etc)
  
  INTEGER, INTENT(OUT) :: &
    ierr,                 & ! error flag 0/1=ok/error
    surf_typ                ! Surface type

  REAL, INTENT(OUT)    :: &
    rlat,rlon         ! location of data

  TYPE(obs_data), INTENT(OUT) :: obs(:)      ! Data for all levels
  TYPE(info_scatt), INTENT(OUT) :: obs_scatt(:)  ! Additional SCATs specific data

  LOGICAL, INTENT(OUT) ::  &
    lend         ! .false.=end of file

! Parameters:
!-----------------

  INTEGER, PARAMETER    ::        &
    idate          = 1              ,&
    itime          = 2              ,&  ! Self-explanatory index pointers for 
    ilat           = 3              ,&  ! items retrieved from binary file
    ilon           = 4              ,&
    iu             = 5              ,&  ! u in odd rows
    iv             = 6              ,&  ! v in odd rows
    ifg_dep_u      = 7             ,&  ! u in odd rows
    ifg_dep_v      = 8             ,&  ! v in odd rows
    ian_dep_u      = 9             ,&  ! u in odd rows
    ian_dep_v      = 10             ,&  ! v in odd rows
    iactive        = 1              ,&
    ipassive       = 2              ,&
    irejected      = 3              ,&
    iblacklisted   = 4              ,&
    irdb_rejected  = 5              ,&
    idat_redundant = 6              ,&
    ilev_redundant = 7              ,&
    idepar2big     = 8              ,&
    iduplicate     = 9              ,&
    iredundant     = 10             ,&
    ivarqc         = 11             ,&
    ifg            = 12             ,&
    ivertco        = 13               

  ! Local variables:
  !-----------------

  REAL(8) :: data8(10)     ! Data array
  INTEGER :: data_flag(13) ! ODB-array for flag info

  REAL(KIND=8)   :: &
    in_time                    ! Time of input data (yyyymmddhh.{min/60})
  
  INTEGER irerr
  INTEGER j


!-------------------------------------------------------------------------------
! Begin Subroutine odb_datin_scatt
!-------------------------------------------------------------------------------

!  Section 1: Read one record from binary file
!------------------------------------
  ierr = 0
  lend = .FALSE.
  READ(unit_in, IOSTAT=irerr) data8, data_flag


  IF (irerr /= 0) THEN
      lend=.true.
      ierr=1
      RETURN
  ENDIF

! Check time
  in_time = data8(idate)*100.+DBLE(data8(itime))/10000
  IF (begintime >= in_time .OR. endtime < in_time) THEN
      ierr=1
      RETURN
  ENDIF

!-------------------------------------------------------------------------------
! Section 2: extract necessary information
! 2a) mode-dependent part
!-------------------------------------------------------------------------------

  SELECT CASE (TRIM(mode))
    CASE ('scatt_u')
      obs%obs_dat = REAL(data8(iu),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = REAL(data8(ifg_dep_u),KIND=KIND(obs%fg_dep))
      obs%an_dep  = REAL(data8(ian_dep_u),KIND=KIND(obs%an_dep)) 
      obs%bias_cor= 0.
    CASE ('scatt_v')
      obs%obs_dat = REAL(data8(iv),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = REAL(data8(ifg_dep_v),KIND=KIND(obs%fg_dep))
      obs%an_dep  = REAL(data8(ian_dep_v),KIND=KIND(obs%an_dep)) 
      obs%bias_cor= 0.
    CASE ('scatt_speed')   
      obs%obs_dat = REAL(SQRT(data8(iu)**2 + data8(iv)**2),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = obs%obs_dat -   & 
                REAL(SQRT((data8(iu)-data8(ifg_dep_u))**2 + &
                 (data8(iv)-data8(ifg_dep_v))**2),KIND=KIND(obs%fg_dep))
      obs%bias_cor= 0.
      obs%an_dep  = obs%obs_dat -   & 
                REAL(SQRT((data8(iu)-data8(ian_dep_u))**2 + &
                 (data8(iv)-data8(ian_dep_v))**2),KIND=KIND(obs%an_dep))
    CASE ('scatt_dir')  
      obs%obs_dat = REAL(direction(data8(iu),data8(iv)),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = REAL(MODULO(direction(data8(ifg_dep_u),data8(ifg_dep_v))+180.D0,360.D0)-180.,  &
                          KIND=KIND(obs%fg_dep))
      obs%bias_cor= 0.
      obs%an_dep  = REAL(MODULO(direction(data8(ian_dep_u),data8(ian_dep_v))+180.D0,360.D0)-180.,  &
                          KIND=KIND(obs%an_dep))
    CASE ('scatt_vd')     ! Vector difference tricky: the next lines should
                        ! give the required results for bcor FG dep 
      obs%obs_dat = REAL(SQRT(data8(iu)**2 + data8(iv)**2),KIND=KIND(obs%obs_dat))
      obs%fg_dep  = obs%obs_dat- REAL(SQRT((data8(iu)-data8(ifg_dep_u))**2   &
                               + (data8(iv)-data8(ifg_dep_v))**2),KIND=KIND(obs%fg_dep))
      obs%bias_cor= 0.
      obs%an_dep  = obs%obs_dat- REAL(SQRT((data8(iu)-data8(ian_dep_u))**2   &
                               + (data8(iv)-data8(ian_dep_v))**2),KIND=KIND(obs%an_dep))
    END SELECT  

!-------------------------------------------------------------------------------
! 2b: mode-independent part
!-------------------------------------------------------------------------------

  rlat     = REAL(data8(ilat),KIND=KIND(rlat))
  rlon     = REAL(data8(ilon),KIND=KIND(rlon))
  IF(rlat > 90. .OR. rlat < -90. .OR. rlon > 360. .OR. rlon < -360.)THEN
    PRINT*, 'WARNING: rejecting SCATT with unrealistic lat/lon'
    ierr = 1
    RETURN
  ENDIF

  obs_scatt%u   = REAL(data8(iu),KIND=KIND(obs_scatt%u))
  obs_scatt%v   = REAL(data8(iv),KIND=KIND(obs_scatt%v))
  obs_scatt%ff  = REAL(SQRT(data8(iu)**2 + data8(iv)**2),KIND=KIND(obs_scatt%ff))
  obs_scatt%dd  = REAL(direction(data8(iu),data8(iv)),KIND=KIND(obs_scatt%dd))
  obs_scatt%mod_u  = REAL(data8(iu)- data8(ifg_dep_u),KIND=KIND(obs_scatt%mod_u))
  obs_scatt%mod_v  = REAL(data8(iv)- data8(ifg_dep_v),KIND=KIND(obs_scatt%mod_v))
  obs_scatt%mod_ff = REAL(SQRT((data8(iu)- data8(ifg_dep_u))**2 + &
                             (data8(iv)- data8(ifg_dep_v))**2 ),&
                        KIND=KIND(obs_scatt%mod_ff))
  obs_scatt%mod_dd = REAL(direction((data8(iu)- data8(ifg_dep_u)), &
                                  (data8(iv)- data8(ifg_dep_v))), &
                        KIND=KIND(obs_scatt%mod_dd))

!-------------------------------------------------------------------------------
! 2c: analysis flags
!-------------------------------------------------------------------------------

  obs%flag%nodata=0
  obs%flag%used=0
  obs%flag%active=0
  obs%flag%passive=0
  obs%flag%blacklisted=0
  obs%flag%rdbrej=0
  obs%flag%redundant=0
  obs%flag%fgrej=0
  obs%flag%varqc=0
  obs%flag%varqc_num=0

! used/active :
  obs%flag%active = data_flag(iactive)
  IF (data_flag(irejected) == 1 .AND. data_flag(iactive) == 1) obs%flag%active = 0
  IF (data_flag(irejected) == 0 .AND. data_flag(iactive) == 1) obs%flag%used = 1


! VarQC-Flag
  IF ( data_flag(ivarqc) > 0 ) THEN
    obs%flag%varqc     = 1
    obs%flag%varqc_num = data_flag(ivarqc)
  ENDIF
! redundancy
  obs%flag%redundant =   data_flag(iredundant)          &
                       + data_flag(idat_redundant)      &
                       + data_flag(ilev_redundant)      &
                       + data_flag(iduplicate)
! FG-rejection
  obs%flag%fgrej     =   data_flag(ivertco)

  IF (  (data_flag(irejected) == 1) .AND.  &
      ( data_flag(ifg) == 2 .OR. data_flag(ifg) == 3) ) THEN
    obs%flag%fgrej   =  1 
  ENDIF
! RDB-rejection
  obs%flag%rdbrej      = data_flag(irdb_rejected)
! blacklisted
  obs%flag%blacklisted = data_flag(iblacklisted)
! blacklisted
  obs%flag%passive     = data_flag(ipassive)

! All observations are over sea
  surf_typ=3

! Only one level available (surface)
  obs%level = 1

  RETURN

END SUBROUTINE odb_datin_scatt 
!-------------------------------------------------------------------------------

SUBROUTINE odb_datin_hsris( unit_in, hsris_chan, begintime, endtime,   & ! input
                           hsris_chan_num,               &
                           rlat, rlon, surf_typ, obs, obs_hsris,      & ! output
                           ierr, lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads AIRS/IASI information for one view from binary file extracted from the ODB. 
! Author : Jonathan Smith 
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20030402  Jonathan Smith (based on odb_datin_amv by Niels Bormann)
!            20030609  Jonathan Smith use "redundant datum" flag in EVENT1 
!                                     rather than active flag as "clear" 
!                                              (will work even if not used)
!                                     remove bias correction from departures
!                                                 (to match rest of Satmon) 
!            20030613  Jonathan Smith set "clear" flag as NOT of "redundant datum"
!                                                                    (from Event1)
!                                     remove bias from an_dep & fg_dep 
!                                                      (to match rest of satmon)
!            20030818  Jonathan Smith removed two print statements
!            200702    Gerald vd Grijn made more general to make it work for IASI
!                                                       as well.
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)  :: &
    unit_in          ,&! Input file unit
    hsris_chan(:)    ,&! ordered array of channel numbers (out of the total 2,378 for AIRS instrument) 
    begintime        ,&! End time (yyyymmddhh) of monitoring interval (inclusive)
    endtime          ,&! End time (yyyymmddhh) of monitoring interval (inclusive)
    hsris_chan_num     ! maximum number of AIRS channels sent in BUFR  
  
  REAL, INTENT(OUT)    :: &
    rlat, rlon         ! location of data

  INTEGER, INTENT(OUT) :: &
    surf_typ           ! surface type (2=land,3=sea) Sea ice not implemented

  TYPE(obs_data),  INTENT(OUT) ::  & 
    obs(:)             ! Data for all channels

  TYPE(info_hsris), INTENT(OUT) ::  & 
    obs_hsris(:)       ! Additional AIRS/IASI specific data for this fov

  INTEGER, INTENT(OUT) :: &
    ierr               ! error flag 0/1=ok/error

  LOGICAL, INTENT(OUT) ::  &
    lend               ! .false.=end of file

! Local Parameters:
!-----------------

  INTEGER, PARAMETER    ::        &     ! Index pointers to items retrieved from ODB (compare with parameters in get_airs_odb.F90)
    itime          = 1              ,&      
    ilat           = 2              ,&
    ilon           = 3              ,&
    iland_sea      = 4              ,&
    ichannels      = 5              ,&
    isolar_zen     = 6              ,&    
    iscan_ang      = 7              ,&    
    ichan_id       = 8 -  iscan_ang ,&  ! start of per channel data - back to 1 as it was written separately
    iradiance      = 9 - iscan_ang  ,&  
    ifg_depar      = 10 - iscan_ang ,&    
    ian_depar      = 11 - iscan_ang ,&    
    icloud_trip    = 12 - iscan_ang ,&        
    ictoper        = 13 - iscan_ang ,&        
    ibias          = 14 - iscan_ang ,&    
    iactive        = 1              ,&  ! start of flag positions (per channel)    
    ipassive       = 2              ,&  !    (order defined in "view_flag")    
    irejected      = 3              ,&                                         
    iblacklisted   = 4              ,&    
    irdb_rejected  = 5              ,&    
    idat_redundant = 6              ,&    
    ilev_redundant = 7              ,&    
    iduplicate     = 8              ,&    
    iredundant     = 9              ,&     
    ivarqc         = 10             ,&         
    ifg            = 11             ,& !end of index pointers 
    odb_sea        = 0              ,& ! value of sea in ODB 
    odb_land       = 1              ,& !   "   "  land "  "  
    sat_sea        = 3              ,& ! value of sea for sat_mon 
    sat_land       = 2                 !   "   "  land "     "    
  REAL (KIND=8), PARAMETER :: &
    hundred        =100.            ,& !to multiply date to give an offset from time 
    tenthousand    =10000.             !to  divide  time  "   "   "    "     "  date 
! Local variables:
!-----------------
  REAL (KIND=8)     :: in_time                     ! time & date combined 
  REAL (KIND=8)     :: date                        ! date as a number to be read in from file

  REAL              :: data_header( 1:iscan_ang )  ! "Header" array of data for one fov
  REAL              :: ch_data( ichan_id:ibias )   ! data per channel (per fov)

  INTEGER           :: ch_data_flag( iactive:ifg ) ! array for ODB flag info 
  INTEGER           :: ioerr, num_chan, channel, skip, slot, chan_id, surface 

  LOGICAL           :: found                       !for locating slot in the 324 possible

!-------------------------------------------------------------------------------
! 1. (within odb_datin_hsris) 
!----------------------------
!      Begin subroutine. Read one header from binary file & exit if wrong time
  ierr = 0
  lend = .FALSE.
  READ(unit_in, IOSTAT=ioerr) date, data_header
  IF (ioerr /= 0) THEN
      print *, ioerr, '=err from read @ ', date, data_header
      lend=.true.
      ierr=1
      RETURN
  END IF   
  !get number of channels
  num_chan = data_header(ichannels)
  ! combine time & date
  in_time = ( date*hundred ) + ( DBLE(data_header(itime)) / tenthousand )
  ! check time & date 
  IF (begintime >= in_time .OR. endtime < in_time) THEN
    ierr=1
    skip_all : do skip = 1, num_chan                    ! read to start of next field of view 
      read( unit_in, IOSTAT=ioerr) ch_data, ch_data_flag        !   do not store the data 
    end do skip_all
! READ(unit_in, IOSTAT=ioerr) date, data_header
! print *, ioerr, '=err from read @ ', date, data_header
! stop
    RETURN
  END IF

  FORALL (slot=1:hsris_chan_num) 
    obs(slot)%flag%nodata = 1  ! set all channels as missing - overwritten if channel found 
  END FORALL 
! 2. (within odb_datin_hsris) 
!----------------------------
!      Read rest of data for this view, obs & flags and assign to correct channel slot 
  channels : do channel = 1, num_chan                   !read data & flags for each channel together
    read( unit_in, IOSTAT=ioerr) ch_data, ch_data_flag
    IF (ioerr /= 0) THEN
      PRINT*, 'WARNING: end of I/O on AIRS/IASI data file'
      lend=.true.
      ierr=1
      RETURN
    END IF 
    chan_id = NINT(ch_data( ichan_id )) 
    slot = 0  
    found = .false. 
    
    findslot : DO WHILE ( (slot < hsris_chan_num) .AND. (.not. found) )
      slot = slot + 1 
      IF (hsris_chan(slot) == chan_id) found = .true.
    END DO findslot
    in_array : IF (slot <= hsris_chan_num) THEN                    ! allow arrays to be less than hsris_chan_num - only assign if slot within array 
      obs(slot)%obs_dat  = ch_data( iradiance )                    ! real data  - for obs
      obs(slot)%fg_dep   = ch_data( ifg_depar ) + ch_data( ibias ) ! remove bias to match rest of Satmon  
      obs(slot)%an_dep   = ch_data( ian_depar ) + ch_data( ibias )                                        
      obs(slot)%bias_cor = ch_data( ibias     )
      obs_hsris(slot)%trip_level = ch_data( icloud_trip )          ! & for obs_hsris
      obs_hsris(slot)%ctoper = ch_data(ictoper) 
      obs_hsris(slot)%solar_zenith = data_header( isolar_zen ) 
      obs_hsris(slot)%scan_pos = data_header( iscan_ang ) 
      obs(slot)%level    = chan_id                                 ! integer (already extracted)
      !flag data
      obs(slot)%flag%nodata = 0                     !this channel was found
      ! "clear" flag from NOT redundant datum in Event1 (set in ~ifs/pp_obs/hretr.F90)
      IF (ch_data_flag(idat_redundant) == 0) THEN 
        obs(slot)%flag%active = 1            
      ELSE 
        obs(slot)%flag%active = 0 
      END IF  
          
      ! used flag from active & NOT rejected 
    IF ( ch_data_flag(irejected) == 0 .AND. ch_data_flag(iactive) == 1 .AND. &
&        ch_data_flag(ipassive) == 0) THEN
        obs(slot)%flag%used = 1
      ELSE
         obs(slot)%flag%used=0
      END IF

   ! obs that passed fg check
      IF (  (ch_data_flag(irejected) == 1) .AND.  &
          ( ch_data_flag(ifg) == 2 .OR. ch_data_flag(ifg) == 3) ) THEN
        sat_qc(slot)%l_qc(6) = .false.
      ELSE
        sat_qc(slot)%l_qc(6) = .true.
        sat_qc(slot)%nflag_qc(6)=sat_qc(slot)%nflag_qc(6)+1
      END IF

      ! VarBC passive data
    IF ( ch_data_flag(irejected) == 0 .AND. ch_data_flag(iactive) == 0 .AND. &
&        ch_data_flag(ipassive) == 1) THEN
        sat_qc(slot)%l_qc(7) = .true.
        sat_qc(slot)%nflag_qc(7)=sat_qc(slot)%nflag_qc(7)+1
      ELSE
        sat_qc(slot)%l_qc(7) = .false.
      END IF

      ! VarQC-Flag
      IF ( ch_data_flag(ivarqc) > 0 ) THEN
        obs(slot)%flag%varqc     = 1
        obs(slot)%flag%varqc_num = ch_data_flag(ivarqc)
      ELSE 
        obs(slot)%flag%varqc=0
        obs(slot)%flag%varqc_num=0
      END IF
      ! redundancy
      obs(slot)%flag%redundant =  ch_data_flag(iredundant)      &
                                + ch_data_flag(idat_redundant)  &
                                + ch_data_flag(ilev_redundant)  &
                                + ch_data_flag(iduplicate)
      ! FG-rejection
      IF (  (ch_data_flag(irejected) == 1) .AND.  &
          ( ch_data_flag(ifg) == 2 .OR. ch_data_flag(ifg) == 3) ) THEN
        obs(slot)%flag%fgrej   =  1
      ELSE    
        obs(slot)%flag%fgrej   =  0
      END IF
      ! RDB-rejection
      obs(slot)%flag%rdbrej      = ch_data_flag(irdb_rejected)
      ! blacklisted
      obs(slot)%flag%blacklisted = ch_data_flag(iblacklisted)
      ! blacklisted
      obs(slot)%flag%passive     = ch_data_flag(ipassive)
    END IF in_array
  END DO channels

! 3. (within odb_datin_hsris) 
!----------------------------
!      Now assign the fov data  
!lat. & long. 
  rlat  = data_header(ilat)
  rlon  = data_header(ilon)
  IF(rlat > 90. .OR. rlat < -90. .OR. rlon > 360. .OR. rlon < -360.)THEN
    PRINT*, 'WARNING: rejecting AIRS/IASI with unrealistic lat/lon'
    ierr = 1
    RETURN
  END IF
  !surface 
  surface  = NINT( data_header( iland_sea ) )
  IF (surface == odb_sea) THEN 
    surf_typ = sat_sea 
  ELSE  
    IF (surface == odb_land) THEN 
      surf_typ = sat_land 
    ELSE 
      surf_typ = iundef
    END IF
  END IF        

  RETURN

END SUBROUTINE odb_datin_hsris
!-------------------------------------------------------------------------------


SUBROUTINE odb_datin_tcwv( unit_in, begintime, endtime,              & ! input
                           rlat, rlon, surf_typ, obs, obs_tcwv,      & ! output
                           ierr, lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads TCWV information for one view from binary file extracted from the ODB. 
! Author : Gerald van der Grijn
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   200503    Gerald van der Grijn (based on odb_datin_airs by Jonathan Smith)
!            200804    Mohamed DAHOUI (remove VarBc passive data from "used" data)
!
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)  :: &
    unit_in         ,& ! Input file unit
    begintime       ,& ! End time (yyyymmddhh) of monitoring interval (inclusive)
    endtime            ! End time (yyyymmddhh) of monitoring interval (inclusive)
  
  REAL, INTENT(OUT)    :: &
    rlat, rlon         ! location of data

  INTEGER, INTENT(OUT) :: &
    surf_typ           ! surface type (2=land,3=sea) Sea ice not implemented

  TYPE(obs_data),  INTENT(OUT) ::  & 
    obs(:)             ! Data for all channels

  TYPE(info_tcwv), INTENT(OUT) ::  & 
    obs_tcwv(:)  ! Additional TCWV specific data

  INTEGER, INTENT(OUT) :: &
    ierr               ! error flag 0/1=ok/error

  LOGICAL, INTENT(OUT) ::  &
    lend               ! .false.=end of file

! Local Parameters:
!-----------------

  INTEGER, PARAMETER    ::        &     
    itime          = 1              ,&
    isatid         = 2              ,& 
    ilat           = 3              ,&
    ilon           = 4              ,&
    isurface       = 5              ,&
    iobsval        = 6 - isurface   ,&
    ifgdep         = 7 - isurface   ,&
    iandep         = 8 - isurface   ,&
    ibcor          = 9 - isurface   ,&
    iactive        = 10 - isurface  ,&
    ipassive       = 11 - isurface  ,&
    irejected      = 12 - isurface  ,&
    iblacklisted   = 13 - isurface  ,&
    irdb_rejected  = 14 - isurface  ,&
    idat_redundant = 15 - isurface  ,&
    ilev_redundant = 16 - isurface  ,&
    iduplicate     = 17 - isurface  ,&
    iredundant     = 18 - isurface  ,&
    ivarqc         = 19 - isurface  ,&
    ifg            = 20 - isurface  ,&
    odb_sea        = 5              ,& ! value of sea in ODB
    odb_land       = 2              ,& !   "   "  land "  "
    odb_ice        = 4              ,& !   "   "  ice  "  " 
    sat_sea        = 3              ,& ! value of sea for sat_mon
    sat_land       = 2              ,& !   "   "  land "     "
    sat_ice        = 4              ,& !   "   "  ice  "     "
    max_tcwv_ch    = 1                 ! Maximum number of channels expected in data file
     
  REAL (KIND=8), PARAMETER :: &
    hundred        =100.            ,& !to multiply date to give an offset from time 
    tenthousand    =10000.             !to  divide  time  "   "   "    "     "  date 

! Local variables:
!-----------------
  REAL (KIND=8)     :: in_time                       ! time & date combined 
  REAL (KIND=8)     :: date                          ! date as a number to be read in from file

  REAL              :: data_header( 1:isurface )     ! "Header" array of data for one fov
  REAL              :: ch_data( iobsval:ifg )   ! data per channel (per fov)

  INTEGER           :: ioerr, num_chan, channel, skip, chanid, varno, surface, onedvar

!-------------------------------------------------------------------------------
! Begin Subroutine odb_datin_tcwv
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1: Read one record from binary file
!-------------------------------------------------------------------------------
  ierr = 0
  lend = .FALSE.
  READ(unit_in, IOSTAT=ioerr) date, data_header
  IF (ioerr /= 0) THEN
      PRINT *, ioerr, '=err from read @ ', date, data_header
      lend=.true.
      ierr=1
      RETURN
  END IF

! Number of TCWV channels is 'hard coded' as 1
!---------------------------------------------
  num_chan = max_tcwv_ch
  

! Check time. When time is outside the requited time window set the cursor at
! the start of the next FOV before exiting this subroutine.
!----------------------------------------------------------------------------
  in_time = (date*100.)+(DBLE(data_header(itime))/10000)
  IF (begintime >= in_time .OR. endtime < in_time) THEN
    ierr=1
    
    ! Read until start of next FOV
    !-----------------------------
    skip_all : DO skip = 1, num_chan
      read( unit_in, IOSTAT=ioerr) ch_data
    END DO skip_all
    RETURN
  END IF

!-------------------------------------------------------------------------------
! Section 2: Within odb_datin_tcwv
!-------------------------------------------------------------------------------

! Read rest of data for this view
!--------------------------------
  channels : DO channel = 1, num_chan
    READ( unit_in, IOSTAT=ioerr) ch_data
    IF (ioerr /= 0) THEN
      PRINT*, 'WARNING: end of I/O on TCWV data file'
      lend=.true.
      ierr=1
      RETURN
    END IF 
    
    chanid=channel
        
    ! Do simple channel check
    !---------------------------------------------------------------
    good_id : IF ((chanid > max_tcwv_ch) .OR. (chanid < 1)) THEN 
      PRINT*, 'WARNING: rejecting TCWV with unrealistic channel number ',chanid,' ch_data: ',ch_data
      ierr=1
    ELSE
      onedvar = 2
      
      !
      ! Store standard obs and departures info
      !---------------------------------------
      obs(chanid)%obs_dat  = ch_data( iobsval )
      obs(chanid)%fg_dep   = ch_data( ifgdep ) + ch_data( ibcor )  ! remove bias to match rest of Satmon
      obs(chanid)%an_dep   = ch_data( iandep ) + ch_data( ibcor )                                        
      obs(chanid)%bias_cor = ch_data( ibcor )

      ! Store TCWV specific info
      !-------------------------
      obs_tcwv(chanid)%ifail_1dvar = 2           ! not used anymore
      obs_tcwv(chanid)%iiter = 2                 ! not used anymore
      obs(chanid)%level    = chanid
      obs(chanid)%flag%nodata = 0                     !this channel was found 
      IF ( NINT(ch_data(iactive)) == 1 ) THEN 
        obs(chanid)%flag%active = 1            
      ELSE 
        obs(chanid)%flag%active = 0 
      END IF
    ! used flag from active, NOT rejected & NOT passive (remove VarBC passive data)
      IF ( NINT(ch_data(irejected)) == 0 .AND. NINT(ch_data(iactive)) == 1     &
&          .AND. NINT(ch_data(ipassive)) == 0 ) THEN 
        obs(chanid)%flag%used = 1
      ELSE
        obs(chanid)%flag%used=0
      END IF
    ! VarQC-Flag
      IF ( NINT(ch_data(ivarqc)) > 0 ) THEN
        obs(chanid)%flag%varqc     = 1
        obs(chanid)%flag%varqc_num = NINT(ch_data(ivarqc))
      ELSE
        obs(chanid)%flag%varqc=0
        obs(chanid)%flag%varqc_num=0
      END IF
    ! redundancy
      obs(chanid)%flag%redundant =  NINT(ch_data(iredundant))      &
                                  + NINT(ch_data(idat_redundant))  &
                                  + NINT(ch_data(ilev_redundant))  &
                                  + NINT(ch_data(iduplicate))
    ! FG-rejection
      IF (  (NINT(ch_data(irejected)) == 1) .AND.  &
         ( NINT(ch_data(ifg)) == 2 .OR. NINT(ch_data(ifg)) == 3) ) THEN
        obs(chanid)%flag%fgrej   =  1
      ELSE    
        obs(chanid)%flag%fgrej   =  0
      END IF
    ! RDB-rejection
      obs(chanid)%flag%rdbrej      = NINT(ch_data(irdb_rejected))
    ! blacklisted
      obs(chanid)%flag%blacklisted = NINT(ch_data(iblacklisted))
    ! passsive
      obs(chanid)%flag%passive     = NINT(ch_data(ipassive))

    END IF good_id
  END DO channels
  
!-------------------------------------------------------------------------------
! Section 3. (within odb_datin_tcwv)
!-------------------------------------------------------------------------------

! Now assign the fov data
!-----------------------------

! Lat/lon
!--------
  rlat  = data_header(ilat)
  rlon  = data_header(ilon)
  IF(rlat > 90. .OR. rlat < -90. .OR. rlon > 360. .OR. rlon < -360.)THEN
    PRINT*, 'WARNING: rejecting FOV with unrealistic lat/lon'
    ierr = 1
    RETURN
  END IF

! Surface 
!--------
  surface  = NINT( data_header( isurface ) )
  IF (surface == odb_sea) THEN
    surf_typ = sat_sea
  ELSE
    IF (surface == odb_land) THEN
      surf_typ = sat_land
    ELSE IF (surface == odb_ice) THEN
      surf_typ = sat_ice
    ELSE
      surf_typ = iundef
    END IF
  END IF
  
  RETURN

END SUBROUTINE odb_datin_tcwv
!-------------------------------------------------------------------------------

SUBROUTINE odb_datin_slmoist( unit_in, begintime, endtime,              & ! input
                           rlat, rlon, surf_typ, obs, obs_slmoist,      & ! output
                           ierr, lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads Soil MOisture information for one view from binary file extracted from the ODB. 
! Author : Gerald van der Grijn
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   200503    Gerald van der Grijn (based on odb_datin_airs by Jonathan Smith)
!
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)  :: &
    unit_in         ,& ! Input file unit
    begintime       ,& ! End time (yyyymmddhh) of monitoring interval (inclusive)
    endtime            ! End time (yyyymmddhh) of monitoring interval (inclusive)
  
  REAL, INTENT(OUT)    :: &
    rlat, rlon         ! location of data

  INTEGER, INTENT(OUT) :: &
    surf_typ           ! surface type (2=land,3=sea) Sea ice not implemented

  TYPE(obs_data),  INTENT(OUT) ::  & 
    obs(:)             ! Data for all channels

  TYPE(info_slmoist), INTENT(OUT) ::  & 
    obs_slmoist(:)       ! Additional specific data for this fov


  INTEGER, INTENT(OUT) :: &
    ierr               ! error flag 0/1=ok/error

  LOGICAL, INTENT(OUT) ::  &
    lend               ! .false.=end of file

! Local Parameters:
!-----------------

  INTEGER, PARAMETER    ::        &     
    itime          = 1              ,&
    isatid         = 2              ,& 
    icellno        = 3              ,&
    ilat           = 4              ,&
    ilon           = 5              ,&
    iobsval        = 6 - ilon   ,&
    ifgdep         = 7 - ilon   ,&
    iandep         = 8 - ilon   ,&
    iactive        = 9 - ilon  ,&
    ipassive       = 10 - ilon  ,&
    irejected      = 11 - ilon  ,&
    iblacklisted   = 12 - ilon  ,&
    irdb_rejected  = 13 - ilon  ,&
    idat_redundant = 14 - ilon  ,&
    ilev_redundant = 15 - ilon  ,&
    iduplicate     = 16 - ilon  ,&
    iredundant     = 17 - ilon  ,&
    ivarqc         = 18 - ilon  ,&
    ifg            = 19 - ilon  ,&
    odb_sea        = 5              ,& ! value of sea in ODB
    odb_land       = 2              ,& !   "   "  land "  "
    odb_ice        = 4              ,& !   "   "  ice  "  " 
    sat_sea        = 3              ,& ! value of sea for sat_mon
    sat_land       = 2              ,& !   "   "  land "     "
    sat_ice        = 4              ,& !   "   "  ice  "     "
    max_slmoist_ch    = 1                 ! Maximum number of channels expected in data file
     
  REAL (KIND=8), PARAMETER :: &
    hundred        =100.            ,& !to multiply date to give an offset from time 
    tenthousand    =10000.             !to  divide  time  "   "   "    "     "  date 

! Local variables:
!-----------------
  REAL (KIND=8)     :: in_time                       ! time & date combined 
  REAL (KIND=8)     :: date                          ! date as a number to be read in from file

  REAL              :: data_header( 1:ilon )     ! "Header" array of data for one fov
  REAL              :: ch_data( iobsval:ifg )   ! data per channel (per fov)

  INTEGER           :: ioerr, num_chan, channel, skip, chanid, varno, surface, onedvar

!-------------------------------------------------------------------------------
! Begin Subroutine odb_datin_slmoist
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1: Read one record from binary file
!-------------------------------------------------------------------------------
  ierr = 0
  lend = .FALSE.
  READ(unit_in, IOSTAT=ioerr) date, data_header
  IF (ioerr /= 0) THEN
      PRINT *, ioerr, '=err from read @ ', date, data_header
      lend=.true.
      ierr=1
      RETURN
  END IF

! Number of Soil Moisture channels is 'hard coded' as 1
!---------------------------------------------
  num_chan = max_slmoist_ch
  

! Check time. When time is outside the requited time window set the cursor at
! the start of the next FOV before exiting this subroutine.
!----------------------------------------------------------------------------
  in_time = (date*100.)+(DBLE(data_header(itime))/10000)
  IF (begintime >= in_time .OR. endtime < in_time) THEN
    ierr=1
    
    ! Read until start of next FOV
    !-----------------------------
    skip_all : DO skip = 1, num_chan
      read( unit_in, IOSTAT=ioerr) ch_data
    END DO skip_all
    RETURN
  END IF

!-------------------------------------------------------------------------------
! Section 2: Within odb_datin_slmoist
!-------------------------------------------------------------------------------

! Read rest of data for this view
!--------------------------------
  channels : DO channel = 1, num_chan
    READ( unit_in, IOSTAT=ioerr) ch_data
    IF (ioerr /= 0) THEN
      PRINT*, 'WARNING: end of I/O on Soil Moisture data file'
      lend=.true.
      ierr=1
      RETURN
    END IF 
    
    chanid=channel
        
    ! Do simple channel check
    !---------------------------------------------------------------
    good_id : IF ((chanid > max_slmoist_ch) .OR. (chanid < 1)) THEN 
      PRINT*, 'WARNING: rejecting Soil Moisture with unrealistic channel number ',chanid,' ch_data: ',ch_data
      ierr=1
    ELSE
      !
      ! Store standard obs and departures info
      !---------------------------------------
      obs(chanid)%obs_dat  = ch_data( iobsval )
      obs(chanid)%fg_dep   = ch_data( ifgdep )  
      obs(chanid)%an_dep   = ch_data( iandep )                                         
      obs(chanid)%bias_cor = 0.
      obs_slmoist(chanid)%cellno = data_header (icellno)
      obs(chanid)%level    = chanid
      obs(chanid)%flag%nodata = 0                     !this channel was found 
      IF ( NINT(ch_data(iactive)) == 1 ) THEN 
        obs(chanid)%flag%active = 1            
      ELSE 
        obs(chanid)%flag%active = 0 
      END IF
    ! used flag from active, NOT rejected & NOT passive 
      IF ( NINT(ch_data(irejected)) == 0 .AND. NINT(ch_data(iactive)) == 1     &
&          .AND. NINT(ch_data(ipassive)) == 0 ) THEN 
        obs(chanid)%flag%used = 1
      ELSE
        obs(chanid)%flag%used=0
      END IF
    ! VarQC-Flag
      IF ( NINT(ch_data(ivarqc)) > 0 ) THEN
        obs(chanid)%flag%varqc     = 1
        obs(chanid)%flag%varqc_num = NINT(ch_data(ivarqc))
      ELSE
        obs(chanid)%flag%varqc=0
        obs(chanid)%flag%varqc_num=0
      END IF
    ! redundancy
      obs(chanid)%flag%redundant =  NINT(ch_data(iredundant))      &
                                  + NINT(ch_data(idat_redundant))  &
                                  + NINT(ch_data(ilev_redundant))  &
                                  + NINT(ch_data(iduplicate))
    ! FG-rejection
      IF (  (NINT(ch_data(irejected)) == 1) .AND.  &
         ( NINT(ch_data(ifg)) == 2 .OR. NINT(ch_data(ifg)) == 3) ) THEN
        obs(chanid)%flag%fgrej   =  1
      ELSE    
        obs(chanid)%flag%fgrej   =  0
      END IF
    ! RDB-rejection
      obs(chanid)%flag%rdbrej      = NINT(ch_data(irdb_rejected))
    ! blacklisted
      obs(chanid)%flag%blacklisted = NINT(ch_data(iblacklisted))
    ! passsive
      obs(chanid)%flag%passive     = NINT(ch_data(ipassive))

    END IF good_id
  END DO channels
  
!-------------------------------------------------------------------------------
! Section 3. (within odb_datin_slmoist)
!-------------------------------------------------------------------------------

! Now assign the fov data
!-----------------------------

! Lat/lon
!--------
  rlat  = data_header(ilat)
  rlon  = data_header(ilon)
  IF(rlat > 90. .OR. rlat < -90. .OR. rlon > 360. .OR. rlon < -360.)THEN
    PRINT*, 'WARNING: rejecting FOV with unrealistic lat/lon'
    ierr = 1
    RETURN
  END IF

! Surface 
!--------
  surface  = 2
  IF (surface == odb_sea) THEN
    surf_typ = sat_sea
  ELSE
    IF (surface == odb_land) THEN
      surf_typ = sat_land
    ELSE IF (surface == odb_ice) THEN
      surf_typ = sat_ice
    ELSE
      surf_typ = iundef
    END IF
  END IF
  
  RETURN

END SUBROUTINE odb_datin_slmoist


SUBROUTINE odb_datin_dmsprainy( unit_in, sensor, begintime, endtime,              & ! input
                           rlat, rlon, surf_typ, obs, obs_dmsprainy,      & ! output
                           ierr, lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads rain affected radiance (from DMSP) information for one view from
!   binary file extracted from the ODB. 
! Author : Gerald van der Grijn
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   200503    Gerald van der Grijn (based on odb_datin_airs by Jonathan Smith)
!            200804    Mohamed DAHOUI (remove VarBc passive data from "used" data)
!
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)  :: &
    unit_in         ,& ! Input file unit
    sensor          ,& ! sensor
    begintime       ,& ! End time (yyyymmddhh) of monitoring interval (inclusive)
    endtime            ! End time (yyyymmddhh) of monitoring interval (inclusive)
  
  REAL, INTENT(OUT)    :: &
    rlat, rlon         ! location of data

  INTEGER, INTENT(OUT) :: &
    surf_typ           ! surface type (2=land,3=sea) Sea ice not implemented

  TYPE(obs_data),  INTENT(OUT) ::  & 
    obs(:)             ! Data for all channels

  TYPE(info_tcwv), INTENT(OUT) ::  & 
    obs_dmsprainy(:)  ! Additional dmsprainy specific data

  INTEGER, INTENT(OUT) :: &
    ierr               ! error flag 0/1=ok/error

  LOGICAL, INTENT(OUT) ::  &
    lend               ! .false.=end of file

! Local Parameters:
!-----------------

  INTEGER, PARAMETER    ::        &     
    itime          = 1              ,&
    isatid         = 2              ,&
    ilat           = 3              ,&
    ilon           = 4              ,&
    isurface       = 5              ,&
    ichanid        = 6 - isurface   ,&
    iobsval        = 7 - isurface   ,&
    ifgdep         = 8 - isurface   ,&
    iandep         = 9  - isurface  ,&
    ibcor          = 10 - isurface  ,&
    i1dvar         = 11 - isurface  ,&
    iiterno        = 12 - isurface  ,&
    iactive        = 13 - isurface  ,&
    ipassive       = 14 - isurface  ,&
    irejected      = 15 - isurface  ,&
    iblacklisted   = 16 - isurface  ,&
    irdb_rejected  = 17 - isurface  ,&
    idat_redundant = 18 - isurface  ,&
    ilev_redundant = 19 - isurface  ,&
    iduplicate     = 20 - isurface  ,&
    iredundant     = 21 - isurface  ,&
    ivarqc         = 22 - isurface  ,&
    ifg            = 23 - isurface  ,&
    odb_sea        = 5              ,& ! value of sea in ODB
    odb_land       = 2              ,& !   "   "  land "  "
    odb_ice        = 4              ,& !   "   "  ice  "  "
    sat_sea        = 3              ,& ! value of sea for sat_mon
    sat_land       = 2              ,& !   "   "  land "     "
    sat_ice        = 4                 !   "   "  ice  "     "
     
  REAL (KIND=8), PARAMETER :: &
    hundred        =100.            ,& !to multiply date to give an offset from time 
    tenthousand    =10000.             !to  divide  time  "   "   "    "     "  date 

! Local variables:
!-----------------
  REAL (KIND=8)     :: in_time                       ! time & date combined 
  REAL (KIND=8)     :: date                          ! date as a number to be read in from file

  REAL              :: data_header( 1:isurface )     ! "Header" array of data for one fov
  REAL              :: ch_data( ichanid:ifg )        ! data per channel (per fov)

  INTEGER           :: ioerr, num_chan, channel, skip, chanid, varno, surface, onedvar
  INTEGER           :: max_dmsprainy_ch ! maximum number of channels excpected

!-------------------------------------------------------------------------------
! Begin Subroutine odb_datin_dmsprainy
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1: Read one record from binary file
!-------------------------------------------------------------------------------
  ierr = 0
  lend = .FALSE.
  READ(unit_in, IOSTAT=ioerr) date, data_header
  IF (ioerr /= 0) THEN
      PRINT *, ioerr, '=err from read @ ', date, data_header
      lend=.true.
      ierr=1
      RETURN
  END IF

  max_dmsprainy_ch = 7               ! initialisation of max_dmsprainy_ch
  if ( sensor == 10 ) max_dmsprainy_ch = 24
  if ( sensor == 17 ) max_dmsprainy_ch = 12
  if ( sensor == 9 ) max_dmsprainy_ch = 9
  if ( sensor == 6 ) max_dmsprainy_ch = 7

   num_chan = max_dmsprainy_ch

! Check time. When time is outside the requited time window set the cursor at
! the start of the next FOV before exiting this subroutine.
!----------------------------------------------------------------------------
  in_time = (date*100.)+(DBLE(data_header(itime))/10000)
  IF (begintime >= in_time .OR. endtime < in_time) THEN
    ierr=1
    
    ! Read until start of next FOV
    !-----------------------------
    skip_all : DO skip = 1, num_chan
      read( unit_in, IOSTAT=ioerr) ch_data
    END DO skip_all
    RETURN
  END IF

!-------------------------------------------------------------------------------
! Section 2: Within odb_datin_dmsprainy
!-------------------------------------------------------------------------------

! Read rest of data for this view
!--------------------------------
  channels : DO channel = 1, num_chan
    READ( unit_in, IOSTAT=ioerr) ch_data
    IF (ioerr /= 0) THEN
      PRINT*, 'WARNING: end of I/O on dmsprainy data file'
      lend=.true.
      ierr=1
      RETURN
    END IF 
    
    chanid = NINT(ch_data( ichanid )) 
        
    ! Do simple channel check
    !---------------------------------------------------------------
    good_id : IF ((chanid > max_dmsprainy_ch) .OR. (chanid < 1)) THEN 
      PRINT*, 'WARNING: rejecting dmsprainy with unrealistic channel number ',chanid,' ch_data: ',ch_data
      ierr=1
    ELSE
      onedvar = NINT(ch_data( i1dvar ))
       
      !
      ! Store standard obs and departures info
      !---------------------------------------
      obs(chanid)%obs_dat  = ch_data( iobsval )
      obs(chanid)%fg_dep   = ch_data( ifgdep ) + ch_data( ibcor )  ! remove bias to match rest of Satmon
      obs(chanid)%an_dep   = ch_data( iandep ) + ch_data( ibcor )
      obs(chanid)%bias_cor = ch_data( ibcor )
      obs(chanid)%level = chanid
      
      ! Store dmsprainy specific info
      !-------------------------
      obs_dmsprainy(chanid)%ifail_1dvar = NINT(ch_data( i1dvar ))
      obs_dmsprainy(chanid)%iiter = NINT(ch_data( iiterno ))
      
      ! Store flag info
      !-------------------------
      obs(chanid)%flag%nodata = 0
      IF (ch_data(iactive) == 1 ) THEN 
        obs(chanid)%flag%active = 1            
      ELSE 
        obs(chanid)%flag%active = 0 
      END IF
    ! used flag from active, NOT rejected & NOT passive (remove VarBc passive data)
      IF ( ch_data(irejected) == 0 .AND. ch_data(iactive) == 1       &
&           .AND. ch_data(ipassive) == 0 ) THEN 
        obs(chanid)%flag%used = 1
      ELSE
        obs(chanid)%flag%used=0
      END IF
    ! VarQC-Flag
      IF ( ch_data(ivarqc) > 0 ) THEN
        obs(chanid)%flag%varqc     = 1
        obs(chanid)%flag%varqc_num = ch_data(ivarqc)
      ELSE
        obs(chanid)%flag%varqc=0
        obs(chanid)%flag%varqc_num=0
      END IF
    ! redundancy
      obs(chanid)%flag%redundant =  ch_data(iredundant)      &
                                  + ch_data(idat_redundant)  &
                                  + ch_data(ilev_redundant)  &
                                  + ch_data(iduplicate)
    ! FG-rejection
      IF (  (ch_data(irejected) == 1) .AND.  &
         ( ch_data(ifg) == 2 .OR. ch_data(ifg) == 3) ) THEN
        obs(chanid)%flag%fgrej   =  1
      ELSE    
        obs(chanid)%flag%fgrej   =  0
      END IF
    ! RDB-rejection
      obs(chanid)%flag%rdbrej      = ch_data(irdb_rejected)
    ! blacklisted
      obs(chanid)%flag%blacklisted = ch_data(iblacklisted)
    ! passsive
      obs(chanid)%flag%passive     = ch_data(ipassive)

    END IF good_id
  END DO channels
  
!-------------------------------------------------------------------------------
! Section 3. (within odb_datin_dmsprainy)
!-------------------------------------------------------------------------------

! Now assign the fov data
!-----------------------------

! Lat/lon
!--------
  rlat  = data_header(ilat)
  rlon  = data_header(ilon)
  IF(rlat > 90. .OR. rlat < -90. .OR. rlon > 360. .OR. rlon < -360.)THEN
    PRINT*, 'WARNING: rejecting FOV with unrealistic lat/lon'
    ierr = 1
    RETURN
  END IF

! Surface 
!--------
  surface  = NINT( data_header( isurface ) )
  IF (surface == odb_sea) THEN
    surf_typ = sat_sea
  ELSE
    IF (surface == odb_land) THEN
      surf_typ = sat_land
    ELSE 
      surf_typ = iundef
    END IF
  END IF
  
  RETURN

END SUBROUTINE odb_datin_dmsprainy
!-------------------------------------------------------------------------------

SUBROUTINE odb_datin_gpsro( unit_in, begintime, endtime,         & ! input
                           rlat, rlon, surf_typ, obs, obs_gpsro, & ! output
                           ierr, lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads GPSRO information for one view from binary file extracted from the ODB. 
! Author : Gerald van der Grijn
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   200604    Gerald van der Grijn
!            200804    Mohamed DAHOUI (remove VarBc passive data from "used" data)
!
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)  :: &
    unit_in         ,& ! Input file unit
    begintime       ,& ! End time (yyyymmddhh) of monitoring interval (inclusive)
    endtime            ! End time (yyyymmddhh) of monitoring interval (inclusive)
  
  REAL, INTENT(OUT)    :: &
    rlat, rlon         ! location of data
  
  INTEGER, INTENT(OUT) :: &
    surf_typ           ! surface type (2=land,3=sea,4=sea-ice)
  
  TYPE(obs_data),  INTENT(OUT) ::  & 
    obs(:)             ! Data for all channels

  TYPE(info_gpsro), INTENT(OUT) ::  & 
    obs_gpsro(:)  ! Additional gpsro specific data

  INTEGER, INTENT(OUT) :: &
    ierr               ! error flag 0/1=ok/error

  LOGICAL, INTENT(OUT) ::  &
    lend               ! .false.=end of file


! Local Parameters:
!-----------------

  INTEGER, PARAMETER    ::        &
    itime          = 1              ,&
    isatid         = 2              ,&
    ilat           = 3              ,&
    ilon           = 4              ,&
    iretrtype      = 5              ,&
    iheight        = 6  - iretrtype ,&
    iobsval        = 7  - iretrtype ,&
    ifgdep         = 8  - iretrtype ,&
    iandep         = 9  - iretrtype ,&
    ibcor          = 10 - iretrtype ,&
    iactive        = 11 - iretrtype ,&
    ipassive       = 12 - iretrtype ,&
    irejected      = 13 - iretrtype ,&
    iblacklisted   = 14 - iretrtype ,&
    irdb_rejected  = 15 - iretrtype ,&
    idat_redundant = 16 - iretrtype ,&
    ilev_redundant = 17 - iretrtype ,&
    iduplicate     = 18 - iretrtype ,&
    iredundant     = 19 - iretrtype ,&
    ivarqc         = 20 - iretrtype ,&
    ifg            = 21 - iretrtype ,&
    isurface       = 1              ,&
    ilev           = 2              ,&
    odb_sea        = 5              ,& ! value of sea in ODB
    odb_land       = 2              ,& !   "   "  land "  "
    odb_ice        = 4              ,& !   "   "  ice  "  " 
    sat_sea        = 3              ,& ! value of sea for sat_mon
    sat_land       = 2              ,& !   "   "  land "     "
    sat_ice        = 4                 !   "   "  ice  "     "
    
  REAL (KIND=8), PARAMETER :: &
    hundred        =100.            ,& !to multiply date to give an offset from time 
    tenthousand    =10000.             !to  divide  time  "   "   "    "     "  date 

! Local variables:
!-----------------
  REAL (KIND=8)     :: in_time                       ! time & date combined 
  REAL (KIND=8)     :: date                          ! date as a number to be read in from file

  REAL              :: data_header( 1:iretrtype )    ! "Header" array of data for one fov
  REAL              :: lev_data( iheight:ifg )       ! data for the different levels (per fov)
  REAL, PARAMETER   :: badvalue=2147483647

  INTEGER           :: data_header_2(isurface:ilev)
  INTEGER           :: ioerr, nlev, level, skip, levid, varno, surface, onedvar

!-------------------------------------------------------------------------------
! Begin Subroutine odb_datin_gpsro
!-------------------------------------------------------------------------------


!-------------------------------------------------------------------------------
! Section 1: Read one record from binary file
!-------------------------------------------------------------------------------
  ierr = 0
  lend = .FALSE.
  READ(unit_in, IOSTAT=ioerr) date, data_header, data_header_2
  IF (ioerr /= 0) THEN
      PRINT *, ioerr, '=err from read @ '
      lend=.true.
      ierr=1
      RETURN
  END IF

  nlev = data_header_2( ilev )

! Check time. When time is outside the requited time window set the cursor at
! the start of the next FOV before exiting this subroutine.
!----------------------------------------------------------------------------
  in_time = (date*100.)+(DBLE(data_header(itime))/10000)
  IF (begintime >= in_time .OR. endtime < in_time) THEN
    ierr=1
    ! Read until start of next FOV
    !-----------------------------
    skip_all : DO skip = 1, nlev
      read( unit_in, IOSTAT=ioerr) lev_data
    END DO skip_all
    RETURN
  END IF

!-------------------------------------------------------------------------------
! Section 2: Within odb_datin_gpsro
!-------------------------------------------------------------------------------
! Read rest of data for this view
!--------------------------------
  channels : DO level = 1, nlev
    READ( unit_in, IOSTAT=ioerr) lev_data
    IF (ioerr /= 0) THEN
      PRINT*, 'WARNING: end of I/O on gpsro data file'
      lend=.true.
      ierr=1
      RETURN
    END IF 
    
    levid = NINT(lev_data( iheight )) 

    ! Do simple level check
    !---------------------------------------------------------------
    good_id : IF (levid <= 0) THEN 
!      PRINT*, 'WARNING: rejecting gpsro with negative height number ',levid,' lev_data: ',lev_data
      ierr=1
    ELSEIF (levid > size(obs)) THEN
!      PRINT*, 'WARNING: rejecting gpsro with heights above ',levid,' lev_data: ',lev_data
    ELSE
       
      !
      ! Store standard obs and departures info
      !---------------------------------------
      obs(levid)%obs_dat  = lev_data( iobsval )
      obs(levid)%fg_dep   = lev_data( ifgdep ) + lev_data( ibcor )  ! remove bias to match rest of Satmon
      obs(levid)%an_dep   = lev_data( iandep ) + lev_data( ibcor )
      obs(levid)%bias_cor = lev_data( ibcor )
      obs(levid)%level = levid
      
      ! Store gpsrorainy specific info
      !-------------------------
      obs_gpsro(levid)%retrtype = data_header( iretrtype )
      
      ! Store flag info
      !-------------------------
      obs(levid)%flag%nodata = 0
      IF (lev_data(iactive) == 1 ) THEN 
        obs(levid)%flag%active = 1            
      ELSE 
        obs(levid)%flag%active = 0 
      END IF
    ! used flag from active, NOT rejected & NOT passive (remove VarBc passive data)
      IF ( lev_data(irejected) == 0 .AND. lev_data(iactive) == 1     &
&           .AND. lev_data(ipassive) == 0 ) THEN 
        obs(levid)%flag%used = 1
      ELSE
        obs(levid)%flag%used=0
      END IF
    ! VarQC-Flag
      IF ( lev_data(ivarqc) > 0 ) THEN
        obs(levid)%flag%varqc     = 1
        obs(levid)%flag%varqc_num = lev_data(ivarqc)
      ELSE
        obs(levid)%flag%varqc=0
        obs(levid)%flag%varqc_num=0
      END IF
    ! redundancy
      obs(levid)%flag%redundant =  lev_data(iredundant)      &
                                 + lev_data(idat_redundant)  &
                                 + lev_data(ilev_redundant)  &
                                 + lev_data(iduplicate)
    ! obs rejected by fg check
      IF (  (lev_data(irejected) == 1) .AND.  &
         ( lev_data(ifg) == 2 .OR. lev_data(ifg) == 3) ) THEN
        obs(levid)%flag%fgrej   =  1
      ELSE    
        obs(levid)%flag%fgrej   =  0
      END IF

    ! obs that passed fg check
      IF (  (lev_data(irejected) == 1) .AND.  &
         ( lev_data(ifg) == 2 .OR. lev_data(ifg) == 3) ) THEN
        sat_qc(levid)%l_qc(6) = .false.
      ELSE    
        sat_qc(levid)%l_qc(6) = .true.
        sat_qc(levid)%nflag_qc(6)=sat_qc(levid)%nflag_qc(6)+1
      END IF

    ! VarBc passive data
      IF ( lev_data(irejected) == 0 .AND. lev_data(iactive) == 0     &
&           .AND. lev_data(ipassive) == 1 ) THEN 
        sat_qc(levid)%l_qc(7) = .true.
        sat_qc(levid)%nflag_qc(7)=sat_qc(levid)%nflag_qc(7)+1
      ELSE
        sat_qc(levid)%l_qc(7) = .false.
      END IF

    ! RDB-rejection
      obs(levid)%flag%rdbrej      = lev_data(irdb_rejected)
    ! blacklisted
      obs(levid)%flag%blacklisted = lev_data(iblacklisted)
    ! passsive
      obs(levid)%flag%passive     = lev_data(ipassive)

    END IF good_id
  END DO channels
  
!-------------------------------------------------------------------------------
! Section 3. (within odb_datin_gpsro)
!-------------------------------------------------------------------------------

! Now assign the fov data
!-----------------------------

! Lat/lon
!--------
  rlat  = data_header(ilat)
  rlon  = data_header(ilon)
  IF(rlat > 90. .OR. rlat < -90. .OR. rlon > 360. .OR. rlon < -360.)THEN
    PRINT*, 'WARNING: rejecting FOV with unrealistic lat/lon'
    ierr = 1
    RETURN
  END IF

! Surface 
!--------
  surface  = data_header_2(isurface)
  IF (surface == odb_sea) THEN
    surf_typ = sat_sea
  ELSE IF (surface == odb_land) THEN
    surf_typ = sat_land
  ELSE IF (surface == odb_ice) THEN
    surf_typ = sat_ice
  ELSE
    surf_typ = iundef
  END IF
  RETURN

END SUBROUTINE odb_datin_gpsro


SUBROUTINE odb_datin_mwimg( unit_in, begintime, endtime,    & ! input
                           rlat, rlon, surf_typ, obs,       & ! output
                           ierr, lend)
!-------------------------------------------------------------------------------
!
! Description:
!   Reads radiances from microwave imagers for one view from
!   binary file extracted from the ODB. 
! Author : Niels Bormann
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   200503    Niels Bormann 
!            200804    Mohamed DAHOUI (remove VarBc passive data from "used" data)
!
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)  :: &
    unit_in         ,& ! Input file unit
    begintime       ,& ! End time (yyyymmddhh) of monitoring interval (inclusive)
    endtime            ! End time (yyyymmddhh) of monitoring interval (inclusive)
  
  REAL, INTENT(OUT)    :: &
    rlat, rlon         ! location of data

  INTEGER, INTENT(OUT) :: &
    surf_typ           ! surface type (2=land,3=sea) Sea ice not implemented

  TYPE(obs_data),  INTENT(OUT) ::  & 
    obs(:)             ! Data for all channels

  INTEGER, INTENT(OUT) :: &
    ierr               ! error flag 0/1=ok/error

  LOGICAL, INTENT(OUT) ::  &
    lend               ! .false.=end of file

! Local Parameters:
!-----------------

  INTEGER, PARAMETER    ::         &     
    itime          = 1            ,&
    ilat           = 2            ,&
    ilon           = 3            ,&
    isurface       = 4            ,&
    inchan         = 5            ,&
    ichanid        = 6 - inchan   ,&
    iobsval        = 7 - inchan   ,&
    ifgdep         = 8 - inchan   ,&
    iandep         = 9  - inchan  ,&
    ibcor          = 10 - inchan  ,&
    iactive        = 11 - inchan  ,&
    ipassive       = 12 - inchan  ,&
    irejected      = 13 - inchan  ,&
    iblacklisted   = 14 - inchan  ,&
    irdb_rejected  = 15 - inchan  ,&
    idat_redundant = 16 - inchan  ,&
    ilev_redundant = 17 - inchan  ,&
    iduplicate     = 18 - inchan  ,&
    iredundant     = 19 - inchan  ,&
    ivarqc         = 20 - inchan  ,&
    ifg            = 21 - inchan  ,&
    icldflag       = 22 - inchan  ,&
    odb_sea        = 0              ,& ! value of sea in ODB
    odb_land       = 1              ,& !   "   "  land "  "
!    odb_ice        = 4              ,& !   "   "  ice  "  "
    sat_sea        = 3              ,& ! value of sea for sat_mon
    sat_land       = 2                 !   "   "  land "     "
!    sat_ice        = 4                 !   "   "  ice  "     "

! Local variables:
!-----------------
  REAL (KIND=8)     :: in_time                       ! time & date combined 
  REAL (KIND=8)     :: date                          ! date as a number to be read in from file

  REAL              :: data_header( 1:inchan )       ! "Header" array of data for one fov
  REAL              :: ch_data( icldflag )        ! data per channel (per fov)

  INTEGER           :: ioerr, num_chan, channel, skip, chanid, varno, surface

  INTEGER           :: ICLDFLG

  INTEGER, ALLOCATABLE :: ICLD_FG(:), ICLD_OBS(:)

  INTEGER           :: iallsky

  LOGICAL           :: LCLD

!-------------------------------------------------------------------------------
! Begin Subroutine odb_datin_mwimg
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1: Read one record from binary file
!-------------------------------------------------------------------------------
  ierr = 0
  lend = .FALSE.

  READ(unit_in, IOSTAT=ioerr) iallsky, date, data_header

  IF (ioerr /= 0) THEN
      PRINT *, ioerr, '=err from read @ ', date, data_header
      lend=.true.
      ierr=1
      RETURN
  END IF

  num_chan = NINT(data_header(inchan))

  ! Fast forward to required time window. 
  !----------------------------------------------------------------------------
  DO

    in_time = (date*100.)+(DBLE(data_header(itime))/10000)
    IF (begintime < in_time .AND. endtime >= in_time) EXIT

    ! Read until start of next FOV
    !-----------------------------
    skip_all : DO skip = 1, num_chan
      if (iallsky == 1) then
        read( unit_in, IOSTAT=ioerr) ch_data(1:icldflag)
      else
        read( unit_in, IOSTAT=ioerr) ch_data(1:ifg)
      endif
    END DO skip_all

    READ(unit_in, IOSTAT=ioerr) iallsky, date, data_header

    IF (ioerr /= 0) THEN
        PRINT *, ioerr, '=err from read '
        lend=.true.
        ierr=1
        RETURN
    END IF

    num_chan = NINT(data_header(inchan))

  ENDDO

  allocate(icld_fg(num_chan))
  allocate(icld_obs(num_chan))

!-------------------------------------------------------------------------------
! Section 2: Read channel data
!-------------------------------------------------------------------------------

! Read rest of data for this view
!--------------------------------
  channels : DO channel = 1, num_chan
    if (iallsky == 1) then
      read( unit_in, IOSTAT=ioerr) ch_data(1:icldflag)
    else
      read( unit_in, IOSTAT=ioerr) ch_data(1:ifg)
    endif

    IF (ioerr /= 0) THEN
      PRINT*, 'WARNING: end of I/O on mwimg data file'
      lend=.true.
      ierr=1
      RETURN
    END IF 
    
    chanid = NINT(ch_data( ichanid )) 

        
    ! Do simple channel check
    !---------------------------------------------------------------
    good_id : IF ((chanid > num_chan) .OR. (chanid < 1)) THEN 
      PRINT*, 'WARNING: rejecting mwimg with unrealistic channel number ',chanid,' ch_data: ',ch_data
      ierr=1
    ELSE
       
      !
      ! Store standard obs and departures info
      !---------------------------------------
      obs(chanid)%obs_dat  = ch_data( iobsval )
      obs(chanid)%fg_dep   = ch_data( ifgdep ) + ch_data( ibcor )  ! remove bias to match rest of Satmon
      obs(chanid)%an_dep   = ch_data( iandep ) + ch_data( ibcor )
      obs(chanid)%bias_cor = ch_data( ibcor )
      obs(chanid)%level    = chanid

      if (iallsky == 1) then
        icldflg=ch_data(icldflag)
!       Obs cloud status
        lcld=btest(icldflg,0)
        icld_obs(chanid)=0
        if (lcld) icld_obs(chanid)=1

!       FG cloud status
        lcld=btest(icldflg,1)
        icld_fg(chanid)=0
        if (lcld) icld_fg(chanid)=1
      endif

      ! Store flag info
      !-------------------------
      obs(chanid)%flag%nodata = 0
      IF (ch_data(iactive) == 1 ) THEN 
        obs(chanid)%flag%active = 1            
      ELSE 
        obs(chanid)%flag%active = 0 
      END IF
    ! used flag from active, NOT rejected & NOT passive (remove VarBc passive data)
      IF ( ch_data(irejected) == 0 .AND. ch_data(iactive) == 1     &
&        .AND. ch_data(ipassive) == 0 ) THEN 
        obs(chanid)%flag%used = 1
      ELSE
        obs(chanid)%flag%used=0
      END IF


    ! VarQC-Flag
      IF ( ch_data(ivarqc) > 0 ) THEN
        obs(chanid)%flag%varqc     = 1
        obs(chanid)%flag%varqc_num = ch_data(ivarqc)
      ELSE
        obs(chanid)%flag%varqc=0
        obs(chanid)%flag%varqc_num=0
      END IF
    ! redundancy
      obs(chanid)%flag%redundant =  ch_data(iredundant)      &
                                  + ch_data(idat_redundant)  &
                                  + ch_data(ilev_redundant)  &
                                 + ch_data(iduplicate)
    ! FG-rejection
      IF (  (ch_data(irejected) == 1) .AND.  &
         ( ch_data(ifg) == 2 .OR. ch_data(ifg) == 3) ) THEN
        obs(chanid)%flag%fgrej   =  1
      ELSE    
        obs(chanid)%flag%fgrej   =  0
      END IF

      IF (iallsky == 1) THEN
    ! Clear data  
        IF ( icld_fg(chanid) == 0 .and. icld_obs(chanid) == 0 ) then
          sat_qc(chanid)%l_qc(1) = .true.
          sat_qc(chanid)%nflag_qc(1)=sat_qc(chanid)%nflag_qc(1)+1
        ENDIF

    ! Cloud status for used data 
        IF (obs(chanid)%flag%used == 1 ) then
          IF ( icld_fg(chanid) == 0 .and. icld_obs(chanid) == 0 ) then
            sat_qc(chanid)%l_qc(7) = .true.
            sat_qc(chanid)%nflag_qc(7)=sat_qc(chanid)%nflag_qc(7)+1
          ELSE
            sat_qc(chanid)%l_qc(8) = .true.
            sat_qc(chanid)%nflag_qc(8)=sat_qc(chanid)%nflag_qc(8)+1
          ENDIF
        ENDIF
      ENDIF

    ! obs that passed fg check
      IF ( obs(chanid)%flag%fgrej  ==  0) then
        sat_qc(chanid)%l_qc(6) = .true.
        sat_qc(chanid)%nflag_qc(6)=sat_qc(chanid)%nflag_qc(6)+1
      ELSE
        sat_qc(chanid)%l_qc(6) = .false.
      END IF

    ! RDB-rejection
      obs(chanid)%flag%rdbrej      = ch_data(irdb_rejected)
    ! blacklisted
      obs(chanid)%flag%blacklisted = ch_data(iblacklisted)
    ! passsive
      obs(chanid)%flag%passive     = ch_data(ipassive)
    END IF good_id
  END DO channels

  deallocate(icld_fg)
  deallocate(icld_obs)
  
!-------------------------------------------------------------------------------
! Section 3.  Assign the fov data
!-------------------------------------------------------------------------------

! Lat/lon
!--------
  rlat  = data_header(ilat)
  rlon  = data_header(ilon)
  IF(rlat > 90. .OR. rlat < -90. .OR. rlon > 360. .OR. rlon < -360.)THEN
    PRINT*, 'WARNING: rejecting FOV with unrealistic lat/lon'
    ierr = 1
    RETURN
  END IF

! Surface 
!--------
  surface  = NINT( data_header( isurface ) )
  SELECT CASE (surface)
  CASE(odb_sea)
    surf_typ = sat_sea
  CASE(odb_land)
    surf_typ = sat_land
!  CASE(odb_ice)
!    surf_typ = sat_ice
  CASE DEFAULT
    surf_typ = iundef
  END SELECT

  RETURN

END SUBROUTINE odb_datin_mwimg
!-------------------------------------------------------------------------------


SUBROUTINE qc1_rad_ir(obs,l_qc,n_qc)
!-------------------------------------------------------------------------------
!
! Description:
!   Check infrared radiances for gross errors in radiances.
!   The channels are checked individually.
!
! Method: TB outside rather wide min,max values, currently constant
!         and set to tbmin=150, tbmax=400 K
!         Values outside that range are flagged as bad data (l_qc=false)
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! initial    20001010   stc / Ch. Ko"pken
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)  ! ! obs data, fg_dep, bcor etc per channel

  LOGICAL, INTENT(OUT)  :: &
    l_qc(:)     ! .true./.false. = data ok/bad
  INTEGER, INTENT(INOUT)  :: &
    n_qc(:)     ! total number of rejected data in each channel

! Local parameters, scalars, arrays:
!------------------------------------
  INTEGER  :: ich     ! 
 
  REAL     :: &
    tbmin(40)   ,&! minimal tolerated TB (IR, WV + more MSG2 channels lateron)
    tbmax(40)     ! maximal tolerated TB

  DATA tbmin/40*150./   
  DATA tbmax/40*400./   
    
!-------------------------------------------------------------------------------
! Begin Subroutine qc1_rad_ir
!-------------------------------------------------------------------------------

  IF (SIZE(obs) > 40)  THEN
    PRINT*, 'QC1_RAD_IR: Too many channels for subroutine qc1_radiance'
    CALL EXIT(1)
  ENDIF

!-------------------------------------------------------------------------------
! Section 1: check for missing/bad data
!-------------------------------------------------------------------------------

  l_qc = .true.

  DO ich=1,SIZE(obs)
     IF ( obs(ich)%obs_dat < tbmin(ich) .or. obs(ich)%obs_dat > tbmax(ich) .or. &
           obs(ich)%fg_dep > obs(ich)%obs_dat .or.  obs(ich)%an_dep > obs(ich)%obs_dat  ) THEN
          l_qc(ich)=.false.
          n_qc(ich)=n_qc(ich)+1
     ENDIF
  ENDDO


  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE qc1_rad_ir

SUBROUTINE qc1_rad_mw(obs,l_qc,n_qc)
!-------------------------------------------------------------------------------
!
! Description:
!   Check of microwave radiances for gross errors in radiances.
!   The channels are checked individually.
!
! Method: TB outside rather wide min,max values, currently constant
!         and set to tbmin=50, tbmax=350 K
!         Values outside that range are flagged as bad data (l_qc=false).
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001010   stc / Ch. Ko"pken
!            20030205   Pauline Butterworth: changing Tbmin to accommodate SSMI
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)  ! ! obs data, fg_dep, bcor etc per channel

  LOGICAL, INTENT(OUT)  :: &
    l_qc(:)     ! .true./.false. = data ok/bad
  INTEGER, INTENT(INOUT)  :: &
    n_qc(:)     ! total number of rejected data in each channel

! Local parameters, scalars, arrays:
!------------------------------------
  INTEGER  :: ich     ! 
 
  REAL     :: &
    tbmin(40)   ,&! minimal tolerated TB (IR, WV + more MSG2 channels lateron)
    tbmax(40)     ! maximal tolerated TB

  REAL, PARAMETER :: badvalue=-2147483647.

  DATA tbmin/40*50./   
  DATA tbmax/40*350./   
    
!-------------------------------------------------------------------------------
! Begin Subroutine qc1_rad_mw
!-------------------------------------------------------------------------------

  IF (SIZE(obs) > 40) THEN
    PRINT*, 'QC1_RAD_MW: Too many channels for subroutine qc1_radiance'
    CALL EXIT(1)
  ENDIF

!-------------------------------------------------------------------------------
! Section 1: check for missing/bad data
!-------------------------------------------------------------------------------

  l_qc = .true.

  DO ich=1,SIZE(obs)
     IF ( obs(ich)%obs_dat < tbmin(ich) .or. obs(ich)%obs_dat > tbmax(ich) &
           .or. obs(ich)%fg_dep == badvalue .or. obs(ich)%an_dep == badvalue ) THEN
          l_qc(ich)=.false.
          n_qc(ich)=n_qc(ich)+1
     ENDIF
  ENDDO


  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE qc1_rad_mw


SUBROUTINE qc1_tcwv(obs_dat,l_qc,n_qc)
!-------------------------------------------------------------------------------
!
! Description:
!   Check of TCWV data for gross errors.
!
! Method: Observed values outside rather wide min,max values.
!         Values outside that range are flagged as bad data (l_qc=false).
!
! Author : Gerald van der Grijn
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    200503	Gerald van der Grijn (based on qc1_rad_mw)
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  REAL, INTENT(IN)    :: &
    obs_dat(:)  ! observed data for each channel

  LOGICAL, INTENT(OUT)  :: &
    l_qc(:)     ! .true./.false. = data ok/bad
  INTEGER, INTENT(INOUT)  :: &
    n_qc(:)     ! total number of rejected data in each channel

! Local parameters, scalars, arrays:
!------------------------------------
  INTEGER  :: ich     ! 
 
  REAL, PARAMETER :: &
    tcwvmin=0.      ,& ! minimum tolerated value
    tcwvmax=100.       ! maximum tolerated value
      
!-------------------------------------------------------------------------------
! Begin Subroutine qc1_tcwv
!-------------------------------------------------------------------------------
  IF (SIZE(obs_dat) > 1) THEN
    PRINT*, 'qc1_tcwv: Too many channels for subroutine qc1_tcwv'
    CALL EXIT(1)
  ENDIF

!-------------------------------------------------------------------------------
! Section 1: check for missing/bad data
!-------------------------------------------------------------------------------

  l_qc = .true.
  
  DO ich=1,SIZE(obs_dat)

    IF ( obs_dat(ich) < tcwvmin .or. obs_dat(ich) > tcwvmax ) THEN
         l_qc(ich)=.false.
         n_qc(ich)=n_qc(ich)+1
    ENDIF

  ENDDO

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE qc1_tcwv

SUBROUTINE qc1_slmoist(obs_dat,l_qc,n_qc)
!-------------------------------------------------------------------------------
!
! Description:
!   Check of SOIL MOISTURE data for gross errors.
!
! Method: Observed values outside rather wide min,max values.
!         Values outside that range are flagged as bad data (l_qc=false).
!
! Author : Gerald van der Grijn
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    200503	Gerald van der Grijn (based on qc1_rad_mw)
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  REAL, INTENT(IN)    :: &
    obs_dat(:)  ! observed data for each channel

  LOGICAL, INTENT(OUT)  :: &
    l_qc(:)     ! .true./.false. = data ok/bad
  INTEGER, INTENT(INOUT)  :: &
    n_qc(:)     ! total number of rejected data in each channel

! Local parameters, scalars, arrays:
!------------------------------------
  INTEGER  :: ich     ! 
 
  REAL, PARAMETER :: &
    tcwvmin=0.      ,& ! minimum tolerated value
    tcwvmax=100.       ! maximum tolerated value
      
!-------------------------------------------------------------------------------
! Begin Subroutine qc1_tcwv
!-------------------------------------------------------------------------------
  IF (SIZE(obs_dat) > 1) THEN
    PRINT*, 'qc1_slmoist: Too many channels for subroutine qc1_tcwv'
    CALL EXIT(1)
  ENDIF

!-------------------------------------------------------------------------------
! Section 1: check for missing/bad data
!-------------------------------------------------------------------------------

  l_qc = .true.


! No gross check performed currenctly
  
  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE qc1_slmoist


SUBROUTINE qc1_gpsro(obs_dat,obs_fgdep,obs_andep,l_qc,n_qc)
!-------------------------------------------------------------------------------
!
! Description:
!   Check of GPSRO data for gross errors in bending angles.
!   The levels are checked individually.
!
! Method: Observed values outside rather wide min,max values.
!         Values outside that range are flagged as bad data (l_qc=false).
!         Check also departues as these are nomalized and can be very
!         as a result of dividing by a very large number.
!
! Author : Gerald van der Grijn (200604)
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    200604     Gerald van der Grijn
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  REAL, INTENT(IN)    :: &
    obs_dat(:)    ,& ! observed data for each level
    obs_fgdep(:)  ,& ! fg dep for each level
    obs_andep(:)     ! an dep for each level


  LOGICAL, INTENT(OUT)  :: &
    l_qc(:)     ! .true./.false. = data ok/bad
  INTEGER, INTENT(INOUT)  :: &
    n_qc(:)     ! total number of rejected data in each level

! Local parameters, scalars, arrays:
!------------------------------------
  REAL, PARAMETER :: pi = 3.1415926536, pi2 = 2*pi, pi2min=-1*pi2

  INTEGER  :: ich     ! 
 
  REAL     :: &
    anglemin(60)   ,&! minimal tolerated bending angle
    anglemax(60)   ,&! maximal tolerated bending angle
    depmin(60)     ,&! minimal tolerated departure
    depmax(60)       ! maximal tolerated departure

  DATA anglemin/60*-1e6/   
  DATA anglemax/60*1e6/
  DATA depmin/60*-1E6/   
  DATA depmax/60*1E6/
    
!-------------------------------------------------------------------------------
! Begin Subroutine qc1_gpsro
!-------------------------------------------------------------------------------

  IF (SIZE(obs_dat) > 60) THEN
    PRINT*, 'QC1_GPSRO: Too many levels for subroutine qc1_gpsro'
    CALL EXIT(1)
  ENDIF

!-------------------------------------------------------------------------------
! Section 1: check for missing/bad data
!-------------------------------------------------------------------------------

  l_qc = .true.

  DO ich=1,SIZE(obs_dat)
     IF ( obs_dat(ich) < anglemin(ich) .or. obs_dat(ich) > anglemax(ich) .or.    &
          obs_fgdep(ich) < depmin(ich) .or. obs_fgdep(ich) > depmax(ich) .or.&
	  obs_andep(ich) < depmin(ich) .or. obs_andep(ich) > depmax(ich) ) THEN
            l_qc(ich)=.false.
            n_qc(ich)=n_qc(ich)+1
     ENDIF
  ENDDO

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE qc1_gpsro


SUBROUTINE satqc_hirs(obs,nobs)
!-------------------------------------------------------------------------------
!
! Description:
!   1. HIRS IR radiances passing cloud check 
!   2. Used HIRS radiances
!   3. Blacklisted HIRS radiances
!   4. FG rejected HIRS radiances
!   5. VarQC rejected HIRS radiances
!
! Method: Cloud check 
!      Departures of co2/longwave HIRS channels are checked top to bottom.
!      Uses gradients of departures from top 15 mircon chs to determine cloud layer
!      (channels 1-8 ) . It is assumed no cloud present in channels 1 2.
!      Channel with first evidence of cloud contamination is flagged.
!      This channel and all lower peaking ones are flagged as cloud affected.
!      The shortwave channels and WV channels are flagged according to
!      similar height of weighting function peak.
!      -> cloud check from hirs_cld.F90 from ifs_CY25R1 (Graeme Kelly)
!
! Author : Ch. Ko"pken/Graeme Kelly
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20020712   stc / Ch. Ko"pken
!
!===============================================================================
!
! Declarations:
!===============================================================================
IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------

  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel

  INTEGER, INTENT(IN) ::   &
    nobs              ! number of channels

  INTEGER      ::   &
    kchc           ,& ! level index for: cloud begins in this channel
    kchl(nobs)     ,& ! array of hirs cloud flags
    i,jj  

  INTEGER :: iscstep, nbscan, isc

  REAL         ::   &
    pbt_fg(nobs)  ,& ! bias corrected FG departures
    pbt_cd(nobs)  ,& ! 
    zzsig(nobs)   ,& !
    zsig(nobs)    ,& !
    zsigLIM

  REAL         ::   &
    zsigX(15)= (/   1.39,  0.25,  0.26,  0.26,  0.29,  0.38,       &
              0.50,  0.84, 1.13,   0.79,   1.18,   1.52 , 0.60,   0.33,   0.34 /) 
    

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_hirs
!-------------------------------------------------------------------------------

  IF (SIZE(obs) < 15) THEN
     PRINT *,'SATQC_HIRS: Less than 15 channels in HIRS data, some error...'
     CALL EXIT(1)
  ENDIF

!-------------------------------------------------------------------------------
! 1. Cloud detection (routine ifs : hirs_cloud.F90)
!-------------------------------------------------------------------------------
! get bias corrected departures
  pbt_fg(1:SIZE(obs)) = obs(1:SIZE(obs))%fg_dep - obs(1:SIZE(obs))%bias_cor

! set up used limits and scaling factors
  zsigLIM=3
  zsig=2.
  DO jj=1,15
    zsig(jj) = zsigLIM*zsigX(jj)    
  ENDDO

  zzsig=-zsig

! normalize departures
  DO jj=1,15

     if (jj > 1 .AND. jj <= 15) & 
       pbt_cd(jj)=pbt_fg(jj)/(zsig(jj)/zsigLIM)-pbt_fg(jj-1)/(zsig(jj-1)/zsigLIM)

  ENDDO

! determine cloud channel clear               

  kchl = 0
  kchc = 3

  IF(pbt_fg(2) > zzsig(2)    .AND. pbt_fg(2) < zsig(2) .AND. & 
     pbt_cd(3) > -1.5       .AND. pbt_cd(3) < 1.5    .AND. & 
     pbt_fg(3) > zzsig(3)    .AND. pbt_fg(3) < zsig(3)  ) kchc = 4

  IF(pbt_fg(2) > zzsig(2) .AND. pbt_fg(2) < zsig(2) .AND. & 
     pbt_fg(3) > zzsig(3) .AND. pbt_fg(3) < zsig(3) .AND. &
     pbt_cd(4) > -1.5    .AND. pbt_cd(4) < 1.5    .AND. & 
     pbt_fg(4) > zzsig(4) .AND. pbt_fg(4) < zsig(4)  ) kchc  = 5

  IF(pbt_fg(3) > zzsig(3) .AND. pbt_fg(3) < zsig(3) .AND. &
     pbt_fg(4) > zzsig(4) .AND. pbt_fg(4) < zsig(4) .AND. &
     pbt_cd(5) > -1.5    .AND. pbt_cd(5) < 1.5    .AND. & 
     pbt_fg(5) > zzsig(5) .AND. pbt_fg(5) < zsig(5)  ) kchc  = 6

  IF(pbt_fg(4) > zzsig(4) .AND. pbt_fg(4) < zsig(4) .AND. &
     pbt_fg(5) > zzsig(5) .AND. pbt_fg(5) < zsig(5) .AND. &
     pbt_cd(6) > -1.5    .AND. pbt_cd(6) < 1.5    .AND. & 
     pbt_fg(6) > zzsig(6) .AND. pbt_fg(6) < zsig(6)  ) kchc  = 7

  IF(pbt_fg(5) > zzsig(5) .AND. pbt_fg(5) < zsig(5) .AND. &
     pbt_fg(6) > zzsig(6) .AND. pbt_fg(6) < zsig(6) .AND. &
     pbt_cd(7) > -1.5    .AND. pbt_cd(7) < 1.5    .AND. & 
     pbt_fg(7) > zzsig(7) .AND. pbt_fg(7) < zsig(7)  ) kchc  = 8 

  IF(pbt_fg(6) > zzsig(6) .AND. pbt_fg(6) < zsig(6) .AND. &
     pbt_fg(7) > zzsig(7) .AND. pbt_fg(7) < zsig(7) .AND. &
     pbt_cd(8) > -1.5    .AND. pbt_cd(8) < 1.5    .AND. & 
     pbt_fg(8) > zzsig(8) .AND. pbt_fg(8) < zsig(8)  ) kchc  = 9 


  DO jj=1,8 
    IF( jj >= kchc ) kchl(jj)=1
  ENDDO 

! cloud settings for non 15 micron channels other than surface channel
   kchl( 9)=kchl(8)
   kchl(10)=kchl(8)
   kchl(11)=kchl(7)
   kchl(12)=kchl(5)
   kchl(13)=kchl(8)
   kchl(14)=kchl(7)
   kchl(15)=kchl(6)

!-------------------------------------------------------------------------------
! 2. Set cloud detection flags
!-------------------------------------------------------------------------------

  kchl(16)=kchl(4)
  kchl(17)=0
  kchl(18)=kchl(8)
  kchl(19)=kchl(8)

  DO jj=1, size(sat_qc)
    IF ( kchl(jj) == 0 ) then
     sat_qc(jj)%l_qc(1) = .true.
     sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
    endif
  ENDDO

!-------------------------------------------------------------------------------
! 3. Selection depending on data usage: used data
!-------------------------------------------------------------------------------
  DO jj=1, size(sat_qc)
  IF ( obs(jj)%flag%used == 1 ) THEN
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
  ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
  IF ( obs(jj)%flag%blacklisted == 1 ) THEN
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
  ENDIF
! Selection depending on data usage: fg rejected data
!----------------------------------------------------
  IF ( obs(jj)%flag%fgrej == 1 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
  ENDIF
! Selection depending on data usage: VarQC rejected data
!----------------------------------------------------
  IF ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
  ENDIF

  ENDDO


  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE satqc_hirs


SUBROUTINE satqc_hirs_win(obs,surf_typ)
!-------------------------------------------------------------------------------
!
! Description:
!   Select HIRS radiances according to following criteria :
!   1. HIRS IR radiances passing a simple cloud check (window channel FG-departure)
!   2. Used HIRS radiances
!   3. Blacklisted HIRS radiances
!   4. FG rejected HIRS radiances
!   5. VarQC rejected HIRS radiances
!
! Method: Cloud check :
!         Departure of window channel 8 radiance (bias corrected) from 
!         predicted (FG) value is checked. A different set of channels 
!         passes depending on which threshhold is exceeded.
!         
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010713   stc / Ch. Ko"pken
!            20020103   stc / Ch. Ko"pken, moved from qc2_hirs to satqc_hirs_win
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------

  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  INTEGER, INTENT(IN) ::   &
    surf_typ          ! surface type    2=land, 3=sea, 4=sea-ice

  INTEGER      :: i,ch_window=8           ! number of window channel 
  REAL         :: test_value,test_limit   ! value and limit for the tested variable

  INTEGER      :: jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_hirs_win
!-------------------------------------------------------------------------------

  IF (SIZE(obs) < 19) THEN
     PRINT *,'satqc_hirs_win: Less than 19 channels in HIRS data, some error...'
     CALL EXIT(1)
  ENDIF

  ch_window=8
  test_value=obs(ch_window)%fg_dep - obs(ch_window)%bias_cor

! set flag l_qc(1) : (is flag=11 in history files)
  IF (abs(test_value) .lt. 2.0 ) THEN
      do jj= 1, size(sat_qc)
        sat_qc(jj)%l_qc(1) = .true.        ! obs considered to be clear sky
        sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
      enddo
  ELSEIF (abs(test_value) .lt. 10.0 ) THEN
      sat_qc(1)%l_qc(1) = .true.      ! accept only HIRS-1,2,12,17
      sat_qc(1)%nflag_qc(1)=sat_qc(1)%nflag_qc(1) + 1
      sat_qc(2)%l_qc(1) = .true.      ! accept only HIRS-1,2,12,17
      sat_qc(2)%nflag_qc(1)=sat_qc(2)%nflag_qc(1) + 1
      sat_qc(12)%l_qc(1) = .true.      ! accept only HIRS-1,2,12,17
      sat_qc(12)%nflag_qc(1)=sat_qc(12)%nflag_qc(1) + 1
      sat_qc(17)%l_qc(1) = .true.      ! accept only HIRS-1,2,12,17
      sat_qc(17)%nflag_qc(1)=sat_qc(17)%nflag_qc(1) + 1
  ELSEIF (abs(test_value) .ge. 10.0 ) THEN
      do jj= 1, size(sat_qc)
        sat_qc(jj)%l_qc(1) = .false.       ! obs considered to see high cloud
      enddo
  ENDIF

! until implementation of splitting of geo/hov files according to
! usage flags : selection of special data possible by these satqc - options

! Selection depending on data usage: used data
!---------------------------------------------
  do jj=1, size(obs)
   IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
   ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
    IF ( obs(jj)%flag%blacklisted == 1 ) THEN
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
    ENDIF
! Selection depending on data usage: fg rejected data
!----------------------------------------------------
    IF ( obs(jj)%flag%fgrej == 1 ) THEN
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
    ENDIF
! Selection depending on data usage: VarQC rejected data
!----------------------------------------------------
    IF ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
    ENDIF

  enddo

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_hirs_win

SUBROUTINE satqc_csr(sensor,nchan,obs,csr_qi,data_tovs,surf_typ)
!-------------------------------------------------------------------------------
!
! Description:
!   Extra quality control of CSR data for probable cloud contamination.
!
! Method: Additional information on percentage of clear/cloudy pixels
!         within CSR-mean is used. Checks with different severity are applied
!         and data falling into one check category are set to sat_qc%l_qc=true,
!         others to false.
!     METEOSAT : different QC-categories/limits for WV, IR
!     GOES     : same limits for all channels, since the %clear is identical
!                satqc_5 : data that pass blacklist (status 25R3 blacklist)
!
! Remark: At later stage use of the QIs from data provider (EUMETSAT, NESDIS)
!         may be useful. currently the EUMETSAT QIs don't contain more info
!         that the %clear and the stdv.
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010903   stc / Ch. Ko"pken
!            20011120   stc / Ch. Ko"pken : generalized for GOES data
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  TYPE(info_tovs), INTENT(IN)   ::   &
    data_tovs         ! additional info on radiance data treated
  TYPE(obs_geos_qi), INTENT(IN)    ::   &
    csr_qi(:)         ! quality indicator information on obs
!   REAL     :: qitot       ,&! overall quality indicator
!               qi1         ,&! quality indicator 1
!               qi2         ,&! quality indicator 2
!               stdv        ,&! standard deviation of TBs of clear pixels in CSR
!               pclear      ,&! percent clear (pixels in data average)
!               pcloud        ! percent cloudy (pixels in data average)
  INTEGER, INTENT(IN) ::   &
    sensor          ,&! sensor id
    nchan           ,&! number of channels
    surf_typ          ! surface type    2=land, 3=sea


! local variables
!------------------
  INTEGER      :: ich_window     ,& ! index of window channel
                  ich,i
  INTEGER      :: jj
  LOGICAL      :: l_black

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_csr
!-------------------------------------------------------------------------------

  SELECT CASE (sensor)
  CASE(20)   ! METEOSAT
    ich_window=2
  ! WV channel
  !------------
    ich=1
    IF ( csr_qi(ich)%pclear <  70. ) THEN
         sat_qc(ich)%l_qc(1) = .true.
         sat_qc(ich)%nflag_qc(1)=sat_qc(ich)%nflag_qc(1) + 1
    ENDIF
    IF ( csr_qi(ich)%pclear >= 70. ) THEN
         sat_qc(ich)%l_qc(2) = .true.
         sat_qc(ich)%nflag_qc(2)=sat_qc(ich)%nflag_qc(2) + 1
    ENDIF
    IF ( csr_qi(ich_window)%pclear >= 100. ) THEN
         sat_qc(ich)%l_qc(3) = .true.
         sat_qc(ich)%nflag_qc(3)=sat_qc(ich)%nflag_qc(3) + 1
    ENDIF

  ! IR channel
  !------------
    ich=2
    IF ( csr_qi(ich)%pclear <  80. ) THEN
         sat_qc(ich)%l_qc(1) = .true.
         sat_qc(ich)%nflag_qc(1)=sat_qc(ich)%nflag_qc(1) + 1
    ENDIF
    IF ( csr_qi(ich)%pclear >= 80. ) THEN
         sat_qc(ich)%l_qc(2) = .true.
         sat_qc(ich)%nflag_qc(2)=sat_qc(ich)%nflag_qc(2) + 1
    ENDIF
    IF ( csr_qi(ich_window)%pclear >= 100. ) THEN
         sat_qc(ich)%l_qc(3) = .true.
         sat_qc(ich)%nflag_qc(3)=sat_qc(ich)%nflag_qc(3) + 1
    ENDIF

  ! Selection depending on data usage: fg+varQC rejected data
  !----------------------------------------------------------
    do jj=1, size(obs)
     IF ( obs(jj)%flag%fgrej == 1 .or. &
          ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3) ) THEN
         sat_qc(jj)%l_qc(5) = .true.
         sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
     ENDIF
    enddo



  CASE(21)  ! MSG
    ich_window=6

  ! WV channel
  !------------
    DO ich=2,3
      IF ( csr_qi(ich)%pclear <  70. ) THEN
           sat_qc(ich)%l_qc(1) = .true.
           sat_qc(ich)%nflag_qc(1)=sat_qc(ich)%nflag_qc(1) + 1
      ENDIF
      IF ( csr_qi(ich)%pclear >= 70. ) THEN
           sat_qc(ich)%l_qc(2) = .true.
           sat_qc(ich)%nflag_qc(2)=sat_qc(ich)%nflag_qc(2) + 1
      ENDIF
      IF ( csr_qi(ich_window)%pclear >= 100. ) THEN
           sat_qc(ich)%l_qc(3) = .true.
           sat_qc(ich)%nflag_qc(3)=sat_qc(ich)%nflag_qc(3) + 1
      ENDIF
    END DO

  ! IR channel
  !------------
    ich = 1
    IF ( csr_qi(ich)%pclear <  80. ) THEN
         sat_qc(ich)%l_qc(1) = .true.
         sat_qc(ich)%nflag_qc(1)=sat_qc(ich)%nflag_qc(1) + 1
    ENDIF
    IF ( csr_qi(ich)%pclear >= 80. ) THEN
         sat_qc(ich)%l_qc(2) = .true.
         sat_qc(ich)%nflag_qc(2)=sat_qc(ich)%nflag_qc(2) + 1
    ENDIF
    IF ( csr_qi(ich_window)%pclear >= 100. ) THEN
         sat_qc(ich)%l_qc(3) = .true.
         sat_qc(ich)%nflag_qc(3)=sat_qc(ich)%nflag_qc(3) + 1
    ENDIF

    DO ich=4,8
      IF ( csr_qi(ich)%pclear <  80. ) THEN
           sat_qc(ich)%l_qc(1) = .true.
           sat_qc(ich)%nflag_qc(1)=sat_qc(ich)%nflag_qc(1) + 1
      ENDIF
      IF ( csr_qi(ich)%pclear >= 80. ) THEN
           sat_qc(ich)%l_qc(2) = .true.
           sat_qc(ich)%nflag_qc(2)=sat_qc(ich)%nflag_qc(2) + 1
      ENDIF
      IF ( csr_qi(ich_window)%pclear >= 100. ) THEN
           sat_qc(ich)%l_qc(3) = .true.
           sat_qc(ich)%nflag_qc(3)=sat_qc(ich)%nflag_qc(3) + 1
      ENDIF
    END DO

  ! Selection depending on data usage: fg+varQC rejected data
  !----------------------------------------------------------
   do jj=1, size(obs)
    IF ( obs(jj)%flag%fgrej == 1 .or. &
          ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3) ) then
         sat_qc(jj)%l_qc(5) = .true.
         sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
    ENDIF
   enddo


  CASE(22)  ! GOES
    ! check on channel two (WV), since all have same %clear
    ! (other channels may be not all present)
    IF ( csr_qi(2)%pclear >= 40. ) THEN
      do jj=1, size(obs)
         sat_qc(jj)%l_qc(1) = .true.
         sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
      enddo
    ENDIF
    IF ( csr_qi(2)%pclear >= 70. ) THEN
      do jj=1, size(obs)
         sat_qc(jj)%l_qc(2) = .true.
         sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
      enddo
    ENDIF
    IF ( csr_qi(2)%pclear >= 100. ) THEN
      do jj=1, size(obs)
         sat_qc(jj)%l_qc(3) = .true.
         sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
      enddo
    ENDIF

    ! data that are not blacklisted for WV channel
    ! (apart from midnight effect blacklisting and high orography)
    !-------------------------------------------------------------

    l_black=.false.
    ! sea
    IF (surf_typ == 3 .AND. obs(3)%fg_dep < -3.) l_black=.true.
    ! land
    IF (surf_typ == 2 .AND. csr_qi(2)%pclear < 40.) l_black=.true.
    IF (data_tovs%zangle > 60.) l_black=.true.
    IF (.not.l_black) THEN
      do jj=1, size(obs)
        sat_qc(jj)%l_qc(5) = .true.
        sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
      enddo
    ENDIF

 
 CASE(24)  ! MTSAT
    ! check on channel three (WV), since all have same %clear
    ! (other channels may be not all present)
    IF ( csr_qi(3)%pclear >= 40. ) THEN
      do jj=1, size(obs)
         sat_qc(jj)%l_qc(1) = .true.
         sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
      enddo
    ENDIF
    IF ( csr_qi(3)%pclear >= 70. ) THEN
      do jj=1, size(obs)
         sat_qc(jj)%l_qc(2) = .true.
         sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
      enddo
    ENDIF
    IF ( csr_qi(3)%pclear >= 100. ) THEN
      do jj=1, size(obs)
         sat_qc(jj)%l_qc(3) = .true.
         sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
      enddo
    ENDIF

    ! data that are not blacklisted for WV channel
    ! (apart from midnight effect blacklisting and high orography)
    !-------------------------------------------------------------

    l_black=.false.
    ! sea
    IF (surf_typ == 3 .AND. obs(3)%fg_dep < -3.) l_black=.true.
    ! land
    IF (surf_typ == 2 .AND. csr_qi(2)%pclear < 70.) l_black=.true.
    IF (data_tovs%zangle > 60.) l_black=.true.
    IF (.not.l_black) THEN
      do jj=1, size(obs)
        sat_qc(jj)%l_qc(5) = .true.
        sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
      enddo
    ENDIF


  END SELECT

! Selection depending on data usage: used data
!---------------------------------------------
  do jj=1, size(obs)
     IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
     ENDIF
  enddo

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_csr

SUBROUTINE satqc_o3(obs)
!-------------------------------------------------------------------------------
!
! Description:
!   Select ozone data depending on additional information, e.g.:
!     1. Used data      
!     2. Blacklisted data      
!     3. Poduction quality flag
!     4. Solar elevation
!     5. Cloud cover
!
! Method: Additional information given in data_o3 is used.
!         Checks are applied and data falling into one check 
!         category are set to sat_qc%l_qc=true, others to false.
!         The selection criteria and limits are hardcoded and 
!         might have to be changed in the subroutine depending 
!         on the ozone data used.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010918   std / Antje Dethof
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel

! local variables
!------------------
  INTEGER      :: ich,i,jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_o3 
!-------------------------------------------------------------------------------

! Selection depending on data usage: used data
!---------------------------------------------
  do jj=1, size(obs)
    IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(1) = .true.
       sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
    ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
    IF ( obs(jj)%flag%blacklisted == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
    ENDIF
! Selection depending on production quality flag (0=good data)
!-------------------------------------------------------------
     IF ( data_o3%iqc == 0 ) THEN
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
     ENDIF
! Selection depending on solar elevation
!---------------------------------------
     IF ( data_o3%sol_elev < 10. ) THEN
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
     ENDIF
! Selection depending on cloud cover
!---------------------------------------
     IF ( data_o3%cc > 80. ) THEN
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
     ENDIF

  enddo


!-------------------------------------------------------------------------------
! Other possible selection criteria:
!-------------------------------------------------------------------------------
! Selection depending on product type (KNMI GOME = 1)
!---------------------------------------
!  IF ( data_o3%ipt == 1 ) THEN
!       sat_qc(:)%l_qc(1) = .true.
!       sat_qc(:)%nflag_qc(1)=sat_qc(:)%nflag_qc(1) + 1
!  ENDIF
! Selection depending on product type (DLR GOME = 11)
!---------------------------------------
!  IF ( data_o3%ipt == 11 ) THEN
!       sat_qc(:)%l_qc(2) = .true.
!       sat_qc(:)%nflag_qc(2)=sat_qc(:)%nflag_qc(2) + 1
!  ENDIF
! Selection depending on cloud top pressure
!------------------------------------------
!  IF ( data_o3%cloud_top_pres > 30000. ) THEN
!       sat_qc(:)%l_qc(3) = .true.
!       sat_qc(:)%nflag_qc(3)=sat_qc(:)%nflag_qc(3) + 1
!  ENDIF

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE satqc_o3

SUBROUTINE satqc_pwc(obs)
!-------------------------------------------------------------------------------
!
! Description:
!   Select water vapour data depending on additional information, e.g.:
!     1. Used data
!     2. Blacklisted data
!     3. Poduction quality flag
!     4. Solar elevation
!     5. Cloud cover
!
! Method: Additional information given in data_o3 is used.
!         Checks are applied and data falling into one check
!         category are set to sat_qc%l_qc=true, others to false.
!         The selection criteria and limits are hardcoded and
!         might have to be changed in the subroutine depending
!         on the pwc data used.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20020221   std / Antje Dethof
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel

! local variables
!------------------
  INTEGER      :: ich,i, jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_pwc
!-------------------------------------------------------------------------------


! Selection depending on data usage: used data
!---------------------------------------------
  do jj=1, size(obs)
   IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(1) = .true.
       sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
   ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
   IF ( obs(jj)%flag%blacklisted == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
   ENDIF
! Selection depending on production quality flag (0=good data)
!-------------------------------------------------------------
    IF ( data_o3%iqc == 0 ) THEN
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
    ENDIF
! Selection depending on solar elevation
!---------------------------------------
    IF ( data_o3%sol_elev < 10. ) THEN
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
    ENDIF
! Selection depending on cloud cover
!---------------------------------------
    IF ( data_o3%cc > 80. ) THEN
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
    ENDIF
 enddo

!-------------------------------------------------------------------------------
! Other possible selection criteria:
!-------------------------------------------------------------------------------
! Selection depending on product type (KNMI GOME = 1)
!---------------------------------------
!  IF ( data_o3%ipt == 1 ) THEN
!       sat_qc(:)%l_qc(1) = .true.
!       sat_qc(:)%nflag_qc(1)=sat_qc(:)%nflag_qc(1) + 1
!  ENDIF
! Selection depending on product type (DLR GOME = 11)
!---------------------------------------
!  IF ( data_o3%ipt == 11 ) THEN
!       sat_qc(:)%l_qc(2) = .true.
!       sat_qc(:)%nflag_qc(2)=sat_qc(:)%nflag_qc(2) + 1
!  ENDIF
! Selection depending on cloud top pressure
!------------------------------------------
!  IF ( data_o3%cloud_top_pres > 30000. ) THEN
!       sat_qc(:)%l_qc(3) = .true.
!       sat_qc(:)%nflag_qc(3)=sat_qc(:)%nflag_qc(3) + 1
!  ENDIF

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE satqc_pwc

SUBROUTINE satqc_temp(obs)
!-------------------------------------------------------------------------------
!
! Description:
!   Select temperature data depending on additional information, e.g.:
!     1. Used data
!     2. Blacklisted data
!     3. Poduction quality flag
!     4. Solar elevation
!     5. Cloud cover
!
! Method: Additional information given in data_o3 is used.
!         Checks are applied and data falling into one check
!         category are set to sat_qc%l_qc=true, others to false.
!         The selection criteria and limits are hardcoded and
!         might have to be changed in the subroutine depending
!         on the temperature data used.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20020221   std / Antje Dethof
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel

! local variables
!------------------
  INTEGER      :: ich,i,jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_temp
!-------------------------------------------------------------------------------

! Selection depending on data usage: used data
!---------------------------------------------
  do jj=1, size(obs)
   IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(1) = .true.
       sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
   ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
   IF ( obs(jj)%flag%blacklisted == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
   ENDIF
! Selection depending on production quality flag (0=good data)
!-------------------------------------------------------------
   IF ( data_o3%iqc == 0 ) THEN
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
   ENDIF
! Selection depending on solar elevation
!---------------------------------------
   IF ( data_o3%sol_elev < 10. ) THEN
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
   ENDIF
! Selection depending on cloud cover
!---------------------------------------
   IF ( data_o3%cc > 80. ) THEN
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
   ENDIF
 enddo


!-------------------------------------------------------------------------------
! Other possible selection criteria:
!-------------------------------------------------------------------------------
! Selection depending on product type (KNMI GOME = 1)
!---------------------------------------
!  IF ( data_o3%ipt == 1 ) THEN
!       sat_qc(:)%l_qc(1) = .true.
!       sat_qc(:)%nflag_qc(1)=sat_qc(:)%nflag_qc(1) + 1
!  ENDIF
! Selection depending on product type (DLR GOME = 11)
!  IF ( data_o3%ipt == 11 ) THEN
!       sat_qc(:)%l_qc(2) = .true.
!       sat_qc(:)%nflag_qc(2)=sat_qc(:)%nflag_qc(2) + 1
!  ENDIF
! Selection depending on cloud top pressure
!------------------------------------------
!  IF ( data_o3%cloud_top_pres > 30000. ) THEN
!       sat_qc(:)%l_qc(3) = .true.
!       sat_qc(:)%nflag_qc(3)=sat_qc(:)%nflag_qc(3) + 1
!  ENDIF

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE satqc_temp


SUBROUTINE satqc_amv(obs,obs_amv)
!-------------------------------------------------------------------------------
!
! Description:
!   Set up extra quality control for AMVs by QI
!
! Method: Set quality control flags accoring to the following QI intervals:
!   QI<=20, QI>=20, QI>=65, QI >= 80, QI>=90
!
! Author : Niels Bormann
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20011119   str / Niels Bormann
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  TYPE(info_amv), INTENT(IN)    ::   &
    obs_amv(:)         ! Additional AMV specific information 

! local variables
!------------------
  INTEGER  :: i

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_amv
!-------------------------------------------------------------------------------

  chan_loop: DO i = 1,SIZE(obs)                    ! i-th observation
    sat_qc(i)%l_qc = .false.
    IF ( obs_amv(i)%qi <= 20. ) THEN
      sat_qc(i)%l_qc(1) = .true.
      sat_qc(i)%nflag_qc(1)=sat_qc(i)%nflag_qc(1) + 1
    ENDIF
    IF ( obs_amv(i)%qi >= 20. ) THEN
      sat_qc(i)%l_qc(2) = .true.
      sat_qc(i)%nflag_qc(2)=sat_qc(i)%nflag_qc(2) + 1
    ENDIF
    IF ( obs_amv(i)%qi >= 65. ) THEN
      sat_qc(i)%l_qc(3) = .true.
      sat_qc(i)%nflag_qc(3)=sat_qc(i)%nflag_qc(3) + 1
    ENDIF
    IF ( obs_amv(i)%qi >= 80. ) THEN
      sat_qc(i)%l_qc(4) = .true.
      sat_qc(i)%nflag_qc(4)=sat_qc(i)%nflag_qc(4) + 1
    ENDIF
    IF ( obs_amv(i)%qi >= 90. ) THEN
      sat_qc(i)%l_qc(5) = .true.
      sat_qc(i)%nflag_qc(5)=sat_qc(i)%nflag_qc(5) + 1
    ENDIF

  END DO chan_loop

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_amv

SUBROUTINE satqc_scatt(obs,obs_scatt)
!-------------------------------------------------------------------------------
!
! Description:
!   Set up extra quality control for SCATs 
!
! Author : Mohamed DAHOUI 
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20090511   Mohamed DAHOUI
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  TYPE(info_scatt), INTENT(IN)    ::   &
    obs_scatt(:)         ! Additional SCATT specific information 

! local variables
!------------------
  INTEGER  :: i

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_scatt
!-------------------------------------------------------------------------------

  chan_loop: DO i = 1,SIZE(obs)                    ! i-th observation
    sat_qc(i)%l_qc = .false.
    IF ( obs(i)%flag%active == 1  ) THEN
      sat_qc(i)%l_qc(1) = .true.
      sat_qc(i)%nflag_qc(1)=sat_qc(i)%nflag_qc(1) + 1
    ENDIF
  END DO chan_loop

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_scatt

SUBROUTINE satqc_amsu(cname_instr,obs,surf_typ)
!-------------------------------------------------------------------------------
!
! Description:
!   Select AMSU radiances according to following criteria :
!   1. AMSU IR radiances passing a simple cloud check (window channel FG-departure)
!   2. Used AMSU radiances
!   3. Blacklisted AMSU radiances
!   4. FG rejected AMSU radiances
!   5. VarQC rejected AMSU radiances
!
! Method: Departure of window channel radiance (bias corrected) 
!         from predicted (FG) value is checked using a threshold value.
!         All channels are flagged if rain is detected.
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001010   stc / Ch. Ko"pken
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  CHARACTER (LEN=*), INTENT(IN)  :: &
    cname_instr       ! instrument name
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  INTEGER, INTENT(IN) ::   &
    surf_typ          ! surface type    2=land, 3=sea, 4=sea-ice


  INTEGER      :: i,ch_window
  REAL         :: test_value,test_limit
  INTEGER :: iscstep, nbscan, isc
  INTEGER :: jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_amsu
!-------------------------------------------------------------------------------

  IF (TRIM(cname_instr) == 'AMSU-A') THEN
     ch_window=3
     IF (SIZE(obs%fg_dep) < ch_window) THEN
        PRINT *,'satqc_amsu: Less than ',ch_window,' channels in data set, some error...'
        CALL EXIT(1)
     ENDIF
     test_value=obs(ch_window)%fg_dep - obs(ch_window)%bias_cor
     test_limit=3.
     IF ( abs(test_value) .lt. test_limit ) THEN
       do jj=1, size(obs)
         sat_qc(jj)%l_qc(1) = .true.
         sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
       enddo
     ELSE  ! threshold exceeded -> keep only channels 9-14
       do jj=9, 14
         sat_qc(jj)%l_qc(1) = .true.
         sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
       enddo
     ENDIF
!        sat_qc(:)%l_qc(1) = .true.
!        sat_qc(:)%nflag_qc(1)=sat_qc(:)%nflag_qc(1) + 1

  ELSEIF (TRIM(cname_instr) == 'AMSU-B' .or. TRIM(cname_instr) == 'MHS') THEN
     ch_window=2
     IF (SIZE(obs%fg_dep) < ch_window) THEN
        PRINT *,'satqc_amsu: Less than ',ch_window,' channels in data set, some error...'
        CALL EXIT(1)
     ENDIF
     test_value=obs(ch_window)%fg_dep - obs(ch_window)%bias_cor
     test_limit=5.
     IF ( abs(test_value) .lt. test_limit ) THEN
       do jj=1, size(obs)
         sat_qc(jj)%l_qc(1) = .true.
         sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
       enddo
     ENDIF

  ELSEIF (TRIM(cname_instr) == 'MSU')    THEN
     ch_window=1
     test_value=obs(ch_window)%fg_dep - obs(ch_window)%bias_cor
     test_limit=6.
     IF ( abs(test_value) .lt. test_limit ) THEN
       do jj=1, size(obs)
         sat_qc(jj)%l_qc(1) = .true.
         sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
       enddo
     ENDIF
  ENDIF


! until implementation of splitting of geo/hov files according to
! usage flags : selection of special data possible by these satqc - options

! Selection depending on data usage: used data
!---------------------------------------------
  do jj=1, size(obs)
    IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
    ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
    IF ( obs(jj)%flag%blacklisted == 1 ) THEN
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
    ENDIF
! Selection depending on data usage: fg rejected data
!----------------------------------------------------
    IF ( obs(jj)%flag%fgrej == 1 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
    ENDIF
! Selection depending on data usage: VarQC rejected data
!----------------------------------------------------
    IF ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
    ENDIF
 enddo

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_amsu

SUBROUTINE satqc_mw_tcwv(cname_instr,obs,surf_typ)
!-------------------------------------------------------------------------------
!
! Description:
!   Select MERIS/TCWV according to following criteria :
!   1. ALL TCWV
!   2. Used MERIS TCWV radiances
!   3. Blacklisted radiances
!   4. FG rejected radiances
!   5. VarQC rejected TCWV
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001010   stc / Ch. Ko"pken
!            20030205   P. Butterworth & P. Bauer: SSMI QC based on AMSU-B
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  CHARACTER (LEN=*), INTENT(IN)  :: &
    cname_instr       ! instrument name
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  INTEGER, INTENT(IN) ::   &
    surf_typ          ! surface type    2=land, 3=sea, 4=sea-ice


  INTEGER      :: i, jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_mw_tcwv
!-------------------------------------------------------------------------------

!  All data
  
  do jj=1, size(obs)

   sat_qc(jj)%l_qc(1) = .true.
   sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1

! Selection depending on data usage: used data
!---------------------------------------------
   IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
   ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
   IF ( obs(jj)%flag%blacklisted == 1 ) then
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
   ENDIF
! Selection depending on data usage: fg rejected data
!----------------------------------------------------
   IF ( obs(jj)%flag%fgrej == 1 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
   ENDIF
! Selection depending on data usage: VarQC rejected data
!----------------------------------------------------
   IF ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
   ENDIF
 enddo

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_mw_tcwv

SUBROUTINE satqc_slmoist(cname_instr,obs,surf_typ)
!-------------------------------------------------------------------------------
!
! Description:
!   Select SOIL MOISTURE according to following criteria :
!   1. FG rejected radiances
!   2. VarQC rejected TCWV
!   3. FG Passed Check
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001010   stc / Ch. Ko"pken
!            20030205   P. Butterworth & P. Bauer: SSMI QC based on AMSU-B
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  CHARACTER (LEN=*), INTENT(IN)  :: &
    cname_instr       ! instrument name
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  INTEGER, INTENT(IN) ::   &
    surf_typ          ! surface type    2=land, 3=sea, 4=sea-ice


  INTEGER      :: i, jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_slmoist
!-------------------------------------------------------------------------------

!  All data
  
  do jj=1, size(obs)

! Selection depending on data usage: fg rejected data
!----------------------------------------------------
   IF ( obs(jj)%flag%fgrej == 1 ) then
       sat_qc(jj)%l_qc(1) = .true.
       sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
   ENDIF
! Selection depending on data usage: VarQC rejected data
!----------------------------------------------------
   IF ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
   ENDIF
 enddo

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_slmoist

SUBROUTINE satqc_ssmi(cname_instr,obs,surf_typ)
!-------------------------------------------------------------------------------
!
! Description:
!   Select SSMI radiances according to following criteria :
!   1. SSMI radiances passing a simple cloud check (window channel FG-departure)
!       as well as a liquid water path check (channels 3 and 4)
!   2. Used SSMI radiances
!   3. Blacklisted radiances
!   4. FG rejected radiances
!   5. VarQC rejected SSMI radiances
!
! Method: Departure of window channel radiance (bias corrected) 
!         from predicted (FG) value is checked using a threshold value.
!          LWP calculation included.
!
! Author : Ch. Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001010   stc / Ch. Ko"pken
!            20030205   P. Butterworth & P. Bauer: SSMI QC based on AMSU-B
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  CHARACTER (LEN=*), INTENT(IN)  :: &
    cname_instr       ! instrument name
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  INTEGER, INTENT(IN) ::   &
    surf_typ          ! surface type    2=land, 3=sea, 4=sea-ice


  INTEGER      :: i,ch_window
  REAL         :: test_value,test_limit,test_lwp
  INTEGER      :: jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_ssmi
!-------------------------------------------------------------------------------

  IF (TRIM(cname_instr) == 'SSM/I') THEN
     ch_window=3
     IF (SIZE(obs%fg_dep) < ch_window) THEN
        PRINT *,'satqc_ssmi: Less than ',ch_window,' channels in data set, some error...'
        CALL EXIT(1)
     ENDIF


! FG check depending on window channel
!-------------------------------------------------------------------------------
     test_value=obs(ch_window)%fg_dep - obs(ch_window)%bias_cor
     test_limit=20.

! Test for LWP depending on channels 3 and 4
!-------------------------------------------------------------------------------
     test_lwp=4.2993 + 0.399635 * LOG(280.0 - obs(3)%obs_dat) &
       &             - 1.406920 * LOG(280.0 - obs(4)%obs_dat)

! Allow ob through if passes both previous checks = clear-sky data
!-------------------------------------------------------------------------------

     IF ( (abs(test_value) < test_limit) .AND. (test_lwp <= 0.01) ) THEN
       do jj=1, size(obs)
         sat_qc(jj)%l_qc(1) = .true.
         sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
       enddo
     ENDIF

ENDIF

! until implementation of splitting of geo/hov files according to
! usage flags : selection of special data possible by these satqc - options

! Selection depending on data usage: used data
!---------------------------------------------
  do jj=1, size(obs)
    IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
    ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
    IF ( obs(jj)%flag%blacklisted == 1 ) then
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
    ENDIF
! Selection depending on data usage: fg rejected data
!----------------------------------------------------
    IF ( obs(jj)%flag%fgrej == 1 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
    ENDIF
! Selection depending on data usage: VarQC rejected data
!----------------------------------------------------
    IF ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
    ENDIF

 enddo


  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_ssmi

SUBROUTINE satqc_mwimg(cname_instr,obs,surf_typ,l_allsky)
!-------------------------------------------------------------------------------
!
! Description:
!   Select radiances according to following criteria :
!   1. Radiances passing a simple cloud check (window channel FG-departure)
!       as well as a liquid water path check (channels 3 and 4)
!   2. Used radiances
!   3. Blacklisted radiances
!   4. FG rejected radiances
!   5. VarQC rejected radiances
!
! Method: Departure of window channel radiance (bias corrected) 
!         from predicted (FG) value is checked using a threshold value.
!          LWP calculation included.
!
!
! History:
! Version    Date       Name
! ---------- ---------- ----
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  CHARACTER (LEN=*), INTENT(IN)  :: &
    cname_instr       ! instrument name
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel
  INTEGER, INTENT(IN) ::   &
    surf_typ          ! surface type    2=land, 3=sea, 4=sea-ice

  INTEGER      :: i,ch_window
  INTEGER      :: idx(1)
  REAL         :: test_value,test_limit,test_lwp
  REAL         :: z22v,z37v
  INTEGER      :: jj
 
  LOGICAL, INTENT(IN)  :: l_allsky

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_ssmi
!-------------------------------------------------------------------------------



  SELECT CASE (TRIM(cname_instr))
  CASE('AMSRE')
    IF(COUNT(obs(:)%level == 7) /= 1 .OR. COUNT(obs(:)%level == 9) /= 1)THEN
      PRINT *,'satqc_mwimg: Required channels not in data for '//TRIM(cname_instr)
      CALL EXIT(1)
    ENDIF
    idx = MAXLOC(obs(:)%level, MASK=obs(:)%level == 7)
    z22v=obs(idx(1))%obs_dat + 0.2
    ch_window=idx(1)
    idx = MAXLOC(obs(:)%level, MASK=obs(:)%level == 9)
    z37v=obs(idx(1))%obs_dat + 2.8

    IF (surf_typ == 3 .AND. z22v < 280.0 .AND. z37v < 280.0) THEN
      test_lwp = 4.2405 + 0.6027 * LOG(280.0 - z22v) &
           &            - 1.6150 * LOG(280.0 - z37v) 
    ELSE
      test_lwp = 999.
    ENDIF

  CASE('TMI')
    IF(COUNT(obs(:)%level == 6) /= 1 .OR. COUNT(obs(:)%level == 7) /= 1)THEN
      PRINT *,'satqc_mwimg: Required channels not in data for '//TRIM(cname_instr)
      CALL EXIT(1)
    ENDIF
    idx = MAXLOC(obs(:)%level, MASK=obs(:)%level == 6)
    z22v=obs(idx(1))%obs_dat + 1.8
    ch_window=idx(1)
    idx = MAXLOC(obs(:)%level, MASK=obs(:)%level == 7)
    z37v=obs(idx(1))%obs_dat + 3.4

    IF (surf_typ == 3 .AND. z22v < 280.0 .AND. z37v < 280.0) THEN
      test_lwp = 3.9291 + 0.6112 * LOG(280.0 - z22v) &
           &            - 1.5461 * LOG(280.0 - z37v) 
    ELSE
      test_lwp = 999.
    ENDIF

  CASE('SSMIS')
    IF(COUNT(obs(:)%level == 14) /= 1 .OR. COUNT(obs(:)%level == 16) /= 1)THEN
      PRINT *,'satqc_mwimg: Required channels not in data for '//TRIM(cname_instr)
      CALL EXIT(1)
    ENDIF
    idx = MAXLOC(obs(:)%level, MASK=obs(:)%level == 14)
    z22v=obs(idx(1))%obs_dat - 1.8
    ch_window=idx(1)
    idx = MAXLOC(obs(:)%level, MASK=obs(:)%level == 16)
    z37v=obs(idx(1))%obs_dat - 0.0

    IF (surf_typ == 3 .AND. z22v < 280.0 .AND. z37v < 280.0) THEN
      test_lwp = 4.5367 + 0.4768 * LOG(280.0 - z22v) &
           &            - 1.5442 * LOG(280.0 - z37v) 
    ELSE
      test_lwp = 999.
    ENDIF
  CASE('SSM/I')
    ch_window=3
    IF (SIZE(obs%fg_dep) < ch_window) THEN
        PRINT *,'satqc_mwimg: Less than ',ch_window,' channels in data set, some error...'
        CALL EXIT(1)
     ENDIF
    z22v=obs(3)%obs_dat
    z37v=obs(4)%obs_dat
    IF (surf_typ == 3 .AND. z22v < 280.0 .AND. z37v < 280.0) THEN
     test_lwp=4.2993 + 0.399635 * LOG(280.0 - z22v) &
       &             - 1.406920 * LOG(280.0 - z37v)
    ELSE
      test_lwp = 999.
    ENDIF
  END SELECT

! FG check depending on window channel
!-------------------------------------------------------------------------------
  test_value=obs(ch_window)%fg_dep - obs(ch_window)%bias_cor
  test_limit=20.

! Allow ob through if passes both previous checks = clear-sky data
!-------------------------------------------------------------------------------

  IF (.not.l_allsky) then

    IF(TRIM(cname_instr) == 'SSMIS')THEN
      IF ( (abs(test_value) < test_limit) .AND. (test_lwp <= 0.015) ) THEN
        do jj=8, 18
          sat_qc(jj)%l_qc(1) = .true.
          sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
        enddo
      ENDIF
      IF ( (abs(test_value) < test_limit) .AND. (test_lwp <= 0.3) ) THEN
        do jj=1, 4
          sat_qc(jj)%l_qc(1) = .true.
          sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
        enddo
      ENDIF
    ELSEIF (TRIM(cname_instr) == 'SSM/I') then
      IF ( (abs(test_value) < test_limit) .AND. (test_lwp <= 0.01) ) THEN
        do jj=1, size(obs)
          sat_qc(jj)%l_qc(1) = .true.
          sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
        enddo
      ENDIF
    ELSE
      IF ( (abs(test_value) < test_limit) .AND. (test_lwp <= 0.015) ) THEN
        do jj=1, size(obs)
          sat_qc(jj)%l_qc(1) = .true.
          sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
        enddo
      ENDIF
    ENDIF
  ENDIF

! until implementation of splitting of geo/hov files according to
! usage flags : selection of special data possible by these satqc - options

! Selection depending on data usage: used data
!---------------------------------------------
  do jj=1, size(obs)
   IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
   ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
   IF ( obs(jj)%flag%blacklisted == 1 ) then
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
   ENDIF
! Selection depending on data usage: fg rejected data
!----------------------------------------------------
   IF ( obs(jj)%flag%fgrej == 1 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
   ENDIF

! Selection depending on data usage: VarQC rejected data
!----------------------------------------------------
   IF ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
   ENDIF

  IF (.not.l_allsky) then

! Selection depending on data usage: clear-used
!----------------------------------------------------
      IF ( sat_qc(jj)%l_qc(1) .and. obs(jj)%flag%used == 1 ) then
         sat_qc(jj)%l_qc(7) = .true.
         sat_qc(jj)%nflag_qc(7)=sat_qc(jj)%nflag_qc(7) + 1
      ENDIF

! Selection depending on data usage: cloudy/rainy-used
!----------------------------------------------------
      IF ( .not.sat_qc(jj)%l_qc(1) .and. obs(jj)%flag%used == 1 ) then
         sat_qc(jj)%l_qc(8) = .true.
         sat_qc(jj)%nflag_qc(8)=sat_qc(jj)%nflag_qc(8) + 1
      ENDIF
    ENDIF
  ENDDO

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_mwimg

SUBROUTINE satqc_tcwv(obs,obs_spec)
!-------------------------------------------------------------------------------
!
! Description:
!   Select TCWV data according to following criteria :
!   1. iterations <= 5
!   2. iterations <= 10
!   3. iterations <= 15
!   4. iterations > 15
!   5. good 1dvar
!
! Author : Gerald van der Grijn
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    200503	Gerald van der Grijn
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)                  ! obs data, fg_dep, bcor etc per channel
  TYPE(info_tcwv), INTENT(IN)    ::   &
    obs_spec(:)       ! additional specific information


  INTEGER      :: i, jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_tcwv
!-------------------------------------------------------------------------------

! Selection depending on number of iterations
!--------------------------------------------
  do jj=1, size(obs)
    IF ( obs_spec(jj)%iiter <= 5 ) then
       sat_qc(jj)%l_qc(1) = .true.
       sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
    ENDIF

    IF ( obs_spec(jj)%iiter <= 10 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
    ENDIF

    IF ( obs_spec(jj)%iiter <= 15 ) then
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
    ENDIF
  
    IF ( obs_spec(jj)%iiter > 15 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
    ENDIF
  
    IF ( obs_spec(jj)%ifail_1dvar == 0 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
    ENDIF
 enddo

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_tcwv


SUBROUTINE satqc_gpsro(obs,obs_spec)
!-------------------------------------------------------------------------------
!
! Description:
!   Select GPSRO data according to following criteria :
!   1. retrtype <= 10000
!   2. retrtype <= 20000
!   3. retrtype <= 30000
!   4. retrtype <= 40000
!   5. retrtype > 50000
!
! Author : Gerald van der Grijn
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    200604	Gerald van der Grijn
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
   
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)                  ! obs data, fg_dep, bcor etc per channel
  TYPE(info_gpsro), INTENT(IN)    ::   &
    obs_spec(:)       ! additional specific information


  INTEGER      :: i, jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_gpsro
!-------------------------------------------------------------------------------

! Selection depending on number of retrtype
!--------------------------------------------
  do jj=1, size(obs)
    IF ( obs_spec(jj)%retrtype <= 10000 ) then
       sat_qc(jj)%l_qc(1) = .true.
       sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
    ENDIF 

    IF ( obs_spec(jj)%retrtype <= 20000 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
    ENDIF 

    IF ( obs_spec(jj)%retrtype <= 30000 ) then
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
    ENDIF
  
    IF ( obs_spec(jj)%retrtype <= 40000 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
    ENDIF
  
    IF ( obs_spec(jj)%retrtype > 50000 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
    ENDIF
  enddo

  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_gpsro


SUBROUTINE satqc_hsris( obs, obs_hsris )
!-------------------------------------------------------------------------------
!
! Description:
!   Transfer over flags from obs%flag to sat_qc 
! 
!
! Method: Pass over flags from AIRS status & event flags
!     sat_qc(1) 'clear'   => active     flag 
!     sat_qc(2) ' used'   =  used        "
!     sat_qc(3) 'black'   =  blaclisted  "
!     sat_qc(4) 'fgrej'   =  first guess "
!     sat_qc(5) 'VarQC'   =  Var QC      "
!
! Author : Jonathan Smith 
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20030407   sts / Jonathan Smith ! 
!                                (based on satqc_amsu by Ch. Ko"pken)
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  TYPE(obs_data), INTENT(IN)    ::   &
    obs(:)            ! obs data, fg_dep, bcor etc per channel

  TYPE(info_hsris), INTENT(IN) ::  & 
    obs_hsris(:)       ! Additional AIRS/IASI specific data for this fov


  INTEGER      :: ii, i, jj

!-------------------------------------------------------------------------------
! Begin Subroutine satqc_airs
!-------------------------------------------------------------------------------

  
! Selection depending on channel passed as clear, equivalent to active flag
!--------------------------------------------------------------------------
  do jj=1, size(obs)
    IF ( obs(jj)%flag%active == 1 .and. obs_hsris(jj)%ctoper <= 1. ) then
       sat_qc(jj)%l_qc(1) = .true.
       sat_qc(jj)%nflag_qc(1)=sat_qc(jj)%nflag_qc(1) + 1
    ENDIF
! Selection depending on data usage: used data
!---------------------------------------------
    IF ( obs(jj)%flag%used == 1 ) then
       sat_qc(jj)%l_qc(2) = .true.
       sat_qc(jj)%nflag_qc(2)=sat_qc(jj)%nflag_qc(2) + 1
    ENDIF
! Selection depending on data usage: blacklisted data
!----------------------------------------------------
    IF ( obs(jj)%flag%blacklisted == 1 ) then
       sat_qc(jj)%l_qc(3) = .true.
       sat_qc(jj)%nflag_qc(3)=sat_qc(jj)%nflag_qc(3) + 1
    ENDIF
! Selection depending on data usage: fg rejected data
!----------------------------------------------------
    IF ( obs(jj)%flag%fgrej == 1 ) then
       sat_qc(jj)%l_qc(4) = .true.
       sat_qc(jj)%nflag_qc(4)=sat_qc(jj)%nflag_qc(4) + 1
    ENDIF
! Selection depending on data usage: VarQC rejected data
!----------------------------------------------------
    IF ( obs(jj)%flag%varqc == 1 .and. obs(jj)%flag%varqc_num == 3 ) then
       sat_qc(jj)%l_qc(5) = .true.
       sat_qc(jj)%nflag_qc(5)=sat_qc(jj)%nflag_qc(5) + 1
    ENDIF 
  enddo
  RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE satqc_hsris

SUBROUTINE qc1_o3(obs_dat,l_qc1,n_qc1)
!-------------------------------------------------------------------------------
!
! Description:
!   Check of O3 values for gross errors.
!   All levels are checked individually.
!
! Method: O3 outside rather wide min,max values (0, 0.02kg/m2), corresponding to
! 0 to about  1000 DU) for each level are flagged as bad data.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! initial    20001010   stc / Ch. Ko"pken
! adapted    20001025   std / Antje Dethof
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  REAL, INTENT(IN)    :: &
    obs_dat(:)  ! observations for each channel/level

  INTEGER, INTENT(INOUT)  :: &
    n_qc1(:)    ! total number of rejected data in each channel

  LOGICAL, INTENT(OUT)  :: &
    l_qc1(:)    ! .true./.false. = data ok/bad

! Local parameters, scalars, arrays:
!------------------------------------
  INTEGER  :: ich      ! 

  INTEGER  :: jj

  REAL     :: &
    o3min   ,&! minimal tolerated O3 in kg/m2
    o3max     ! maximal tolerated O3 in kg/m2

  DATA o3min/0.  /  ! 
  DATA o3max/0.02/  !corresponds to about 1000 DU
 
!-------------------------------------------------------------------------------
! Begin Subroutine qc1_o3
!-------------------------------------------------------------------------------
! Section 1: check for missing/bad data
!-------------------------------------------------------------------------------
  l_qc1 = .true.
  DO ich=1,SIZE(obs_dat)
     IF ( obs_dat(ich) < o3min .or. obs_dat(ich) > o3max ) THEN
          l_qc1(ich)=.false.
          n_qc1(ich)=n_qc1(ich)+1
     ENDIF
  ENDDO

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE qc1_o3

SUBROUTINE qc1_pwc(obs_dat,l_qc1,n_qc1)
!-------------------------------------------------------------------------------
!
! Description:
!   Check of PWC values for gross errors.
!   All levels are checked individually.
!
! Method: PWC outside rather wide min,max values (0, 100kg/m2)
! for each level are flagged as bad data. Realistic max tocol values would be ~50kg/m2.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! initial    200020221  std / Antje Dethof
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  REAL, INTENT(IN)    :: &
    obs_dat(:)  ! observations for each channel/level

  INTEGER, INTENT(INOUT)  :: &
    n_qc1(:)    ! total number of rejected data in each channel

  LOGICAL, INTENT(OUT)  :: &
    l_qc1(:)    ! .true./.false. = data ok/bad

! Local parameters, scalars, arrays:
!------------------------------------
  INTEGER  :: ich      !

  REAL     :: &
    pwcmin   ,&! minimal tolerated PWC in kg/m2
    pwcmax     ! maximal tolerated PWC in kg/m2

  DATA pwcmin/0.  /
  DATA pwcmax/100./

!-------------------------------------------------------------------------------
! Begin Subroutine qc1_pwc
!-------------------------------------------------------------------------------
! Section 1: check for missing/bad data
!-------------------------------------------------------------------------------
  l_qc1 = .true.
  DO ich=1,SIZE(obs_dat)
     IF ( obs_dat(ich) < pwcmin .or. obs_dat(ich) > pwcmax ) THEN
          l_qc1(ich)=.false.
          n_qc1(ich)=n_qc1(ich)+1
     ENDIF
  ENDDO

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE qc1_pwc

SUBROUTINE qc1_temp(obs_dat,l_qc1,n_qc1)
!-------------------------------------------------------------------------------
!
! Description:
!   Check of temp values for gross errors.
!   All levels are checked individually.
!
! Method: Temp outside rather wide min,max values (100, 400 K)
! for each level are flagged as bad data.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! initial    200020221  std / Antje Dethof
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  REAL, INTENT(IN)    :: &
    obs_dat(:)  ! observations for each channel/level

  INTEGER, INTENT(INOUT)  :: &
    n_qc1(:)    ! total number of rejected data in each channel

  LOGICAL, INTENT(OUT)  :: &
    l_qc1(:)    ! .true./.false. = data ok/bad

! Local parameters, scalars, arrays:
!------------------------------------
  INTEGER  :: ich      !

  REAL     :: &
    tempmin   ,&! minimal tolerated temp in K
    tempmax     ! maximal tolerated temp in K

  DATA tempmin/100./
  DATA tempmax/400./

!-------------------------------------------------------------------------------
! Begin Subroutine qc1_temp
!-------------------------------------------------------------------------------
! Section 1: check for missing/bad data
!-------------------------------------------------------------------------------
  l_qc1 = .true.
  DO ich=1,SIZE(obs_dat)
     IF ( obs_dat(ich) < tempmin .or. obs_dat(ich) > tempmax ) THEN
          l_qc1(ich)=.false.
          n_qc1(ich)=n_qc1(ich)+1
     ENDIF
  ENDDO

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE qc1_temp

SUBROUTINE qc2_hsris( obs_nodata, l_qc2, n_qc2 )
!-------------------------------------------------------------------------------
!
! Description:
!   Pass missing channel flag to QC2, so not included in sat_monitor statistics
!
! Method: If obs%flag%no_data set true then set QC2 to false 
!
! Author : Jonathan Smith 
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! initial    20030407   sts / Jonathan Smith 
!                        ( based on qc1_temp by Antje Dethof )
!
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Input/output scalars, arrays:
!-------------------------------------------------------------------------------
  INTEGER, INTENT(IN)    :: &
    obs_nodata(:)  ! observations for each channel/level

  INTEGER, INTENT(INOUT)  :: &
    n_qc2(:)    ! total number of rejected data in each channel

  LOGICAL, INTENT(OUT)  :: &
    l_qc2(:)    ! .true./.false. = data present / missing 

! Local parameters, scalars, arrays:
!------------------------------------
  INTEGER  :: ich      !


!-------------------------------------------------------------------------------
! Begin Subroutine qc2_hsris
  l_qc2 = .true.
  DO ich = 1, SIZE(obs_nodata)
     IF ( obs_nodata(ich) .ne. 0 ) THEN
       l_qc2(ich) = .false.
       n_qc2(ich) = n_qc2(ich) + 1
     END IF
  END DO

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE qc2_hsris

SUBROUTINE  add_alldata_flag (mode,isel,surf_typ,obs)                             
!-------------------------------------------------------------------------------
!
! Description:
!   Add up all data usage flags regardless of qc check.
!
! Namelist parameters used: 
!
! Method: Loop over selected channel/levels and add up data usage flag info.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial     200010??   Antje Dethof
!             20010625   Niels Bormann: Introduced "mode" & obs_data structure
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
  TYPE(obs_data), INTENT(IN)    :: &
    obs(:)  

  CHARACTER (LEN=*), INTENT(IN)  :: &
    mode

  INTEGER, INTENT(IN) :: &
    isel(:) ,&!
    surf_typ         ! 1=all, 2=land, 3=sea

  INTEGER     :: &
    i,j           ,&             ! loop index
    is
!-------------------------------------------------------------------------------
! Begin Subroutine add_alldata_flag
!-------------------------------------------------------------------------------
! Section 1: Add up flags regardless of qc
!-------------------------------------------------------------------------------
! i   - index for obs
! is  - index for selected channel/level
!---------------------------------------
 chan_loop: DO i = 1,SIZE(obs)
     IF(.NOT.ANY(isel == obs(i)%level)) CYCLE chan_loop

!-------------------------------------------------------------------------------
! Section 1a: total number of data (everywhere, for selected channels)
!-------------------------------------------------------------------------------
     DO j = 1,SIZE(isel)
      IF( isel(j) == obs(i)%level ) is = j                ! index in netcdf file
     ENDDO       

     alldata_flag(is,1)%all=alldata_flag(is,1)%all + 1

     alldata_flag(is,1)%active=alldata_flag(is,1)%active + obs(i)%flag%active
     alldata_flag(is,1)%used=alldata_flag(is,1)%used + obs(i)%flag%used  
     alldata_flag(is,1)%varqc=alldata_flag(is,1)%varqc+ obs(i)%flag%varqc 
     alldata_flag(is,1)%blacklisted=alldata_flag(is,1)%blacklisted + obs(i)%flag%blacklisted
     alldata_flag(is,1)%fgrej=alldata_flag(is,1)%fgrej + obs(i)%flag%fgrej
     alldata_flag(is,1)%rdbrej=alldata_flag(is,1)%rdbrej + obs(i)%flag%rdbrej
     alldata_flag(is,1)%redundant=alldata_flag(is,1)%redundant + obs(i)%flag%redundant
     alldata_flag(is,1)%passive=alldata_flag(is,1)%passive + obs(i)%flag%passive
     alldata_flag(is,1)%missing=alldata_flag(is,1)%missing + obs(i)%flag%nodata 

!-------------------------------------------------------------------------------
! Section 1b: data over land or sea
!-------------------------------------------------------------------------------
     IF(surf_typ /= iundef) THEN
        alldata_flag(is,surf_typ)%all=alldata_flag(is,surf_typ)%all + 1

        alldata_flag(is,surf_typ)%active=alldata_flag(is,surf_typ)%active + obs(i)%flag%active
        alldata_flag(is,surf_typ)%used=alldata_flag(is,surf_typ)%used + obs(i)%flag%used
        alldata_flag(is,surf_typ)%varqc=alldata_flag(is,surf_typ)%varqc+ obs(i)%flag%varqc 
        alldata_flag(is,surf_typ)%blacklisted=alldata_flag(is,surf_typ)%blacklisted + obs(i)%flag%blacklisted
        alldata_flag(is,surf_typ)%fgrej=alldata_flag(is,surf_typ)%fgrej + obs(i)%flag%fgrej
        alldata_flag(is,surf_typ)%rdbrej=alldata_flag(is,surf_typ)%rdbrej + obs(i)%flag%rdbrej
        alldata_flag(is,surf_typ)%redundant=alldata_flag(is,surf_typ)%redundant + obs(i)%flag%redundant
        alldata_flag(is,surf_typ)%passive=alldata_flag(is,surf_typ)%passive + obs(i)%flag%passive
        alldata_flag(is,surf_typ)%missing=alldata_flag(is,surf_typ)%missing + obs(i)%flag%nodata 
     ENDIF

  ENDDO chan_loop 
  
  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE add_alldata_flag

SUBROUTINE  add_hist(rlat,rlon                                     ,&
                    isel,narea,maxsurf,maxflag                     ,&
                    obs,surf_typ                            ,&
                    lon_west,lon_east,lat_north,lat_south)
!-------------------------------------------------------------------------------
!
! Description:
!   Add up fields for selected channel/levels, flags, surface types,
!   areas to calcullate statistics for history plots
!
! Method: Loop over area, channel/level, flags and add up fields and rms for
!         history files.
!
! Author : Antje Dethof
!
! History:
! Version     Date       Name
! ----------  ---------- ----
! Original   200010??    Antje Dethof
!            20010626    Niels Bormann: "obs_data" structure, monitor obs
!                          on area boundaries only once.
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)   ::  &
    isel(:)     ,&!
    narea       ,&!
    maxsurf     ,&!
    maxflag     ,&!
    surf_typ

  TYPE(obs_data), INTENT(IN)  :: obs(:)

  REAL, INTENT(IN)::  &
    rlat,rlon              ,&
    lon_west(narea), lon_east(narea),lat_north(narea),lat_south(narea)

  INTEGER     :: &
    ilon,ilat   ,&! indices in regular lon/lat grid
    ia          ,&! area index
    is          ,&! channel counter
    iflag,if    ,&! flag index
    i,ii,j,jj     ! loop index

  REAL        :: &
    xlon        ,&! longitute in interval [0.,360.]
    zdat          ! local variable for selected obs, departures etc.

!-------------------------------------------------------------------------------
! Begin Subroutine add_hist
!-------------------------------------------------------------------------------
! Section 1: 
!-------------------------------------------------------------------------------
  xlon = rlon
  IF (xlon < 0.0) xlon = xlon + 360.0
  IF (xlon == 360.) xlon = 0.           ! has to stay after previous line

!-------------------------------------------------------------------------------
! Section 2: add data to area bins
!-------------------------------------------------------------------------------
 area_loop: DO ia = 1,narea
!---------------------------
   IF (rlat <= lat_south(ia) .or. rlat > lat_north(ia)) CYCLE area_loop
   IF (lon_east(ia) < lon_west(ia) ) THEN   ! interval around 0 deg longitude
      IF (xlon < lon_west(ia) .and. xlon >= lon_east(ia)) CYCLE area_loop
   ELSE
      IF (xlon < lon_west(ia) .or.  xlon >= lon_east(ia)) CYCLE area_loop
   ENDIF

   ! i   - index for obs
   ! is  - index for selected channel/level
   ! if  - index for flag
   ! ia  - index for area
   chan_loop: DO i = 1,SIZE(obs)                    ! i-th observation
   !-----------------------------
   ! check if channel selected and if good data in this channel/level
     IF(.NOT.ANY(isel(1:SIZE(isel)) == obs(i)%level)) CYCLE chan_loop
     IF (.not.obs(i)%l_qc) CYCLE chan_loop
     DO j = 1,SIZE(isel)
       IF( isel(j) == obs(i)%level ) is = j       ! index in netcdf file
     ENDDO       

! ETAPE

     flag_loop: DO if=1,maxflag
     !---------------------------
       iflag=0
       ! flags from IFS (analysis usage)
       !--------------------------------
       IF(if == 1 .and. obs(i)%flag%nodata == 0) iflag=if                                   !all data
       IF(if == 2 .and. obs(i)%flag%active ==1 ) iflag=if                                   !active data
       IF(if == 3 .and. obs(i)%flag%used ==1   ) iflag=if                                   !used data
       IF(if == 4 .and. obs(i)%flag%varqc ==1 .and. obs(i)%flag%varqc_num == 3) iflag=if    !varqc rej
       IF(if == 5 .and. obs(i)%flag%blacklisted ==1) iflag=if                               !blacklisted
       IF(if == 6 .and. obs(i)%flag%fgrej ==1      ) iflag=if                               !fg rej
       IF(if == 7 .and.(obs(i)%flag%passive == 1 .or. obs(i)%flag%blacklisted == 1 .or.  &  !not active
               obs(i)%flag%fgrej == 1)             ) iflag=if
       IF(if == 8 .and. (obs(i)%flag%rdbrej ==1 .or. obs(i)%flag%redundant == 1 .or.  &     !failed
          (obs(i)%flag%varqc == 1 .and. obs(i)%flag%varqc_num == 3))) iflag=if

       ! flags from sat monitor (any QC on obs)
       !---------------------------------------
       DO jj=1,max_satqc
          IF(if == 10+jj .and. sat_qc(i)%l_qc(jj) ) then
             iflag=if                                   !all data
          endif
       ENDDO


       IF (iflag == 0) CYCLE flag_loop

!-------------------------------------------------------------------------------
! Section 2a: All surf types
!-------------------------------------------------------------------------------
! total number of data
       hist_number(is,ia,1,iflag) =  hist_number(is,ia,1,iflag) + 1
! observation
       zdat = obs(i)%obs_dat
       hist_obs(is,ia,1,iflag)      = hist_obs(is,ia,1,iflag) + zdat
       hist_obs_rms(is,ia,1,iflag)  = hist_obs_rms(is,ia,1,iflag) + zdat*zdat
! FG - deviation (uncorrected)
       zdat = obs(i)%fg_dep
       hist_fg_dep(is,ia,1,iflag)       = hist_fg_dep(is,ia,1,iflag) + zdat
       zdat = obs(i)%fg_dep - obs(i)%bias_cor
       hist_fg_dep_cor(is,ia,1,iflag)       = hist_fg_dep_cor(is,ia,1,iflag) + zdat
       hist_fg_dep_cor_rms(is,ia,1,iflag)  = hist_fg_dep_cor_rms(is,ia,1,iflag) + zdat*zdat
! ANA - deviation
       zdat = obs(i)%an_dep
       hist_an_dep(is,ia,1,iflag)       = hist_an_dep(is,ia,1,iflag) + zdat
       zdat = obs(i)%an_dep - obs(i)%bias_cor
       hist_an_dep_cor(is,ia,1,iflag)    = hist_an_dep_cor(is,ia,1,iflag) + zdat
       hist_an_dep_cor_rms(is,ia,1,iflag)  = hist_an_dep_cor_rms(is,ia,1,iflag) + zdat*zdat
! bias correction
       zdat = obs(i)%bias_cor
       hist_bcor(is,ia,1,iflag)       = hist_bcor(is,ia,1,iflag) + zdat
       hist_bcor_rms(is,ia,1,iflag)  = hist_bcor_rms(is,ia,1,iflag) + zdat*zdat
!-------------------------------------------------------------------------------
! Section 2b: Data binned according to surface type
!-------------------------------------------------------------------------------
! total number of data

       IF (surf_typ /= iundef ) THEN
          IF (surf_typ > maxsurf) THEN 
             PRINT*, 'ADD_HIST: Surface type not allowed'
             CALL EXIT(1)
          ENDIF
          hist_number(is,ia,surf_typ,iflag)    = hist_number(is,ia,surf_typ,iflag) + 1
! observation
          zdat = obs(i)%obs_dat
          hist_obs(is,ia,surf_typ,iflag)       = hist_obs(is,ia,surf_typ,iflag) + zdat
          hist_obs_rms(is,ia,surf_typ,iflag)  = hist_obs_rms(is,ia,surf_typ,iflag) + zdat*zdat
! FG - deviation (uncorrected)
          zdat = obs(i)%fg_dep
          hist_fg_dep(is,ia,surf_typ,iflag)       = hist_fg_dep(is,ia,surf_typ,iflag) + zdat
          zdat = obs(i)%fg_dep - obs(i)%bias_cor
          hist_fg_dep_cor(is,ia,surf_typ,iflag)    = hist_fg_dep_cor(is,ia,surf_typ,iflag) + zdat
          hist_fg_dep_cor_rms(is,ia,surf_typ,iflag)  = hist_fg_dep_cor_rms(is,ia,surf_typ,iflag) + zdat*zdat
! ANA - deviation
          zdat = obs(i)%an_dep
          hist_an_dep(is,ia,surf_typ,iflag)       = hist_an_dep(is,ia,surf_typ,iflag) + zdat
          zdat = obs(i)%an_dep - obs(i)%bias_cor
          hist_an_dep_cor(is,ia,surf_typ,iflag)    = hist_an_dep_cor(is,ia,surf_typ,iflag) + zdat
          hist_an_dep_cor_rms(is,ia,surf_typ,iflag)  = hist_an_dep_cor_rms(is,ia,surf_typ,iflag) + zdat*zdat
! bias correction
          zdat = obs(i)%bias_cor
          hist_bcor(is,ia,surf_typ,iflag)       = hist_bcor(is,ia,surf_typ,iflag) + zdat
          hist_bcor_rms(is,ia,surf_typ,iflag)  = hist_bcor_rms(is,ia,surf_typ,iflag) + zdat*zdat

       ENDIF
  ENDDO flag_loop
  ENDDO chan_loop
  ENDDO area_loop

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE add_hist

! Module procedure for calculating time means on a geographical grid.
!-------------------------------------------------------------------------------

SUBROUTINE  add_geo(rlat,rlon,isel,maxflag,obs)
!-------------------------------------------------------------------------------
!
! Description:
!  Add current values to the mean on geographical grid (i.e. localisation of
!  data within grid and updating of all fields (like FG departure, mean obs etc)
!  for the selected channels.
!  Selection of which fields are writtten to file is only done in the 
!  output routine.
!
! Author : Christina Ko"pken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   ????????    Christina Ko"pken
!            20010626    Niels Bormann: "obs_data" structure
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)   ::  &
    isel(:)       ,&! selected channels
    maxflag

  TYPE(obs_data), INTENT(IN) :: obs(:)
  
  REAL, INTENT(IN)::  &
    rlat,rlon     ! lat/lon position of the current set of data

  INTEGER     :: &
    ilon,ilat   ,&! indices of data position in regular lon/lat grid
    is          ,&! channel counter
    iflag,if    ,&! flag index
    i,j,jj        ! loop index

  REAL        :: &
    xlon          ! longitute adjusted to lie in interval [0.,360.]

!-------------------------------------------------------------------------------
! Begin Subroutine add_geo
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1: get position within grid
!-------------------------------------------------------------------------------
  xlon = rlon
  IF (xlon < 0.0) xlon = xlon + 360.0
  IF (xlon == 360.) xlon = 0.           ! has to stay after previous line
  ilon = INT((xlon-rwest)/dlon) + 1
  ilat = INT((rlat-rnorth)/dlat) + 1

  if ( ilat .gt. 180) ilat=180

  IF (ilat > nlat .or. ilon > nlon ) THEN
      PRINT *,'ADD_GEO: out of domain lat/lon :',rlat,xlon,ilat,ilon,dlat,dlon
      CALL EXIT(1) 
  ENDIF

!-------------------------------------------------------------------------------
! Section 2: add data to average grid 
!-------------------------------------------------------------------------------

 chan_loop: DO i = 1,SIZE(obs)                        ! i-th observation
!-----------------------------

! check if channel selected and if good data in this channel/level
   IF(.NOT.ANY(isel(1:SIZE(isel)) == obs(i)%level)) CYCLE chan_loop
   IF (.not.obs(i)%l_qc) CYCLE chan_loop    
   DO j = 1,SIZE(isel)
       IF( isel(j) == obs(i)%level ) is = j       ! index in netcdf file
   ENDDO  
   
   flag_loop: DO if=1,maxflag
   !---------------------------
     iflag=0
     ! flags from IFS (analysis usage)
     !--------------------------------
     IF(if == 1 .and. obs(i)%flag%nodata == 0) iflag=if                                   !all data
     IF(if == 2 .and. obs(i)%flag%active ==1 ) iflag=if                                   !active data
     IF(if == 3 .and. obs(i)%flag%used ==1   ) iflag=if                                   !used data
     IF(if == 4 .and. obs(i)%flag%varqc ==1 .and. obs(i)%flag%varqc_num == 3) iflag=if    !varqc rej
     IF(if == 5 .and. obs(i)%flag%blacklisted ==1) iflag=if                               !blacklisted
     IF(if == 6 .and. obs(i)%flag%fgrej ==1      ) iflag=if                               !fg rej
     IF(if == 7 .and.(obs(i)%flag%passive == 1 .or. obs(i)%flag%blacklisted == 1 .or.  &  !not active
             obs(i)%flag%fgrej == 1)             ) iflag=if
     IF(if == 8 .and. (obs(i)%flag%rdbrej ==1 .or. obs(i)%flag%redundant == 1 .or.  &     !failed
        (obs(i)%flag%varqc == 1 .and. obs(i)%flag%varqc_num == 3))) iflag=if

     ! flags from sat monitor (any QC on obs)
     !---------------------------------------
     DO jj=1,max_satqc
        IF(if == 10+jj .and. sat_qc(i)%l_qc(jj) ) iflag=if                                   !all data
     ENDDO

     IF (iflag == 0) CYCLE flag_loop

   ! total number of data and for grid square
     g_number(iflag,is,ilat,ilon)    = g_number(iflag,is,ilat,ilon) + 1.
     ngeo(iflag,is) = ngeo(iflag,is)+1

   ! observation
     g_obs(iflag,is,ilat,ilon)     = g_obs(iflag,is,ilat,ilon) + obs(i)%obs_dat
     g_obs_rms(iflag,is,ilat,ilon) = g_obs_rms(iflag,is,ilat,ilon) + obs(i)%obs_dat*obs(i)%obs_dat

   ! FG - deviation (uncorrected)
     g_fg_dep(iflag,is,ilat,ilon)     = g_fg_dep(iflag,is,ilat,ilon) + obs(i)%fg_dep
     g_fg_dep_rms(iflag,is,ilat,ilon) = g_fg_dep_rms(iflag,is,ilat,ilon) + obs(i)%fg_dep*obs(i)%fg_dep
          
   ! ANA - deviation
     g_an_dep(iflag,is,ilat,ilon)     = g_an_dep(iflag,is,ilat,ilon) + obs(i)%an_dep
     g_an_dep_rms(iflag,is,ilat,ilon) = g_an_dep_rms(iflag,is,ilat,ilon) + obs(i)%an_dep*obs(i)%an_dep

   ! bias correction
     g_bcor(iflag,is,ilat,ilon)     = g_bcor(iflag,is,ilat,ilon) + obs(i)%bias_cor
     g_bcor_rms(iflag,is,ilat,ilon) = g_bcor_rms(iflag,is,ilat,ilon) + obs(i)%bias_cor*obs(i)%bias_cor

   ENDDO flag_loop
 ENDDO chan_loop
 
 RETURN

!-------------------------------------------------------------------------------
END SUBROUTINE add_geo

! Module procedure for calculating zonal mean fields for hovmoeller plots
!-------------------------------------------------------------------------------
SUBROUTINE  add_hov(rlat,isel,maxflag,obs)
!-------------------------------------------------------------------------------
!
! Description:
!   Calculate zonal mean fields on latitude grid for hovmoeller output
!
!   Namelist parameters used: 
!
! Method: Loop over channels/levels and bin fields into zonal mean bins (with
!         latitude resolution dlat_h) for hovmoeller output
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   200010??    Antje Dethof
!            20010626    Niels Bormann: "obs_data" structure
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
  INTEGER, INTENT(IN)   ::  &
    isel(:)      ,&! selected channels
    maxflag

  REAL, INTENT(IN)::  &
    rlat         ! lat position of the current set of data

  TYPE(obs_data), INTENT(IN) :: obs(:)
  
  INTEGER     :: &
    nlat_h      ,&! number of latitude lines in grid (=180/dlat_h)
    ilat        ,&! index in regular lat grid
    is          ,&! channel counter
    iflag,if    ,&! flag index
    i,j,jj        ! loop index


!-------------------------------------------------------------------------------
! Begin Subroutine add_hov
!-------------------------------------------------------------------------------
! Section 1: get position within grid
!-------------------------------------------------------------------------------
  nlat_h=INT(180/dlat_h)  
  ilat = INT((rnorth-rlat)/dlat_h) + 1

  if (ilat .gt. nlat_h) ilat=nlat_h

  IF (ilat > nlat_h ) THEN
      PRINT *,'ADD_HOV: out of domain lat :',rlat,ilat,dlat_h,nlat_h
      CALL EXIT(1) 
  ENDIF

!-------------------------------------------------------------------------------
! Section 2: bin data into latitude bins
!-------------------------------------------------------------------------------
  chan_loop: DO i = 1,SIZE(obs)                    ! i-th observation
 !-----------------------------

! check if channel selected and if good data in this channel
     IF(.NOT.ANY(isel(1:SIZE(isel)) == obs(i)%level)) CYCLE chan_loop
     IF (.not.obs(i)%l_qc) CYCLE chan_loop    
     DO j = 1,SIZE(isel)
       IF( isel(j) == obs(i)%level ) is = j       ! index in netcdf file
     ENDDO  
    

! check if good/selected data in this channel/level
      IF (.not.obs(i)%l_qc) CYCLE chan_loop
   
      flag_loop: DO if=1,maxflag
      !---------------------------
        iflag=0
        ! flags from IFS (analysis usage)
        !--------------------------------
        IF(if == 1 .and. obs(i)%flag%nodata == 0) iflag=if                                   !all data
        IF(if == 2 .and. obs(i)%flag%active ==1 ) iflag=if                                    !active data
        IF(if == 3 .and. obs(i)%flag%used ==1   ) iflag=if                                   !used data
        IF(if == 4 .and. obs(i)%flag%varqc ==1 .and. obs(i)%flag%varqc_num == 3) iflag=if    !varqc rej
        IF(if == 5 .and. obs(i)%flag%blacklisted ==1) iflag=if                               !blacklisted
        IF(if == 6 .and. obs(i)%flag%fgrej ==1      ) iflag=if                               !fg rej
        IF(if == 7 .and.(obs(i)%flag%passive == 1 .or. obs(i)%flag%blacklisted == 1 .or. &   !not active
                         obs(i)%flag%fgrej == 1)) iflag=if
        IF(if == 8 .and.(obs(i)%flag%rdbrej ==1 .or. obs(i)%flag%redundant == 1 .or. &       !failed
                        (obs(i)%flag%varqc == 1 .and. obs(i)%flag%varqc_num == 3))) iflag=if

        ! flags from sat monitor (any QC on obs)
        !---------------------------------------
        DO jj=1,max_satqc
           IF(if == 10+jj .and. sat_qc(i)%l_qc(jj) ) iflag=if                                !all data
        ENDDO

        IF (iflag == 0) CYCLE flag_loop
	
!	WHERE (isel == obs(i)%level)
          
      ! total number of data and for grid square
          h_number(ilat,is,iflag)    = h_number(ilat,is,iflag) + 1
          nhov(is,iflag) = nhov(is,iflag)+1

      ! observation
          h_obs(ilat,is,iflag)           = h_obs(ilat,is,iflag) + obs(i)%obs_dat
          h_obs_rms(ilat,is,iflag)       = h_obs_rms(ilat,is,iflag) + obs(i)%obs_dat*obs(i)%obs_dat

      ! FG - deviation 
          h_fg_dep(ilat,is,iflag)      = h_fg_dep(ilat,is,iflag) + obs(i)%fg_dep
          h_fg_dep_rms(ilat,is,iflag)  = h_fg_dep_rms(ilat,is,iflag) + obs(i)%fg_dep*obs(i)%fg_dep

      ! ANA - deviation
          h_an_dep(ilat,is,iflag)      = h_an_dep(ilat,is,iflag) + obs(i)%an_dep
          h_an_dep_rms(ilat,is,iflag)  = h_an_dep_rms(ilat,is,iflag) + obs(i)%an_dep*obs(i)%an_dep

      ! bias correction
          h_bcor(ilat,is,iflag)       = h_bcor(ilat,is,iflag) + obs(i)%bias_cor
          h_bcor_rms(ilat,is,iflag)   = h_bcor_rms(ilat,is,iflag) + obs(i)%bias_cor*obs(i)%bias_cor

!       END WHERE
      
      ENDDO flag_loop
    ENDDO chan_loop

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE add_hov

SUBROUTINE  out_scatter(rlat,rlon,midtime,in_time,satellite,sensor  ,&
                        isel,mode,obs,surf_typ,n_sat_qc      ,&
                        csr_qi,obs_amv, obs_slmoist          ,&
                        unit1,ierr)
!-------------------------------------------------------------------------------
!
! Description:
!   Writes output to ASCII scatter file.
!
!   Namelist parameters used: 
!
! Method: Loops over channels/levels and writes selected fields to ASCII file
!         for scatter plot output. Different output options depending on mode.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   200010??    Antje Dethof
!            20010626    Niels Bormann: "obs_data" structure
!            20020418    Niels Bormann: Binary scat files for AMVs (for pvwave)
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  CHARACTER (LEN=*), INTENT(IN)  :: &
    mode

  INTEGER, INTENT(IN)   ::  &
    satellite,sensor,midtime,isel(:),unit1,surf_typ,n_sat_qc

  TYPE(obs_data),    INTENT(IN) :: obs(:)
  TYPE(obs_geos_qi), INTENT(IN) :: csr_qi(:)
  TYPE(info_amv), INTENT(IN)    :: obs_amv(:)
  TYPE(info_slmoist), INTENT(IN)    :: obs_slmoist(:)

  REAL, INTENT(IN)::  &
    rlat,rlon     ! lat/lon position of the current set of data

  REAL(KIND=8), INTENT(IN) :: &
    in_time       ! Time of input data record (yyyymmddhh.{mi/60})

  INTEGER, INTENT(OUT)   ::  &
    ierr

  INTEGER     :: &
    day,hh      ,&! day and hour of obs
    ilat        ,&! index in regular lat grid
    ich         ,&! channel index
    unit        ,&! unit index   
    isat_qc(max_satqc) ,&! integer flag for sat_qc
    i           ,&! loop index
    k             ! loop index

  REAL        :: &
    zdat,bcor   ,&! local variable for selected obs, bias correction
    z_fg        ,&! local variable for selected fg departures
    z_an          ! local variable for selected an departures

  CHARACTER(LEN=10) :: cdummy

!-------------------------------------------------------------------------------
! Begin Subroutine out_scatter
!-------------------------------------------------------------------------------
  WRITE(cdummy,'(i10.10)') midtime
  READ(cdummy,'(i8.8,i2.2)') day,hh

  chan_loop: DO i = 1,SIZE(isel)
 !-----------------------------

     unit = unit1 + i

     obs_loop: DO ich = 1,SIZE(obs)
    !-----------------------------
        IF(obs(ich)%level /= isel(i)) CYCLE obs_loop
        ! check if good/selected data in this channel/level
        IF (.not.obs(ich)%l_qc) CYCLE obs_loop

        zdat = obs(ich)%obs_dat
        z_fg = obs(ich)%obs_dat - obs(ich)%fg_dep
        z_an = obs(ich)%obs_dat - obs(ich)%an_dep
        bcor = obs(ich)%bias_cor

        if (data_o3%ipt == iundef)          data_o3%ipt = -9
        if (data_o3%iqc == iundef)          data_o3%iqc = -9
        if (data_o3%cc == iundef)           data_o3%cc = -9

        SELECT CASE (TRIM(mode))
        CASE ('o3','o3knmi','o3msg')
          WRITE(unit,'(I10.10,1x,2F8.2,1x,F8.2,(3(1x,E10.3)),x,I2,x,I5,x,I3,x,I6,x,I3,6(1x,i1))') &
               midtime,rlat,rlon,data_o3%sol_elev,zdat,z_fg,z_an, &
               data_o3%iqc,data_o3%fov ,&
               data_o3%cc,data_o3%cloud_top_pres, data_o3%ipt, &
               obs(ich)%flag%active,obs(ich)%flag%fgrej               ,& ! flag: act, fgrj
               obs(ich)%flag%varqc,obs(ich)%flag%varqc_num            ,& !       varqc
               obs(ich)%flag%blacklisted,obs(ich)%flag%used              ! blackl, used
        CASE ('pwc')
          WRITE(unit,'(I10.10,1x,2F8.2,1x,F8.2,(3(1x,E10.3)),x,I2,x,I5,x,I3,x,I6,x,I3,6(1x,i1))') &
               midtime,rlat,rlon,data_o3%sol_elev,zdat,z_fg,z_an, &
               data_o3%iqc,data_o3%fov ,&
               data_o3%cc,data_o3%cloud_top_pres, data_o3%ipt, &
               obs(ich)%flag%active,obs(ich)%flag%fgrej               ,& ! flag: act, fgrj
               obs(ich)%flag%varqc,obs(ich)%flag%varqc_num            ,& !       varqc
               obs(ich)%flag%blacklisted,obs(ich)%flag%used              ! blackl, used
        CASE ('temp')
          WRITE(unit,'(I10.10,1x,2F8.2,1x,F8.2,(3(1x,E10.3)),x,I2,x,I5,x,I3,x,I6,x,I3,6(1x,i1))') &
               midtime,rlat,rlon,data_o3%sol_elev,zdat,z_fg,z_an, &
               data_o3%iqc,data_o3%fov ,&
               data_o3%cc,data_o3%cloud_top_pres, data_o3%ipt, &
               obs(ich)%flag%active,obs(ich)%flag%fgrej               ,& ! flag: act, fgrj
               obs(ich)%flag%varqc,obs(ich)%flag%varqc_num            ,& !       varqc
               obs(ich)%flag%blacklisted,obs(ich)%flag%used              ! blackl, used
        CASE ('geos')
          IF (sensor == 20) THEN  ! METEOSAT
             isat_qc=0
             WHERE (sat_qc(ich)%l_qc) isat_qc=1



WRITE(unit,'(i10.10,1x,f6.2,1x,f7.2,1x,i1,1x,f4.1,3(1x,f5.1),1x,f5.1,2(1x,f5.1),1x,f5.2,9(1x,i1),f6.2)') &
               NINT(in_time),rlat,rlon,surf_typ,data_tovs%zangle   ,&  ! date,lat,lon,surf,zangle
!              csr_qi(ich)%qi1,csr_qi(ich)%qi2,csr_qi(ich)%qitot   ,&  ! QI1, QI2, QItot
               zdat,z_fg,z_an,obs(ich)%fg_dep-obs(ich)%bias_cor    ,&  ! obs,fg,an,fg_dep_bcor
               csr_qi(ich)%pclear,csr_qi(ich)%pcloud,csr_qi(ich)%stdv ,& ! %clear,%cloud,stdv
               obs(ich)%flag%active,obs(ich)%flag%fgrej               ,& ! flag: act, fgrj
               obs(ich)%flag%varqc,obs(ich)%flag%varqc_num            ,& !       varqc
               obs(ich)%flag%blacklisted,obs(ich)%flag%used           ,& ! blackl, used
               isat_qc(1:3),obs(ich)%bias_cor                            ! satqc 1-3
          ELSE
!ck          ! version to produce one file with all channels
!ck          ! to use: select any one channel for scatter output, to get all four
!ck          isat_qc=0
!ck          WHERE (sat_qc(2)%l_qc) isat_qc=1
!ck          WRITE(unit,'(i10.10,1x,f8.4,1x,f9.4,1x,i1,1x,f4.1,12(1x,f6.2),1x,f5.1,1x,i2)') &
!ck            NINT(in_time),rlat,rlon,surf_typ,data_tovs%zangle   ,&  ! date,lat,lon,surf,zangle
!ck           (obs(k)%obs_dat,obs(k)%obs_dat-obs(k)%fg_dep,obs(k)%fg_dep,k=1,4) ,&
!ck            csr_qi(1)%pclear,isat_qc(5)                            ! same %cl,cc for ch=1-4
             ! version for detailed one channel output per file
             isat_qc=0
             WHERE (sat_qc(ich)%l_qc) isat_qc=1
             WRITE(unit,'(i10.10,1x,f6.2,1x,f7.2,1x,i1,1x,f4.1,3(1x,f5.1),1x,f6.2,3(1x,f5.1),15(1x,i1))') &
!with QI WRITE(unit,'(i10.10,1x,f6.2,1x,f7.2,1x,i1,1x,f4.1,3(1x,f5.1),3(1x,f5.1),1x,f5.2,2(1x,f5.1),15(1x,i1))') &
                NINT(in_time),rlat,rlon,surf_typ,data_tovs%zangle   ,&  ! date,lat,lon,surf,zangle
!with QI        csr_qi(ich)%qi1,csr_qi(ich)%qi2,csr_qi(ich)%qitot   ,&  ! QI1, QI2, QItot
                zdat,z_fg,z_an,obs(ich)%fg_dep-obs(ich)%bias_cor    ,&  ! obs,fg,an,fg_dep_bcor
                csr_qi(ich)%pclear,csr_qi(ich)%pcloud,csr_qi(ich)%stdv ,& ! %clear,%cloud,stdv
                obs(ich)%flag%active,obs(ich)%flag%fgrej               ,& ! flag: act, fgrj
                obs(ich)%flag%varqc,obs(ich)%flag%varqc_num            ,& !       varqc
                obs(ich)%flag%blacklisted,obs(ich)%flag%used           ,& ! blackl, used
                isat_qc(1:3)                                              ! satqc 1-3
          ENDIF
        CASE('noaa','dmsp','airs','ears','pacrars')
          WRITE(unit,'(i8.8,1x,i2.2,1x,f6.2,1x,f7.2,i3,(5(1x,f8.3)),7i2)') &
               day,hh,rlat,rlon,surf_typ,      &
               zdat,z_fg,z_an,zdat-bcor,obs(ich)%fg_dep-bcor    ,&
               obs(ich)%flag%active,obs(ich)%flag%fgrej,&
               obs(ich)%flag%varqc,obs(ich)%flag%varqc_num      ,&
               obs(ich)%flag%blacklisted,obs(ich)%flag%used     ,&  ! blackl, used
               sat_qc(ich)%l_qc(1)
!         WRITE(unit,'(i10.10,1x,f6.2,1x,f7.2,i3,1x,i2,(4(1x,f8.3)),6i2)') &
!              NINT(in_time),rlat,rlon,surf_typ,data_tovs%iscan_pos     ,&
!              zdat,z_fg,bcor,obs(ich)%fg_dep                           ,&
!              sat_qc(ich)%l_qc(1)
!         Version with all channels in one file
!         WRITE(unit,'(2f8.2,i4,i4,/,19(i3,2f8.3,i3,/))') &
!              rlat,rlon,surf_typ,data_tovs%iscan_pos      ,&
!              (k,obs(k)%obs_dat,obs(k)%fg_dep,sat_qc(k)%l_qc(1),k=1,SIZE(obs))
        CASE('amv_speed','amv_dir','amv_u','amv_v','amv_vd',&
         &   'dbamv_speed','dbamv_dir','dbamv_u','dbamv_v','dbamv_vd')
          WRITE(unit) 413,sensor, 40-20*obs(ich)%flag%used,  &
             INT(midtime/100), MOD(midtime,100)*10000, &
            rlat,rlon,obs_amv(ich)%p/100.,obs_amv(ich)%u,obs_amv(ich)%v,  &
            obs_amv(ich)%ff,obs_amv(ich)%dd,obs_amv(ich)%qi,         &
            obs_amv(ich)%mod_u,obs_amv(ich)%mod_v,    &
            obs_amv(ich)%mod_ff,obs_amv(ich)%mod_dd,    &
            obs_amv(ich)%tb
        CASE('slmoist')
          WRITE(unit,'(i8.8,1x,i2.2,1x,f6.2,1x,f7.2,1x,i2,(2(1x,f8.3)),6i2)') &
               day,hh,rlat,rlon, obs_slmoist(ich)%cellno,  &
               zdat,obs(ich)%fg_dep   ,&
               obs(ich)%flag%active,obs(ich)%flag%fgrej,&
               obs(ich)%flag%varqc,obs(ich)%flag%varqc_num      ,&
               obs(ich)%flag%blacklisted,obs(ich)%flag%used       ! blackl, used
        END SELECT

   ENDDO obs_loop

 ENDDO chan_loop

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE out_scatter

! Module procedure for output of averages of data+departures on geo grid
!-------------------------------------------------------------------------------
SUBROUTINE out_geo_nc(file_nc,satellite,sensor,codetype,expver       ,&
                   lgeo_tslot,begintime,midtime,endtime              ,&
                   nselect,isel_chan,nflag,isel_f                    ,&
                   lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor        ,&
                   lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms,&
                   ierr)
!-------------------------------------------------------------------------------
!
! Description:
!   Ouput of the mean fields on a geographical grid to a prepared netCDF file.
!   The netCDF file is opened, its content cheked versus the specifications 
!   (selections) of the current run. Fields are only updated if the file and 
!   current specifications are compatible.
!   Note:
!   The fields are NOT normalized here to allow continuous updating. Nomalization
!   is done with a separate program (sat_nomalize_geo.f90).
!
! Author : Christina K"opken, stc
!
! History:
! Version    Date       Name
! ---------- ---------- ----
!            20001208   Christina K"opken, initial version.
!            20011108   Niels Bormann: More flexible time interval
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
! 1. Call variables
!-------------------------------------------------------------------------------
  CHARACTER (LEN=*), INTENT(IN) :: &
    expver      ,&! experiment ID
    file_nc       ! netCDF file name (output file)

  LOGICAL, INTENT(IN)   ::  &
    lgeo_tslot    ,&  ! switch for separate geo mean fields for each monitoring
                      ! slot (e.g. hourly, 3 hourly...)
    lgeo_obs,lgeo_fg_dep,lgeo_an_dep  ,&  ! switches for individual fields
    lgeo_bcor                         ,&
    lgeo_obs_rms,lgeo_fg_rms          ,&
    lgeo_an_rms,lgeo_bcor_rms

  INTEGER, INTENT(IN)   ::  &
    midtime                    ,&! Mid time of monitoring interval
    begintime                  ,&! Begin time (yyyymmddhh) of monitoring interval
    endtime                    ,&! End-time (yyyymmddhh) of monitoring interval
    satellite, sensor, codetype,&! instrument identification
    nselect,isel_chan(nselect) ,&! number and indicators of selecte channels/levels
    nflag,isel_f(nflag)       ! number and indicators of selected flags

  INTEGER, INTENT(OUT)  ::  ierr  ! error flag

! 2. Local variables
!-------------------------------------------------------------------------------
  INTEGER       :: &
    i,if,j,k,ich  ,&! loop indices
    date_start      ! first date (time_start) in netCDF file/means

  REAL, DIMENSION(:,:,:,:), ALLOCATABLE    ::  &
    a_number    ,&! arrays for the mean and rms fields per channel/flag/lat/lon
    a_obs       ,&!
    a_fg_dep    ,&!
    a_an_dep    ,&!
    a_bcor      ,&!
    a_obs_rms   ,&!
    a_fg_dep_rms,&!
    a_an_dep_rms,&!
    a_bcor_rms    !

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    time          ! array for updated times (used in the mean values)

  CHARACTER (LEN=250) :: &
    text1         ! test string 

  CHARACTER (LEN=10)   :: chour=' '
  CHARACTER (LEN=10)   :: ctext=' '

! 3. Variables for netCDF
!-----------------------
  INTEGER       :: &
    ncid        ,&! current file unit
    iret        ,&! return code
    ndims       ,&! # of global dimensions in netCDF file
    nvars       ,&! # of ariables in netCDF file
    natts       ,&! # of global attributes
    recdim      ,&! record dimension
    nrec        ,&! position of current new record (in time string)

    nvatts      ,&! # of attributes assoc to given var
    nvdims      ,&! # of variable dimensions
    dimsiz      ,&! array holding dimension sizes

    attype      ,&! netCDF attribute type
    attlen      ,&! attribute length

    varid       ,&! variable handle
    vartyp      ,&! netCDF variable type
    varid_chan=-1      ,&! pointer to stored channel array
    varid_t=-1         ,&! pointer to times array
    varid_ntot=-1      ,&! pointer to totl number of data array
    varid_num=-1       ,&! pointer to grid with number of data
    varid_obs=-1       ,&! pointer to grid with obs
    varid_fg_dep=-1    ,&! pointer to grid with FG departures
    varid_an_dep=-1    ,&! pointer to grid with analysis departures    
    varid_bcor=-1      ,&! pointer to grid with bias cirrections
    varid_obs_rms=-1   ,&! pointer to grid with rms of obs
    varid_fg_rms=-1    ,&! pointer to grid with rms of FG departures
    varid_an_rms=-1    ,&! pointer to grid with rms of analysis departures
    varid_bcor_rms=-1  ,&! pointer to grid with rms of bias cirrections

    varsize_t          ,&! dimension of array with times
    varsize_lon        ,&! dimension of array with longitudes
    varsize_lat        ,&! dimension of array with latitudes
    varsize_nchan      ,&! dimension of array with channels
    varsize_flag       ,&! dimension of array with flags
    ival1(nselect+nflag) ! dummy array for reading integers from netCDF file

  INTEGER, ALLOCATABLE     :: &
    start(:)    ,&! indices for start of each dimension of the 3D field arrays
    count(:)      ! size of each of the dimensionss of the 3D field arrays

  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions

  REAL   :: &
    miss_nc   ,&! default value in netCDF file
    rval1       ! dummy array for reading reals from netCDF file

  CHARACTER (LEN=31) :: &
    attnam    ,&! attribute name
    varnam    ,&! variable names
    dimnam      ! dimension names

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text        ! text data area

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval        ! numerical data area

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    ival        ! numerical data area

!-------------------------------------------------------------------------------
! Begin Subroutine out_geo_nc
!-------------------------------------------------------------------------------
  PRINT *,'Begin of out_geo_nc.f90'

  ierr = 0
!-------------------------------------------------------------------------------
! Section 1:  Open netCDF file and read global info
!             Get number of dimensions, variables, and read global attributes.
!             Check grid and selected channels and flags of the field
!-------------------------------------------------------------------------------

  PRINT *
  PRINT *,'Use geo means netCDF file :',file_nc

  iret = nf_open(file_nc,nf_write,ncid)
  IF(iret /= nf_noerr) CALL check_err(iret)

  iret=nf_inq(ncid,ndims,nvars,natts,recdim)
  DO j=1,natts

    iret=nf_inq_attname(ncid,NF_GLOBAL,j,attnam)       ! Get attribute names.
    iret=nf_inq_atttype(ncid,NF_GLOBAL,attnam,attype)  ! Get attribute types
    iret=nf_inq_attlen(ncid,NF_GLOBAL,attnam,attlen)   ! Get attribute lengths

! read a global attribute
    ival1 = iundef
    rval1 = rundef
    IF (attype.eq.2) THEN                                 ! charater attr. type
      allocate(text(attlen))
      iret=nf_get_att_text(ncid,NF_GLOBAL,attnam,text)
      PRINT *,attnam,(text(k),k=1,attlen)
      DO k=1,attlen
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
      PRINT *,attnam,(ival(k),k=1,attlen)
      IF (attlen > nselect+nflag) THEN
         CALL EXIT(1)
      ENDIF
      ival1(1:attlen)=ival(1:attlen)
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
      rval1=rval(1)
      deallocate(rval)
    ENDIF

! check file contents (satellite, sensor, grid position, size)
    IF (attnam == 'satellite' .and. satellite /= ival1(1)) THEN
       PRINT*, 'OUT_GEO_NC: Wrong satellite in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'sensor' .and. sensor /= ival1(1)) THEN
       PRINT*, 'OUT_GEO_NC: Wrong sensor in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'codetype' .and. codetype /= ival1(1)) THEN
       PRINT*, 'OUT_GEO_NC: Wrong codetype in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'expver' .and. TRIM(expver) /= text1(1:attlen)) THEN
      PRINT*, 'OUT_GEO_NC: Wrong expver in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'lon_west'.and. rwest /= rval1) THEN
      PRINT*, 'OUT_GEO_NC: Wrong western longitude in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'lat_north' .and. rnorth /= rval1) THEN
      PRINT*, 'OUT_GEO_NC: Wrong northern latitude in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'del_lon'.and. dlon /= rval1) THEN
      PRINT*, 'OUT_GEO_NC: Wrong longitude resolution in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'del_lat'.and. dlat /= rval1) THEN
      PRINT*, 'OUT_GEO_NC: Wrong latitude resolution in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'nlon'.and. nlon /= ival1(1)) THEN
      PRINT*, 'OUT_GEO_NC: Wrong number of longitude lines in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'nlat'.and. nlat /= ival1(1)) THEN
      PRINT*, 'OUT_GEO_NC: Wrong number of latitude lines in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'channels') THEN
      ierr=0
      IF (attlen /= nselect) ierr=ierr+1
      DO i=1,attlen
         IF (isel_chan(i) /= ival1(i)) ierr=ierr+1
      ENDDO
        PRINT *, 'Channels in netCDF : ',ival1(1:attlen)
        PRINT *, 'Channels in program: ',isel_chan(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_GEO_NC: Wrong channels/order in netCDF file grid'
        PRINT *, 'In netCDF : ',ival1(1:attlen)
        PRINT *, 'In program: ',isel_chan(1:attlen)
        CALL EXIT(1)  
      ENDIF
    ELSEIF (attnam == 'nflag'.and. nflag /= ival1(1)) THEN
       PRINT*, 'OUT_GEO_NC: Wrong number of flag types in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'flag_types') THEN
      ierr=0
      IF (attlen /= nflag) ierr=ierr+1
      DO i=1,attlen
         IF (isel_f(i) /= ival1(i)) ierr=ierr+1
      ENDDO
        PRINT *, 'Flags in netCDF : ',ival1(1:attlen)
        PRINT *, 'Flags in program: ',isel_f(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_GEO_NC: Wrong flag order in netCDF file'
        PRINT *, 'In netCDF : ',ival1(1:attlen)
        PRINT *, 'In program: ',isel_f(1:attlen)
        CALL EXIT(1)  
      ENDIF
    ELSEIF (attnam == 'date_start') THEN
      IF (midtime < ival1(1)) THEN
          PRINT *,'OUT_GEO_NC: Current date earlier than initial date '
          PRINT *,'Initial date in netCDF : ',ival1(1), '  here: ',midtime
          CALL EXIT(1)  
      ENDIF
    ELSEIF (attnam == 'hour_of_day') THEN
      WRITE(chour,'(I2.2,"-",I2.2," UTC")') begintime-INT(begintime/100)*100,&
        endtime - INT(endtime/100)*100
      IF (lgeo_tslot .and. text1(1:attlen) /= TRIM(chour)) ierr=1
      IF (.not.lgeo_tslot .and. text1(1:attlen) /= 'all')  ierr=1
      IF (ierr == 1) THEN
         PRINT *,'OUT_GEO_NC: Hour in netCDF file is not the hour treated here !'
         PRINT *,'In netCDF : ',ctext, '  here: ', TRIM(chour)
         CALL EXIT(1) 
      ENDIF
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: Get variable names, set pointers to the fields
!            Check variable types and dimensions
!-------------------------------------------------------------------------------
!  PRINT *
!  PRINT *,'Read variables names and check that fields have identical dimensions'

! set dimension sizes, used then for cheking that all fields have the
! same dimensions
  varsize_lon=-1
  varsize_lat=-1
  varsize_nchan=-1
  varsize_flag=-1

  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

! get pointers and dimensions of the variables/field arrays
    IF(varnam == 'date' ) THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_GEO_NC: Error in dimension of time array'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_t=varid
      varsize_t=dimsiz
    ELSEIF(varnam == 'num_tot' ) THEN
      IF (nvdims /= 3 ) THEN
         PRINT*, 'OUT_GEO_NC: Error in dimension of total number of data array'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims(j),dimnam,dimsiz)
      varid_ntot=varid             ! size equals varsize_t*varsize_nchan
    ELSEIF(varnam /= 'lon' .and. varnam /= 'lat' .and. varnam /= 'nchan' .and. varnam /= 'flag') THEN
      IF (nvdims /= 4 ) THEN
         PRINT*, 'OUT_GEO_NC: Wrong number of dimension of geo arrays (1)'
         CALL EXIT(1)
      ENDIF
      DO j=1,nvdims
         iret=nf_inq_dim(ncid,vdims(j),dimnam,dimsiz)
         IF (dimnam == 'lon' .and. j== 4)   varsize_lon=dimsiz
         IF (dimnam == 'lat' .and. j== 3)   varsize_lat=dimsiz
	 IF (dimnam == 'nchan'.and. j== 2)  varsize_nchan=dimsiz
         IF (dimnam == 'flag' .and. j== 1)  varsize_flag=dimsiz
      ENDDO
! check that dimensions of the different fields are as in current run
      IF (varsize_lon /= nlon .or. varsize_lat /= nlat .or.  &
          varsize_nchan /= nselect .or. varsize_flag /= nflag) THEN
          PRINT*, 'OUT_GEO_NC: Error in dimension of geo array '
          CALL EXIT(1)
      ENDIF
! assign pointers to fields
      IF(varnam == 'number' ) THEN
         varid_num=varid
! get missing data value
         iret=nf_get_att_real(ncid,varid_num,'missing_value',miss_nc)
!         PRINT *,'Missing data value from field ''number'' :',miss_nc
      ENDIF
      IF(varnam == 'obs' ) varid_obs=varid
      IF(varnam == 'fg_dep' ) varid_fg_dep=varid
      IF(varnam == 'an_dep' ) varid_an_dep=varid
      IF(varnam == 'bcor' ) varid_bcor=varid
      IF(varnam == 'obs_stdv' ) varid_obs_rms=varid
      IF(varnam == 'fg_stdv' ) varid_fg_rms=varid
      IF(varnam == 'an_stdv' ) varid_an_rms=varid
      IF(varnam == 'bcor_stdv' ) varid_bcor_rms=varid
!     PRINT *,'Field found/pointer : ',varnam,varid
    ENDIF

  ENDDO varid_loop

  IF (varid_num == -1) THEN
     PRINT *,'OUT_GEO_NC: Error : No field containing number of obs found ...'
     CALL EXIT(1)  
  ELSEIF (varid_t == -1) THEN
     PRINT *,'OUT_GEO_NC: Error : No field with time information found ... '
     CALL EXIT(1)  
  ENDIF

! check selection of fields
  ierr = 0
  IF ((lgeo_obs.and.varid_obs==-1) .or. (.not.lgeo_obs.and.varid_obs/=-1)) ierr=1
  IF ((lgeo_fg_dep.and.varid_fg_dep==-1) .or. &
       (.not.lgeo_fg_dep.and.varid_fg_dep/=-1)) ierr=1
  IF ((lgeo_an_dep.and.varid_an_dep==-1) .or. &
       (.not.lgeo_an_dep.and.varid_an_dep/=-1)) ierr=1
  IF ((lgeo_bcor.and.varid_bcor==-1) .or. &
       (.not.lgeo_bcor.and.varid_bcor/=-1)) ierr=1
  IF ((lgeo_obs_rms.and.varid_obs_rms==-1) .or. &
       (.not.lgeo_obs_rms.and.varid_obs_rms/=-1)) ierr=1
  IF ((lgeo_fg_rms.and.varid_fg_rms==-1) .or. &
       (.not.lgeo_fg_rms.and.varid_fg_rms/=-1)) ierr=1
  IF ((lgeo_an_rms.and.varid_an_rms==-1) .or. &
       (.not.lgeo_an_rms.and.varid_an_rms/=-1)) ierr=1
  IF ((lgeo_bcor_rms.and.varid_bcor_rms==-1) .or. &
       (.not.lgeo_bcor_rms.and.varid_bcor_rms/=-1)) ierr=1
  IF (ierr /= 0) THEN
     PRINT *,'OUT_GEO_NC: Selection of fields does not correspond to netCDF file !'
     PRINT *,'OUT_GEO_NC: Check setting lgeo_... with header of *.nc file (ncdump file.nc)'
     CALL EXIT(1)  
  ENDIF

  
!-------------------------------------------------------------------------------
! Section 3: Read and update time field 
!            Check that current time is larger than last
!            Check that correct hour is in file
!-------------------------------------------------------------------------------
! Look at time things...
  ALLOCATE(time(varsize_t+1)      , STAT = iret )   ; ierr=ierr+iret
  IF (ierr /= 0) THEN
    PRINT*, 'OUT_GEO_NC: Error in allocating time array'
    CALL EXIT(1)
  ENDIF

! read and check time
  IF(varsize_t > 0) THEN
    ALLOCATE(ival(varsize_t)        , STAT = iret )   ; ierr=ierr+iret
    iret=nf_get_var_int(ncid, varid_t, ival)
    PRINT*, midtime, varsize_t

    IF (midtime <= ival(varsize_t)) THEN
      PRINT *,'OUT_GEO_NC: Current date not later than last one in running mean !'
      PRINT *,'OUT_GEO_NC: Last date in netCDF : ',ival(varsize_t), '  here: ',midtime

      CALL EXIT(1) 
    ENDIF
    time(1:varsize_t) = ival(1:varsize_t)
  ENDIF
! update time and store back
  nrec=varsize_t+1
  time(nrec) = midtime
!  PRINT *,'Updated times in netCDF file :',(time(i),i=1,nrec)

  ALLOCATE(start(1))
  ALLOCATE(count(1))
  start(1)=1
  count(1)=nrec

  iret = nf_put_vara_int(ncid,varid_t,start,count,time)
  call check_err(iret)

  DEALLOCATE(start)
  DEALLOCATE(count)
  IF(ALLOCATED(ival)) DEALLOCATE(ival)
  DEALLOCATE(time)


!-------------------------------------------------------------------------------
! Section 3a: Update field for total number of data per time (and chan)
!-------------------------------------------------------------------------------

  ALLOCATE(start(3))
  ALLOCATE(count(3))
  start(1)=1
  start(2)=1
  start(3)=nrec
  count(1)=nflag
  count(2)=nselect
  count(3)=1

  iret=nf_put_vara_int(ncid,varid_ntot,start,count,ngeo)
  call check_err(iret)

  DEALLOCATE(start)
  DEALLOCATE(count)

!-------------------------------------------------------------------------------
! Section 4: Read fields 
!-------------------------------------------------------------------------------

  ALLOCATE(start(4))
  ALLOCATE(count(4))

!  PRINT *
!  PRINT *,'Read data fields '

  ALLOCATE(a_obs(nflag,nselect,nlat,nlon)         , STAT = iret )   ; ierr=ierr+iret
  a_obs = 0.
  ALLOCATE(a_fg_dep(nflag,nselect,nlat,nlon)      , STAT = iret )   ; ierr=ierr+iret
  a_fg_dep = 0.
  ALLOCATE(a_an_dep(nflag,nselect,nlat,nlon)      , STAT = iret )   ; ierr=ierr+iret
  a_an_dep = 0.
  ALLOCATE(a_bcor(nflag,nselect,nlat,nlon)        , STAT = iret )   ; ierr=ierr+iret
  a_bcor = 0.
  ALLOCATE(a_obs_rms(nflag,nselect,nlat,nlon)     , STAT = iret )   ; ierr=ierr+iret
  a_obs_rms = 0.
  ALLOCATE(a_fg_dep_rms(nflag,nselect,nlat,nlon)  , STAT = iret )   ; ierr=ierr+iret
  a_fg_dep_rms = 0.
  ALLOCATE(a_an_dep_rms(nflag,nselect,nlat,nlon)  , STAT = iret )   ; ierr=ierr+iret
  a_an_dep_rms = 0.
  ALLOCATE(a_bcor_rms(nflag,nselect,nlat,nlon)    , STAT = iret )   ; ierr=ierr+iret
  a_bcor_rms = 0.
  ALLOCATE(a_number(nflag,nselect,nlat,nlon)      , STAT = iret )   ; ierr=ierr+iret
  a_number = 0.
  IF (ierr /= 0) THEN
     PRINT*, 'OUT_GEO_NC: Error in allocating fields'
     CALL EXIT(1)
  ENDIF

  start(1)=1
  start(2)=1
  start(3)=1
  start(4)=1
  count(1)=nflag
  count(2)=nselect
  count(3)=nlat
  count(4)=nlon

! read the required fields
  iret=nf_get_var_real(ncid, varid_num, a_number)
  IF (lgeo_obs)     iret=nf_get_var_real(ncid, varid_obs, a_obs)
  IF (lgeo_fg_dep)  iret=nf_get_var_real(ncid, varid_fg_dep, a_fg_dep)
  IF (lgeo_an_dep)  iret=nf_get_var_real(ncid, varid_an_dep, a_an_dep)
  IF (lgeo_bcor)    iret=nf_get_var_real(ncid, varid_bcor, a_bcor)
  IF (lgeo_obs_rms) iret=nf_get_var_real(ncid, varid_obs_rms, a_obs_rms)
  IF (lgeo_fg_rms)  iret=nf_get_var_real(ncid, varid_fg_rms, a_fg_dep_rms)
  IF (lgeo_an_rms)  iret=nf_get_var_real(ncid, varid_an_rms, a_an_dep_rms)
  IF (lgeo_bcor_rms)iret=nf_get_var_real(ncid, varid_bcor_rms, a_bcor_rms)

!-------------------------------------------------------------------------------
! Section 5: Update the averages
!-------------------------------------------------------------------------------

  WHERE (a_number == miss_nc)
    a_number     = 0.
    a_obs        = 0.
    a_fg_dep     = 0.
    a_an_dep     = 0.
    a_bcor       = 0.
    a_obs_rms    = 0.
    a_fg_dep_rms = 0.
    a_an_dep_rms = 0.
    a_bcor_rms   = 0.
  ENDWHERE
   
!   PRINT *,MAXVAL(g_number),MINVAL(g_number)
!   PRINT *,MAXVAL(g_obs),MINVAL(g_obs)
!   PRINT *,MAXVAL(g_fg_dep),MINVAL(g_fg_dep)
!   PRINT *,MAXVAL(g_an_dep),MINVAL(g_an_dep)
!   PRINT *,MAXVAL(g_bcor),MINVAL(g_bcor)
!   PRINT *,MAXVAL(g_obs_rms),MINVAL(g_obs_rms)
!   PRINT *,MAXVAL(g_an_dep_rms),MINVAL(g_an_dep_rms)
!   PRINT *,MAXVAL(g_fg_dep_rms),MINVAL(g_fg_dep_rms)
!   PRINT *,MAXVAL(g_bcor_rms),MINVAL(g_bcor_rms)

   DO if=1, nflag
    a_obs(if,:,:,:)        = a_obs(if,:,:,:)        + g_obs(isel_f(if),:,:,:)
    a_fg_dep(if,:,:,:)     = a_fg_dep(if,:,:,:)     + g_fg_dep(isel_f(if),:,:,:)
    a_an_dep(if,:,:,:)     = a_an_dep(if,:,:,:)     + g_an_dep(isel_f(if),:,:,:)
    a_bcor(if,:,:,:)       = a_bcor(if,:,:,:)       + g_bcor(isel_f(if),:,:,:)
    a_obs_rms(if,:,:,:)    = a_obs_rms(if,:,:,:)    + g_obs_rms(isel_f(if),:,:,:)
    a_fg_dep_rms(if,:,:,:) = a_fg_dep_rms(if,:,:,:) + g_fg_dep_rms(isel_f(if),:,:,:)
    a_an_dep_rms(if,:,:,:) = a_an_dep_rms(if,:,:,:) + g_an_dep_rms(isel_f(if),:,:,:)
    a_bcor_rms(if,:,:,:)   = a_bcor_rms(if,:,:,:)   + g_bcor_rms(isel_f(if),:,:,:)
    a_number(if,:,:,:)     = a_number(if,:,:,:)     + g_number(isel_f(if),:,:,:)
   ENDDO

!   PRINT *,MAXVAL(a_number),MINVAL(a_number)
!   PRINT *,MAXVAL(a_obs),MINVAL(a_obs)
!   PRINT *,MAXVAL(a_fg_dep,MINVAL(a_fg_dep)
!   PRINT *,MAXVAL(a_an_dep),MINVAL(a_an_dep)
!   PRINT *,MAXVAL(a_bcor),MINVAL(a_bcor)
!   PRINT *,MAXVAL(a_obs_rms),MINVAL(a_obs_rms)
!   PRINT *,MAXVAL(a_an_dep_rms),MINVAL(a_an_dep_rms)
!   PRINT *,MAXVAL(a_fg_dep_rms),MINVAL(a_fg_dep_rms)
!   PRINT *,MAXVAL(a_bcor_rms),MINVAL(a_bcor_rms)

  WHERE (a_number < 1.)
    a_number     = miss_nc
    a_obs        = miss_nc
    a_fg_dep     = miss_nc
    a_an_dep     = miss_nc
    a_bcor       = miss_nc
    a_obs_rms    = miss_nc
    a_fg_dep_rms = miss_nc
    a_an_dep_rms = miss_nc
    a_bcor_rms   = miss_nc
  ENDWHERE

!   PRINT *,MAXVAL(a_number),MINVAL(a_number)
!   PRINT *,MAXVAL(a_obs),MINVAL(a_obs)
!   PRINT *,MAXVAL(a_fg_dep,MINVAL(a_fg_dep)
!   PRINT *,MAXVAL(a_an_dep),MINVAL(a_an_dep)
!   PRINT *,MAXVAL(a_bcor),MINVAL(a_bcor)
!   PRINT *,MAXVAL(a_obs_rms),MINVAL(a_obs_rms)
!   PRINT *,MAXVAL(a_an_dep_rms),MINVAL(a_an_dep_rms)
!   PRINT *,MAXVAL(a_fg_dep_rms),MINVAL(a_fg_dep_rms)
!   PRINT *,MAXVAL(a_bcor_rms),MINVAL(a_bcor_rms)
!-------------------------------------------------------------------------------
! Section 5: Write updated fields to netCDF file
!-------------------------------------------------------------------------------

!  PRINT *,'Write back updated fields'
  start(1)=1
  start(2)=1
  start(3)=1
  start(4)=1
  count(1)=nflag
  count(2)=nselect
  count(3)=nlat
  count(4)=nlon

! write the fields
  iret=nf_put_vara_real(ncid, varid_num, start, count, a_number)
  call check_err(iret)  
  IF (lgeo_obs) THEN
    iret=nf_put_vara_real(ncid, varid_obs, start, count, a_obs)
    call check_err(iret)
  ENDIF
  IF (lgeo_fg_dep) THEN
    iret=nf_put_vara_real(ncid, varid_fg_dep, start, count, a_fg_dep)
    call check_err(iret)
  ENDIF
  IF (lgeo_an_dep) THEN
    iret=nf_put_vara_real(ncid, varid_an_dep, start, count, a_an_dep)
    call check_err(iret)
  ENDIF
  IF (lgeo_bcor) THEN
    iret=nf_put_vara_real(ncid, varid_bcor, start, count, a_bcor)
    call check_err(iret)
  ENDIF
  IF (lgeo_obs_rms) THEN
    iret=nf_put_vara_real(ncid, varid_obs_rms, start, count, a_obs_rms)
    call check_err(iret)
  ENDIF
  IF (lgeo_fg_rms) THEN
    iret=nf_put_vara_real(ncid, varid_fg_rms, start, count, a_fg_dep_rms)
    call check_err(iret)
  ENDIF
  IF (lgeo_an_rms) THEN
    iret=nf_put_vara_real(ncid, varid_an_rms, start, count, a_an_dep_rms)
    call check_err(iret)
  ENDIF
  IF (lgeo_bcor_rms) THEN
    iret=nf_put_vara_real(ncid, varid_bcor_rms, start, count, a_bcor_rms)
    call check_err(iret)
  ENDIF

  DEALLOCATE(start)
  DEALLOCATE(count)
!-------------------------------------------------------------------------------
! Section 6: close file
!-------------------------------------------------------------------------------
  PRINT *,'Geo netCDF updated'
  PRINT *
  iret = nf_close(ncid)
  call check_err(iret)

  ierr = iret

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE out_geo_nc

SUBROUTINE out_hov_nc(file_nc,satellite,sensor,codetype,expver       ,&
                   tslot_h,midtime,nselect,isel_chan,nflag,isel_flag ,&
                   lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor        ,&
		   lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms,&
                   ierr)
!-------------------------------------------------------------------------------
!
! Description:
! Program for writing a new time slice to a netCDF file

! Namelist parameters used: 
!
! Method: Open netcdf file, check attributes, get variables and dimensions,
!         uptdate the file.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
!            200010??   Antje Dethof
!            20011108   Niels Bormann: More flexible time interval
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE


!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
! 1. Call variables
!-------------------------------------------------------------------------------
  CHARACTER (LEN=*), INTENT(IN) :: &
    expver      ,&! experiment ID
    file_nc

  LOGICAL, INTENT(IN)   ::  &
    lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor,&
    lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms     

  INTEGER, INTENT(IN)   ::  &
    tslot_h,midtime           ,&
    nselect,isel_chan(nselect),&
    nflag,isel_flag(nflag)    ,&
    satellite, sensor, codetype 

  INTEGER, INTENT(OUT)  ::  ierr

! 2. Local variables
!-------------------------------------------------------------------------------
  INTEGER    ::           &
    unit                 ,&! current file unit
    imm,idd,ihh          ,&! month, hour, day to be treated
    ival1(nselect+nflag) ,&! 
    i,if,j,ich                ! loop index
    
  INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: &
    a_number      ! array for the number of obs per lat/channel/flag
    
  REAL, DIMENSION(:,:,:), ALLOCATABLE    ::  &
    a_obs       ,&! arrays for the mean and rms fields per lat/channel/flag
    a_fg_dep    ,&!
    a_an_dep    ,&!
    a_bcor      ,&!
    a_obs_rms   ,&!
    a_fg_dep_rms,&!
    a_an_dep_rms,&!
    a_bcor_rms    !
  
  INTEGER :: &
    iret           ,&! read code
    ncid           ,&! netCDF file handle
    ndims          ,&! # of dimensions
    nvars          ,&! # of variables
    natts          ,&! # of attributes
    recdim         ,&! record dimension
    varid             ,&! variable handle
    varid_t=-1        ,&! variable handle
    varid_lev=-1      ,&! variable handle
    varid_flag=-1     ,&! variable handle
    varid_lat=-1      ,&! variable handle
    varid_date=-1     ,&! variable handle
    varid_num=-1      ,&! variable handle
    varid_obs=-1      ,&! variable handle
    varid_fg_dep=-1   ,&! variable handle
    varid_an_dep=-1   ,&! variable handle
    varid_bcor=-1     ,&! variable handle
    varid_obs_rms=-1  ,&! variable handle
    varid_fg_rms=-1   ,&! variable handle
    varid_an_rms=-1   ,&! variable handle
    varid_bcor_rms=-1 ,&! variable handle
    vartyp         ,&! netCDF variable type
    var_size       ,&! variable handle
    varsize_t      ,&! variable handle
    varsize_lev    ,&! variable handle
    varsize_flag   ,&! variable handle
    varsize_lat    ,&! variable handle
    varsize_date   ,&! variable handle
    nvatts         ,&! # of attributes assoc to given var
    nvatts_t       ,&! # of attributes assoc to given var
    nvatts_flag    ,&! # of attributes assoc to given var
    dimsiz         ,&! array holding dimension sizes
    nvdims         ,&! # of variable dimensions
    attype         ,&! netCDF attribute type
    attlen         ,&! attribute length
    time_start     ,&! index where first time value will be written 
    time_count     ,&! number of indices selected along the time dimension
    nrec           ,&! new length of time dimension
    nlat_h         ,&! number of latitude lines in Hovmoeller grid (=180/dlat_h)
    dtime          ,&!
    time_new       ,&! 
    yy1,yy2        ,&! variable for year
    mm1,mm2        ,&! variable for month
    dd1,dd2        ,&! variable for day
    hh1,hh2        ,&! variable for hour
    starttime      ,&! variable for starttime yyyymmddhh
    k                ! loop indices
 
  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions

  CHARACTER (LEN=31) :: &
    dimnam  ,&!array holding dimension names
    varnam  ,&!array holding variable names
    attnam    !array holding dimension sizes

  CHARACTER (LEN=250) :: &
    text1     

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text    ! character data area

  REAL :: &
    miss_nc ,&! default value in netCDF file
    rval1

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval    ,&! numerical data area  
    field     ! data

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    ival    ,&! numerical data area
    start   ,&! vector specifying where first data values will be written
    count     ! vector specifying the number of indices selected along
              ! each dimension

!-------------------------------------------------------------------------------
! Begin Subroutine out_hov_nc
!-------------------------------------------------------------------------------
  PRINT*,'Begin of out_hov_nc.f90'
  PRINT *,'netcdf file :',TRIM(file_nc)
  nlat_h=INT(180/dlat_h)  ! number of latitude lines in grid (=180/dlat_h)
  ierr = 0

!-------------------------------------------------------------------------------
! Section 1: open netCDF file, Inquire about the global attributes
!            and carry out checks.
!-------------------------------------------------------------------------------
  iret = nf_open(TRIM(file_nc),nf_write,ncid)
  IF(iret /= nf_noerr) CALL check_err(iret)

  iret=nf_inq(ncid,ndims,nvars,natts,recdim)

  DO j=1,natts
    iret=nf_inq_attname(ncid,NF_GLOBAL,j,attnam)       ! Get attribute names.
    iret=nf_inq_atttype(ncid,NF_GLOBAL,attnam,attype)  ! Get attribute types
    iret=nf_inq_attlen(ncid,NF_GLOBAL,attnam,attlen)   ! Get attribute lengths
! read a global attribute
    ival1 = iundef
    rval1 = rundef
    IF (attype.eq.2) THEN                                 ! charater attr. type
      allocate(text(attlen))
      iret=nf_get_att_text(ncid,NF_GLOBAL,attnam,text)
!      PRINT *,attnam,(text(k),k=1,attlen)
      DO k=1,attlen
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
!      PRINT *,attnam,(ival(k),k=1,attlen)
      IF (attlen > nselect+nflag ) THEN
         PRINT*, 'OUT_HOV_NC: problem ival1: attlen larger nchan'
         CALL EXIT(1)
      ENDIF
      ival1(1:attlen)=ival(1:attlen)
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
!      PRINT *,attnam,(rval(k),k=1,attlen)
      rval1=rval(1)
      deallocate(rval)
    ENDIF

! check file contents (satellite, sensor, grid position, size)
    IF (attnam == 'satellite' .and. satellite /= ival1(1)) THEN
       PRINT*, 'OUT_HOV_NC: Wrong satellite in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'sensor' .and. sensor /= ival1(1)) THEN
       PRINT*, 'OUT_HOV_NC: Wrong sensor in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'codetype' .and. codetype /= ival1(1)) THEN
       PRINT*, 'OUT_HOV_NC: Wrong codetype in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'expver' .and. TRIM(expver) /= text1(1:attlen)) THEN
       PRINT*, 'OUT_HOV_NC: Wrong expver in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'nlat'.and. nlat_h /= ival1(1)) THEN
       PRINT*, 'OUT_HOV_NC: Wrong number of latitude lines in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'nlev'.and. nselect /= ival1(1)) THEN
       PRINT*, 'OUT_HOV_NC: Wrong number of level lines in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'levels') THEN
      ierr=0
      IF (attlen /= nselect) ierr=ierr+1
      DO i=1,attlen
         IF (isel_chan(i) /= ival1(i)) ierr=ierr+1
      ENDDO
        PRINT *, 'Channels in netCDF : ',ival1(1:attlen)
        PRINT *, 'Channels in program: ',isel_chan(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HOV_NC: Wrong channels/order in netCDF file grid'
        PRINT *, 'In netCDF : ',ival1(1:attlen)
        PRINT *, 'In program: ',isel_chan(1:attlen)
        CALL EXIT(1) 
      ENDIF
    ELSEIF (attnam == 'nflag'.and. nflag /= ival1(1)) THEN
       PRINT*, 'OUT_HOV_NC: Wrong number of flag types in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'flag_types') THEN
      ierr=0
      IF (attlen /= nflag) ierr=ierr+1
      DO i=1,attlen
         IF (isel_flag(i) /= ival1(i)) ierr=ierr+1
      ENDDO
        PRINT *, 'Channels in netCDF : ',ival1(1:attlen)
        PRINT *, 'Channels in program: ',isel_flag(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HOV_NC: Wrong flag order in netCDF file'
        PRINT *, 'In netCDF : ',ival1(1:attlen)
        PRINT *, 'In program: ',isel_flag(1:attlen)
        CALL EXIT(1)  
      ENDIF  
    ELSEIF (attnam == 'date_start') THEN
        IF( midtime < ival1(1)) THEN
           PRINT*, 'OUT_HOV_NC: Current date earlier than initial date'
           CALL EXIT(1)
        ELSE
           starttime=ival1(1)
        ENDIF
    ELSEIF (attnam == 'date_end' ) THEN
      IF( midtime < ival1(1)) THEN
        PRINT*, 'OUT_HOV_NC: Current date earlier than last written date'
        CALL EXIT(1)
      ELSE
! Determine time increment dtime for update of varid_t (below)
        IF (ival1(1) == 0) ival1(1) = starttime
        ierr = 0
        yy1=ival1(1)/1000000
        mm1=(ival1(1) - yy1*1000000)/10000
        dd1=(ival1(1) - yy1*1000000 - mm1*10000)/100
        hh1=ival1(1) - yy1*1000000 - mm1*10000 - dd1*100
        yy2=midtime/1000000
        mm2=(midtime - yy2*1000000)/10000
        dd2=(midtime - yy2*1000000 - mm2*10000)/100
        hh2=midtime - yy2*1000000 - mm2*10000 - dd2*100
        CALL HOURDIFF(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,ierr)
        IF(ierr /= 0 ) PRINT*,'OUT_HOV_NC: ERROR in call to HOURDIFF.'

        iret=NF_REDEF(ncid)
        call check_err(iret)
        iret = nf_put_att_int(ncid, NF_GLOBAL, 'date_end', NF_INT, 1, midtime)
        call check_err(iret)
        iret = nf_enddef(ncid)
        call check_err(iret)
      ENDIF
    ELSEIF (attnam == 'time_increment'.and. tslot_h /= ival1(1)) THEN
       PRINT*, 'OUT_HOV_NC: Wrong time increment in netCDF file grid'
       CALL EXIT(1)
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: get variable names, their types and their shapes.
!-------------------------------------------------------------------------------
  varsize_lat =-1
  varsize_lev =-1
  varsize_flag=-1

  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

!-------------------------------------------------------------------------------
! Section 2a: get info about the dimension
!-------------------------------------------------------------------------------
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
! get pointers and dimensions of the variables/field arrays
    IF(varnam == 'time' ) THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HOV_NC: Error in dimension of time array'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_t=varid
      varsize_t=dimsiz
      nvatts_t=nvatts
    ELSEIF(varnam == 'flag' ) THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HOV_NC: Error in dimension of flag array'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_flag=varid
      varsize_flag=dimsiz
      nvatts_flag=nvatts
    ELSEIF(varnam == 'lat') THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HOV_NC: Wrong number of dimension of hov lat arrays'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_lat=dimsiz
      varid_lat = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_lat /= nlat_h) THEN
          PRINT*, 'OUT_HOV_NC: Error in dimension of hov array '
          CALL EXIT(1)
      ENDIF
    ELSEIF(varnam == 'level') THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HOV_NC: Wrong number of dimension of hov level arrays'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_lev=dimsiz
      varid_lev = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_lev /= nselect) THEN
          PRINT*, 'OUT_HOV_NC: Error in dimension of hov array '
          CALL EXIT(1)
      ENDIF
    ELSEIF(varnam == 'date' ) THEN
      IF (nvdims /= 1 ) THEN   
         PRINT*,'OUT_HOV_NC: Error in dimension of date array'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_date=varid
      varsize_date=dimsiz
    ELSE
      IF (nvdims /= 4 ) THEN
         PRINT*, 'OUT_HOV_NC: Wrong number of dimension of hov field arrays'
         CALL EXIT(1)
      ENDIF
! assign pointers to fields
      IF(varnam == 'number' ) THEN
        varid_num=varid
! get missing data value
        iret=nf_get_att_real(ncid,varid_num,'missing_value',miss_nc)
!        PRINT *,'Missing data value from field ''number'' :',miss_nc
      ENDIF
      IF(varnam == 'obs' )       varid_obs=varid
      IF(varnam == 'fg_dep' )    varid_fg_dep=varid
      IF(varnam == 'an_dep' )    varid_an_dep=varid
      IF(varnam == 'bcor' )      varid_bcor=varid
      IF(varnam == 'obs_stdv' )  varid_obs_rms=varid
      IF(varnam == 'fg_stdv' )   varid_fg_rms=varid
      IF(varnam == 'an_stdv' )   varid_an_rms=varid
      IF(varnam == 'bcor_stdv' ) varid_bcor_rms=varid
    ENDIF

  ENDDO varid_loop   

!-------------------------------------------------------------------------------
! Section 2b: check that file template is correct
!-------------------------------------------------------------------------------
   IF (varid_num == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

   IF (lhov_obs .AND. varid_obs == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

   IF (lhov_fg_dep .AND. varid_fg_dep == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

   IF (lhov_an_dep .AND. varid_an_dep == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

   IF (lhov_bcor .AND. varid_an_dep == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF
   
   IF (lhov_obs_rms .AND. varid_obs == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

   IF (lhov_fg_dep .AND. varid_fg_dep == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

   IF (lhov_an_dep .AND. varid_an_dep == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

   IF (lhov_bcor .AND. varid_an_dep == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

!-------------------------------------------------------------------------------
! Section 2c: Read the values of the time dimension and extend it
!-------------------------------------------------------------------------------
  ALLOCATE(ival(varsize_t))
  iret=nf_get_var_int(ncid, varid_t, ival)

  ALLOCATE(start(1))
  ALLOCATE(count(1))

  nrec=varsize_t+1
  start(1)=nrec
  count(1)=1       
  IF(nrec > 1) time_new = ival(nrec-1) + dtime   
  IF(nrec == 1) time_new = dtime
  iret = nf_put_vara_int(ncid,varid_t,start,count,time_new)

  DEALLOCATE(start)
  DEALLOCATE(count)
  DEALLOCATE(ival)

!-------------------------------------------------------------------------------
! Section 2d: put new date
!-------------------------------------------------------------------------------
  ALLOCATE(start(1))
  ALLOCATE(count(1))

  start(1)=nrec
  count(1)=1

  iret = nf_put_vara_int(ncid, varid_date, start, count, midtime)
  call check_err(iret)
  DEALLOCATE(start)
  DEALLOCATE(count)

!-------------------------------------------------------------------------------
! Section 3: write field(s) for new time slot to netcdf file
!-------------------------------------------------------------------------------
  ALLOCATE(start(4))
  ALLOCATE(count(4))
  
  ALLOCATE(a_obs(nlat_h,nselect,nflag)         , STAT = iret )   ; ierr=ierr+iret
  a_obs = 0.
  ALLOCATE(a_fg_dep(nlat_h,nselect,nflag)      , STAT = iret )   ; ierr=ierr+iret
  a_fg_dep = 0.
  ALLOCATE(a_an_dep(nlat_h,nselect,nflag)      , STAT = iret )   ; ierr=ierr+iret
  a_an_dep = 0.
  ALLOCATE(a_bcor(nlat_h,nselect,nflag)        , STAT = iret )   ; ierr=ierr+iret
  a_bcor = 0.
  ALLOCATE(a_obs_rms(nlat_h,nselect,nflag)     , STAT = iret )   ; ierr=ierr+iret
  a_obs_rms = 0.
  ALLOCATE(a_fg_dep_rms(nlat_h,nselect,nflag)  , STAT = iret )   ; ierr=ierr+iret
  a_fg_dep_rms = 0.
  ALLOCATE(a_an_dep_rms(nlat_h,nselect,nflag)  , STAT = iret )   ; ierr=ierr+iret
  a_an_dep_rms = 0.
  ALLOCATE(a_bcor_rms(nlat_h,nselect,nflag)    , STAT = iret )   ; ierr=ierr+iret
  a_bcor_rms = 0.
  ALLOCATE(a_number(nlat_h,nselect,nflag)      , STAT = iret )   ; ierr=ierr+iret
  a_number = 0
  IF (ierr /= 0) THEN
     PRINT*, 'OUT_HOV_NC: Error in allocating fields'
     CALL EXIT(1)
  ENDIF

  start(1)=1
  start(2)=1
  start(3)=1
  start(4)=nrec

  count(1)=varsize_lat
  count(2)=varsize_lev
  count(3)=varsize_flag
  count(4)=1
      
!-------------------------------------------------------------------------------
! Section 3a: write number of observations to netcdf file
!-------------------------------------------------------------------------------
  DO if=1, nflag
    
    WHERE(h_number(:,:,isel_flag(if)) /= 0)
      a_number(:,:,if)=h_number(:,:,isel_flag(if))
    ELSEWHERE
      a_number(:,:,if)=0
    END WHERE
    
    iret=nf_put_vara_int(ncid,varid_num,start,count,a_number)  
    CALL check_err(iret)
    
  ENDDO
!-------------------------------------------------------------------------------
! Section 3b: write obs to netcdf file
!-------------------------------------------------------------------------------
  IF (lhov_obs) THEN
    
    DO if=1, nflag
    
      WHERE(h_number(:,:,isel_flag(if)) /= 0) 
        a_obs(:,:,if)=h_obs(:,:,isel_flag(if))/h_number(:,:,isel_flag(if))
      ELSEWHERE
        a_obs(:,:,if)=miss_nc
      END WHERE
  
    ENDDO
    
    iret=nf_put_vara_real(ncid,varid_obs,start,count,a_obs)   !write array of values at new time
    CALL check_err(iret)
    
  ENDIF

!-------------------------------------------------------------------------------
! Section 3c: write fg departures to netcdf file
!-------------------------------------------------------------------------------
  IF (lhov_fg_dep) THEN
    
    DO if=1, nflag
    
      WHERE(h_number(:,:,isel_flag(if)) /= 0) 
        a_fg_dep(:,:,if)=h_fg_dep(:,:,isel_flag(if))/h_number(:,:,isel_flag(if))
      ELSEWHERE
        a_fg_dep(:,:,if)=miss_nc
      END WHERE

    ENDDO

    iret=nf_put_vara_real(ncid,varid_fg_dep,start,count,a_fg_dep)   !write array of values at new time
    CALL check_err(iret)
    
  ENDIF

!-------------------------------------------------------------------------------
! Section 3d: write an departures to netcdf file
!-------------------------------------------------------------------------------
  IF (lhov_an_dep) THEN

    DO if=1, nflag

      WHERE(h_number(:,:,isel_flag(if)) /= 0) 
        a_an_dep(:,:,if)=h_an_dep(:,:,isel_flag(if))/h_number(:,:,isel_flag(if))
      ELSEWHERE
        a_an_dep(:,:,if)=miss_nc
      END WHERE

    ENDDO

    iret=nf_put_vara_real(ncid,varid_an_dep,start,count,a_an_dep)   !write array of values at new time
    CALL check_err(iret)
    
  ENDIF

!-------------------------------------------------------------------------------
! Section 3e: write bias correction to netcdf file
!-------------------------------------------------------------------------------
  IF (lhov_bcor) THEN

    DO if=1, nflag

      WHERE(h_number(:,:,isel_flag(if)) /= 0) 
        a_bcor(:,:,if)=h_bcor(:,:,isel_flag(if))/h_number(:,:,isel_flag(if))
      ELSEWHERE
        a_bcor(:,:,if)=1.e20
      END WHERE

    ENDDO

    iret=nf_put_vara_real(ncid,varid_bcor,start,count,a_bcor)   !write array of values at new time
    CALL check_err(iret)
    
  ENDIF

!-------------------------------------------------------------------------------
! Section 3f: write stdv of obs to netcdf file
!-------------------------------------------------------------------------------
  IF (lhov_obs_rms) THEN
    
    DO if=1, nflag

      WHERE(h_number(:,:,isel_flag(if)) /= 0) 
	a_obs_rms(:,:,if)=h_obs_rms(:,:,isel_flag(if))/a_number(:,:,if) - a_obs(:,:,if)*a_obs(:,:,if)
	a_obs_rms(:,:,if)=sqrt(MAX(0.0,a_obs_rms(:,:,if)))
      ELSEWHERE
        a_obs_rms(:,:,if)=miss_nc
      END WHERE

    ENDDO
    
    iret=nf_put_vara_real(ncid,varid_obs_rms,start,count,a_obs_rms)   !write array of values at new time
    CALL check_err(iret)
    
  ENDIF

!-------------------------------------------------------------------------------
! Section 3g: write stdv of fg departures to netcdf file
!-------------------------------------------------------------------------------
  IF (lhov_fg_rms) THEN

    DO if=1, nflag

    WHERE(h_number(:,:,isel_flag(if)) /= 0) 
      a_fg_dep_rms(:,:,if)=h_fg_dep_rms(:,:,isel_flag(if))/a_number(:,:,if) - a_fg_dep(:,:,if)*a_fg_dep(:,:,if)
      a_fg_dep_rms(:,:,if)=sqrt(MAX(0.0,a_fg_dep_rms(:,:,if)))
    ELSEWHERE
      a_fg_dep_rms(:,:,if)=miss_nc
    END WHERE

    ENDDO

    iret=nf_put_vara_real(ncid,varid_fg_rms,start,count,a_fg_dep_rms)   !write array of values at new time
    CALL check_err(iret)

  ENDIF

!-------------------------------------------------------------------------------
! Section 3h: write stdv of an departures to netcdf file
!-------------------------------------------------------------------------------
  IF (lhov_an_rms) THEN

    DO if=1, nflag

    WHERE(h_number(:,:,isel_flag(if)) /= 0) 
      a_an_dep_rms(:,:,if)=h_an_dep_rms(:,:,isel_flag(if))/a_number(:,:,if) - a_an_dep(:,:,if)*a_an_dep(:,:,if)
      a_an_dep_rms(:,:,if)=sqrt(MAX(0.0,a_an_dep_rms(:,:,if)))
    ELSEWHERE
      a_an_dep_rms(:,:,if)=miss_nc
    END WHERE

    ENDDO

    iret=nf_put_vara_real(ncid,varid_an_rms,start,count,a_an_dep_rms)   !write array of values at new time
    CALL check_err(iret)

  ENDIF

!-------------------------------------------------------------------------------
! Section 3i: write stdv of bias correction to netcdf file
!-------------------------------------------------------------------------------
  IF (lhov_bcor_rms) THEN

    DO if=1, nflag

    WHERE(h_number(:,:,isel_flag(if)) /= 0) 
      a_bcor_rms(:,:,if)=h_bcor_rms(:,:,isel_flag(if))/a_number(:,:,if) - a_bcor(:,:,if)*a_bcor(:,:,if)
      a_bcor_rms(:,:,if)=sqrt(MAX(0.0,a_bcor_rms(:,:,if)))
    ELSEWHERE
      a_bcor_rms(:,:,if)=miss_nc
    END WHERE

    ENDDO

    iret=nf_put_vara_real(ncid,varid_bcor_rms,start,count,a_bcor_rms)   !write array of values at new time
    CALL check_err(iret)
  
  ENDIF
  
  DEALLOCATE(count)
  DEALLOCATE(start)

!-------------------------------------------------------------------------------
! Section 4: close netcdf file
!-------------------------------------------------------------------------------
  PRINT *
  iret = nf_close(ncid)
  call check_err(iret)
  print*,'hovmoeller netcdf file updated'

  ierr = iret

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE out_hov_nc

SUBROUTINE out_hist_nc(file_nc,satellite,sensor,codetype,expver ,&
                      tslot_h,midtime                          ,&
                      nselect,isel,narea,nsurf,isel_s           ,&
                      max_alldata_flag,nflag,isel_f                      ,&
                      lon_west,lon_east,lat_north,lat_south     ,&
                      lh_fg_dep,lh_an_dep                       ,&
                      ierr)
!-------------------------------------------------------------------------------
!
! Description:
! Program for writing a new time slice to a netCDF history file
!
!   Namelist parameters used: 
!
! Method: Open netcdf file, check attributes, get variables and dimensions,
!         uptdate the file.
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
!            200010??   Antje Dethof
!            20011108   Niels Bormann: More flexible time interval
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
! 1. Call variables
!-------------------------------------------------------------------------------
  CHARACTER (LEN=*), INTENT(IN) :: &
    expver      ,&! experiment ID
    file_nc

  LOGICAL, INTENT(IN)   ::  &
    lh_fg_dep   ,&!
    lh_an_dep   
  INTEGER, INTENT(IN)   ::  &
    tslot_h,midtime,nselect,isel(nselect),satellite, sensor,codetype, &!
    narea,max_alldata_flag,nflag,isel_f(nflag),nsurf,isel_s(nsurf)

  REAL, INTENT(IN) :: &
    lon_west(narea)  ,&!
    lon_east(narea)  ,&!
    lat_north(narea) ,&!
    lat_south(narea) 

  INTEGER, INTENT(OUT)  ::  ierr

! 2. Local variables
!-------------------------------------------------------------------------------
  INTEGER    ::  &
    unit       ,&! current file unit
    ival1(nselect+nsurf+nflag)      ,&! 
    i,j,ich      ! loop index

  INTEGER :: &
    iret           ,&! read code
    ncid           ,&! netCDF file handle
    ndims          ,&! # of dimensions
    nvars          ,&! # of variables
    natts          ,&! # of attributes
    recdim         ,&! record dimension
    varid          ,&! variable handle
    varid_t=-1     ,&! variable handle
    varid_lev=-1   ,&! variable handle
    varid_area=-1  ,&! variable ids
    varid_surf=-1  ,&! variable ids
    varid_flag=-1  ,&!
    varid_date=-1  ,&! variable handle
    varid_num=-1   ,&! variable handle
    varid_alldata_flag=-1,&! variable ids
    varid_alldata_flag_id=-1,&! variable ids
    varid_obs=-1   ,&! variable handle
    varid_obs_std=-1   ,&! variable handle
    varid_fg_dep=-1,&! variable handle
    varid_an_dep=-1,&! variable handle
    varid_fg_dep_cor=-1,&! variable ids
    varid_an_dep_cor=-1,&! variable ids
    varid_fg_dep_cor_std=-1,&! variable ids
    varid_an_dep_cor_std=-1,&! variable ids
    varid_bcor=-1  ,&! variable handle
    varid_bcor_std=-1  ,&! variable handle
    vartyp         ,&! netCDF variable type
    var_size       ,&! variable handle
    varsize_t      ,&! variable handle
    varsize_lev    ,&! variable handle
    varsize_area   ,&! variable handle
    varsize_surf   ,&! variable handle
    varsize_flag   ,&! variable handle
    varsize_alldata_flag_id   ,&! variable handle
    varsize_date   ,&! variable handle
    nvatts         ,&! # of attributes assoc to given var
    nvatts_t       ,&! # of attributes assoc to given var
    dimsiz         ,&! array holding dimension sizes
    nvdims         ,&! # of variable dimensions
    attype         ,&! netCDF attribute type
    attlen         ,&! attribute length
    time_start     ,&! index where first time value will be written 
    time_count     ,&! number of indices selected along the time dimension
    nrec           ,&! new length of time dimension
    nlat_h         ,&! 
    dtime          ,&! 
    time_new       ,&! 
    yy1,yy2        ,&! variable for year
    mm1,mm2        ,&! variable for month
    dd1,dd2        ,&! variable for day
    hh1,hh2        ,&! variable for hour
    starttime      ,&! variable for starttime yyyymmddhh
    k,ia,if,is       ! loop indices
 
  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions

  CHARACTER (LEN=31) :: &
    dimnam  ,&!array holding dimension names
    varnam  ,&!array holding variable names
    attnam    !array holding dimension sizes

  CHARACTER (LEN=250) :: &
    text1     

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text    ! character data area

  REAL :: &
    lon_help     ,&!
    miss_nc      ,&! default value in netCDF file
    rval2(narea) ,&!
    rval1

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval    ,&! numerical data area  
    field     ! data

  REAL, DIMENSION(:,:,:,:), ALLOCATABLE    ::  &
    a_obs           ,&!
    a_obs_std       ,&!
    a_fg_dep        ,&!
    a_an_dep        ,&!
    a_fg_dep_cor    ,&!
    a_an_dep_cor    ,&!
    a_fg_dep_cor_std,&!
    a_an_dep_cor_std,&!
    a_bcor          ,&!
    a_bcor_std        !

  INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE    ::  &
    a_number    !

  INTEGER, DIMENSION(:,:,:), ALLOCATABLE    ::  &
    a_alldata_flag  !

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    ival    ,&! numerical data area
    start   ,&! vector specifying where first data values will be written
    count     ! vector specifying the number of indices selected along
              ! each dimension

!-------------------------------------------------------------------------------
! Begin Subroutine out_hist_nc
!-------------------------------------------------------------------------------
  PRINT*,'Begin of out_hist_nc.f90'
  PRINT *,'netcdf file :',file_nc
  ierr = 0

!-------------------------------------------------------------------------------
! Section 1: open netCDF file, Inquire about the global attributes
!            and carry out checks.
!-------------------------------------------------------------------------------
  iret = nf_open(file_nc,nf_write,ncid)
  IF(iret /= nf_noerr) CALL check_err(iret)

  iret=nf_inq(ncid,ndims,nvars,natts,recdim)

  DO j=1,natts
    iret=nf_inq_attname(ncid,NF_GLOBAL,j,attnam)       ! Get attribute names.
    iret=nf_inq_atttype(ncid,NF_GLOBAL,attnam,attype)  ! Get attribute types
    iret=nf_inq_attlen(ncid,NF_GLOBAL,attnam,attlen)   ! Get attribute lengths

! read a global attribute
    ival1 = iundef
    rval1 = rundef
    IF (attype.eq.2) THEN                                 ! charater attr. type
      allocate(text(attlen))
      iret=nf_get_att_text(ncid,NF_GLOBAL,attnam,text)
!      PRINT *,attnam,(text(k),k=1,attlen)
      DO k=1,attlen
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
!      PRINT *,attnam,(ival(k),k=1,attlen)
      IF (attlen > nselect+nsurf+nflag ) THEN
         PRINT*, 'OUT_HIST_NC: problem ival1: attlen larger nchan'
         CALL EXIT(1)
      ENDIF
      ival1(1:attlen)=ival(1:attlen)
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
!      PRINT *,attnam,(rval(k),k=1,attlen)
      rval1=rval(1)
      rval2=rval(1:attlen)
      deallocate(rval)
    ENDIF

! check file contents (satellite, sensor, grid position, size)
    IF (attnam == 'satellite' .and. satellite /= ival1(1)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong satellite in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'sensor' .and. sensor /= ival1(1)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong sensor in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'codetype' .and. codetype /= ival1(1)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong codetype in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'expver' .and. TRIM(expver) /= text1(1:attlen)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong expver in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'narea'.and. narea /= ival1(1)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong number of areas in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'lon_west') THEN
      ierr=0
      IF (attlen /= narea) ierr=ierr+1
      DO i=1,attlen
          lon_help=MOD(lon_west(i),360.)
!         IF (lon_west(i) /= rval2(i)) ierr=ierr+1
         IF(rval2(i) < 0.) rval2(i)=rval2(i)+360.
         IF(rval2(i) == 360.) rval2(i)=0.
         IF (lon_help /= rval2(i)) ierr=ierr+1
      ENDDO
!        PRINT *, 'Longitudes In netCDF : ',rval2(1:attlen)
!        PRINT *, 'Longitudes In program: ',lon_west(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HIST_NC: Wrong western longitude in netCDF file'
        PRINT *, 'In netCDF : ',rval2(1:attlen)
        PRINT *, 'In program: ',lon_west(1:attlen)
        CALL EXIT(1) 
      ENDIF
    ELSEIF (attnam == 'lon_east') THEN
      ierr=0
      IF (attlen /= narea) ierr=ierr+1
      DO i=1,attlen
          lon_help=MOD(lon_east(i),360.)
!         IF (lon_east(i) /= rval2(i)) ierr=ierr+1
         IF(rval2(i) < 0.) rval2(i)=rval2(i)+360.
         IF(rval2(i) == 360.) rval2(i)=0.
         IF (lon_help /= rval2(i)) ierr=ierr+1
      ENDDO
!        PRINT *, 'Longitudes In netCDF : ',rval2(1:attlen)
!        PRINT *, 'Longitudes In program: ',lon_east(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HIST_NC: Wrong eastern longitude in netCDF file'
        PRINT *, 'In netCDF : ',rval2(1:attlen)
        PRINT *, 'In program: ',lon_east(1:attlen)
        CALL EXIT(1) 
      ENDIF
    ELSEIF (attnam == 'lat_north') THEN
      ierr=0
      IF (attlen /= narea) ierr=ierr+1
      DO i=1,attlen
         IF (lat_north(i) /= rval2(i)) ierr=ierr+1
      ENDDO
!        PRINT *, 'Latitudes In netCDF : ',rval2(1:attlen)
!        PRINT *, 'Latitudes In program: ',lat_north(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HIST_NC: WRONG northern latitude in netCDF file'
        PRINT *, 'In netCDF : ',rval2(1:attlen)
        PRINT *, 'In program: ',lat_north(1:attlen)
        CALL EXIT(1) 
      ENDIF
    ELSEIF (attnam == 'lat_south') THEN
      ierr=0
      IF (attlen /= narea) ierr=ierr+1
      DO i=1,attlen
         IF (lat_south(i) /= rval2(i)) ierr=ierr+1
      ENDDO
!        PRINT *, 'Latitudes In netCDF : ',rval2(1:attlen)
!        PRINT *, 'Latitudes In program: ',lat_south(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HIST_NC: WRONG southern latitude in netCDF file'
        PRINT *, 'In netCDF : ',rval2(1:attlen)
        PRINT *, 'In program: ',lat_south(1:attlen)
        CALL EXIT(1) 
      ENDIF
    ELSEIF (attnam == 'nlev'.and. nselect /= ival1(1)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong number of level lines in netCDF file grid'
       CALL EXIT(1)
    ELSEIF (attnam == 'levels') THEN
      ierr=0
      IF (attlen /= nselect) ierr=ierr+1
      DO i=1,attlen
         IF (isel(i) /= ival1(i)) ierr=ierr+1
      ENDDO
!        PRINT *, 'Channels In netCDF : ',ival1(1:attlen)
!        PRINT *, 'Channels In program: ',isel(1:attlen)
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HIST_NC: Wrong channels/order in netCDF file'
        PRINT *, 'In netCDF : ',ival1(1:attlen)
        PRINT *, 'In program: ',isel(1:attlen)
        CALL EXIT(1)
      ENDIF
    ELSEIF (attnam == 'nsurf'.and. nsurf /= ival1(1)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong number of surface types in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'surface_types') THEN
      ierr=0
      IF (attlen /= nsurf) ierr=ierr+1
      DO i=1,attlen
         IF (isel_s(i) /= ival1(i)) ierr=ierr+1
      ENDDO
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HIST_NC: Wrong surface type order in netCDF file'
        PRINT *, 'In netCDF : ',ival1(1:attlen)
        PRINT *, 'In program: ',isel_s(1:attlen)
        CALL EXIT(1) 
      ENDIF
    ELSEIF (attnam == 'nflag'.and. nflag /= ival1(1)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong number of flag types in netCDF file'
       CALL EXIT(1)
    ELSEIF (attnam == 'flag_types') THEN
      ierr=0
      IF (attlen /= nflag) ierr=ierr+1
      DO i=1,attlen
         IF (isel_f(i) /= ival1(i)) ierr=ierr+1
      ENDDO
      IF (ierr /= 0) THEN
        PRINT *, 'OUT_HIST_NC: Wrong flag order in netCDF file'
        PRINT *, 'In netCDF : ',ival1(1:attlen)
        PRINT *, 'In program: ',isel_f(1:attlen)
        CALL EXIT(1)  
      ENDIF
    ELSEIF (attnam == 'date_start') THEN
        IF( midtime < ival1(1)) THEN
           PRINT*, 'OUT_HIST_NC: Current date earlier than initial date'
           CALL EXIT(1)
        ELSE
           starttime=ival1(1)
        ENDIF
    ELSEIF (attnam == 'date_end' ) THEN
      IF( midtime < ival1(1)) THEN
        PRINT*, 'OUT_HIST_NC: Current date earlier than last written date'
        CALL EXIT(1)  
      ELSE
! Determine time increment dtime for update of varid_t (below)
        IF (ival1(1) == 0) ival1(1) = starttime
        ierr = 0
        yy1=ival1(1)/1000000
        mm1=(ival1(1) - yy1*1000000)/10000
        dd1=(ival1(1) - yy1*1000000 - mm1*10000)/100
        hh1=ival1(1) - yy1*1000000 - mm1*10000 - dd1*100
        yy2=midtime/1000000
        mm2=(midtime - yy2*1000000)/10000
        dd2=(midtime - yy2*1000000 - mm2*10000)/100
        hh2=midtime - yy2*1000000 - mm2*10000 - dd2*100
        CALL HOURDIFF(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,ierr)
        IF(ierr /= 0 ) PRINT*,'OUT_HIST_NC: ERROR in call to HOURDIFF.'

        iret=NF_REDEF(ncid)
        call check_err(iret)
        iret = nf_put_att_int(ncid, NF_GLOBAL, 'date_end', NF_INT, 1, midtime)
        call check_err(iret)
        iret = nf_enddef(ncid)
        call check_err(iret)
      ENDIF
    ELSEIF (attnam == 'time_increment'.and. tslot_h /= ival1(1)) THEN
       PRINT*, 'OUT_HIST_NC: Wrong time increment in netCDF file grid'
       CALL EXIT(1)
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: get variable names, their types and their shapes.
!-------------------------------------------------------------------------------
  varsize_lev =-1
  varsize_area =-1
  varsize_surf =-1
  varsize_flag =-1

  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

!-------------------------------------------------------------------------------
! Section 2a: get info about the dimension
!-------------------------------------------------------------------------------
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
!    PRINT*,ncid,varid,varnam,vartyp,nvdims,vdims,nvatts
! get pointers and dimensions of the variables/field arrays
    IF(varnam == 'time' ) THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HIST_NC: Error in dimension of time array'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_t=varid
      varsize_t=dimsiz
      nvatts_t=nvatts
    ELSEIF(varnam == 'area') THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HIST_NC: Wrong number of dimension of hist area arrays'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_area=dimsiz
      varid_area = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_area /= narea) THEN
          PRINT*, 'OUT_HIST_NC: Error in dimension of hist array '
         CALL EXIT(1)
      ENDIF
    ELSEIF(varnam == 'surface') THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HIST_NC: Wrong number of dimension of hist surface arrays'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_surf=dimsiz
      varid_surf = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_surf /= nsurf) THEN
          PRINT*, 'OUT_HIST_NC: Error in dimension of hist array '
          CALL EXIT(1)
      ENDIF
    ELSEIF(varnam == 'flag') THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HIST_NC: Wrong number of dimension of hist area arrays'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_flag=dimsiz
      varid_flag = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_flag /= nflag) THEN
          PRINT*, 'OUT_HIST_NC: Error in dimension of hist array '
          CALL EXIT(1)
      ENDIF
    ELSEIF(varnam == 'alldata_flag_id') THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HIST_NC: Wrong number of dimension of hist area arrays'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_alldata_flag_id=dimsiz
      varid_alldata_flag_id = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_alldata_flag_id /= max_alldata_flag) THEN
          PRINT*, 'OUT_HIST_NC: Error in dimension of hist array '
          CALL EXIT(1)
      ENDIF
    ELSEIF(varnam == 'level') THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HIST_NC: Wrong number of dimension of hist level arrays'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_lev=dimsiz
      varid_lev = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_lev /= nselect) THEN
          PRINT*, 'OUT_HIST_NC: Error in dimension of hist array '
          CALL EXIT(1)
      ENDIF
    ELSEIF(varnam == 'date' ) THEN
      IF (nvdims /= 1 ) THEN
         PRINT*, 'OUT_HIST_NC: Error in dimension of date array'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_date=varid
      varsize_date=dimsiz
    ELSEIF(varnam == 'alldata_flag' ) THEN
      IF (nvdims /= 4 )  THEN
         PRINT*,'OUT_HIST_NC: Error in dimension of alldata_flag array'
         CALL EXIT(1)
      ENDIF
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_alldata_flag=varid
    ELSE
      IF (nvdims /= 5 )  THEN
         PRINT*,'OUT_HIST_NC: Wrong number of dimension of hist field arrays'
         CALL EXIT(1)
      ENDIF
! assign pointers to fields
      IF(varnam == 'number' ) THEN
        varid_num=varid
! get missing data value
        iret=nf_get_att_real(ncid,varid_num,'missing_value',miss_nc)
!        PRINT *,'Missing data value from field ''number'' :',miss_nc
      ENDIF
      IF(varnam == 'obs' ) varid_obs=varid
      IF(varnam == 'obs_std' ) varid_obs_std=varid
      IF(varnam == 'fg_dep' ) varid_fg_dep=varid
      IF(varnam == 'fg_dep_cor' ) varid_fg_dep_cor=varid
      IF(varnam == 'fg_dep_cor_std' ) varid_fg_dep_cor_std=varid
      IF(varnam == 'an_dep' ) varid_an_dep=varid
      IF(varnam == 'an_dep_cor' ) varid_an_dep_cor=varid
      IF(varnam == 'an_dep_cor_std' ) varid_an_dep_cor_std=varid
      IF(varnam == 'bcor' ) varid_bcor=varid
      IF(varnam == 'bcor_std' ) varid_bcor_std=varid
    ENDIF

  ENDDO varid_loop   

!-------------------------------------------------------------------------------
! Section 2b: check that file template is correct
!-------------------------------------------------------------------------------
   IF (varid_num == -1) THEN
     ierr=1
     print*,'NetCDF template does not contain the correct fields'
     RETURN
   ENDIF

  ALLOCATE(ival(varsize_t))
  iret=nf_get_var_int(ncid, varid_t, ival)

  ALLOCATE(start(1))
  ALLOCATE(count(1))

  nrec=varsize_t+1
  start(1)=nrec
  count(1)=1       
  IF(nrec > 1) time_new = ival(nrec-1) + dtime   
  IF(nrec == 1) time_new = dtime
  iret = nf_put_vara_int(ncid,varid_t,start,count,time_new)

!-------------------------------------------------------------------------------
! Section 2c: Read the values of the time dimension and determine number of slots
!-------------------------------------------------------------------------------
  DEALLOCATE(start)
  DEALLOCATE(count)
  DEALLOCATE(ival)

!-------------------------------------------------------------------------------
! Section 2d: put new date
!-------------------------------------------------------------------------------
  ALLOCATE(start(1))
  ALLOCATE(count(1))

  start(1)=nrec
  count(1)=1

  iret = nf_put_vara_int(ncid, varid_date, start, count, midtime)
  call check_err(iret)
  DEALLOCATE(start)
  DEALLOCATE(count)

!-------------------------------------------------------------------------------
! Section 3: write field(s) for new time slot to netcdf file
!-------------------------------------------------------------------------------
! Section 3a: write total number of obs per flag (independent of qc) to netcdf file
!-------------------------------------------------------------------------------
  ALLOCATE(start(4))
  ALLOCATE(count(4))

  start(1)=1
  start(2)=1
  start(3)=1
  start(4)=nrec

  count(1)=varsize_lev
  count(2)=varsize_surf
  count(3)=varsize_alldata_flag_id
  count(4)=1

  ALLOCATE(a_alldata_flag(nselect,nsurf,max_alldata_flag))

  DO is=1,nsurf  
  DO if=1,max_alldata_flag  
    IF(if == 1)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%all  
    IF(if == 2)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%active
    IF(if == 3)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%used 
    IF(if == 4)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%varqc
    IF(if == 5)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%blacklisted
    IF(if == 6)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%fgrej
    IF(if == 7)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%rdbrej
    IF(if == 8)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%redundant
    IF(if == 9)  a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%passive
    IF(if == 10) a_alldata_flag(:,is,if) = alldata_flag(:,isel_s(is))%missing
  ENDDO
  ENDDO

  iret=nf_put_vara_int(ncid,varid_alldata_flag,start,count,a_alldata_flag) 
  call check_err(iret)

  DEALLOCATE(start)
  DEALLOCATE(count)
  DEALLOCATE(a_alldata_flag)

!-------------------------------------------------------------------------------
! Section 3b: write number of obs (used in average), mean of obs and bias corr, 
!             and stdev of obs and bias corr to netcdf file
!-------------------------------------------------------------------------------
  ALLOCATE(start(5))
  ALLOCATE(count(5))

  start(1)=1
  start(2)=1
  start(3)=1
  start(4)=1
  start(5)=nrec

  count(1)=varsize_lev
  count(2)=varsize_area
  count(3)=varsize_surf
  count(4)=varsize_flag
  count(5)=1

  ALLOCATE(a_number(nselect,narea,nsurf,nflag))
  ALLOCATE(a_obs(nselect,narea,nsurf,nflag))
  ALLOCATE(a_obs_std(nselect,narea,nsurf,nflag))
  ALLOCATE(a_bcor(nselect,narea,nsurf,nflag))
  ALLOCATE(a_bcor_std(nselect,narea,nsurf,nflag))

  DO ia=1,narea  
  DO is=1,nsurf  
  DO if=1,nflag  
    a_number(:,ia,is,if) = hist_number(:,ia,isel_s(is),isel_f(if))
    a_obs(:,ia,is,if) = hist_obs(:,ia,isel_s(is),isel_f(if))
    a_obs_std(:,ia,is,if) = hist_obs_rms(:,ia,isel_s(is),isel_f(if))
    a_bcor(:,ia,is,if) = hist_bcor(:,ia,isel_s(is),isel_f(if))
    a_bcor_std(:,ia,is,if) = hist_bcor_rms(:,ia,isel_s(is),isel_f(if))
  ENDDO
  ENDDO
  ENDDO
     
  iret=nf_put_vara_int(ncid,varid_num,start,count,a_number)  
  call check_err(iret)

  WHERE(a_number /= 0.) 
    a_obs = a_obs/a_number
    a_obs_std = a_obs_std/a_number - a_obs*a_obs
    a_obs_std = SQRT(MAX(0.0,a_obs_std))
    a_bcor = a_bcor/a_number
    a_bcor_std = a_bcor_std/a_number - a_bcor*a_bcor
    a_bcor_std = SQRT(MAX(0.0,a_bcor_std))
  ELSEWHERE
    a_obs = 1.e20
    a_bcor = 1.e20
    a_obs_std = 1.e20
    a_bcor_std = 1.e20
  END WHERE


  iret=nf_put_vara_real(ncid,varid_obs,start,count,a_obs)   !write array of values at new time
  call check_err(iret)
  iret=nf_put_vara_real(ncid,varid_obs_std,start,count,a_obs_std)   !write array of values at new time
  call check_err(iret)
  iret=nf_put_vara_real(ncid,varid_bcor,start,count,a_bcor)   !write array of values at new time
  call check_err(iret)
  iret=nf_put_vara_real(ncid,varid_bcor_std,start,count,a_bcor_std)   !write array of values at new time
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 3c: write fg departures and corrections to netcdf file
!-------------------------------------------------------------------------------
  IF (lh_fg_dep) THEN 
    ALLOCATE(a_fg_dep(nselect,narea,nsurf,nflag))
    ALLOCATE(a_fg_dep_cor(nselect,narea,nsurf,nflag))
    ALLOCATE(a_fg_dep_cor_std(nselect,narea,nsurf,nflag))

    DO ia=1,narea  
    DO is=1,nsurf  
    DO if=1,nflag  
      a_fg_dep(:,ia,is,if) = hist_fg_dep(:,ia,isel_s(is),isel_f(if))
      a_fg_dep_cor(:,ia,is,if) = hist_fg_dep_cor(:,ia,isel_s(is),isel_f(if))
      a_fg_dep_cor_std(:,ia,is,if) = hist_fg_dep_cor_rms(:,ia,isel_s(is),isel_f(if))
    ENDDO
    ENDDO
    ENDDO
     
    WHERE(a_number /= 0.) 
      a_fg_dep=a_fg_dep/a_number
      a_fg_dep_cor=a_fg_dep_cor/a_number
      a_fg_dep_cor_std=a_fg_dep_cor_std/a_number - a_fg_dep_cor*a_fg_dep_cor
      a_fg_dep_cor_std = SQRT(MAX(0.0,a_fg_dep_cor_std))
    ELSEWHERE
      a_fg_dep(:,:,:,:)=1.e20
      a_fg_dep_cor(:,:,:,:)=1.e20
      a_fg_dep_cor_std(:,:,:,:)=1.e20
    END WHERE
!
    iret=nf_put_vara_real(ncid,varid_fg_dep,start,count,a_fg_dep)   !write array of values at new time
    call check_err(iret)
    iret=nf_put_vara_real(ncid,varid_fg_dep_cor,start,count,a_fg_dep_cor) 
    call check_err(iret)
    iret=nf_put_vara_real(ncid,varid_fg_dep_cor_std,start,count,a_fg_dep_cor_std)
    call check_err(iret)

    DEALLOCATE(a_fg_dep)
    DEALLOCATE(a_fg_dep_cor)
    DEALLOCATE(a_fg_dep_cor_std)

  ENDIF

  IF (lh_an_dep) THEN 
    ALLOCATE(a_an_dep(nselect,narea,nsurf,nflag))
    ALLOCATE(a_an_dep_cor(nselect,narea,nsurf,nflag))
    ALLOCATE(a_an_dep_cor_std(nselect,narea,nsurf,nflag))

    DO ia=1,narea  
    DO is=1,nsurf  
    DO if=1,nflag  
      a_an_dep(:,ia,is,if) = hist_an_dep(:,ia,isel_s(is),isel_f(if))
      a_an_dep_cor(:,ia,is,if) = hist_an_dep_cor(:,ia,isel_s(is),isel_f(if))
      a_an_dep_cor_std(:,ia,is,if) = hist_an_dep_cor_rms(:,ia,isel_s(is),isel_f(if))
    ENDDO
    ENDDO
    ENDDO
     
    WHERE(a_number /= 0.) 
      a_an_dep=a_an_dep/a_number
      a_an_dep_cor=a_an_dep_cor/a_number
      a_an_dep_cor_std=a_an_dep_cor_std/a_number - a_an_dep_cor*a_an_dep_cor
      a_an_dep_cor_std = SQRT(MAX(0.0,a_an_dep_cor_std))
    ELSEWHERE
      a_an_dep(:,:,:,:)=1.e20
      a_an_dep_cor(:,:,:,:)=1.e20
      a_an_dep_cor_std(:,:,:,:)=1.e20
    END WHERE
!
    iret=nf_put_vara_real(ncid,varid_an_dep,start,count,a_an_dep)   !write array of values at new time
    call check_err(iret)
    iret=nf_put_vara_real(ncid,varid_an_dep_cor,start,count,a_an_dep_cor)
    call check_err(iret)
    iret=nf_put_vara_real(ncid,varid_an_dep_cor_std,start,count,a_an_dep_cor_std)
    call check_err(iret)

    DEALLOCATE(a_an_dep)
    DEALLOCATE(a_an_dep_cor)
    DEALLOCATE(a_an_dep_cor_std)

  ENDIF

  DEALLOCATE(a_number)
  DEALLOCATE(a_obs)
  DEALLOCATE(a_obs_std)
  DEALLOCATE(a_bcor)
  DEALLOCATE(a_bcor_std)

  DEALLOCATE(count)
  DEALLOCATE(start)

!-------------------------------------------------------------------------------
! Section 4: close netcdf file
!-------------------------------------------------------------------------------
  iret = nf_close(ncid)
  call check_err(iret)
  print*,'history netcdf file updated'
  print*

  ierr = iret

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE out_hist_nc

! Subroutine for netcdf errors
!-------------------------------------------------------------------------------
SUBROUTINE check_err(iret)
  INTEGER iret
  IF (iret /= NF_NOERR) THEN
    print *, 'CHECK_ERR: ',nf_strerror(iret)
    CALL EXIT(1)
  ENDIF
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE check_err

SUBROUTINE set_lev_boundaries(mode,satellite,sensor   ,&
                      l_inter, isel_chan              ,&
                      def_lev_t,def_lev_b,lev_t,lev_b ,&
                      ierr)
!-------------------------------------------------------------------------------
!
! Description:
! Set level boundaries for O3 and AMV if namelist parameters pres_t and pres_b
! are undefined.
! Select output levels lev_t(1:nchan),lev_b(1,nchan).
!
!   Namelist parameters used:
!
! Method: Set up default level boundaries for satellites and sensors.
!         If l_inter==true the levels are the input levels given in fb-file or
!         odb, if l_inter==false the levels are specified here or in the namelist.
!
! Author : Antje Dethof
!
! History:
! Version    Date      Name
! ---------- --------  ----
! Original   200010??  Antje Dethof
!            20010703  Niels Bormann: Introduced AMVs
!            20050210  Elias Holm: Introduced MLS on AURA
!            20060425  Gerald van der Grijn: Introduced GPS Radio Occultation data
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

  INTEGER, INTENT(IN) :: &
    satellite    ,&! satellite to treat
    sensor         ! instrument to treat

  INTEGER, INTENT(INOUT) :: &
    isel_chan(:) ! list of channels/levels to treat

  CHARACTER (LEN=*), INTENT(IN)  :: &
    mode

  LOGICAL, INTENT(IN)      :: &
    l_inter        ! switch for intepolation of output to 'standard' pressure levels
  INTEGER, INTENT(OUT) :: &
    ierr

  REAL, INTENT(INOUT) :: &
    def_lev_t(:),def_lev_b(:)  

  REAL, INTENT(OUT) :: &
    lev_t(:), lev_b(:)

  INTEGER :: &
    i

!-------------------------------------------------------------------------------
! Begin subroutine  set_lev_boundaries
!-------------------------------------------------------------------------------
  SELECT CASE (TRIM(mode)) 
!-------------------------------------------------------------------------------
! Section 1: Set default values for temperature
!-------------------------------------------------------------------------------
  CASE('temp')

    IF(     SIZE(def_lev_b) /= SIZE(def_lev_t))THEN
      PRINT*, 'SET_LEV_BOUNDARIES: Should have SIZE(def_lev_b)=SIZE(def_lev_t)'
      CALL EXIT(1)
    ENDIF
    IF ( ALL(def_lev_b == rundef) .OR. ALL(def_lev_t == rundef) )THEN
!-------------------------------------------------------------------------------
! Section 1.1: MIPAS from ENVISAT
!-------------------------------------------------------------------------------
      IF (sensor == 161 .and. satellite == 60) THEN
        def_lev_t(1) = 10
        def_lev_t(2) = 20
        def_lev_t(3) = 40
        def_lev_t(4) = 70  
        def_lev_t(5) = 110
        def_lev_t(6) = 170
        def_lev_t(7) = 260
        def_lev_t(8) = 390
        def_lev_t(9) = 610 
        def_lev_t(10) = 1000
        def_lev_t(11) = 2000
        def_lev_t(12) = 4000
        def_lev_t(13) = 6000
        def_lev_t(14) = 8000
        def_lev_t(15) = 10000
        def_lev_t(16) = 12000

        def_lev_b(1) = 20
        def_lev_b(2) = 40
        def_lev_b(3) = 70  
        def_lev_b(4) = 110
        def_lev_b(5) = 170
        def_lev_b(6) = 260
        def_lev_b(7) = 390
        def_lev_b(8) = 610  
        def_lev_b(9) = 1000
        def_lev_b(10) = 2000
        def_lev_b(11) = 4000
        def_lev_b(12) = 6000
        def_lev_b(13) = 8000
        def_lev_b(14) = 10000
        def_lev_b(15) = 12000
        def_lev_b(16) = 15000

!-------------------------------------------------------------------------------
! Section 1.2: GOMOS from ENVISAT
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 172 .and. satellite == 60) THEN
        def_lev_t(1) = 10
        def_lev_t(2) = 20
        def_lev_t(3) = 40
        def_lev_t(4) = 70  
        def_lev_t(5) = 110
        def_lev_t(6) = 170
        def_lev_t(7) = 260
        def_lev_t(8) = 390
        def_lev_t(9) = 610 
        def_lev_t(10) = 1000
        def_lev_t(11) = 2000
        def_lev_t(12) = 4000
        def_lev_t(13) = 6000
        def_lev_t(14) = 8000
        def_lev_t(15) = 10000
        def_lev_t(16) = 12000

        def_lev_b(1) = 20
        def_lev_b(2) = 40
        def_lev_b(3) = 70  
        def_lev_b(4) = 110
        def_lev_b(5) = 170
        def_lev_b(6) = 260
        def_lev_b(7) = 390
        def_lev_b(8) = 610  
        def_lev_b(9) = 1000
        def_lev_b(10) = 2000
        def_lev_b(11) = 4000
        def_lev_b(12) = 6000
        def_lev_b(13) = 8000
        def_lev_b(14) = 10000
        def_lev_b(15) = 12000
        def_lev_b(16) = 15000

!-------------------------------------------------------------------------------
! Section 1.1.8: MLS from AURA
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 387 .and. satellite == 785) THEN
!!!!!!! As introduced by Elias Holm:
!        def_lev_t(1) = 21544
!        def_lev_t(2) = 14678
!        def_lev_t(3) = 10000
!        def_lev_t(4) = 6813
!        def_lev_t(5) = 4642
!        def_lev_t(6) = 3162
!        def_lev_t(7) = 2154
!        def_lev_t(8) = 1468
!        def_lev_t(9) = 1000
!        def_lev_t(10) = 681
!        def_lev_t(11) = 464
!        def_lev_t(12) = 316
!        def_lev_t(13) = 215
!        def_lev_t(14) = 147
!        def_lev_t(15) = 100
!        def_lev_t(16) = 68.1
!        def_lev_t(17) = 46.4
!        def_lev_t(18) = 31.6
!        def_lev_t(19) = 21.5
!        def_lev_t(20) = 14.7
!        def_lev_t(21) = 10
!
!        def_lev_b(1) = 31623
!        def_lev_b(2) = 21544
!        def_lev_b(3) = 14678
!        def_lev_b(4) = 10000
!        def_lev_b(5) = 6813
!        def_lev_b(6) = 4642
!        def_lev_b(7) = 3162
!        def_lev_b(8) = 2154
!        def_lev_b(9) = 1468
!        def_lev_b(10) = 1000
!        def_lev_b(11) = 681
!        def_lev_b(12) = 464
!        def_lev_b(13) = 316
!        def_lev_b(14) = 215
!        def_lev_b(15) = 147
!        def_lev_b(16) = 100
!        def_lev_b(17) = 68.1
!        def_lev_b(18) = 46.4
!        def_lev_b(19) = 31.6
!        def_lev_b(20) = 21.5
!        def_lev_b(21) = 14.7

        def_lev_b(1) = 21544
        def_lev_b(2) = 14678
        def_lev_b(3) = 10000
        def_lev_b(4) = 6813
        def_lev_b(5) = 4642
        def_lev_b(6) = 3162
        def_lev_b(7) = 2154
        def_lev_b(8) = 1468
        def_lev_b(9) = 1000
        def_lev_b(10) = 681
        def_lev_b(11) = 464
        def_lev_b(12) = 316
        def_lev_b(13) = 215
        def_lev_b(14) = 147
        def_lev_b(15) = 100
        def_lev_b(16) = 68
        def_lev_b(17) = 22

        def_lev_t(1) = 14678
        def_lev_t(2) = 10000
        def_lev_t(3) = 6813
        def_lev_t(4) = 4642
        def_lev_t(5) = 3162
        def_lev_t(6) = 2154
        def_lev_t(7) = 1468
        def_lev_t(8) = 1000
        def_lev_t(9) =  681
        def_lev_t(10) = 464
        def_lev_t(11) = 316
        def_lev_t(12) = 215
        def_lev_t(13) = 147
        def_lev_t(14) = 100
        def_lev_t(15) =  68
        def_lev_t(16) =  22
        def_lev_t(17) =   2

      ELSE
        PRINT*, 'SET_LEV_BOUNDARIES: option not realised yet for temp'
        CALL EXIT(1)
      ENDIF
    ENDIF
!-------------------------------------------------------------------------------
! Section 2: Set default values for ozone or pwc layers
!-------------------------------------------------------------------------------
  CASE('o3','o3knmi','o3msg','pwc')

    IF(     SIZE(def_lev_b) /= SIZE(def_lev_t))THEN
      PRINT*, 'SET_LEV_BOUNDARIES: Should have SIZE(def_lev_b)=SIZE(def_lev_t)'
      CALL EXIT(1)
    ENDIF
    IF ( ALL(def_lev_b == rundef) .OR. ALL(def_lev_t == rundef) )THEN
!-------------------------------------------------------------------------------
! Section 2.1: Use input satellite layers
!-------------------------------------------------------------------------------
    IF(.not.l_inter) THEN
!-------------------------------------------------------------------------------
! Section 2.1.1: GOME
!-------------------------------------------------------------------------------
      IF (satellite == 2 .and. sensor == 170) THEN
        IF(SIZE(def_lev_t) == 1) THEN        ! total column O3 from GOME
          def_lev_t(1)=12
          def_lev_b(1)=101325
        ELSE                       ! O3 profile from GOME
          !!ADE  put profile information when available
        ENDIF

!-------------------------------------------------------------------------------
! Section 2.1.2: SCIAMACHY
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 175) THEN   
        def_lev_t(1)=10
        def_lev_b(1)=101325

!-------------------------------------------------------------------------------
! Section 2.1.3: TOMS
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 431) THEN  
        def_lev_t(1)=10
        def_lev_b(1)=101325

!-------------------------------------------------------------------------------
! Section 2.1.4: SBUV
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 624) THEN

        def_lev_t(1) = 12
        def_lev_t(2) = 99
        def_lev_t(3) = 198
        def_lev_t(4) = 396
        def_lev_t(5) = 792
        def_lev_t(6) = 1583

        def_lev_b(1) = 99
        def_lev_b(2) = 198
        def_lev_b(3) = 396
        def_lev_b(4) = 792
        def_lev_b(5) = 1583
        def_lev_b(6) = 101325

!-------------------------------------------------------------------------------
! Section 2.1.5: MLS from UARS   
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 386 .and. satellite == 781) THEN

!ADE        def_lev_t(1) = 1. 
!ADE        def_lev_t(2) = 2.
!ADE        def_lev_t(3) = 3.
!ADE        def_lev_t(4) = 7.
!ADE        def_lev_t(5) = 15.
!ADE        def_lev_t(6) = 32.
!ADE        def_lev_t(7) = 68.
!ADE        def_lev_t(8) = 147.
!ADE        def_lev_t(9) = 316.
!ADE        def_lev_t(10) = 681.
!ADE        def_lev_t(11) = 1468.
!ADE        def_lev_t(12) = 3162.
!ADE        def_lev_t(13) = 6813.

!ADE        def_lev_b(1) = 2. 
!ADE        def_lev_b(2) = 3.
!ADE        def_lev_b(3) = 7.
!ADE        def_lev_b(4) = 15.
!ADE        def_lev_b(5) = 32.
!ADE        def_lev_b(6) = 68.
!ADE        def_lev_b(7) = 147.
!ADE        def_lev_b(8) = 316.
!ADE        def_lev_b(9) = 681.
!ADE        def_lev_b(10) = 1468.
!ADE        def_lev_b(11) = 3162.
!ADE        def_lev_b(12) = 6813.
!ADE        def_lev_b(13) = 14678

        def_lev_t(1) = 6813.
        def_lev_t(2) = 3162.
        def_lev_t(3) = 1468.
        def_lev_t(4) = 681.
        def_lev_t(5) = 316.
        def_lev_t(6) = 147.
        def_lev_t(7) = 68.
        def_lev_t(8) = 32.
        def_lev_t(9) = 15.
        def_lev_t(10) = 7.
        def_lev_t(11) = 3.
        def_lev_t(12) = 2.
        def_lev_t(13) = 1.

        def_lev_b(1) = 14678
        def_lev_b(2) = 6813.
        def_lev_b(3) = 3162.
        def_lev_b(4) = 1468.
        def_lev_b(5) = 681.
        def_lev_b(6) = 316.
        def_lev_b(7) = 147.
        def_lev_b(8) = 68.
        def_lev_b(9) = 32.
        def_lev_b(10) = 15.
        def_lev_b(11) = 7.
        def_lev_b(12) = 3.
        def_lev_b(13) = 2.
!-------------------------------------------------------------------------------
! Section 2.1.6: MIPAS from ENVISAT
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 161 .and. satellite == 60) THEN
        def_lev_t(1) = 10
        def_lev_t(2) = 20
        def_lev_t(3) = 40
        def_lev_t(4) = 70  
        def_lev_t(5) = 110
        def_lev_t(6) = 170
        def_lev_t(7) = 260
        def_lev_t(8) = 390
        def_lev_t(9) = 610 
        def_lev_t(10) = 1000
        def_lev_t(11) = 2000
        def_lev_t(12) = 4000
        def_lev_t(13) = 6000
        def_lev_t(14) = 8000
        def_lev_t(15) = 10000
        def_lev_t(16) = 100         ! integrated column

        def_lev_b(1) = 20
        def_lev_b(2) = 40
        def_lev_b(3) = 70  
        def_lev_b(4) = 110
        def_lev_b(5) = 170
        def_lev_b(6) = 260
        def_lev_b(7) = 390
        def_lev_b(8) = 610  
        def_lev_b(9) = 1000
        def_lev_b(10) = 2000
        def_lev_b(11) = 4000
        def_lev_b(12) = 6000
        def_lev_b(13) = 8000
        def_lev_b(14) = 10000
        def_lev_b(15) = 15000
        def_lev_b(16) = 10000      ! integrated column between 1 and 100 hPa

!-------------------------------------------------------------------------------
! Section 2.1.7: GOMOS from ENVISAT
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 172 .and. satellite == 60) THEN
        def_lev_t(1) = 10
        def_lev_t(2) = 20
        def_lev_t(3) = 40
        def_lev_t(4) = 70  
        def_lev_t(5) = 110
        def_lev_t(6) = 170
        def_lev_t(7) = 260
        def_lev_t(8) = 390
        def_lev_t(9) = 610 
        def_lev_t(10) = 1000
        def_lev_t(11) = 2000
        def_lev_t(12) = 4000
        def_lev_t(13) = 6000
        def_lev_t(14) = 8000
        def_lev_t(15) = 10000
        def_lev_t(16) = 100         ! integrated column

        def_lev_b(1) = 20
        def_lev_b(2) = 40
        def_lev_b(3) = 70  
        def_lev_b(4) = 110
        def_lev_b(5) = 170
        def_lev_b(6) = 260
        def_lev_b(7) = 390
        def_lev_b(8) = 610  
        def_lev_b(9) = 1000
        def_lev_b(10) = 2000
        def_lev_b(11) = 4000
        def_lev_b(12) = 6000
        def_lev_b(13) = 8000
        def_lev_b(14) = 10000
        def_lev_b(15) = 15000
        def_lev_b(16) = 7500      ! integrated column between 1 and 75 hPa

!-------------------------------------------------------------------------------
! Section 2.1.8: MLS from AURA
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 387 .and. satellite == 785) THEN
!        def_lev_t(1) = 21544
!        def_lev_t(2) = 14678
!        def_lev_t(3) = 10000
!        def_lev_t(4) = 6813
!        def_lev_t(5) = 4642
!        def_lev_t(6) = 3162
!        def_lev_t(7) = 2154
!        def_lev_t(8) = 1468
!        def_lev_t(9) = 1000
!        def_lev_t(10) = 681
!        def_lev_t(11) = 464
!        def_lev_t(12) = 316
!        def_lev_t(13) = 215
!        def_lev_t(14) = 147
!        def_lev_t(15) = 100
!        def_lev_t(16) = 68.1
!        def_lev_t(17) = 46.4
!        def_lev_t(18) = 31.6
!        def_lev_t(19) = 21.5
!        def_lev_t(20) = 14.7
!        def_lev_t(21) = 10
!
!        def_lev_b(1) = 31623
!        def_lev_b(2) = 21544
!        def_lev_b(3) = 14678
!        def_lev_b(4) = 10000
!        def_lev_b(5) = 6813
!        def_lev_b(6) = 4642
!        def_lev_b(7) = 3162
!        def_lev_b(8) = 2154
!        def_lev_b(9) = 1468
!        def_lev_b(10) = 1000
!        def_lev_b(11) = 681
!        def_lev_b(12) = 464
!        def_lev_b(13) = 316
!        def_lev_b(14) = 215
!        def_lev_b(15) = 147
!        def_lev_b(16) = 100
!        def_lev_b(17) = 68.1
!        def_lev_b(18) = 46.4
!        def_lev_b(19) = 31.6
!        def_lev_b(20) = 21.5
!        def_lev_b(21) = 14.7


        def_lev_b(1) = 21544
        def_lev_b(2) = 14678
        def_lev_b(3) = 10000
        def_lev_b(4) = 6813
        def_lev_b(5) = 4642
        def_lev_b(6) = 3162
        def_lev_b(7) = 2154
        def_lev_b(8) = 1468
        def_lev_b(9) = 1000
        def_lev_b(10) = 681
        def_lev_b(11) = 464
        def_lev_b(12) = 316
        def_lev_b(13) = 215
        def_lev_b(14) = 147
        def_lev_b(15) = 100
        def_lev_b(16) = 68
        def_lev_b(17) = 22

        def_lev_t(1) = 14678
        def_lev_t(2) = 10000
        def_lev_t(3) = 6813
        def_lev_t(4) = 4642
        def_lev_t(5) = 3162
        def_lev_t(6) = 2154
        def_lev_t(7) = 1468
        def_lev_t(8) = 1000
        def_lev_t(9) =  681
        def_lev_t(10) = 464
        def_lev_t(11) = 316
        def_lev_t(12) = 215
        def_lev_t(13) = 147
        def_lev_t(14) = 100
        def_lev_t(15) =  68
        def_lev_t(16) =  22
        def_lev_t(17) =   2


!-------------------------------------------------------------------------------
! Section 2.1.9: SEVIRI from METEOSAT-8
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 207 .and. (satellite == 55 .or. satellite == 56)) THEN
        def_lev_t(1)=10
        def_lev_b(1)=101325

!-------------------------------------------------------------------------------
! Section 2.1.10: OMI
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 394) THEN   
        def_lev_t(1)=12
        def_lev_b(1)=101325

!-------------------------------------------------------------------------------
! Section 2.1.11: GOME2
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 220) THEN   
        def_lev_t(1)=12
        def_lev_b(1)=101325

!-------------------------------------------------------------------------------
! Section 2.1.12: other instruments
!-------------------------------------------------------------------------------
      ELSE
        PRINT*, &
         'SET_LEV_BOUNDARIES : boundaries for satellite/sensor undefined at the moment '
        PRINT*, satellite, sensor
        CALL EXIT(1)
      ENDIF

!-------------------------------------------------------------------------------
! Section 2.2: Use standard pressure levels for output
!-------------------------------------------------------------------------------
    ELSEIF(l_inter) THEN

!-------------------------------------------------------------------------------
! Section 2.2.1: SBUV
!-------------------------------------------------------------------------------
      IF (sensor == 624) THEN

        def_lev_t(1) = 12
        def_lev_t(2) = 99
        def_lev_t(3) = 198
        def_lev_t(4) = 396
        def_lev_t(5) = 792
        def_lev_t(6) = 1583
        def_lev_t(7) = 12

        def_lev_b(1) = 99
        def_lev_b(2) = 198
        def_lev_b(3) = 396
        def_lev_b(4) = 792
        def_lev_b(5) = 1583
        def_lev_b(6) = 101325
        def_lev_b(7) = 101325

!-------------------------------------------------------------------------------
! Section 2.1.2: MIPAS from ENVISAT
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 161 .and. satellite == 60) THEN
        def_lev_t(1) = 10
        def_lev_t(2) = 20
        def_lev_t(3) = 40
        def_lev_t(4) = 70  
        def_lev_t(5) = 110
        def_lev_t(6) = 170
        def_lev_t(7) = 260
        def_lev_t(8) = 390
        def_lev_t(9) = 610 
        def_lev_t(10) = 1000
        def_lev_t(11) = 2000
        def_lev_t(12) = 4000
        def_lev_t(13) = 6000
        def_lev_t(14) = 8000
        def_lev_t(15) = 10000
        def_lev_t(16) = 100         ! integrated column

        def_lev_b(1) = 20
        def_lev_b(2) = 40
        def_lev_b(3) = 70  
        def_lev_b(4) = 110
        def_lev_b(5) = 170
        def_lev_b(6) = 260
        def_lev_b(7) = 390
        def_lev_b(8) = 610  
        def_lev_b(9) = 1000
        def_lev_b(10) = 2000
        def_lev_b(11) = 4000
        def_lev_b(12) = 6000
        def_lev_b(13) = 8000
        def_lev_b(14) = 10000
        def_lev_b(15) = 15000
        def_lev_b(16) = 10000      ! integrated column between 1 and 100 hPa

!-------------------------------------------------------------------------------
! Section 2.1.3: GOMOS from ENVISAT
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 172 .and. satellite == 60) THEN
        def_lev_t(1) = 10
        def_lev_t(2) = 20
        def_lev_t(3) = 40
        def_lev_t(4) = 70  
        def_lev_t(5) = 110
        def_lev_t(6) = 170
        def_lev_t(7) = 260
        def_lev_t(8) = 390
        def_lev_t(9) = 610 
        def_lev_t(10) = 1000
        def_lev_t(11) = 2000
        def_lev_t(12) = 4000
        def_lev_t(13) = 6000
        def_lev_t(14) = 8000
        def_lev_t(15) = 10000
        def_lev_t(16) = 100         ! integrated column

        def_lev_b(1) = 20
        def_lev_b(2) = 40
        def_lev_b(3) = 70  
        def_lev_b(4) = 110
        def_lev_b(5) = 170
        def_lev_b(6) = 260
        def_lev_b(7) = 390
        def_lev_b(8) = 610  
        def_lev_b(9) = 1000
        def_lev_b(10) = 2000
        def_lev_b(11) = 4000
        def_lev_b(12) = 6000
        def_lev_b(13) = 8000
        def_lev_b(14) = 10000
        def_lev_b(15) = 15000
        def_lev_b(16) = 7500      ! integrated column between 1 and 75 hPa

!-------------------------------------------------------------------------------
! Section 2.1.8: MLS from AURA
!-------------------------------------------------------------------------------
      ELSEIF (sensor == 387 .and. satellite == 785) THEN
!        def_lev_t(1) = 21544
!        def_lev_t(2) = 14678
!        def_lev_t(3) = 10000
!        def_lev_t(4) = 6813
!        def_lev_t(5) = 4642
!        def_lev_t(6) = 3162
!        def_lev_t(7) = 2154
!        def_lev_t(8) = 1468
!        def_lev_t(9) = 1000
!        def_lev_t(10) = 681
!        def_lev_t(11) = 464
!        def_lev_t(12) = 316
!        def_lev_t(13) = 215
!        def_lev_t(14) = 147
!        def_lev_t(15) = 100
!        def_lev_t(16) = 68.1
!        def_lev_t(17) = 46.4
!        def_lev_t(18) = 31.6
!        def_lev_t(19) = 21.5
!        def_lev_t(20) = 14.7
!        def_lev_t(21) = 10
!
!        def_lev_b(1) = 31623
!        def_lev_b(2) = 21544
!        def_lev_b(3) = 14678
!        def_lev_b(4) = 10000
!        def_lev_b(5) = 6813
!        def_lev_b(6) = 4642
!        def_lev_b(7) = 3162
!        def_lev_b(8) = 2154
!        def_lev_b(9) = 1468
!        def_lev_b(10) = 1000
!        def_lev_b(11) = 681
!        def_lev_b(12) = 464
!        def_lev_b(13) = 316
!        def_lev_b(14) = 215
!        def_lev_b(15) = 147
!        def_lev_b(16) = 100
!        def_lev_b(17) = 68.1
!        def_lev_b(18) = 46.4
!        def_lev_b(19) = 31.6
!        def_lev_b(20) = 21.5
!        def_lev_b(21) = 14.7

        def_lev_b(1) = 21544
        def_lev_b(2) = 14678
        def_lev_b(3) = 10000
        def_lev_b(4) = 6813
        def_lev_b(5) = 4642
        def_lev_b(6) = 3162
        def_lev_b(7) = 2154
        def_lev_b(8) = 1468
        def_lev_b(9) = 1000
        def_lev_b(10) = 681
        def_lev_b(11) = 464
        def_lev_b(12) = 316
        def_lev_b(13) = 215
        def_lev_b(14) = 147
        def_lev_b(15) = 100
        def_lev_b(16) = 68
        def_lev_b(17) = 22

        def_lev_t(1) = 14678
        def_lev_t(2) = 10000
        def_lev_t(3) = 6813
        def_lev_t(4) = 4642
        def_lev_t(5) = 3162
        def_lev_t(6) = 2154
        def_lev_t(7) = 1468
        def_lev_t(8) = 1000
        def_lev_t(9) =  681
        def_lev_t(10) = 464
        def_lev_t(11) = 316
        def_lev_t(12) = 215
        def_lev_t(13) = 147
        def_lev_t(14) = 100
        def_lev_t(15) =  68
        def_lev_t(16) =  22
        def_lev_t(17) =   2
      ELSE
        PRINT*, 'SET_LEV_BOUNDARIES: option not realised yet'
        CALL EXIT(1)
      ENDIF
    ENDIF
  ENDIF

!-------------------------------------------------------------------------------
! Section 3: Set default values for AMV levels if required
!-------------------------------------------------------------------------------
  CASE('amv_speed','amv_dir','amv_u','amv_v','amv_vd',&
   &   'dbamv_speed','dbamv_dir','dbamv_u','dbamv_v','dbamv_vd')
    IF(     SIZE(def_lev_b) /= SIZE(def_lev_t))THEN
      PRINT*, 'SET_LEV_BOUNDARIES: Should have SIZE(def_lev_b)=SIZE(def_lev_t)'
      CALL EXIT(1)
    ENDIF
    IF ( ALL(def_lev_b == rundef) .OR. ALL(def_lev_t == rundef) )THEN
      IF (SIZE(def_lev_t) /= 3) THEN
          PRINT*, 'SET_LEV_BOUNDARIES: Should have SIZE(def_lev_t)=3'
          CALL EXIT(1)
      ENDIF
      
      def_lev_b(1) = 110000.  ! [Pa]
      def_lev_b(2) = 70000.
      def_lev_b(3) = 40000.

      def_lev_t(1) = 70000.
      def_lev_t(2) = 40000.
      def_lev_t(3) = 0.
    ENDIF
  
!-------------------------------------------------------------------------------
! Section 4: Set default values for GPSRO levels if required
!-------------------------------------------------------------------------------
  CASE('gpsro')
    IF(     SIZE(def_lev_b) /= SIZE(def_lev_t))THEN
      PRINT*, 'SET_LEV_BOUNDARIES: Should have SIZE(def_lev_b)=SIZE(def_lev_t)'
      CALL EXIT(1)
    ENDIF
    IF ( ALL(def_lev_b == rundef) .OR. ALL(def_lev_t == rundef) )THEN
      IF (SIZE(def_lev_t) /= 50) THEN
          PRINT*, 'SET_LEV_BOUNDARIES: Should have SIZE(def_lev_t)=50'
          CALL EXIT(1)
      ENDIF
      
      def_lev_b(1) = 0.  ! [Km]
      def_lev_b(2) = 1.
      def_lev_b(3) = 2.
      def_lev_b(4) = 3.
      def_lev_b(5) = 4.
      def_lev_b(6) = 5.
      def_lev_b(7) = 6.
      def_lev_b(8) = 7.
      def_lev_b(9) = 8.
      def_lev_b(10) = 9.
      def_lev_b(11) = 10.
      def_lev_b(12) = 11.
      def_lev_b(13) = 12.
      def_lev_b(14) = 13.
      def_lev_b(15) = 14.
      def_lev_b(16) = 15.
      def_lev_b(17) = 16.
      def_lev_b(18) = 17.
      def_lev_b(19) = 18.
      def_lev_b(20) = 19.
      def_lev_b(21) = 20.
      def_lev_b(22) = 21.
      def_lev_b(23) = 22.
      def_lev_b(24) = 23.
      def_lev_b(25) = 24.
      def_lev_b(26) = 25.
      def_lev_b(27) = 26.
      def_lev_b(28) = 27.
      def_lev_b(29) = 28.
      def_lev_b(30) = 29.
      def_lev_b(31) = 30.
      def_lev_b(32) = 31.
      def_lev_b(33) = 32.
      def_lev_b(34) = 33.
      def_lev_b(35) = 34.
      def_lev_b(36) = 35.
      def_lev_b(37) = 36.
      def_lev_b(38) = 37.
      def_lev_b(39) = 38.
      def_lev_b(40) = 39.
      def_lev_b(41) = 40.
      def_lev_b(42) = 41.
      def_lev_b(43) = 42.
      def_lev_b(44) = 43.
      def_lev_b(45) = 44.
      def_lev_b(46) = 45.
      def_lev_b(47) = 46.
      def_lev_b(48) = 47.
      def_lev_b(49) = 48.
      def_lev_b(50) = 49.
      
      def_lev_t(1) = 1.  ! [Km]
      def_lev_t(2) = 2.
      def_lev_t(3) = 3.
      def_lev_t(4) = 4.
      def_lev_t(5) = 5.
      def_lev_t(6) = 6.
      def_lev_t(7) = 7.
      def_lev_t(8) = 8.
      def_lev_t(9) = 9.
      def_lev_t(10) = 10.
      def_lev_t(11) = 11.
      def_lev_t(12) = 12.
      def_lev_t(13) = 13.
      def_lev_t(14) = 14.
      def_lev_t(15) = 15.
      def_lev_t(16) = 16.
      def_lev_t(17) = 17.
      def_lev_t(18) = 18.
      def_lev_t(19) = 19.
      def_lev_t(20) = 20.
      def_lev_t(21) = 21.
      def_lev_t(22) = 22.
      def_lev_t(23) = 23.
      def_lev_t(24) = 24.
      def_lev_t(25) = 25.
      def_lev_t(26) = 26.
      def_lev_t(27) = 27.
      def_lev_t(28) = 28.
      def_lev_t(29) = 29.
      def_lev_t(30) = 30.
      def_lev_t(31) = 31.
      def_lev_t(32) = 32.
      def_lev_t(33) = 33.
      def_lev_t(34) = 34.
      def_lev_t(35) = 35.
      def_lev_t(36) = 36.
      def_lev_t(37) = 37.
      def_lev_t(38) = 38.
      def_lev_t(39) = 39.
      def_lev_t(40) = 40.
      def_lev_t(41) = 41.
      def_lev_t(42) = 42.
      def_lev_t(43) = 43.
      def_lev_t(44) = 44.
      def_lev_t(45) = 45.
      def_lev_t(46) = 46.
      def_lev_t(47) = 47.
      def_lev_t(48) = 48.
      def_lev_t(49) = 49.
      def_lev_t(50) = 50.
    ENDIF
  END SELECT

!-------------------------------------------------------------------------------
! Section 5: Pick selected levels
!-------------------------------------------------------------------------------

  DO i=1,SIZE(isel_chan)
    lev_t(i) = def_lev_t(isel_chan(i))
    lev_b(i) = def_lev_b(isel_chan(i))
  END DO
  
  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE set_lev_boundaries

SUBROUTINE uv2df_switch(ru,rv,rdd,rff,switch)
!-------------------------------------------------------------------------------
!
! Description:
! Routine to convert (u,v) <-> (dd, ff) for whole arrays
! dd = 0 : north
! set required coordinates to 0.0 before call
! switch=0 : compute rdd and rff
! switch=1 : compute ru  and rv
!
! Author : Niels Bormann
!
! History:
! Version    Date            Name
! ---------- ----------      ----
! Original   23 Aug 2000  Niels Bormann  (based on MR's uv2df_switch)
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

!-----------------------------------------------------------
!   Arguments
!-----------------------------------------------------------
  REAL(KIND=8), DIMENSION(:)  :: ru, rv
  REAL(KIND=8), DIMENSION(:)  :: rdd, rff
  INTEGER             :: switch

!-----------------------------------------------------------
!   Variables
!-----------------------------------------------------------

  REAL(KIND=8), DIMENSION(SIZE(ru)) :: u,v,dd,ff, alpha
  INTEGER i

!-------------------------------------------------------------------------------
! Begin subroutine uv2df_switch 
!-------------------------------------------------------------------------------

  u  = ru
  v  = rv
  dd = rdd
  ff = rff

!---- U,V GIVEN 
  IF ( switch == 0 ) THEN

    DO i=1,SIZE(u) 
      rdd(i)   = direction(u(i),v(i))
    ENDDO
    rff   = SQRT(u**2+v**2)

!----- DD,FF GIVEN  
  ELSEIF ( switch == 1 ) THEN

    alpha = 1.5 * pi - (dd * pi180) 

    u     = ff * COS(alpha)
    v     = ff * SIN(alpha)

    ru    = u
    rv    = v
  ENDIF

  RETURN
END SUBROUTINE uv2df_switch

REAL(8) FUNCTION direction(ru,rv)
!-------------------------------------------------------------------------------
!
! Description:
! Routine to convert (u,v) to direction 
! Author : Niels Bormann
!
! History:
! Version    Date            Name
! ---------- ----------      ----
! Original   20020514        Niels Bormann  (based on MR's uv2df_switch)
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

!-----------------------------------------------------------
!   Arguments
!-----------------------------------------------------------
  REAL(8), INTENT(IN)   :: ru, rv

!-----------------------------------------------------------
!   Variables
!-----------------------------------------------------------

!-------------------------------------------------------------------------------
! Begin function direction
!-------------------------------------------------------------------------------
IF(ru==0.0D0)THEN
  direction = pi/2.0D0 + SIGN(1.0D0,rv)*pi/2.0D0
ELSE
  direction = pi - ATAN(rv / ru) + SIGN(1.0D0,ru)*pi/2.0D0
ENDIF
direction    = direction/pi180

RETURN
END FUNCTION direction

! Module procedure for reading in an external bias correction
!-------------------------------------------------------------
SUBROUTINE read_bcor_ext(unit,satellite,nchan,bcor_ext) 
!-------------------------------------------------------------------------------
!
! Description:
!   Opens file with external bias correction and reads in the coefficients for
!   each channel and the number of predictors
!   Input file in binary format ("coeft_*" file output from calc_bias_1c.f90)
!
! Warning: not implemented/tested for satellites other than GEOS (METEOSAT), 
!          i.e. check the results when using it for other satellites !!!!
!
! Author : Christina K"opken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   20000712   Christina K"opken
!
!===============================================================================

IMPLICIT NONE

! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)        ::    &
    unit        ,&! unit number for file
    satellite   ,&! satellite number
    nchan         ! number of channels

  TYPE(bcor), INTENT(INOUT)  ::    &
    bcor_ext      !  structure for external bias correction

  INTEGER                    ::    &
    iradtype               ! type of radiance (not used)

  INTEGER          ::     &
    i,ii,j,jband,nchan_read       ! indices

  REAL(KIND=JPIL)     ::   &
    coef_sat             ,&! satellite in coefficients file
    coef_year            ,&! date of coeffs : year
    coef_month           ,&! date of coeffs : month
    coef_day             ,&! date of coeffs : day
    reser(bcor_ext%ncoeffchan)       ,&! info in file, not used here
    vmean_dep(bcor_ext%ncoeffchan)   ,&! info in file, not used here
    vstd_dep(bcor_ext%ncoeffchan)      ! info in file, not used here
    
!-------------------------------------------------------------------------------
! Begin Subroutine read_bcor_ext
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1. Open input file
!-------------------------------------------------------------------------------

  PRINT *
  PRINT *,'Read external bias correction coeffs from : bcor_ext'
  OPEN(unit,FILE='bcor_ext',FORM='UNFORMATTED',STATUS='OLD')

!-------------------------------------------------------------------------------
! Section 2. Read information, bias correction regression coefficient
!-------------------------------------------------------------------------------
  READ(unit) coef_sat, coef_year, coef_month, coef_day, bcor_ext%npred, &
             iradtype, bcor_ext%nscanpos, bcor_ext%nbands
  PRINT *,'Time of external bias correction coefs :',&
          coef_sat,coef_year,coef_month,coef_day
  PRINT *,'Number of predictors :',bcor_ext%npred
  IF (bcor_ext%l_scan_cor) THEN
     PRINT *,'Number of scan pos :',bcor_ext%nscanpos
     PRINT *,'Number of lat bands:',bcor_ext%nbands
  ENDIF

  ! check dimensions
  IF (bcor_ext%npred > 4 .or. bcor_ext%npred > maxpreds ) THEN
         PRINT *,'READ_BCOR_EXT: error external bcor : more than 4 predictors, correct ?!?!'
         CALL EXIT(1)
  ENDIF
  IF (bcor_ext%nscanpos > maxscanpos) THEN
         PRINT *,'READ_BCOR_EXT: error external bcor : more than maxscanpos scan positions'
         CALL EXIT(1)
  ENDIF
  IF (bcor_ext%nbands > maxbands ) THEN
         PRINT *,'READ_BCOR_EXT: error external bcor : more than maxbands latitude bands'
         CALL EXIT(1)
  ENDIF
  IF (satellite /= coef_sat) THEN
     PRINT *,'READ_BCOR_EXT: Wrong satellite id in external bias correction file ?!'
     PRINT *,'I treat :',satellite,'   I read coeffs for :',coef_sat
     CALL EXIT(1)
  ENDIF
! nchan_read=MIN(bcor_ext%ncoeffchan,nchan)
  nchan_read=bcor_ext%ncoeffchan         ! defined in sat_monitor, info NOT
                                         ! contained in bcor_ext file....
  PRINT *,'Read coeffs for number of channels',nchan_read
  IF (nchan > bcor_ext%ncoeffchan) THEN
      PRINT*, 'READ_BCOR_EXT: More channels used than in external bias corr file'
      CALL EXIT(1)
  ENDIF

  DO i=1,nchan_read
     READ(unit) ii, vmean_dep(i), vstd_dep(i), reser(i), &
                (bcor_ext%coef(i,j),j=1,bcor_ext%npred), bcor_ext%coef0(i)
!    PRINT 505, ii, vmean_dep(i), vstd_dep(i), reser(i), & 
!               (bcor_ext%coef(i,j),j=1,bcor_ext%npred), bcor_ext%coef0(i)
  ENDDO
  PRINT *,'bias correction coefficients read'
  DO i=1,nchan_read
     PRINT 505, ii, vmean_dep(i), vstd_dep(i), reser(i), & 
                (bcor_ext%coef(i,j),j=1,bcor_ext%npred), bcor_ext%coef0(i)
 505     FORMAT (1X,I3,3F8.2,8F12.5)
  ENDDO

!-------------------------------------------------------------------------------
! Section 3. Read scan correction regression coefficients
!-------------------------------------------------------------------------------
  IF (bcor_ext%l_scan_cor) THEN
   ! set fixed values for latitude band calculations
     bcor_ext%band_div = 180.0/bcor_ext%nbands + 0.0001
     bcor_ext%band_off = bcor_ext%nbands/2 + 1
     DO i=1,nchan_read
       DO jband=1,bcor_ext%nbands
            READ(unit) j,bcor_ext%scancoef(i,1:bcor_ext%nscanpos,jband)
!           PRINT 506, j,bcor_ext%scancoef(i,1:bcor_ext%nscanpos,jband)
!506        FORMAT (i3,1X,30f7.3)
       ENDDO
     ENDDO
     PRINT *,'scan correction coefficients read'
  ENDIF

  CLOSE(unit)

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE read_bcor_ext


! Module procedure for calculating scan correction
!-------------------------------------------------------------
SUBROUTINE get_scancorr(mchan,mscan,mband,rlat,ipos, &
                        scan_cor_coef,banddiv,bandoff, &
                        scan_cor)
!-------------------------------------------------------------------------------
!
! Description:
!   Computed scan correction depending on scan position and latitude band
!   (based on subroutine GET_SCORR from calc_bias_1c.f90 from obstat/bias_sat)
!
! Author : Christina K"opken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   20020808   Christina K"opken
!
!===============================================================================

IMPLICIT NONE

! call parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)        ::    &
    mchan,mscan,mband    ,& ! number of channels,scan positions, lat. bands
    bandoff              ,& ! value to compute position in lat band
    ipos                    ! scan position

  REAL, INTENT(IN)          ::    &
    rlat                 ,& ! latitude of OBS
    banddiv                 ! value to compute position in lat band

  REAL(KIND=JPIL), INTENT(IN)          ::    &
    scan_cor_coef(mchan,mscan,mband)     ! coefficients per channel/scan/band

  REAL, INTENT(OUT)       ::    &
    scan_cor(mchan)         ! scan correction per channel
    
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
  INTEGER    ::  iband, i
  REAL       ::  bandlat,bandlim_up,bandlim_lo

!-------------------------------------------------------------------------------
! Begin Subroutine get_scancorr
!-------------------------------------------------------------------------------

  IF (rlat > 90. .or. rlat < -90. ) THEN
      PRINT *,'get_scancorr : erroneous lat :', rlat 
      CALL EXIT(1)
  ENDIF
  IF (ipos < 1 .or. ipos > mscan) THEN
      PRINT *,'get_scancorr : erroneous scan pos :', ipos
      CALL EXIT(1)
  ENDIF

  iband   = FLOOR(rlat/banddiv) + bandoff
  bandlat = FLOOR(rlat/banddiv)*banddiv

  bandlim_up=bandlat+banddiv/2
  bandlim_lo=bandlat-banddiv/2

  IF (rlat >= bandlim_up) THEN

    IF (iband < mband ) THEN
      scan_cor(1:mchan) = (rlat-bandlim_up) * scan_cor_coef(1:mchan,ipos,iband+1) / banddiv &
                 + ((bandlat+3*banddiv/2)-rlat)*scan_cor_coef(1:mchan,ipos,iband) / banddiv
    ELSE
      scan_cor(1:mchan) = scan_cor_coef(1:mchan,ipos,iband)
    ENDIF

  ELSEIF (rlat < bandlim_up) THEN

    IF (iband > 1) THEN
      scan_cor(1:mchan) = (rlat-bandlim_lo) * scan_cor_coef(1:mchan,ipos,iband  ) / banddiv &
                      + (bandlim_up - rlat) * scan_cor_coef(1:mchan,ipos,iband-1) / banddiv
    ELSE
      scan_cor(1:mchan) = scan_cor_coef(1:mchan,ipos,iband)
    ENDIF

  ENDIF

  PRINT *,'scan_corr : ',ipos,iband,rlat,scan_cor(1:5)

  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE get_scancorr

! Module function for remapping scan positions
!-------------------------------------------------------------
INTEGER FUNCTION def_scanpos(sensor,scanpos)
!-------------------------------------------------------------------------------
!
! Description:
!   Remap scan positions to values from 1 to 30.
!   Needed since it is done within bias correction calcualtion programs, there
!   for HIRS, AMSUB, and MHS, the 56 and 90 scan positions get remapped onto 30 positions
!   (based on function GET_SCAN from mod_rad_bias_1c.f90 from obstat/module)
!
! Author : Christina K"opken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   20020808   Christina K"opken
!
!===============================================================================

  IMPLICIT NONE
  INTEGER, INTENT(IN) ::    sensor, scanpos

!-------------------------------------------------------------------------------
! Begin function def_scanpos
!-------------------------------------------------------------------------------

  SELECT CASE (sensor)
  CASE(0)     ! HIRS
    IF ((scanpos > 56) .OR. (scanpos < 1)) THEN
      PRINT *, 'def_scanpos : unrecognized HIRS scan position ', scanpos
      ! def_scanpos = 56
      CALL EXIT(1)
    ELSE
      def_scanpos = MIN(1+(scanpos-2)/3,18)
    ENDIF

  CASE(4,15)    ! AMSUB & MHS
    IF ((scanpos > 90) .OR. (scanpos < 1)) THEN
      PRINT *, 'def_scanpos : unrecognized AMSUB/MHS scan position ', scanpos
      ! def_scanpos = 90
      CALL EXIT(1)
    ELSE
      def_scanpos = MAX(INT(scanpos/3),1)
    ENDIF

  CASE(3)    ! AMSUA
     def_scanpos = scanpos

  CASE DEFAULT
     PRINT *,'def_scanpos : sensor not defined, sensor=',sensor
     CALL EXIT(1)
  END SELECT

  RETURN
!-------------------------------------------------------------------------------
END FUNCTION def_scanpos


! End of module
!-------------------------------------------------------------------------------
END MODULE mod_sat_monitor

