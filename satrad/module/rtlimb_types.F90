!
module rtlimb_types
  ! Description:
  ! defines all derived types for RTLIMB
  !
  ! Copyright:
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !
  ! Method:
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0   16/03/2004  Original, addapted from rttov_types for RTMIPAS (N Bormann)
  !        19/12/2005  Modified for MLS   (N. Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  ! Imported Parameters:
  Use rtlimb_const, only: &
       & fastem_sp

  Use parkind1, Only : jpim,    jprb

  Implicit none

  ! Surface skin  
  Type sskin_type	
     Integer(Kind=jpim) :: surftype        ! 0=land, 1=sea, 2=sea-ice
     Real(Kind=jprb)    :: t		! radiative skin temperature (K)
     Real(Kind=jprb)    :: fastem(fastem_sp)  ! land/sea-ice surface parameters for fastem-2
  End Type sskin_type

  ! Surface 2m 
  Type s2m_type	
     Real(Kind=jprb) :: t		        ! temperature (K)
     Real(Kind=jprb) :: q                  ! water vapour (ppmv)
     Real(Kind=jprb) :: o                  ! ozone (ppmv)
     Real(Kind=jprb) :: p                  ! surface pressure (hPa)
     Real(Kind=jprb) :: z                  ! surface height [m]
     Real(Kind=jprb) :: u                  ! U wind component (m/s)
     Real(Kind=jprb) :: v                  ! V wind component (m/s)
  End Type s2m_type


  ! structure for atmospheric profiles on model pressure levels
  Type profile_type
     ! number of atmospheric levels
     Integer(Kind=jpim) :: nlevels
     ! ozone, CO2 and cloud liquid water profiles available
     logical :: ozone_data
     logical :: co2_data
     logical :: clw_data
     ! atmosphere defined on nlevels
     Real(Kind=jprb), Pointer :: p(:)      ! pressure (hPa)
     Real(Kind=jprb), Pointer :: t(:)      ! temperature (K)
     Real(Kind=jprb), Pointer :: q(:)      ! water vapour (ppmv)
     Real(Kind=jprb), Pointer :: o3(:)     ! ozone (ppmv)
     Real(Kind=jprb), Pointer :: co2(:)    ! carbon dioxide (ppmv)
     Real(Kind=jprb), Pointer :: clw(:)    ! cloud liquid water (kg/kg)
     Real(Kind=jprb), Pointer :: cgt(:)    ! Curtis Godson temperature (K)
     Real(Kind=jprb), Pointer :: cgw(:)    ! path weigthed water vapour (ppmv)
     Real(Kind=jprb), Pointer :: z(:)      ! Geometric height
     Real(Kind=jprb), Pointer :: zg(:)     ! Geopotential height
     ! surface
     Type(sskin_type) :: skin
     Type(s2m_type)   :: s2m
     Real(Kind=jprb)             :: radcrv
     Real(Kind=jprb)             :: lat
     !angles
     Real(Kind=jprb) :: zenangle
     ! Black body cloud
     Real(Kind=jprb) :: ctp               ! cloud top pressure  (hPa)
     Real(Kind=jprb) :: cfraction         ! cloud fraction (0 - 1) 1 for 100% cloud cover
  End Type profile_type

  ! satellite geometry
  Type geometry_type
     Real(Kind=jprb) :: sinzen
     Real(Kind=jprb) :: sinzen_sq
     Real(Kind=jprb) :: coszen
     Real(Kind=jprb) :: coszen_sq
     Real(Kind=jprb) :: seczen
     Real(Kind=jprb) :: seczen_sq
     Real(Kind=jprb) :: seczen_sqrt
     Real(Kind=jprb) :: seczen_minus1
     Real(Kind=jprb) :: seczen_minus1_sq
     Real(Kind=jprb) :: sinview
     Real(Kind=jprb) :: sinview_sq
     Real(Kind=jprb) :: cosview_sq
     Real(Kind=jprb) :: normzen
     Real(Kind=jprb), Pointer     :: pth(:)    ! Layer path lengths
  End Type geometry_type

  ! Predictors
  Type predictors_type
     ! the nxxxx could be set to 0 to indicate the abscence
     ! of the predictor, in that case there is no need to 
     ! allocate the corresponding predictor
     Integer(Kind=jpim) :: nlevels   ! number of levels for predictors (all same)
     Integer(Kind=jpim) :: nmixed    ! number of variables for Mixed Gases
     Integer(Kind=jpim) :: nwater    ! number of variables for Water Vapour
     Integer(Kind=jpim) :: nozone    ! number of variables for Ozone
     Integer(Kind=jpim) :: nwvcont   ! number of variables for WV Continuum
     Integer(Kind=jpim) :: nco2      ! number of variables for CO2
     Integer(Kind=jpim) :: ncloud    ! number of variables for MW Cloud
     Real(Kind=jprb), Pointer     :: mixedgas(:,:)     ! (nmixed,  nlevels)
     Real(Kind=jprb), Pointer     :: watervapour(:,:)  ! (nwater,  nlevels)
     Real(Kind=jprb), Pointer     :: ozone(:,:)        ! (nozone,  nlevels)
     Real(Kind=jprb), Pointer     :: wvcont(:,:)       ! (nwvcont, nlevels)
     Real(Kind=jprb), Pointer     :: co2(:,:)          ! (nco2,    nlevels)
     Real(Kind=jprb), Pointer     :: clw(:)            ! (nlevels)
  End Type predictors_type


  Type rtlimb_coef
     ! Structure for the storage of RTLIMB coefficients
     ! this may differ from what is stored in the coefficient files especially 
     ! for the units (ie kg/kg to ppmv)
     ! Gases are separated in MxG WV O3
     ! Number of levels is the same for all gases (taken from MxG).
     !
     Integer(Kind=jpim) :: id_platform	! platform   
     Integer(Kind=jpim) :: id_sat	! satellite  (.....)
     Integer(Kind=jpim) :: id_inst	! instrument (.....)
     Integer(Kind=jpim) :: id_sensor	! sensor        
     !  1 = Infrared
     !  2 = Micro Wave
     !  3 = High resolution
     Integer(Kind=jpim) :: id_comp_lvl	! RTLIMB version compatibility level
     Integer(Kind=jpim) :: id_creation_date(3)	! YYYY MM DD
     Character (len=80) :: id_creation		! Creation comment
     Character (len=32) :: id_Common_name	! usual name of the satellite


     !FAST_MODEL_VARIABLES section
     Character (len=32)    :: fmv_model_def  ! FMV definition (RTTOV6 OPTRAN RTTOV7)
     Integer(Kind=jpim)               :: fmv_chn        ! number of channels in file
     Integer(Kind=jpim)               :: fmv_nobs      ! Number of possible obs.
     Integer(Kind=jpim)               :: fmv_max_nsc   ! Max. number of sub-channels
     Integer(Kind=jpim)               :: fmv_gas        ! number of gases in file 
     Integer(Kind=jpim), Pointer      :: fmv_gas_id(:)  ! gas id. number i gas_id list (fmv_gas)
     Integer(Kind=jpim), Pointer      :: fmv_gas_pos(:) ! respective position of each gas of gas_id list (fmv_gas)
     Integer(Kind=jpim), Pointer      :: fmv_var(:)     ! number of variables/predictors by gaz (fmv_gas)
     Integer(Kind=jpim), Pointer      :: fmv_lvl(:)     ! number of levels(pres/absorber) by gaz (fmv_gas)
     Integer(Kind=jpim)               :: nmixed         ! number of variables/predictors for Mixed Gases
     Integer(Kind=jpim)               :: nwater         ! number of variables/predictors for Water Vapour
     Integer(Kind=jpim)               :: nozone         ! number of variables/predictors for Ozone
     Integer(Kind=jpim)               :: nwvcont        ! number of variables/predictors for WV continuum
     Integer(Kind=jpim)               :: nco2           ! number of variables/predictors for CO2
     Integer(Kind=jpim)               :: nn2o           ! number of variables/predictors for N2O
     Integer(Kind=jpim)               :: nco            ! number of variables/predictors for CO
     Integer(Kind=jpim)               :: nch4           ! number of variables/predictors for CH4
     Integer(Kind=jpim)               :: nlevels        ! number of levels(pres/absorber) same for all gases

     !GAZ_UNITS section
     ! gases are in the order of gas id codes
     Integer(Kind=jpim), Pointer      :: gaz_units(:)   ! unit of gaz concentration for each gaz
                                             ! default value is specific conc. (kg/kg)
                                             ! value inside RTLIMB calculations (ppmv)
     !FILTER_FUNCTIONS section  array size is fmv_chn
     Integer(Kind=jpim) ,Pointer :: ff_ori_chn(:)   ! original chan number
     Integer(Kind=jpim) ,Pointer :: ff_val_chn(:)   ! validity of the channel (1=OK)
     Real(Kind=jprb) ,Pointer :: ff_cwn (:)      ! cental wave number (cm-1)
     Real(Kind=jprb) ,Pointer :: ff_bco (:)      ! band correction offset (K)
     Real(Kind=jprb) ,Pointer :: ff_bcs (:)      ! band correction slope (K/K)
     Real(Kind=jprb) ,Pointer :: ff_gam (:)      ! gamma factor transm. correction
     Integer(Kind=jpim) ,Pointer :: ff_nsc(:)    ! Number of sub-channels
     Integer(Kind=jpim) ,Pointer :: ff_isc(:,:)  ! Indeces of sub-channels
     Real(Kind=jprb) ,Pointer    :: ff_wsc(:,:)  ! Sub-channel weights

     !FUNDAMENTAL_CONSTANTS section
     Real(Kind=jprb) :: fc_speedl         ! speed of light (cm/s)
     Real(Kind=jprb) :: fc_planck_c1      ! first radiation constant (mW/(m2*sr*cm-4))
     Real(Kind=jprb) :: fc_planck_c2      ! second radiation constant (cm*K)
     Real(Kind=jprb) :: fc_sat_height     ! satellite nominal altitude (km)

     !FASTEM section
     Integer(Kind=jpim) :: fastem_ver	    ! fastem version number
     Integer(Kind=jpim) :: fastem_coef_nb ! number of coefficients
     Real(Kind=jprb), Pointer    :: fastem_coef(:)  ! coefficients (fastem_coef_nb)
     Integer(Kind=jpim), Pointer :: fastem_polar(:) ! polarisation of each channel
     ! 0 = 0.5 V+H
     ! 1 = 90 - incident angle
     ! 2 = incident angle
     ! 3 = vertical
     ! 4 = horizontal

     !SSIREM section     array size is fmv_chn
     ! ems =   ssirem_a0 
     !       - ssirem_a1*(zen**ssirem_xzn1) 
     !       - ssirem_a2*(zen**ssirem_xzn2)
     ! where zen is satellite zenith angle in degrees, divided by 60.
     Integer(Kind=jpim) :: ssirem_ver                            ! version number
     Integer(Kind=jpim),  Pointer  :: ssirem_chn(:)  ! original chan number
     Real(Kind=jprb),  Pointer     :: ssirem_a0(:)   ! constant coef 
     Real(Kind=jprb),  Pointer     :: ssirem_a1(:)   ! first coef
     Real(Kind=jprb),  Pointer     :: ssirem_a2(:)   ! second coef
     Real(Kind=jprb),  Pointer     :: ssirem_xzn1(:) ! 1st exponent on zenith angle
     Real(Kind=jprb),  Pointer     :: ssirem_xzn2(:) ! 2nd exponent on zenith angle

     !REFERENCE_PROFILE section  defined on Mixed gases pressure levels
     ! Not working for OPTRAN gas absorber levels
     ! gases are in the order of gas id codes
     ! unit for mr in coeff file is kg/kg or ppmv (see gaz_units section)
     ! unit for mr for optical depth calculations is ppmv
     Real(Kind=jprb), Pointer      :: ref_prfl_p(:)    ! pressure  (hPa)       (levels)
     Real(Kind=jprb), Pointer      :: ref_prfl_t(:,:)  ! temperature (K)       (levels, gases)
     Real(Kind=jprb), Pointer      :: ref_prfl_z(:)    ! height (m)            (levels)
     Real(Kind=jprb), Pointer      :: ref_prfl_mr(:,:) ! mixing ratio (ppmv)   (levels, gases)
     !PROFILE_LIMITS section
     ! gases are in the order of gas id codes
     ! unit for mr in coeff file is kg/kg or ppmv (see gaz_units section)
     ! unit for mr for optical depth calculations is ppmv
     Real(Kind=jprb), Pointer      :: lim_prfl_p(:)    ! pressure  (hPa)       (levels)
     Real(Kind=jprb), Pointer      :: lim_prfl_tmax(:) ! max temperature (K)   (levels)
     Real(Kind=jprb), Pointer      :: lim_prfl_tmin(:) ! min temperature (K)   (levels)
     Real(Kind=jprb), Pointer      :: lim_prfl_gmax(:,:) ! max mixing r (ppmv) (levels, gases)
     Real(Kind=jprb), Pointer      :: lim_prfl_gmin(:,:) ! min mixing r (ppmv) (levels, gases)

     !FOV section
     Integer(Kind=jpim)            :: nfov             ! Number of FOV points
     Real(Kind=jprb), Pointer      :: fov_z(:)         ! FOV pts in z, rel. to tan.z.[m]
     Real(Kind=jprb), Pointer      :: fov_y(:)         ! FOV fct at FOV pts
     Real(Kind=jprb), Pointer      :: fov_a(:)         ! FOV slopes
     Real(Kind=jprb)               :: fov_int          ! Integrated FOV for normalisation
     Integer(Kind=jpim)            :: mfov             ! Order of integration required

     !TANGENT LEVELS section
     ! Numbers of levels which are to be used for pencil beam
     ! calculations.
     Integer(Kind=jpim)            :: nftan
     Integer(Kind=jpim), Pointer   :: iftan(:)

     !FAST_COEFFICIENTS section
     ! separate arrays to allow dififerent number of variables for each gaz
     Real(Kind=jprb), Pointer      :: mixedgas(:,:,:)    ! Mixed gases coefs  (levels, channels, variables)
     Real(Kind=jprb), Pointer      :: watervapour(:,:,:) ! Water vapour coefs (levels, channels, variables)
     Real(Kind=jprb), Pointer      :: ozone(:,:,:)       ! Ozone coefs        (levels, channels, variables)
     Real(Kind=jprb), Pointer      :: wvcont(:,:,:)      ! WV Cont coefs      (levels, channels, variables)
     Real(Kind=jprb), Pointer      :: co2(:,:,:)         ! CO2 coefs          (levels, channels, variables)
     Real(Kind=jprb), Pointer      :: n2o(:,:,:)         ! N2O coefs          (levels, channels, variables)
     Real(Kind=jprb), Pointer      :: co(:,:,:)          ! CO coefs           (levels, channels, variables)
     Real(Kind=jprb), Pointer      :: ch4(:,:,:)         ! CH4 coefs          (levels, channels, variables)

     ! Auxillary variables
     Real(Kind=jprb)               :: ratoe 	    ! ratio (H+R)/R  H=sat height, R=Earth radius
     Real(Kind=jprb), pointer      :: planck1(:) 	    ! C1 * Nu**3
     Real(Kind=jprb), pointer      :: planck2(:)       ! C2 * Nu
     Real(Kind=jprb), pointer      :: frequency_ghz(:) ! frequency in GHz

     ! variables specific to RTLIMB model, see Science and Validation report 
     Real(Kind=jprb), pointer      :: dp(:)        ! interval between standard p levels (hPa)
     Real(Kind=jprb), pointer      :: dpp(:)       ! pressure based variable (hPa**2)
     Real(Kind=jprb), pointer      :: tstar(:)     ! layer temp (K)
     Real(Kind=jprb), pointer      :: to3star(:)   ! layer temp for O3 calculations (K)
     Real(Kind=jprb), pointer      :: wstar(:)     ! layer WV  (ppmv)
     Real(Kind=jprb), pointer      :: ostar(:)     ! layer O3  (ppmv)

     ! variables for RTMIPAS
     Real(Kind=jprb), pointer      :: dzstar(:)    ! Layer heights [km] of reference
     Real(Kind=jprb), pointer      :: spthstar(:)  ! Scaled layer path length of reference
  End Type rtlimb_coef

  ! Structure describing the limb view
  Type limb_geometry
     Integer(Kind=jpim)            :: nhoriz
     Integer(Kind=jpim)            :: ntan
     Integer(Kind=jpim)            :: icntr
     Real(Kind=jprb), Pointer      :: p_tan(:)
     Real(Kind=jprb), Pointer      :: z_tan(:)
     Real(Kind=jprb), Pointer      :: theta_tan(:)
     Real(Kind=jprb)               :: dtheta
     Logical            :: ltan_pres
  End Type limb_geometry

  type radiance_type
     ! Radiance and corresponding brightness temperature
     ! Array size is of size nchannels 
     ! except for cloudy calculations (nlevels, nchannels)
     ! unit for radiance is mw/cm-1/ster/sq.m
     ! unit for temperature is Kelvin
     !
     logical :: lcloud	! if true the last array is calculated
                        ! if false it does not need to be allocated
     !
     Real(Kind=jprb), pointer  :: clear(:)      ! clear sky radiance
     Real(Kind=jprb), pointer  :: cloudy(:)     ! 100% cloudy radiance for given cloud
     Real(Kind=jprb), pointer  :: total(:)      ! cloudy radiance for given cloud
     Real(Kind=jprb), pointer  :: bt(:)         ! Brightness temp equivalent to total radiance
     Real(Kind=jprb), pointer  :: bt_clear(:)   ! Brightness temp equivalent to clear radiance
     Real(Kind=jprb), pointer  :: upclear(:)    ! clear sky radiance without reflection term
     Real(Kind=jprb), pointer  :: reflclear(:)  ! reflected clear sky downwelling radiance
     Real(Kind=jprb), pointer  :: overcast(:,:) ! overcast radiance at given cloud 
                                     !      top  (levels,channels)
     Real(Kind=jprb), pointer  :: downcld(:,:)  ! contribution to radiance of downward 
                                     !      cloud emission at given cloud top  
                                     !      (levels,channels)
  end type radiance_type


  type radiance_aux
     ! auxillary calculation arrays for RTE integration 
     ! Direct model arrays need to be passed to TL AD and K codes
     ! array size is of (nchannels) or (nlevels, nchannels)
     Real(Kind=jprb), pointer :: layer(:,:) 
     Real(Kind=jprb), pointer :: surfair(:)
     Real(Kind=jprb), pointer :: skin(:)
     Real(Kind=jprb), pointer :: cosmic(:)
     Real(Kind=jprb), pointer :: up(:,:)         ! sum( B * dT )
     Real(Kind=jprb), pointer :: down(:,:)       ! sum ( B / T**2 dT )
     Real(Kind=jprb), pointer :: down_cloud(:,:) 
     Real(Kind=jprb), pointer :: opdp_ref(:,:)
     Real(Kind=jprb), pointer :: tau(:,:)
  end type radiance_aux

  type tau_aux
     Integer(Kind=jpim)       :: nlevels
     Integer(Kind=jpim)       :: nchannels
     Real(Kind=jprb), pointer :: tau_layer(:,:)
     Real(Kind=jprb), pointer :: opdp_ref(:,:)
     Real(Kind=jprb), pointer :: rad_layer(:,:)
  end type tau_aux

End Module rtlimb_types
