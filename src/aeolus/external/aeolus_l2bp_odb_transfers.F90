!+ ECMWF subroutine to transfer ODB to/from aeolus datastructures (L1B, AMD, L2B).
!
subroutine aeolus_l2bp_ODB_Transfers(JOBS,JMASTER,&
&                                    NFLEVG, RG, RMDI, &
&                                    ROBHDR, &
&                                    aeolus_hdr_in_odb, &
&                                    l1b_in_odb, amd_in_odb, l2b_in_odb, &
!                                    MDB_LIST,&
& MDB_TSLOT_AT_INDEX , MDBDAT     , MDBETM     , MDBLAT     , MDBLON     , &
!
& mdb_geoid_seprtn_at_aeolus_hdr , mdb_mie_gwdhls_at_aeolus_hdr   , mdb_mie_gwdhlswt_at_aeolus_hdr , &
& mdb_ray_gwdhls_at_aeolus_hdr   , mdb_ray_gwdhlswt_at_aeolus_hdr , &
& mdb_laser_wavlen_at_aeolus_hdr , mdb_mie_errquant_at_aeolus_hdr , mdb_ray_errquant_at_aeolus_hdr , &
& mdb_tripod_corrn_at_aeolus_hdr , mdb_mie_msmnsens_at_aeolus_hdr , mdb_mie_mszrfreq_at_aeolus_hdr , &
& mdb_mie_msrspesd_at_aeolus_hdr , mdb_mie_rpmnsens_at_aeolus_hdr , &
& mdb_ray_msmnsens_at_aeolus_hdr , mdb_ray_mszrfreq_at_aeolus_hdr , &
& mdb_ray_msrspesd_at_aeolus_hdr , mdb_ray_rpmnsens_at_aeolus_hdr , &
& mdb_dem_int_alt_at_aeolus_hdr  , &
!
& mdb_azimuth_at_aeolus_1b        , mdb_channel_at_aeolus_1b        , &
& mdb_aeolus_bin1b_at_aeolus_1b   , mdb_aeolus_meas_at_aeolus_1b    , &
& mdb_lat_at_aeolus_1b            , mdb_lon_at_aeolus_1b            , &
& mdb_altitude_at_aeolus_1b       , mdb_aocs_los_veloc_at_aeolus_1b , &
& mdb_scat_ratio_at_aeolus_1b     , mdb_mie_ref_pulse_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
& mdb_raya_refpulse_at_aeolus_1b  , mdb_rayb_refpulse_at_aeolus_1b  , &
& mdb_mie_meas_data_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
& mdb_mie_usefulsig_at_aeolus_1b  , mdb_raya_usefulsig_at_aeolus_1b , mdb_rayb_usefulsig_at_aeolus_1b , &
& mdb_mie_snr_at_aeolus_1b        , mdb_raya_snr_at_aeolus_1b       , mdb_rayb_snr_at_aeolus_1b       , &
!
& mdb_lat_at_aeolus_auxmet     , mdb_lon_at_aeolus_auxmet     , &
& mdb_lev_at_aeolus_auxmet     , mdb_ptop_at_aeolus_auxmet    , mdb_pnom_at_aeolus_auxmet    , &
& mdb_ztop_at_aeolus_auxmet    , mdb_znom_at_aeolus_auxmet    , &
& mdb_u_at_aeolus_auxmet       , mdb_v_at_aeolus_auxmet       , &
& mdb_t_at_aeolus_auxmet       , mdb_rh_at_aeolus_auxmet      , &
& mdb_q_at_aeolus_auxmet       , mdb_cc_at_aeolus_auxmet      , &
& mdb_clwc_at_aeolus_auxmet    , mdb_ciwc_at_aeolus_auxmet    , &
& mdb_error_t_at_aeolus_auxmet , mdb_error_rh_at_aeolus_auxmet, &
& mdb_error_p_at_aeolus_auxmet , &
& error_flag,&
& L1B, AMD, L2B,&
& odb_to_L1B, odb_to_AMD, L2B_to_odb)
! warning More than 39 continuation lines is an extension to the Fortran 90
! standard in free source form. The SUN compiler generates ANSI warnings
! for this case, so please try to prevent it.
  !  #[

!
! Description:
! transfer ODB to/from aeolus datastructures (L1B, AMD, L2B).
!
! Method
! see: Aeolus L2BP software documentation (subroutine version?)
!
! Current Code Owner: ECMWF/Aeolus L2BP Project
!
!  Written by:  David Tan, ECMWF
!  Created:     11-Aug-2008
!
!  Modifications:
!     11-Aug-2008 Tan/Poli   Original version.
!     10-Sep-2008 D. Tan     Pass MDB_*_AT_AEOLUS_1B
!     11-Sep-2008 D. Tan     Transfer scalars from ODB to L1B datastructure
!     12-Sep-2008 D. Tan     Replace two placeholders by size()
!     17-Sep-2008 D. Tan     Copy reference pulse data as in bufr2odb_aeolus
!     18-Sep-2008 D. Tan     Index range 1-25 for geolocation and useful signal
!     18-Sep-2008 D. Tan     Index range 1-25 for Mie meas spectra
!     18-Sep-2008 D. Tan     Index range 1-25 for Mie meas scattering ratio + Undo_DB
!     22-Sep-2008 D. Tan     Placeholders for l1b%Geoloc_ADS%Obs_Geoloc fields
!     23-Sep-2008 D. Tan     Placeholders for l1b%Geoloc_ADS%Obs_Geoloc%*_Rangebin_Geoloc(i_bin)%*
!     23-Sep-2008 D. Tan     Placeholders for l1b%GWD_ADS fields
!     24-Sep-2008 D. Tan     Placeholders for l1b screened quantities
!     30-Oct-2008 D. Tan     Meas_centroid_datetime in Meas_AOCS
!     04-Nov-2008 D. Tan     Use of aeolus_hdr values
!     06-Nov-2008 D. Tan     Dem_Int_Alt@aeolus_hdr and SNR at meas_bin level in aeolus_1b
!     07-Nov-2008 J. de Kloe rename Geoid_Separation_of_Height_Bin to Geoid_Separation
!     07-Nov-2008 D. Tan     Replace Undo_dB with db2real, new placeholder for Obs-level Mie_SNR
!     13-Feb-2009 J.de Kloe  a number of smaller fixes to suppress implicit conversion warnings
!                            on platforms with 64-bit default integer/real kind, and on the sun.
!     16-Apr-2009 J. de Kloe added workaround to ensure lat,lon,alt with L1B v1.11 and newer
!                            are filled correctly
!     26-Apr-2010 D. Tan     Index range 1-numACCDCols (=20) for Mie spectra pixel index
!     20-May-2010 D. Tan     Placeholders for Mie_Resp_Calib_Data
!     24-May-2010 D. Tan     Placeholders for [Mie,Rayl]_ch_tot_zero_wind_corr
!     16-Mar-2011 M Rennie   Change sonde_type@hdr to retrtype@hdr
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
! Declarations:
! Modules used:
!
!    Declarations from Aeolus project
  USE Logging,            ONLY : logmsg,log_error
  USE ErrorHandler,       ONLY : no_error
  USE L1B_DataStructure,  ONLY:  L1B_BRC_DataType
  USE AMD_DataStructure,  ONLY:  AMD_BRC_DataType
  !USE AMD_Geoloc_ADS,     ONLY: AMD_Geoloc_ADS_Type
  !USE AMD_Met_MDS,        ONLY: AMD_met_MDS_Type
  USE L2BC_DataStructure, ONLY: L2BC_BRC_DataType
  USE Numerics,           ONLY: r8_, dB2real, missing_real
  USE EE_CFI_Datatypes, only: DateTimeType,SetDateTime, IncrementDateTime, &
                         TestDateTime,&
                         PrintDateTime,&
                         Set_Date_in_DateTime, Set_Time_in_DateTime, &
                         FAdoxy, missing_indicator_FAdoxy, &
                         FAdoxy_to_IntAuc, FAdoxy_to_IntAs, FAdoxy_to_IntAus, &
                         FAdoxy_to_IntAl, FAdoxy_to_IntAul, IntAus, &
                         missing_indicator_IntAus
  USE DateTimeMod, ONLY: convert_int_to_date, convert_HHMMSS_to_time, &
                         Date_Type, Time_Type

!
!   Declarations from ECMWF IFS/IFSAUX
  Use parkind1, Only : JPIM, JPRB

  USE YOMLUN_IFSAUX, ONLY : NULOUT, NULERR
!  USE YOMDB

  IMPLICIT NONE
  INTEGER(KIND=JPIM), parameter                 :: numACCDCols = 20

  INTEGER(KIND=JPIM),               intent(in)  :: JOBS, JMASTER
  INTEGER(KIND=JPIM),               intent(in)  :: NFLEVG
  REAL(KIND=JPRB),                  intent(in)  :: RG
  REAL(KIND=JPRB),                  intent(in)  :: RMDI

! ODB Arrays as defined in ifs/common/yomdb_vars.h
!REAL(KIND=JPRB), intent( in), pointer :: robhdr(:,:)
!REAL(KIND=JPRB), intent( in), pointer :: l1b_in_odb(:,:), amd_in_odb(:,:)
!REAL(KIND=JPRB), intent(out), pointer :: l2b_in_odb(:,:)
REAL(KIND=JPRB), pointer :: robhdr(:,:)
REAL(KIND=JPRB), pointer :: aeolus_hdr_in_odb(:,:)
REAL(KIND=JPRB), pointer :: l1b_in_odb(:,:), amd_in_odb(:,:)
REAL(KIND=JPRB), pointer :: l2b_in_odb(:,:)

! Pointers to columns in ROBHDR
INTEGER(KIND=JPIM), intent(in) :: MDB_TSLOT_AT_INDEX !  'tslot@index'
INTEGER(KIND=JPIM), intent(in) :: MDBDAT             !  ' date@hdr'
INTEGER(KIND=JPIM), intent(in) :: MDBETM             !  ' time@hdr'
INTEGER(KIND=JPIM), intent(in) :: MDBLAT             !  '  lat@hdr'
INTEGER(KIND=JPIM), intent(in) :: MDBLON             !  '  lon@hdr'

! Pointers to columns in aeolus_hdr_in_odb
INTEGER(KIND=JPIM), intent(in) :: mdb_geoid_seprtn_at_aeolus_hdr     !  'geoid_seprtn@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_gwdhls_at_aeolus_hdr       !  'mie_gwdhls@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_gwdhlswt_at_aeolus_hdr     !  'mie_gwdhlswt@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_ray_gwdhls_at_aeolus_hdr       !  'ray_gwdhls@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_ray_gwdhlswt_at_aeolus_hdr     !  'ray_gwdhlswt@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_laser_wavlen_at_aeolus_hdr     !  'laser_wavlen@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_errquant_at_aeolus_hdr(3)  !  'mie_errquant@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_ray_errquant_at_aeolus_hdr(4)  !  'ray_errquant@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_tripod_corrn_at_aeolus_hdr(16) !  'tripod_corrn@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_msmnsens_at_aeolus_hdr     !  'mie_msmnsens@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_mszrfreq_at_aeolus_hdr     !  'mie_mszrfreq@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_msrspesd_at_aeolus_hdr     !  'mie_msrspesd@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_rpmnsens_at_aeolus_hdr     !  'mie_rpmnsens@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_ray_msmnsens_at_aeolus_hdr     !  'ray_msmnsens@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_ray_mszrfreq_at_aeolus_hdr     !  'ray_mszrfreq@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_ray_msrspesd_at_aeolus_hdr     !  'ray_msrspesd@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_ray_rpmnsens_at_aeolus_hdr     !  'ray_rpmnsens@aeolus_hdr'
INTEGER(KIND=JPIM), intent(in) :: mdb_dem_int_alt_at_aeolus_hdr      !  'dem_int_alt@aeolus_hdr'

! Pointers to columns in amd_in_odb
INTEGER(KIND=JPIM), intent(in) :: mdb_lat_at_aeolus_auxmet     !  'lat@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_lon_at_aeolus_auxmet     !  'lon@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_lev_at_aeolus_auxmet     !  'lev@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_ptop_at_aeolus_auxmet    !  'ptop@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_pnom_at_aeolus_auxmet    !  'pnom@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_ztop_at_aeolus_auxmet    !  'ztop@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_znom_at_aeolus_auxmet    !  'znom@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_u_at_aeolus_auxmet       !  'u@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_v_at_aeolus_auxmet       !  'v@aeolus_auxmet'
!
INTEGER(KIND=JPIM), intent(in) :: mdb_t_at_aeolus_auxmet       !  't@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_rh_at_aeolus_auxmet      !  'rh@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_q_at_aeolus_auxmet       !  'q@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_cc_at_aeolus_auxmet      !  'cc@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_clwc_at_aeolus_auxmet    !  'clwc@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_ciwc_at_aeolus_auxmet    !  'ciwc@aeolus_auxmet'
!
INTEGER(KIND=JPIM), intent(in) :: mdb_error_t_at_aeolus_auxmet       !  'error_t@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_error_rh_at_aeolus_auxmet      !  'error_rh@aeolus_auxmet'
INTEGER(KIND=JPIM), intent(in) :: mdb_error_p_at_aeolus_auxmet       !  'error_p@aeolus_auxmet'

! Pointers to columns in l1b_in_odb
INTEGER(KIND=JPIM), intent(in) :: mdb_azimuth_at_aeolus_1b       
INTEGER(KIND=JPIM), intent(in) :: mdb_channel_at_aeolus_1b       
INTEGER(KIND=JPIM), intent(in) :: mdb_aeolus_bin1b_at_aeolus_1b  
INTEGER(KIND=JPIM), intent(in) :: mdb_aeolus_meas_at_aeolus_1b   
INTEGER(KIND=JPIM), intent(in) :: mdb_lat_at_aeolus_1b           
INTEGER(KIND=JPIM), intent(in) :: mdb_lon_at_aeolus_1b           
INTEGER(KIND=JPIM), intent(in) :: mdb_altitude_at_aeolus_1b      
INTEGER(KIND=JPIM), intent(in) :: mdb_aocs_los_veloc_at_aeolus_1b
INTEGER(KIND=JPIM), intent(in) :: mdb_scat_ratio_at_aeolus_1b    
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_ref_pulse_at_aeolus_1b(numACCDCols)
INTEGER(KIND=JPIM), intent(in) :: mdb_raya_refpulse_at_aeolus_1b 
INTEGER(KIND=JPIM), intent(in) :: mdb_rayb_refpulse_at_aeolus_1b 
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_meas_data_at_aeolus_1b(numACCDCols)
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_usefulsig_at_aeolus_1b 
INTEGER(KIND=JPIM), intent(in) :: mdb_raya_usefulsig_at_aeolus_1b
INTEGER(KIND=JPIM), intent(in) :: mdb_rayb_usefulsig_at_aeolus_1b
INTEGER(KIND=JPIM), intent(in) :: mdb_mie_snr_at_aeolus_1b 
INTEGER(KIND=JPIM), intent(in) :: mdb_raya_snr_at_aeolus_1b
INTEGER(KIND=JPIM), intent(in) :: mdb_rayb_snr_at_aeolus_1b

  integer,                          intent(out) :: error_flag

  TYPE( L1B_BRC_DataType), intent(inout) :: L1B
  TYPE( AMD_BRC_DataType), intent(inout) :: AMD
  TYPE(L2BC_BRC_DataType), intent(in)    :: L2B
  LOGICAL,                 intent(in)    :: odb_to_L1B, odb_to_AMD, L2B_to_odb





! Local variables for odb2amd

! not used
!INTEGER(KIND=JPIM) :: i_aeolus_hdr ! indices for ODB arrays
!INTEGER(KIND=JPIM) :: i_sat        ! indices for ODB arrays

! Loop counters
INTEGER(KIND=JPIM) :: ILEV
INTEGER(KIND=JPIM) :: i_num_auxmet
INTEGER(KIND=JPIM) :: JAUXMET_OFFSET, JAUXMET

! Other local variables for odb2l1b
INTEGER(KIND=JPIM) :: i_offset_l1b
INTEGER(KIND=JPIM) :: i_l1b_channel
INTEGER(KIND=JPIM) :: i_num_channels
INTEGER(KIND=JPIM) :: i_num_bins
INTEGER(KIND=JPIM) :: i_num_meas

INTEGER(KIND=JPIM) :: i_spec_index
INTEGER(KIND=JPIM) :: i_tobs
INTEGER(KIND=JPIM) :: i_meas
INTEGER(KIND=JPIM) :: i_bin
INTEGER(KIND=JPIM) :: i_offset_l1b_mie
INTEGER(KIND=JPIM) :: i_offset_l1b_ray
INTEGER(KIND=JPIM) :: JL1B

    integer            :: date_l1b_centroid_odb
    real(r8_)          :: time_l1b_centroid_odb
    TYPE(DateTimeType) :: DateTime_l1b_centroid ! structure

INTEGER(KIND=JPIM) :: i_freqStep, n_FreqStep

!End of local variables for odb2l1b

! Other local variables for odb2amd
    !TYPE(AMD_Geoloc_ADS_Type), pointer :: Geoloc_ADS_selected
    !TYPE(AMD_Met_MDS_Type),    pointer ::    Met_MDS_selected
    real(r8_)                          :: rh_positive, cc_positive

    TYPE(DateTimeType) :: datetime_analysis ! struct
    TYPE(DateTimeType) :: datetime_timeslot ! struct
    real(r8_)          :: time_change  ! in seconds    
    integer            :: slot_seconds ! in seconds    
    integer            :: tslot_at_index
    integer            :: tslot_analysis

    TYPE(Date_Type) :: date
    TYPE(Time_Type) :: time
    integer         :: date_analysis_odb
    real(r8_)       :: time_analysis_odb

    REAL(KIND=JPRB) :: tmp_jprb_val
! not used
!    REAL(FAdoxy)    :: tmp_FAdoxy_val
!    INTEGER(IntAul) :: tmp_IntAul_val
!    integer         :: debug_old_validity_flag

!End of local variables for odb2amd

  ! Initialization
  error_flag = no_error

  IF (odb_to_L1B) THEN

     !call aeolus_l2bp_ODB2L1B(JOBS,JMASTER,&
     !                          error_flag)
     !call aeolus_l2bp_ODB2L1BGeoloc(error_flag)
     !call aeolus_l2bp_ODB2L1BMeas(error_flag)

     !L1B%Geoloc_ADS%... = ROBHDR(JOBS,MDBLAT)

     i_num_channels = 2 ! 0 for Mie, 1 for Rayleigh
     i_num_meas     = int(size(l1b%Geoloc_ADS%Meas_Geoloc),JPIM) ! Typically 20 or 67
     i_num_bins     = int(size(l1b%Geoloc_ADS%Meas_Geoloc(1)%&
                               Mie_Rangebin_Geoloc),JPIM) ! Already dimensioned as 24+1
     i_offset_l1b   = 0 ! Dubious with: ( JOBS - 1 ) * i_num_channels * i_num_meas * i_num_bins
     ! TODO: Try ( JMASTER - 1 ) * i_num_channels * i_num_meas * i_num_bins ! TODO: Generalize for variable BRC sizes

     meas_loop: do i_meas = 1, i_num_meas
         bin_loop: do i_bin = 0, (i_num_bins-1)

             ! Bufr2ODB convention: channel=0 for Mie, channel=1 for Rayleigh
             i_offset_l1b_mie = i_offset_l1b + ( i_meas - 1_JPIM ) * i_num_bins * i_num_channels
             i_offset_l1b_ray = i_offset_l1b_mie + i_num_bins

             i_l1b_channel = 0 ! Mie
             JL1B = i_offset_l1b_mie + i_bin + 1_JPIM

             ! Sanity check on odb Mie row
             if (      ( i_l1b_channel  /= l1b_in_odb(JL1B, MDB_CHANNEL_AT_AEOLUS_1B)      ) &
                & .or. ( i_meas         /= l1b_in_odb(JL1B, MDB_AEOLUS_MEAS_AT_AEOLUS_1B)  ) &
                & .or. ( i_bin          /= l1b_in_odb(JL1B, MDB_AEOLUS_BIN1B_AT_AEOLUS_1B) ) ) then
            WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: WARNING: INDEX CONFLICT, bad transfer for JL1B = ', JL1B
            WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: channel     current/pre-filled = ',&
                            & i_l1b_channel, l1b_in_odb(JL1B, MDB_CHANNEL_AT_AEOLUS_1B )
            WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: bin1b       current/pre-filled = ',&
                            & i_bin, l1b_in_odb(JL1B, MDB_AEOLUS_BIN1B_AT_AEOLUS_1B )
            WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: meas_num current/pre-filled = ',&
                            & i_meas, l1b_in_odb(JL1B, MDB_AEOLUS_MEAS_AT_AEOLUS_1B )
            CALL FLUSH(NULOUT)
             else
               !WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: Mie index check ok '
               !CALL FLUSH(NULOUT)

               l1b%Geoloc_ADS%Meas_Geoloc(i_meas)%Mie_Rangebin_Geoloc(i_bin+1)%lat_of_height_bin = &
                 FAdoxy_to_IntAl( JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_LAT_AT_AEOLUS_1B), RMDI), scale=1000000._r8_ )

               l1b%Geoloc_ADS%Meas_Geoloc(i_meas)%Mie_Rangebin_Geoloc(i_bin+1)%lon_of_height_bin = &
                 FAdoxy_to_IntAl( JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_LON_AT_AEOLUS_1B), RMDI), scale=1000000._r8_ )

               l1b%Geoloc_ADS%Meas_Geoloc(i_meas)%Mie_Rangebin_Geoloc(i_bin+1)%alt_of_height_bin = &
                 JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_ALTITUDE_AT_AEOLUS_1B), RMDI)

               l1b%Geoloc_ADS%Meas_Geoloc(i_meas)%AOCS_LOS_Velocity = &
                 JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_AOCS_LOS_VELOC_AT_AEOLUS_1B), RMDI)

               l1b%PCD_ADS%Measurement_PCD(i_meas)%Meas_Alt_Bin_PCD(i_bin+1)%scattering_ratio = &
                 db2real( JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_SCAT_RATIO_AT_AEOLUS_1B), RMDI) )
                 ! Placeholder was 1.0123_r8_

               !l1b%PCD_ADS%Measurement_PCD(i_meas)%Meas_Alt_Bin_PCD(i_bin+1)%Mie_meas_invalid = .false. !Default! TODO: generalize placeholder
               l1b%PCD_ADS%Measurement_PCD(i_meas)%Meas_Alt_Bin_PCD(i_bin+1)%Mie_SNR = &
                 db2real( JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_MIE_SNR_AT_AEOLUS_1B), RMDI) )
                 ! Placeholder was 5._r8_

               l1b%US_MDS%Meas_US(i_meas)%Mie(i_bin+1)%Useful_Signal = &
                 JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_MIE_USEFULSIG_AT_AEOLUS_1B), RMDI)

               mie_meas_data_loop: do i_spec_index = 1, numACCDCols
                  ! spectrometer counts are of type IntAus 
                  tmp_jprb_val = l1b_in_odb(JL1B, MDB_MIE_MEAS_DATA_AT_AEOLUS_1B(i_spec_index))
                  if (missing_real(tmp_jprb_val)) then
                     l1b%Meas_ADS%Mie_measurement_data(i_meas)%&
                          Mie_spectra_alt_bin(i_bin+1)%spectrometer_count(i_spec_index) = &
                          missing_indicator_IntAus
                  else
                     ! or you could add a function JPRB_to_IntAus here.
                     ! (or convert from 4 to 8 byte real, and then use FAdoxy_to_IntAus ...)
                     l1b%Meas_ADS%Mie_measurement_data(i_meas)%&
                          Mie_spectra_alt_bin(i_bin+1)%spectrometer_count(i_spec_index) = &
                          floor(tmp_jprb_val,IntAus)
                  end if
                  !l1b%Meas_ADS%Mie_measurement_data(i_meas)%&
                  !        Mie_spectra_alt_bin(i_bin+1)%spectrometer_count(i_spec_index) = &
                  !        JPRB_to_FAdoxy(temp_val, RMDI)
               enddo mie_meas_data_loop

               if ( i_bin /= 0 ) then ! ODB row is reporting Mie data for range bins

                 if ( i_meas == 1 ) then
                   L1B%Geoloc_ADS%Obs_Geoloc%Mie_Rangebin_Geoloc(i_bin)%topoc_azim_of_height_bin = &
                     7.0_r8_     ! [degrees] ! TODO: generalize placeholder
                   L1B%Geoloc_ADS%Obs_Geoloc%Mie_Rangebin_Geoloc(i_bin)%topoc_elev_of_height_bin = &
                     53._r8_     ! [degrees] ! TODO: generalize placeholder
                   L1B%Geoloc_ADS%Obs_Geoloc%Mie_Rangebin_Geoloc(i_bin)%satellite_range_of_height_bin = &
                     410000._r8_ ! [m] ! TODO: generalize placeholder

                   ! HLOS_retrieval currently uses Mie_SNR at Observation level.
                   ! Probably needs to change to Mie_SNR at measurement level, weighted.
                   ! As a workaround, simply copy Mie_SNR from measurement number 1.
                   L1B%PCD_ADS%Observation_PCD%Obs_Alt_Bin_PCD(i_bin+1)%Mie_SNR = &
                     0._r8_ !Placeholder suitable to prevent Mie processing
                   ! Alternative placeholder may give problems:  l1b%PCD_ADS%Measurement_PCD(i_meas)%Meas_Alt_Bin_PCD(i_bin+1)%Mie_SNR
                   ! TODO: generalize placeholder or phase out usage to Mie_SNR at measurement level, weighted.
                 endif

               else ! ODB row is reporting spectrometer readout for Mie Reference Pulse

                 mie_ref_pulse_loop: do i_spec_index = 1, numACCDCols
                    ! spectrometer counts are of type IntAus 
                    tmp_jprb_val = l1b_in_odb(JL1B, MDB_MIE_REF_PULSE_AT_AEOLUS_1B(i_spec_index))
                    if (missing_real(tmp_jprb_val)) then
                       l1b%Meas_ADS%Mie_reference_pulses(i_meas)%spectrometer_count(i_spec_index) = &
                            missing_indicator_IntAus
                    else
                       l1b%Meas_ADS%Mie_reference_pulses(i_meas)%spectrometer_count(i_spec_index) = &
                            floor(tmp_jprb_val,IntAus)
                    end if
                    !l1b%Meas_ADS%Mie_reference_pulses(i_meas)%spectrometer_count(i_spec_index) = &
                    !     JPRB_to_FAdoxy( tmp_jprb_val, RMDI)
                 enddo mie_ref_pulse_loop

                 ! Other data not dependent on i_bin
                 date_l1b_centroid_odb =  int( ROBHDR(JOBS, MDBDAT)      ) ! e.g. 20041002
                 time_l1b_centroid_odb = real( ROBHDR(JOBS, MDBETM), r8_ ) ! e.g. 120000
                 date = convert_int_to_date( date_l1b_centroid_odb)
                 time = convert_HHMMSS_to_time(time_l1b_centroid_odb)
                 call Set_Date_in_DateTime(DateTime_l1b_centroid,date)
                 call Set_Time_in_DateTime(DateTime_l1b_centroid,time)
                 l1b%Geoloc_ADS%Meas_AOCS(i_meas)%meas_centroid_datetime = DateTime_l1b_centroid
                 call PrintDateTime(l1b%Geoloc_ADS%Meas_AOCS(i_meas)%meas_centroid_datetime) ! dt-debug

                   L1B%PCD_ADS%Measurement_PCD(i_meas)%num_mie_invalid_ref_pulses    = 0 !TODO: generalize placeholder
!!
                   L1B%PCD_ADS%Measurement_PCD(i_meas)%avg_laser_freq_offset        = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Measurement_PCD(i_meas)%avg_UV_energy                = 99._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Measurement_PCD(i_meas)%laser_freq_offset_std_dev    = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Measurement_PCD(i_meas)%UV_energy_std_dev            = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Measurement_PCD(i_meas)%vel_of_att_uncertainty_error = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Measurement_PCD(i_meas)%mie_mean_emitted_freq        = 0._r8_ !TODO: generalize placeholder
                   !     real(FAdoxy)   :: reference_pulse_FWHM
                   !Done in Rayleigh section:     real(FAdoxy)   :: rayleigh_mean_emitted_freq
                   !Done in Rayleigh section:     real(FAdoxy)   :: rayleigh_emitted_freq_std_dev
                   !     logical        :: uv_energy_quality_flag

                 if ( i_meas == 1 ) then
                   l1b%Geoloc_ADS%Obs_Geoloc%lat_of_DEM_intersection = &
                     FAdoxy_to_IntAl( JPRB_to_FAdoxy( ROBHDR(JOBS, MDBLAT), RMDI), scale=1000000._r8_ )
                   l1b%Geoloc_ADS%Obs_Geoloc%lon_of_DEM_intersection = &
                     FAdoxy_to_IntAl( JPRB_to_FAdoxy( ROBHDR(JOBS, MDBLON), RMDI), scale=1000000._r8_ )
                   l1b%Geoloc_ADS%Obs_Geoloc%alt_of_DEM_intersection = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_DEM_INT_ALT_AT_AEOLUS_HDR), RMDI) ! m
                     ! Placeholder was 12.34

                   ! Compatibility workaround: these fields are used from L1B v1.11 and upwards,
                   ! so make sure they are filled as well..
                   ! TODO: merge with the above 3 statements when removing the compatibility workarounds
                   l1b%Geoloc_ADS%Obs_Geoloc%Geoloc_of_DEM_Intersection%lat_of_DEM_intersection = &
                        l1b%Geoloc_ADS%Obs_Geoloc%lat_of_DEM_intersection
                   l1b%Geoloc_ADS%Obs_Geoloc%Geoloc_of_DEM_Intersection%lon_of_DEM_intersection = &
                        l1b%Geoloc_ADS%Obs_Geoloc%lon_of_DEM_intersection
                   l1b%Geoloc_ADS%Obs_Geoloc%Geoloc_of_DEM_Intersection%alt_of_DEM_intersection = &
                        l1b%Geoloc_ADS%Obs_Geoloc%alt_of_DEM_intersection 

                   l1b%Geoloc_ADS%Obs_Geoloc%Geoid_Separation = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_GEOID_SEPRTN_AT_AEOLUS_HDR), RMDI) ! m
                     ! Placeholder was 7.89

                   L1B%PCD_ADS%Observation_PCD%nr_meas_laser_freq_unlocked    = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_ref_laser_freq_unlocked     = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_sat_not_on_target_meas      = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_corrupt_mie_meas            = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_corrupt_rayleigh_meas       = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_corrupt_mie_ref_pulses      = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_corrupt_rayleigh_ref_pulses = 0 !TODO: generalize placeholder
!
                   L1B%PCD_ADS%Observation_PCD%avg_laser_freq_offset     = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%avg_UV_energy             = 99._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%laser_freq_offset_std_dev = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%UV_energy_std_dev         = 0._r8_ !TODO: generalize placeholder
!
                   L1B%PCD_ADS%Observation_PCD%nr_invalid_mie_peak            = 0 !TODO: generalize placeholder
!
                   L1B%PCD_ADS%Observation_PCD%nr_mie_invalid_meas            = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_mie_invalid_ref_pulses      = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_rayleigh_invalid_meas       = 0 !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%nr_rayleigh_invalid_ref_pulses = 0 !TODO: generalize placeholder
!
                   L1B%PCD_ADS%Observation_PCD%mie_mean_emitted_freq         = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%mie_emitted_freq_std_dev      = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%rayleigh_mean_emitted_freq    = 0._r8_ !TODO: generalize placeholder
                   L1B%PCD_ADS%Observation_PCD%rayleigh_emitted_freq_std_dev = 0._r8_ !TODO: generalize placeholder

                   l1b%GWD_ADS%Mie_ground_corr_velocity       = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_GWDHLS_AT_AEOLUS_HDR), RMDI) ! m/s

                   l1b%GWD_ADS%Mie_grnd_corr_wght_factor      = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_GWDHLSWT_AT_AEOLUS_HDR), RMDI) ! [no unit]

                   ! TODO: HBE terms

                   l1b%GWD_ADS%Mie_ch_tot_zero_wind_corr      = &
                     0._r8_
                     !TODO: JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_TOTZWC_AT_AEOLUS_HDR), RMDI) ! m/s

                   l1b%GWD_ADS%Rayl_ch_tot_zero_wind_corr     = &
                     0._r8_
                     !TODO: JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_RAY_TOTZWC_AT_AEOLUS_HDR), RMDI) ! m/s

                   L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%Err_Quant%Mie_Err_Quant_K1 = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_ERRQUANT_AT_AEOLUS_HDR(1)), RMDI)
                   L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%Err_Quant%Mie_Err_Quant_K2 = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_ERRQUANT_AT_AEOLUS_HDR(2)), RMDI)
                   L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%Err_Quant%Mie_Err_Quant_K3 = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_ERRQUANT_AT_AEOLUS_HDR(3)), RMDI)

                   do i_tobs = 1, 16
                      l1b%Cal_ADS%L1B_Char_Data%Sat_Char_Data%Tripod_Obscur_Corr(i_tobs) = &
                        JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_TRIPOD_CORRN_AT_AEOLUS_HDR(i_tobs)), RMDI)
                   enddo

                   n_freqStep=40 ! TODO: generalize placeholder
                   do i_freqStep = 1, n_FreqStep
                      L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                         Freq_Offset = &
                            0.5_r8_ + (i_freqStep-1) * ( -0.025_r8_ ) ! TODO: generalize placeholder
                      L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                         Freq_Valid = &
                            .true. ! TODO: generalize placeholder
                      L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                         Meas_Resp_Valid = &
                            .true. ! TODO: generalize placeholder
                      L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                         Ref_Pulse_Resp_Valid = &
                            .true. ! TODO: generalize placeholder
                      L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                         Meas_Resp = &
                            L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                               Freq_Offset * (-10.593939_r8_ ) + 8.500407_r8_ ! TODO: generalize placeholders
                      L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                         Meas_Err_Mie_Resp = &
                            0._r8_ ! TODO: generalize placeholder
                      L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                         Ref_Pulse_Resp = &
                            L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                               Freq_Offset * (-10.595521_r8_ ) + 8.500117_r8_ ! TODO: generalize placeholders
                      L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i_FreqStep)%&
                         Ref_Pulse_Err_Mie_Resp = &
                            0._r8_ ! TODO: generalize placeholder
                   enddo

                   L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq = &
                     0._r8_ ! TODO: JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_RPZRFREQ_AT_AEOLUS_HDR), RMDI)
                   L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Meas_Resp_Calib%Meas_Zero_Freq = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_MSZRFREQ_AT_AEOLUS_HDR), RMDI)
                   L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_RPMNSENS_AT_AEOLUS_HDR), RMDI)
                   L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Mie_Meas_Resp_Calib%Meas_Mean_Sensitivity = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_MIE_MSMNSENS_AT_AEOLUS_HDR), RMDI)

                   ! TODO: Check need for L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Meas_Calib_Valid
                   ! TODO: Check need for L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%Ref_Pulse_Calib_Valid

                 endif

               endif

             endif ! Sanity check on odb Mie row

             i_l1b_channel = 1 ! Rayleigh
             JL1B = i_offset_l1b_ray + i_bin + 1_JPIM

             ! Sanity check on odb Rayleigh row
             if (      ( i_l1b_channel  /= l1b_in_odb(JL1B, MDB_CHANNEL_AT_AEOLUS_1B)      ) &
                & .or. ( i_meas         /= l1b_in_odb(JL1B, MDB_AEOLUS_MEAS_AT_AEOLUS_1B)  ) &
                & .or. ( i_bin          /= l1b_in_odb(JL1B, MDB_AEOLUS_BIN1B_AT_AEOLUS_1B) ) ) then
            WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: WARNING: INDEX CONFLICT, bad transfer for JL1B = ', JL1B
            WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: channel     current/pre-filled = ',&
                            & i_l1b_channel, l1b_in_odb(JL1B, MDB_CHANNEL_AT_AEOLUS_1B )
            WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: bin1b       current/pre-filled = ',&
                            & i_bin, l1b_in_odb(JL1B, MDB_AEOLUS_BIN1B_AT_AEOLUS_1B )
            WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: meas_num current/pre-filled = ',&
                            & i_meas, l1b_in_odb(JL1B, MDB_AEOLUS_MEAS_AT_AEOLUS_1B )
            CALL FLUSH(NULOUT)
             else
               !WRITE (NULOUT,*) 'aeolus_l2bp_ODB2L1B: Rayleigh index check ok '
               !CALL FLUSH(NULOUT)

               l1b%Geoloc_ADS%Meas_Geoloc(i_meas)%Rayleigh_Rangebin_Geoloc(i_bin+1)%lat_of_height_bin = &
                 FAdoxy_to_IntAl( JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_LAT_AT_AEOLUS_1B), RMDI), scale=1000000._r8_ )

               l1b%Geoloc_ADS%Meas_Geoloc(i_meas)%Rayleigh_Rangebin_Geoloc(i_bin+1)%lon_of_height_bin = &
                 FAdoxy_to_IntAl( JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_LON_AT_AEOLUS_1B), RMDI), scale=1000000._r8_ )

               l1b%Geoloc_ADS%Meas_Geoloc(i_meas)%Rayleigh_Rangebin_Geoloc(i_bin+1)%alt_of_height_bin = &
                 JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_ALTITUDE_AT_AEOLUS_1B), RMDI)

               !l1b%PCD_ADS%Measurement_PCD(i_meas)%Meas_Alt_Bin_PCD(i_bin+1)%Rayleigh_meas_invalid = .false. ! Default ! TODO: Generalize placeholder
               l1b%PCD_ADS%Measurement_PCD(i_meas)%Meas_Alt_Bin_PCD(i_bin+1)%Rayleigh_snr_channel_A = &
                 db2real( JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_RAYA_SNR_AT_AEOLUS_1B), RMDI) )
                 ! Placeholder was 10._r8_
               l1b%PCD_ADS%Measurement_PCD(i_meas)%Meas_Alt_Bin_PCD(i_bin+1)%Rayleigh_snr_channel_B = &
                 dB2real( JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_RAYB_SNR_AT_AEOLUS_1B), RMDI) )
                 ! Placeholder was 10._r8_ ! TODO: Generalize placeholder

               l1b%US_MDS%Meas_US(i_meas)%Rayleigh(i_bin+1)%Useful_Signal_Channel_A = &
                 JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_RAYA_USEFULSIG_AT_AEOLUS_1B), RMDI)

               l1b%US_MDS%Meas_US(i_meas)%Rayleigh(i_bin+1)%Useful_Signal_Channel_B = &
                 JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_RAYB_USEFULSIG_AT_AEOLUS_1B), RMDI)

               if ( i_bin == 0 ) then ! ODB row is reporting Reference Pulses
                 l1b%Meas_ADS%Rayleigh_reference_pulses_A(i_meas)%spectrometer_count = &
                   JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_RAYA_REFPULSE_AT_AEOLUS_1B), RMDI)
                 l1b%Meas_ADS%Rayleigh_reference_pulses_B(i_meas)%spectrometer_count = &
                   JPRB_to_FAdoxy( l1b_in_odb(JL1B, MDB_RAYB_REFPULSE_AT_AEOLUS_1B), RMDI)

                 l1b%PCD_ADS%Measurement_PCD(i_meas)%num_rayleigh_invalid_ref_pulses = 0 ! TODO: generalize placeholder
                 ! Done in Mie section: real(FAdoxy)   :: avg_laser_freq_offset
                 ! Done in Mie section: real(FAdoxy)   :: avg_UV_energy
                 ! Done in Mie section: real(FAdoxy)   :: laser_freq_offset_std_dev
                 ! Done in Mie section: real(FAdoxy)   :: UV_energy_std_dev
                 ! Done in Mie section: real(FAdoxy)   :: vel_of_att_uncertainty_error
                 l1b%PCD_ADS%Measurement_PCD(i_meas)%rayleigh_mean_emitted_freq    = 0._r8_ ! TODO: generalize placeholder
                 l1b%PCD_ADS%Measurement_PCD(i_meas)%rayleigh_emitted_freq_std_dev = 0._r8_ ! TODO: generalize placeholder


                 ! Other data not dependent on i_bin
                 if ( i_meas == 1 ) then
                   l1b%GWD_ADS%Rayleigh_ground_corr_velocity  = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_RAY_GWDHLS_AT_AEOLUS_HDR), RMDI) ! m/s
                   l1b%GWD_ADS%Rayleigh_grnd_corr_wght_factor = &
                     JPRB_to_FAdoxy( aeolus_hdr_in_odb(JMASTER, MDB_RAY_GWDHLSWT_AT_AEOLUS_HDR), RMDI) ! [no unit]
                 endif

               else                   ! ODB row is reporting Useful Signal for Rayleigh A/B
                 if ( i_meas == 1 ) then
                   L1B%Geoloc_ADS%Obs_Geoloc%Rayleigh_Rangebin_Geoloc(i_bin)%topoc_azim_of_height_bin = &
                     7.0_r8_     ! [degrees] ! TODO: generalize placeholder
                   L1B%Geoloc_ADS%Obs_Geoloc%Rayleigh_Rangebin_Geoloc(i_bin)%topoc_elev_of_height_bin = &
                     53._r8_     ! [degrees] ! TODO: generalize placeholder
                   L1B%Geoloc_ADS%Obs_Geoloc%Rayleigh_Rangebin_Geoloc(i_bin)%satellite_range_of_height_bin = &
                     410000._r8_ ! [m]       ! TODO: generalize placeholder
                 endif
               endif

             endif ! Sanity check on odb Rayleigh row

         enddo bin_loop
     enddo meas_loop

     IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_ODB2L1B")
        return
     END IF

  END IF

  IF (odb_to_AMD) THEN

     WRITE(NULERR,*) 'dt-debug: Calling aeolus_l2bp_ODB2AMD ...'
     !call aeolus_l2bp_ODB2AMD(JOBS,JMASTER,&
     !                         NFLEVG, RG, &
     !                         error_flag)

  ! Initialization
  error_flag = no_error
    slot_seconds   = 1800 ! 30 minute timeslots
    tslot_analysis = 7 ! assuming 12 hour 4d-var, early delivery system 
                       ! and 30 minute timeslots
  i_num_auxmet = NFLEVG+1_JPIM
  JAUXMET_OFFSET = ( JMASTER - 1_JPIM ) * i_num_auxmet ! Offset

     !WRITE(NULERR,*) 'dt-debug: met_layer size = ', size(AMD%Met_MDS_off_nadir%Met_Layer)
     !WRITE(NULERR,*) 'dt-debug: Assigning selected pointers ...'

  !Geoloc_ADS_selected = AMD%Geoloc_ADS_off_nadir ! =>AMD%Geoloc_ADS_off_nadir
  !Met_MDS_selected    = AMD%Met_MDS_off_nadir    ! => AMD%Met_MDS_off_nadir

  ! 2.2 Transfer to aeolus AMD DataStructure from ODB tables for model levels
    LEVEL_LOOP: DO ILEV = 1, NFLEVG

         ! TODO: Check ILEV against MDB_LEV_AT_AEOLUS_AUXMET

         JAUXMET =   JAUXMET_OFFSET + ILEV

     !WRITE(NULERR,*) 'dt-debug: Level_loop with ilev = ', ilev, ' out of ', NFLEVG, ' and JAUXMET = ', JAUXMET

         !Met_MDS_selected%Met_Layer(ILEV)%Validity_Flag = -2 ! -1 when p,z,T all valid, 0 when everything valid
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%Validity_Flag = -2 ! -1 when p,z,T all valid, 0 when everything valid
     !debug_old_validity_flag = int(AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%Validity_Flag)
     !WRITE(NULERR,*) 'dt-debug: Level_loop with ilev = ', ilev, ' new validity_flag (full  reference) = ', debug_old_validity_flag

         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%ptop  = &
              FAdoxy_to_IntAul( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_PTOP_AT_AEOLUS_AUXMET), RMDI) ) ! = PPRESH5(JOBS,ILEV-1) ! FAdoxy_to_IntAul( tmp_FAdoxy_val ) ! 54321 ! int( 54321 - ILEV , IntAul ) ! dt-debug

         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%pbase = &
              FAdoxy_to_IntAul( JPRB_to_FAdoxy( amd_in_odb(JAUXMET+1, MDB_PTOP_AT_AEOLUS_AUXMET), RMDI))
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%pnom  = &
              FAdoxy_to_IntAul( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_PNOM_AT_AEOLUS_AUXMET), RMDI) )

         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%ztop  = &
              FAdoxy_to_IntAl( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_ZTOP_AT_AEOLUS_AUXMET), RMDI),scale=100._r8_/Rg)
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%zbase = &
              FAdoxy_to_IntAl( JPRB_to_FAdoxy( amd_in_odb(JAUXMET+1, MDB_ZTOP_AT_AEOLUS_AUXMET), RMDI),scale=100._r8_/Rg)
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%znom  = &
              FAdoxy_to_IntAl( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_ZNOM_AT_AEOLUS_AUXMET), RMDI),scale=100._r8_/Rg)

         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%T     = &
              FAdoxy_to_IntAus( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_T_AT_AEOLUS_AUXMET), RMDI),scale=100._r8_)
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%err_T = &
              FAdoxy_to_IntAus( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_ERROR_T_AT_AEOLUS_AUXMET), RMDI),scale=100._r8_)

         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%u     = &
              FAdoxy_to_IntAs( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_U_AT_AEOLUS_AUXMET), RMDI),scale=100._r8_)
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%v     = &
              FAdoxy_to_IntAs( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_V_AT_AEOLUS_AUXMET), RMDI),scale=100._r8_)

         rh_positive                               = max(        amd_in_odb(JAUXMET, MDB_RH_AT_AEOLUS_AUXMET), 0._r8_ )
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%rh    = FAdoxy_to_IntAuc( JPRB_to_FAdoxy( rh_positive, RMDI), scale=100._r8_)
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%err_rh=              amd_in_odb(JAUXMET, MDB_ERROR_RH_AT_AEOLUS_AUXMET) * 100._FAdoxy
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%q     =              amd_in_odb(JAUXMET, MDB_Q_AT_AEOLUS_AUXMET)

         cc_positive                               = max(         amd_in_odb(JAUXMET, MDB_CC_AT_AEOLUS_AUXMET), 0._r8_ )
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%cc    = FAdoxy_to_IntAuc( JPRB_to_FAdoxy( cc_positive, RMDI), scale=100._r8_)
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%clwc  = &
              JPRB_to_FAdoxy(amd_in_odb(JAUXMET, MDB_CLWC_AT_AEOLUS_AUXMET), RMDI)
         AMD%Met_MDS_off_nadir%Met_Layer(ILEV)%ciwc  = &
              JPRB_to_FAdoxy(amd_in_odb(JAUXMET, MDB_CIWC_AT_AEOLUS_AUXMET), RMDI)


    ENDDO LEVEL_LOOP

    ! Fill surface data
    ILEV = NFLEVG+1_JPIM

    ! WRITE(NULERR,*) 'dt-debug: surface with ilev = ', ilev, ' out of ', NFLEVG

       JAUXMET      = JAUXMET_OFFSET + ILEV

                ! construct a date-time stamp from the analysis and timeslot 
                ! information present in the IFS ODB (ascii input data file)

                ! IFS experiments for 20041002, 12Z
                !date_analysis_odb = 20041002 !TODO: int(ROBHDR(JOBS, MDB_ANDATE_AT_DESC))
                !time_analysis_odb = 120000   !TODO: ROBHDR(JOBS, MDB_ANTIME_AT_DESC)

                ! IFS experiments for 20040307, 00Z
                date_analysis_odb = 20040307 !TODO: int(ROBHDR(JOBS, MDB_ANDATE_AT_DESC))
                time_analysis_odb = 000000   !TODO: ROBHDR(JOBS, MDB_ANTIME_AT_DESC)

                !WRITE(NULERR,*) 'dt-debug: JOBS, MDB_ANDATE_AT_DESC, MDB_ANTIME_AT_DESC, 
                !WRITE(NULERR,*) 'dt-debug: JOBS, MDB_ANDATE_AT_DESC, int(ROBHDR(JOBS, MDB_ANDATE_AT_DESC)) = ', JOBS, MDB_ANDATE_AT_DESC, int(ROBHDR(JOBS, MDB_ANDATE_AT_DESC))
                !WRITE(NULERR,*) 'dt-debug: JOBS, MDB_ANTIME_AT_DESC, ROBHDR(JOBS, MDB_ANTIME_AT_DESC) = ', JOBS, MDB_ANTIME_AT_DESC, ROBHDR(JOBS, MDB_ANTIME_AT_DESC)

                date = convert_int_to_date( date_analysis_odb)
                time = convert_HHMMSS_to_time(time_analysis_odb)
                call Set_Date_in_DateTime(DateTime_analysis,date)
                call Set_Time_in_DateTime(DateTime_analysis,time)

                tslot_at_index    = int(ROBHDR(JOBS, MDB_TSLOT_AT_INDEX))
                datetime_timeslot = datetime_analysis
                time_change   = ( tslot_at_index - tslot_analysis ) * slot_seconds

                call TestDateTime(datetime_timeslot,error_flag)
                IF (error_flag .ne. no_error) return
   
                call IncrementDateTime(datetime_timeslot,time_change)

     ! WRITE(NULERR,*) 'dt-debug: Filling Surface Geoloc '

    AMD%Geoloc_ADS_off_nadir%DateTime  = datetime_timeslot
    call PrintDateTime(AMD%Geoloc_ADS_off_nadir%DateTime) ! dt-debug
    AMD%Geoloc_ADS_off_nadir%Latitude  = &
         FAdoxy_to_IntAl( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_LAT_AT_AEOLUS_AUXMET), RMDI), scale=1000000._r8_)
    AMD%Geoloc_ADS_off_nadir%Longitude = &
         FAdoxy_to_IntAl( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_LON_AT_AEOLUS_AUXMET), RMDI), scale=1000000._r8_)
    ! TODO: Check Geoloc values are correctly set in amd_in_odb (SATHDR in IFS)

!! TODO: change start_of_obs_datetime to DateTime
!    AMD%Met_MDS_off_nadir%Start_of_Obs_DateTime     = RawProfile%DateTime
! Num_of_Model_Layers?
    AMD%Met_MDS_off_nadir%us           = &
         FAdoxy_to_IntAs( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_U_AT_AEOLUS_AUXMET), RMDI), scale=100._r8_)
    AMD%Met_MDS_off_nadir%vs           = &
         FAdoxy_to_IntAs( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_V_AT_AEOLUS_AUXMET), RMDI), scale=100._r8_)
    AMD%Met_MDS_off_nadir%ps           = &
         FAdoxy_to_IntAul( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_PNOM_AT_AEOLUS_AUXMET), RMDI))
    AMD%Met_MDS_off_nadir%err_ps       = &
         JPRB_to_FAdoxy(amd_in_odb(JAUXMET, MDB_ERROR_P_AT_AEOLUS_AUXMET), RMDI)
    AMD%Met_MDS_off_nadir%zs           = &
         FAdoxy_to_IntAl( JPRB_to_FAdoxy( amd_in_odb(JAUXMET, MDB_ZNOM_AT_AEOLUS_AUXMET), RMDI),scale=100._r8_/Rg)

!!end subroutine aeolus_l2bp_ODB2AMD

!     WRITE(NULOUT,*) 'dt-debug: Done aeolus_l2bp_ODB2AMD ...'
!     CALL FLUSH(NULOUT)

     WRITE(NULERR,*) 'dt-debug: Done aeolus_l2bp_ODB2AMD ...'

     IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_ODB2AMD")
        return
     END IF

  END IF

  IF (L2B_to_odb) THEN

     ! Set i_aeolus_2b


     !call aeolus_l2bp_L2B2ODB(error_flag)
     IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_L2B2ODB")
        return
     END IF

  END IF

! not used
!999 continue ! debug

  return

CONTAINS

!subroutine aeolus_l2bp_ODB2AMD(JOBS,JMASTER,&
!                               NFLEVG, RG, &
!                               error_flag)
!  #[ Transfer from ODB to aeolus AMD_DataStructure
!
!! Type and variable definitions
!IMPLICIT NONE
!
!  INTEGER(KIND=JPIM),               intent(in)  :: JOBS, JMASTER
!  INTEGER(KIND=JPIM),               intent(in)  :: NFLEVG
!  REAL(KIND=JPRB),                  intent(in)  :: RG
!  integer,                          intent(out) :: error_flag
!
!! Local variables
!
!INTEGER(KIND=JPIM) :: i_aeolus_hdr ! indices for ODB arrays
!INTEGER(KIND=JPIM) :: i_sat        ! indices for ODB arrays
!
!! Loop counters
!INTEGER(KIND=JPIM) :: ILEV
!INTEGER(KIND=JPIM) :: i_num_auxmet
!INTEGER(KIND=JPIM) :: JAUXMET_OFFSET, JAUXMET
!
!! Other local variables
!    TYPE(AMD_Geoloc_ADS_Type), pointer :: Geoloc_ADS_selected
!    TYPE(AMD_Met_MDS_Type),    pointer ::    Met_MDS_selected
!    real(r8_)                          :: rh_positive, cc_positive
!
!    TYPE(DateTimeType) :: datetime_analysis ! struct
!    TYPE(DateTimeType) :: datetime_timeslot ! struct
!    real(r8_)          :: time_change  ! in seconds    
!    integer            :: slot_seconds ! in seconds    
!    integer            :: tslot_at_index
!    integer            :: tslot_analysis
!
!    TYPE(Date_Type) :: date
!    TYPE(Time_Type) :: time
!    integer         :: date_analysis_odb
!    real(r8_)       :: time_analysis_odb
!
!
!     WRITE(NULOUT,*) 'dt-debug: Entered aeolus_l2bp_ODB2AMD ...'
!     CALL FLUSH(NULOUT)
!
!    WRITE (NULOUT,*) ' aeolus_getamd: size(ROBHDR(:,1)) = ', size(ROBHDR(:,1))
!    WRITE (NULOUT,*) ' aeolus_getamd: size(ROBHDR(1,:)) = ', size(ROBHDR(1,:))
!    WRITE (NULOUT,*) ' aeolus_getamd: size(ROBHDR     ) = ', size(ROBHDR)
!    WRITE (NULOUT,*) ' aeolus_getamd: size(amd_in_odb(:,1)) = ', size(amd_in_odb(:,1))
!    WRITE (NULOUT,*) ' aeolus_getamd: size(amd_in_odb(1,:)) = ', size(amd_in_odb(1,:))
!    WRITE (NULOUT,*) ' aeolus_getamd: size(amd_in_odb     ) = ', size(amd_in_odb)
!
!     WRITE(NULOUT,*) 'dt-debug: MDB_TSLOT_AT_INDEX           , &
!&mdb_lat_at_aeolus_auxmet     , &
!&mdb_lon_at_aeolus_auxmet     , &
!&mdb_lev_at_aeolus_auxmet     , &
!&mdb_ptop_at_aeolus_auxmet    , &
!&mdb_pnom_at_aeolus_auxmet    , &
!&mdb_ztop_at_aeolus_auxmet    , &
!&mdb_znom_at_aeolus_auxmet    , &
!&mdb_u_at_aeolus_auxmet       , &
!&mdb_v_at_aeolus_auxmet       , &
!&mdb_t_at_aeolus_auxmet       , &
!&mdb_rh_at_aeolus_auxmet      , &
!&mdb_q_at_aeolus_auxmet       , &
!&mdb_cc_at_aeolus_auxmet      , &
!&mdb_clwc_at_aeolus_auxmet    , &
!&mdb_ciwc_at_aeolus_auxmet    , &
!&mdb_error_t_at_aeolus_auxmet , &
!&mdb_error_rh_at_aeolus_auxmet, &
!&mdb_error_p_at_aeolus_auxmet'
!     WRITE(NULOUT,*) MDB_TSLOT_AT_INDEX           , &
!&mdb_lat_at_aeolus_auxmet     , &
!&mdb_lon_at_aeolus_auxmet     , &
!&mdb_lev_at_aeolus_auxmet     , &
!&mdb_ptop_at_aeolus_auxmet    , &
!&mdb_pnom_at_aeolus_auxmet    , &
!&mdb_ztop_at_aeolus_auxmet    , &
!&mdb_znom_at_aeolus_auxmet    , &
!&mdb_u_at_aeolus_auxmet       , &
!&mdb_v_at_aeolus_auxmet       , &
!&mdb_t_at_aeolus_auxmet       , &
!&mdb_rh_at_aeolus_auxmet      , &
!&mdb_q_at_aeolus_auxmet       , &
!&mdb_cc_at_aeolus_auxmet      , &
!&mdb_clwc_at_aeolus_auxmet    , &
!&mdb_ciwc_at_aeolus_auxmet    , &
!&mdb_error_t_at_aeolus_auxmet , &
!&mdb_error_rh_at_aeolus_auxmet, &
!&mdb_error_p_at_aeolus_auxmet
!
!
!end subroutine aeolus_l2bp_ODB2AMD
!  #]

subroutine aeolus_l2bp_L2B2ODB(error_flag)
  !  #[ Transfer from aeolus L2BC_DataStructure to ODB 

! Type and variable definitions
IMPLICIT NONE

  integer,                          intent(out) :: error_flag

  ! Initialization
  error_flag = no_error

!      aeolus_2b_channel_loop: DO i_l2b_channel = 0, 1 ! Rayleigh and Mie channels (or vice versa?)
!       aeolus_2b_rangebin_loop: DO i_l2b_rangebin = 1, jp_num_aeolus_rangebins
!        aeolus_2b_class_loop: DO i_l2b = 1, inum_l2b_obs_classes
!
!         ! TODO: consider the following use of aeolus_hdr.offset@sat
!
!         !i_sat               = ROBHDR(JOBS,  MLNK_HDR2SAT(1))        ! Offset
!         !i_sat               = i_sat + 1
!         i_sat = JOBS
!
!         i_aeolus_hdr        = ROBDDR(i_sat, MLNK_SAT2AEOLUS_HDR(1)) ! Offset
!         i_aeolus_hdr        = i_aeolus_hdr + 1
!
!         !i_aeolus_2b_offset  = ROBSU(i_aeolus_hdr,MLNK_AEOLUS_HDR2AEOLUS_2B(1))
!         !i_aeolus_2b_offset  = ( JOBS - 1 ) * ( 2 * jp_num_aeolus_rangebins * istep_l2b_obs_classes )! Offset test
!         i_aeolus_2b_offset  = ( JMASTER - 1 ) * ( 2 * jp_num_aeolus_rangebins * istep_l2b_obs_classes )! Offset test
!
!         IF( (i_l2b_channel == 0) .AND. (i_l2b_rangebin == 1) .AND. (i_l2b == 1) )THEN
!          IF( ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR) == JP_RETRTYPE_BIN01_L1B )THEN
!            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_aeolus_hdr, i_aeolus_2b_offset = ',&
!                            &           i_aeolus_hdr, i_aeolus_2b_offset
!            CALL FLUSH(NULOUT)
!          ENDIF
!         ENDIF
!
!         i_aeolus_2b = i_aeolus_2b_offset &
!                     & + ( i_l2b_channel * jp_num_aeolus_rangebins + i_l2b_rangebin -1 ) * &
!                     &   istep_l2b_obs_classes &
!                     & + 1 &   ! allows for L1B rows (i_l2b/hlos_method=0)
!                     & + i_l2b ! Index in aeolus_2b table ! TODO: change when kset issue solved?
!         IF ( i_aeolus_2b > size(SATBODY(:,1)) ) THEN
!            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_aeolus_2b exceeds size(satbody(:,1)) = ',&
!                            & i_aeolus_2b, size(SATBODY(:,1))
!            CALL FLUSH(NULOUT)
!         ENDIF
!
!         ! Sanity check of current values vs pre-filled values for channel, aeolus_bin2b and hlos_method
!          IF( ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR) == JP_RETRTYPE_BIN01_L1B )THEN
!            WRITE (NULOUT,*) 'dt-debug: i_aeolus_2b, i_l2b = ',&
!                            & i_aeolus_2b, i_l2b
!            CALL FLUSH(NULOUT)
!          ENDIF
!         if (      ( i_l2b_channel  /= SATBODY(i_aeolus_2b, MDB_CHANNEL_AT_AEOLUS_2B)      ) &
!            & .or. ( i_l2b_rangebin /= SATBODY(i_aeolus_2b, MDB_BIN2B_AT_AEOLUS_2B)        ) &
!            & .or. ( i_l2b          /= SATBODY(i_aeolus_2b, MDB_HLOS_METHOD_AT_AEOLUS_2B)  ) ) then
!            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: WARNING: INDEX CONFLICT, OVERWRITING MAY OCCUR!!'
!            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_aeolus_2b, i_l2b = ',&
!                            & i_aeolus_2b, i_l2b
!            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: channel     current/pre-filled = ',&
!                            & i_l2b_channel, SATBODY(i_aeolus_2b, MDB_CHANNEL_AT_AEOLUS_2B )
!            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: bin2b       current/pre-filled = ',&
!                            & i_l2b_rangebin, SATBODY(i_aeolus_2b, MDB_BIN2B_AT_AEOLUS_2B )
!            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: hlos_method current/pre-filled = ',&
!                            & i_l2b, SATBODY(i_aeolus_2b, MDB_HLOS_METHOD_AT_AEOLUS_2B )
!            CALL FLUSH(NULOUT)
!         else
!          IF( ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR) == JP_RETRTYPE_BIN01_L1B )THEN
!            WRITE(NULOUT,*) 'dt-debug: aeolus_2b table entries match correctly'
!            CALL FLUSH(NULOUT)
!          ENDIF
!         endif
!
!       IF( ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR) == JP_RETRTYPE_BIN01_L1B )THEN
!         ! Set some dummy values for outputs of L2B processor
!         zdummy_cog_lat = ROBHDR(JOBS,MDBLAT) + i_l2b * 0.2_JPRB ! Latitude ! TODO: generalize placeholder
!         zdummy_cog_lon = ROBHDR(JOBS,MDBLON) - i_l2b * 0.2_JPRB ! Longitude ! TODO: generalize placeholder
!
!         zdummy_zmid    = ROBODY(JOBS,MDBPPP)
!         zdummy_zmid    = zdummy_zmid + ( 1 - i_l2b_rangebin ) * 10000._JPRB ! Steps of 10000 m2/s2
!         IF( i_l2b_rangebin > 16 )THEN
!            zdummy_zmid = zdummy_zmid + ( i_l2b_rangebin - 16 ) * ( 10000._JPRB - 4000._JPRB ) ! Reduce steps to 4000 m2/s2
!         ENDIF
!         zdummy_zmid    = zdummy_zmid + i_l2b_channel * 100._JPRB - i_l2b * 10._JPRB
!
!         zdummy_zbase   = zdummy_zmid - 5._JPRB ! zbase geopotential height (not pressure) ! TODO: generalize placeholder
!         zdummy_ztop    = zdummy_zmid + 5._JPRB ! ztop  geopotential height (not pressure) ! TODO: generalize placeholder
!         zdummy_hlos    = ROBODY(JOBS,MDBVAR) - i_l2b_rangebin * 1.0_JPRB &
!                                            & + i_l2b          * 0.1_JPRB &
!                                            & + i_l2b_channel * 0.01_JPRB ! HLOS ! TODO: generalize placeholder
!
!         SATBODY(i_aeolus_2b, MDB_AZIMUTH_AT_AEOLUS_2B )      = 97. ! TODO: generalize placeholder
!         !! SATBODY(i_aeolus_2b, MDB_CHANNEL_AT_AEOLUS_2B )      = i_l2b_channel  ! TODO: overwrite pre-filled value?
!         !! SATBODY(i_aeolus_2b, MDB_BIN2B_AT_AEOLUS_2B )        = i_l2b_rangebin ! TODO: overwrite pre-filled value?
!         !! SATBODY(i_aeolus_2b, MDB_HLOS_METHOD_AT_AEOLUS_2B )  = i_l2b          ! TODO: overwrite pre-filled value?
!         SATBODY(i_aeolus_2b, MDB_COG_LAT_AT_AEOLUS_2B )      = zdummy_cog_lat
!         SATBODY(i_aeolus_2b, MDB_COG_LON_AT_AEOLUS_2B )      = zdummy_cog_lon
!         SATBODY(i_aeolus_2b, MDB_COG_ZBASE_AT_AEOLUS_2B )    = zdummy_zbase       ! TODO: factor of g
!         SATBODY(i_aeolus_2b, MDB_COG_ZTOP_AT_AEOLUS_2B )     = zdummy_ztop        ! TODO: factor of g
!         SATBODY(i_aeolus_2b, MDB_HLOS_AT_AEOLUS_2B )         = zdummy_hlos
!         SATBODY(i_aeolus_2b, MDB_HLOS_ERR_AT_AEOLUS_2B )     = 15._JPRB ! HLOS_error ! TODO: generalize placeholder
!                                                                                      ! to L2B%Met_MDS%...
!       ENDIF
!
!        ENDDO aeolus_2b_class_loop
!       ENDDO aeolus_2b_rangebin_loop
!      ENDDO aeolus_2b_channel_loop

end subroutine aeolus_l2bp_L2B2ODB
!  #]

  function JPRB_to_FAdoxy(rval_in,rmdi_in) result(rval_out)
    !  #[
    real(KIND=JPRB),           intent(in) :: rval_in  ! input
    real(KIND=JPRB),           intent(in) :: rmdi_in  ! input
    real(FAdoxy)                          :: rval_out ! result

    ! Initialize
    ! Nothing to initialize

    ! WARNING: this kind of comparison with reals is not portable
    ! and may suffer from rounding differences when ported to other
    ! platforms causing the check for missing to fail.
    ! A small range of eps=rmdi*1.e-12_r8_ or similar should allways be
    ! allowed when doing a check like this with reals. JK, 13-Feb-2009
    IF (rval_in .eq. rmdi_in) THEN
       rval_out = missing_indicator_FAdoxy
    ELSE
       rval_out = real(rval_in,FAdoxy)
    END IF

    ! No range check, JPRB has smaller range than FAdoxy.

  END function JPRB_to_FAdoxy
    !  #]


end subroutine aeolus_l2bp_ODB_Transfers

  !  #]
