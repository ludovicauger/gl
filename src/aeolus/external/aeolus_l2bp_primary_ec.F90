!+ ECMWF interface to aeolus_l2bp_primary.
!
subroutine aeolus_l2bp_primary_ec( &
     !  #[ subroutine parameters
     JOBS, JMASTER, NFLEVG, RG, RMDI, ROBHDR, aeolus_hdr_in_odb, &
     l1b_in_odb, amd_in_odb, l2b_in_odb, &
     ! MDB_LIST,&
     MDB_TSLOT_AT_INDEX, MDBDAT, MDBETM, MDBLAT, MDBLON, &
     !
     mdb_geoid_seprtn_at_aeolus_hdr , mdb_mie_gwdhls_at_aeolus_hdr   , mdb_mie_gwdhlswt_at_aeolus_hdr , &
     mdb_ray_gwdhls_at_aeolus_hdr   , mdb_ray_gwdhlswt_at_aeolus_hdr , &
     mdb_laser_wavlen_at_aeolus_hdr , mdb_mie_errquant_at_aeolus_hdr , mdb_ray_errquant_at_aeolus_hdr , &
     mdb_tripod_corrn_at_aeolus_hdr , mdb_mie_msmnsens_at_aeolus_hdr , mdb_mie_mszrfreq_at_aeolus_hdr , &
     mdb_mie_msrspesd_at_aeolus_hdr , mdb_mie_rpmnsens_at_aeolus_hdr , &
     mdb_ray_msmnsens_at_aeolus_hdr , mdb_ray_mszrfreq_at_aeolus_hdr , &
     mdb_ray_msrspesd_at_aeolus_hdr , mdb_ray_rpmnsens_at_aeolus_hdr , &
     mdb_dem_int_alt_at_aeolus_hdr  , &
     !
     mdb_azimuth_at_aeolus_1b        , mdb_channel_at_aeolus_1b        , &
     mdb_aeolus_bin1b_at_aeolus_1b   , mdb_aeolus_meas_at_aeolus_1b    , &
     mdb_lat_at_aeolus_1b            , mdb_lon_at_aeolus_1b            , &
     mdb_altitude_at_aeolus_1b       , mdb_aocs_los_veloc_at_aeolus_1b , &
     mdb_scat_ratio_at_aeolus_1b     , mdb_mie_ref_pulse_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
     mdb_raya_refpulse_at_aeolus_1b  , mdb_rayb_refpulse_at_aeolus_1b  , &
     mdb_mie_meas_data_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
     mdb_mie_usefulsig_at_aeolus_1b  , mdb_raya_usefulsig_at_aeolus_1b , mdb_rayb_usefulsig_at_aeolus_1b , &
     mdb_mie_snr_at_aeolus_1b        , &
     mdb_raya_snr_at_aeolus_1b       , mdb_rayb_snr_at_aeolus_1b       , &
     !
     mdb_lev_at_aeolus_auxmet     , mdb_ptop_at_aeolus_auxmet    , mdb_pnom_at_aeolus_auxmet    , &
     mdb_ztop_at_aeolus_auxmet    , mdb_znom_at_aeolus_auxmet    , &
     mdb_u_at_aeolus_auxmet       , mdb_v_at_aeolus_auxmet       , &
     mdb_t_at_aeolus_auxmet       , mdb_rh_at_aeolus_auxmet      , &
     mdb_q_at_aeolus_auxmet       , mdb_cc_at_aeolus_auxmet      , &
     mdb_clwc_at_aeolus_auxmet    , mdb_ciwc_at_aeolus_auxmet    , &
     mdb_error_t_at_aeolus_auxmet , mdb_error_rh_at_aeolus_auxmet, &
     mdb_error_p_at_aeolus_auxmet , &
     error_flag)
     !  #]
     !  #[ Description:
     ! to interface ECMWF IFS variables to aeolus_l2bp_primary
     !
     ! Method
     ! see: Aeolus L2BP software documentation (subroutine version?)
     !
     ! Current Code Owner: ECMWF/Aeolus L2BP Project
     !
     !  Written by:  David Tan, ECMWF
     !  Created:     06-Aug-2007
     !
     !  Modifications:
     !     06-Aug-2007 D. Tan     Original stub.
     !     30-Jan-2008 D. Tan     Remove integer kind i_
     !     11-Aug-2008 Tan/Poli   Interface to IFS
     !     10-Sep-2008 D. Tan     Pass MDB_*_AT_AEOLUS_1B
     !     12-Sep-2008 D. Tan     Placeholder for N_Meas.
     !     04-Nov-2008 D. Tan     Pass MDB_*_AT_AEOLUS_HDR
     !     13-Feb-2009 J. de Kloe convert an integer from JPIM to default integer 
     !                            type, needed by aeolus_l2bp_import_one_AMD_BRC
     !                            and reduce nr of continuation lines
     !     23-Aug-2011 J. de Kloe added some suggestions for possible improvements
     !     25-Aug-2011 J. de Kloe adapted to changed L2BP_primary interface
     !     12-Jan-2012 J. de Kloe reformatted whitespace and continuation marks
     !     11-Apr-2012 J. de Kloe update to recent interface changes
     !                            (just to let it compile, it is still not in 
     !                            working order !!!)
     !
     ! Code Description:
     !   Language:          Fortran 90.
     !   Software Standards: "European Standards for Writing and
     !     Documenting Exchangeable Fortran 90 Code".
     ! Declarations:
     ! Modules used:
     !  #]
  !  #[ Declarations from Aeolus project (modules used)
  USE YOMLUN_IFSAUX,    ONLY : NULOUT, NULERR
  USE EE_CFI_Datatypes, ONLY : maxlen_IntAuc, IntAuc, GetIntAuc
  USE Logging,          ONLY : logmsg,log_error
  USE ErrorHandler,     ONLY : no_error
  
  USE L1B_DataStructure,     ONLY: L1B_BRC_DataType
  USE AMD_DataStructure,     ONLY: AMD_BRC_DataType
  USE Working_DataStructure, ONLY: WorkingDataType
  USE L2BC_DataStructure,    ONLY: L2BC_BRC_DataType
  USE Virtual_DAS,           ONLY: DAS_RBC, DAS_L2BP_Settings
  
  USE L2BP_module, only: L2BP_primary, &
                         aeolus_l2bp_import_one_L1B_BRC, &
                         aeolus_l2bp_import_one_AMD_BRC, &
                         aeolus_l2bp_prepare_primary, &
                         aeolus_l2bp_export_one_L1B_BRC, &
                         aeolus_l2bp_export_L2B_data, &
                         aeolus_l2bp_export_one_AMD_BRC
  USE BrcGrouping, only: Mie_channel, Rayleigh_channel, meas_group_type
  
  !
  !   Declarations from ECMWF IFS/IFSAUX
  Use parkind1, Only : JPIM, JPRB
  !  #]
  IMPLICIT NONE
  INTERFACE
     subroutine aeolus_l2bp_ODB_Transfers( &
          !  #[ subroutine parameters
          JOBS, JMASTER, NFLEVG, RG, RMDI, ROBHDR, &
          aeolus_hdr_in_odb, l1b_in_odb, amd_in_odb, l2b_in_odb, &
          ! MDB_LIST,&
          MDB_TSLOT_AT_INDEX , MDBDAT , MDBETM , MDBLAT , MDBLON , &
          !
          mdb_geoid_seprtn_at_aeolus_hdr , mdb_mie_gwdhls_at_aeolus_hdr   , mdb_mie_gwdhlswt_at_aeolus_hdr , &
          mdb_ray_gwdhls_at_aeolus_hdr   , mdb_ray_gwdhlswt_at_aeolus_hdr , &
          mdb_laser_wavlen_at_aeolus_hdr , mdb_mie_errquant_at_aeolus_hdr , mdb_ray_errquant_at_aeolus_hdr , &
          mdb_tripod_corrn_at_aeolus_hdr , mdb_mie_msmnsens_at_aeolus_hdr , mdb_mie_mszrfreq_at_aeolus_hdr , &
          mdb_mie_msrspesd_at_aeolus_hdr , mdb_mie_rpmnsens_at_aeolus_hdr , &
          mdb_ray_msmnsens_at_aeolus_hdr , mdb_ray_mszrfreq_at_aeolus_hdr , &
          mdb_ray_msrspesd_at_aeolus_hdr , mdb_ray_rpmnsens_at_aeolus_hdr , &
          mdb_dem_int_alt_at_aeolus_hdr  , &
          !
          mdb_azimuth_at_aeolus_1b        , mdb_channel_at_aeolus_1b        , &
          mdb_aeolus_bin1b_at_aeolus_1b   , mdb_aeolus_meas_at_aeolus_1b    , &
          mdb_lat_at_aeolus_1b            , mdb_lon_at_aeolus_1b            , &
          mdb_altitude_at_aeolus_1b       , mdb_aocs_los_veloc_at_aeolus_1b , &
          mdb_scat_ratio_at_aeolus_1b     , mdb_mie_ref_pulse_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
          mdb_raya_refpulse_at_aeolus_1b  , mdb_rayb_refpulse_at_aeolus_1b  , &
          mdb_mie_meas_data_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
          mdb_mie_usefulsig_at_aeolus_1b  , mdb_raya_usefulsig_at_aeolus_1b , mdb_rayb_usefulsig_at_aeolus_1b , &
          mdb_mie_snr_at_aeolus_1b        , mdb_raya_snr_at_aeolus_1b       , mdb_rayb_snr_at_aeolus_1b       , &
          !
          mdb_lev_at_aeolus_auxmet     , mdb_ptop_at_aeolus_auxmet    , mdb_pnom_at_aeolus_auxmet    , &
          mdb_ztop_at_aeolus_auxmet    , mdb_znom_at_aeolus_auxmet    , &
          mdb_u_at_aeolus_auxmet       , mdb_v_at_aeolus_auxmet       , &
          mdb_t_at_aeolus_auxmet       , mdb_rh_at_aeolus_auxmet      , &
          mdb_q_at_aeolus_auxmet       , mdb_cc_at_aeolus_auxmet      , &
          mdb_clwc_at_aeolus_auxmet    , mdb_ciwc_at_aeolus_auxmet    , &
          mdb_error_t_at_aeolus_auxmet , mdb_error_rh_at_aeolus_auxmet, &
          mdb_error_p_at_aeolus_auxmet , &
          error_flag,&
          L1B, AMD, L2B,&
          odb_to_L1B, odb_to_AMD, L2B_to_odb)
       !  #]
       !  #[ Description:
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
       !     11-Aug-2008 Tan/Poli  Original version.
       !     26-Apr-2010 D. Tan    Index range 1-numACCDCols (=20) for Mie spectra pixel index
          
       !
       ! Code Description:
       !   Language:          Fortran 90.
       !   Software Standards: "European Standards for Writing and
       !     Documenting Exchangeable Fortran 90 Code".
       !  #]
       !  #[ Modules used:
       !
       !    Declarations from Aeolus project
       USE Logging,            ONLY : logmsg,log_error
       USE ErrorHandler,       ONLY : no_error
       USE L1B_DataStructure,  ONLY:  L1B_BRC_DataType
       USE AMD_DataStructure,  ONLY:  AMD_BRC_DataType
       USE AMD_Geoloc_ADS,     ONLY: AMD_Geoloc_ADS_Type
       USE AMD_Met_MDS,        ONLY: AMD_met_MDS_Type
       USE L2BC_DataStructure, ONLY: L2BC_BRC_DataType
       USE Numerics,           ONLY: r8_
       USE EE_CFI_Datatypes, only: DateTimeType,SetDateTime, IncrementDateTime, &
                                   TestDateTime,&
                                   Set_Date_in_DateTime, Set_Time_in_DateTime, &
                                   FAdoxy, missing_indicator_FAdoxy, &
                                   FAdoxy_to_IntAuc, FAdoxy_to_IntAs, FAdoxy_to_IntAus, &
                                   FAdoxy_to_IntAl, FAdoxy_to_IntAul
       USE DateTimeMod, ONLY: convert_int_to_date, convert_HHMMSS_to_time, &
                              Date_Type, Time_Type
       
       !
       !   Declarations from ECMWF IFS/IFSAUX
       Use parkind1, Only : JPIM, JPRB
       
       !  USE YOMLUN_IFSAUX, ONLY : NULOUT
       !  USE YOMDB
       !  #]
       !  #[ subroutine interface definition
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
       !  #]
     end subroutine aeolus_l2bp_ODB_Transfers
  END INTERFACE
  !  #[ subroutine interface definition
  INTEGER(KIND=JPIM), parameter            :: numACCDCols = 20

  INTEGER(KIND=JPIM),           intent(in) :: JOBS, JMASTER
  INTEGER(KIND=JPIM),           intent(in)  :: NFLEVG
  REAL(KIND=JPRB),              intent(in)  :: RG
  REAL(KIND=JPRB),              intent(in)  :: RMDI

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
  
  ! Pointers to columns in amd_in_odb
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
  
  integer,                      intent(out) :: error_flag
  !  #]
  !  #[ Local variables
  TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B
  TYPE(AMD_BRC_DataType)  :: AMD
  TYPE(AMD_BRC_DataType), dimension(:), pointer  :: AMD_pointer_array
  TYPE(WorkingDataType)   :: WorkingData
  TYPE(L2BC_BRC_DataType) :: L2B
  LOGICAL                 :: odb_to_L1B, odb_to_AMD, L2B_to_odb

  character(len=maxlen_IntAuc)  :: str_value
  integer(IntAuc)               :: value

  integer :: N_Meas
  
  type(meas_group_type), pointer:: meas_group_Mie
  type(meas_group_type), pointer:: meas_group_Rayleigh
  !  #]
  !  #[ program code
  ! Initialization
  error_flag = no_error
  allocate(L1B(1))
  allocate(meas_group_Mie)
  allocate(meas_group_Rayleigh)

  str_value='+255'
  call GetIntAuc(str_value,value,error_flag)
  IF (error_flag .ne. no_error) THEN
    write (NULOUT,*) 'aeolus_l2bp_primary_ec: error_flag = ', error_flag
  ELSE
    write (NULOUT,*) 'aeolus_l2bp_primary_ec: GetIntAuc returns = ', value
  END IF
  CALL FLUSH (NULOUT) ! note: flush is not portable Fortran90!
                      ! better use flush_aeolus from compiler_features

  ! Initializations of L1B and AMD datastructures, via "import" of empty structure

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: importing one L1B BRC... '
  CALL FLUSH (NULOUT) ! see portability remark above

  N_Meas = 20 ! 67 ! TODO: generalize placeholder
  call aeolus_l2bp_import_one_L1B_BRC &
    (L1B(1), &
     error_flag, &
     flag_init_only = .true. )
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_import_one_L1B_BRC(init)")
        return
  END IF

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: importing one AMD BRC... '
  CALL FLUSH (NULOUT) ! see portability remark above

  call aeolus_l2bp_import_one_AMD_BRC &
    (AMD, &
     error_flag, &
     N_model_layers_in = int(NFLEVG), & ! needs to be default integer !
     flag_init_only = .true. )
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_import_one_AMD_BRC(init)")
        return
  END IF

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: loading L1B and AMD ... '
  CALL FLUSH (NULOUT) ! see portability remark above

  ! Loading of L1B and AMD datastructures, from ODB
  odb_to_L1B = .true.
  odb_to_AMD = .true.
  L2B_to_odb = .false.
     !tmp_jprb_val = amd_in_odb(1, MDB_PTOP_AT_AEOLUS_AUXMET) ! 543121. ! dt-debug ! 
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(ROBHDR)      = ', size(ROBHDR)
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(ROBHDR(:,1)) = ', size(ROBHDR(:,1))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(ROBHDR(1,:)) = ', size(ROBHDR(1,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(ROBHDR(:,:)) = ', size(ROBHDR(:,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(l2b_in_odb)      = ', size(l2b_in_odb)
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(l2b_in_odb(:,1)) = ', size(l2b_in_odb(:,1))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(l2b_in_odb(1,:)) = ', size(l2b_in_odb(1,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(l2b_in_odb(:,:)) = ', size(l2b_in_odb(:,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(aeolus_hdr_in_odb)      = ', size(aeolus_hdr_in_odb)
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(aeolus_hdr_in_odb(:,1)) = ', size(aeolus_hdr_in_odb(:,1))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(aeolus_hdr_in_odb(1,:)) = ', size(aeolus_hdr_in_odb(1,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(aeolus_hdr_in_odb(:,:)) = ', size(aeolus_hdr_in_odb(:,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(l1b_in_odb)      = ', size(l1b_in_odb)
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(l1b_in_odb(:,1)) = ', size(l1b_in_odb(:,1))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(l1b_in_odb(1,:)) = ', size(l1b_in_odb(1,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(l1b_in_odb(:,:)) = ', size(l1b_in_odb(:,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(amd_in_odb)      = ', size(amd_in_odb)
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(amd_in_odb(:,1)) = ', size(amd_in_odb(:,1))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(amd_in_odb(1,:)) = ', size(amd_in_odb(1,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has size(amd_in_odb(:,:)) = ', size(amd_in_odb(:,:))
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has MDB_PTOP              = ', MDB_PTOP_AT_AEOLUS_AUXMET
     WRITE(NULERR,*) 'dt-debug: aeolus_l2bp_primary_ec has ptop_JPRB             = ', amd_in_odb(1, MDB_PTOP_AT_AEOLUS_AUXMET)

  ! JK: I would suggest to:
  ! -do nothing if JMASTER .ne. 1
  ! -to retrieve all L1B data from ODB if JMASTER .eq. 1
  !  ==>to do this, retrieve the number of BRCs
  !  ==>allocate an array large enough to hold all L1B data
  !  ==>allocate an array large enough to hold all L2B data
  !  ==>loop over all BRCs
  !     ==>call aeolus_l2bp_ODB_Transfers with input parameter iBRC in stead of JMASTER
  !  ==>loop over all BRCs ! note: this loop may change later to loop over groups !
  !     ==>call the aeolus_l2bp_prepare_primary and l2bp_primary routines
  !  ==>loop over all BRCs ! note: this loop may change later to loop over groups !
  !     ==>call the aeolus_l2bp_ODB_Transfers routine
  !
  ! This would make this external module much more aligned to the standalone code, of course at the expense
  ! of not doing the processing parallel anymore. This actually can be remedied later. I would suggest to first
  ! develop the grouping algorithm, and only then adapt it to the possibility of doing parallel processing.
  ! (i.e. try to keep it simple at first, and not start with implementing all complexity needed for parallel processing).

  ! JK: What is missing here is a proper allocation of the L1B datastructure before doing the
  !     copy of all these mdb_*_at_aeolus_1b arrays into the L1B datastructure by calling the
  !     aeolus_l2bp_ODB_Transfers subroutine.
  !     Before attempting this copy, all the L1B substructures should be allocated to the
  !     proper size. Examples on how to do that can be found in L1B_file_handling/readl1bdata.F90
  !     aeolus_l2bp_import_one_L1B_BRC called above will only nullify all pointers when called 
  !     with flag_init_only = .true. 

  ! JK: in addition the same is true for the AuxMet data. A proper allocation is missing
  !     before doing a copy of all mdb_*_at_aeolus_auxmet arrays into the AMD_pointer_array or AMD structure
  !     by calling the aeolus_l2bp_ODB_Transfers subroutine.
  !     Again, before attempting this copy, all the AMD substructures should be allocated to the
  !     proper size. Examples on how to do that can be found in AMD_file_handling/readamddata.F90
  !     aeolus_l2bp_import_one_AMD_BRC called above will only nullify all pointers when called 
  !     with flag_init_only = .true. 

  call aeolus_l2bp_ODB_Transfers(&
       JOBS, JMASTER, NFLEVG, RG, RMDI, ROBHDR, &
       aeolus_hdr_in_odb,  l1b_in_odb, amd_in_odb, l2b_in_odb, &
       ! MDB_LIST,&
       MDB_TSLOT_AT_INDEX , MDBDAT , MDBETM , MDBLAT , MDBLON , &
       !
       mdb_geoid_seprtn_at_aeolus_hdr , mdb_mie_gwdhls_at_aeolus_hdr   , mdb_mie_gwdhlswt_at_aeolus_hdr , &
       mdb_ray_gwdhls_at_aeolus_hdr   , mdb_ray_gwdhlswt_at_aeolus_hdr , &
       mdb_laser_wavlen_at_aeolus_hdr , mdb_mie_errquant_at_aeolus_hdr , mdb_ray_errquant_at_aeolus_hdr , &
       mdb_tripod_corrn_at_aeolus_hdr , mdb_mie_msmnsens_at_aeolus_hdr , mdb_mie_mszrfreq_at_aeolus_hdr , &
       mdb_mie_msrspesd_at_aeolus_hdr , mdb_mie_rpmnsens_at_aeolus_hdr , &
       mdb_ray_msmnsens_at_aeolus_hdr , mdb_ray_mszrfreq_at_aeolus_hdr , &
       mdb_ray_msrspesd_at_aeolus_hdr , mdb_ray_rpmnsens_at_aeolus_hdr , &
       mdb_dem_int_alt_at_aeolus_hdr  , &
       !
       mdb_azimuth_at_aeolus_1b        , mdb_channel_at_aeolus_1b        , &
       mdb_aeolus_bin1b_at_aeolus_1b   , mdb_aeolus_meas_at_aeolus_1b    , &
       mdb_lat_at_aeolus_1b            , mdb_lon_at_aeolus_1b            , &
       mdb_altitude_at_aeolus_1b       , mdb_aocs_los_veloc_at_aeolus_1b , &
       mdb_scat_ratio_at_aeolus_1b     , mdb_mie_ref_pulse_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
       mdb_raya_refpulse_at_aeolus_1b  , mdb_rayb_refpulse_at_aeolus_1b  , &
       mdb_mie_meas_data_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
       mdb_mie_usefulsig_at_aeolus_1b  , mdb_raya_usefulsig_at_aeolus_1b , mdb_rayb_usefulsig_at_aeolus_1b , &
       mdb_mie_snr_at_aeolus_1b        , mdb_raya_snr_at_aeolus_1b       , mdb_rayb_snr_at_aeolus_1b       , &
       !
       mdb_lev_at_aeolus_auxmet     , mdb_ptop_at_aeolus_auxmet    , mdb_pnom_at_aeolus_auxmet    , &
       mdb_ztop_at_aeolus_auxmet    , mdb_znom_at_aeolus_auxmet    , &
       mdb_u_at_aeolus_auxmet       , mdb_v_at_aeolus_auxmet       , &
       mdb_t_at_aeolus_auxmet       , mdb_rh_at_aeolus_auxmet      , &
       mdb_q_at_aeolus_auxmet       , mdb_cc_at_aeolus_auxmet      , &
       mdb_clwc_at_aeolus_auxmet    , mdb_ciwc_at_aeolus_auxmet    , &
       mdb_error_t_at_aeolus_auxmet , mdb_error_rh_at_aeolus_auxmet, &
       mdb_error_p_at_aeolus_auxmet , &
       error_flag, &
       L1B(1), AMD, L2B, &
       odb_to_L1B, odb_to_AMD, L2B_to_odb)

  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"failed aeolus_l2bp_ODB_Transfers(L1B/AMD)")
     return
  END IF

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: pointing to AMD... '
  CALL FLUSH (NULOUT) ! see portability remark above

  ! Pointer to AMD for call to aeolus_l2bp_prepare_primary
  nullify(AMD_pointer_array)
  allocate(AMD_pointer_array(1))
  AMD_pointer_array(1) = AMD

  ! JK: todo: repeat the following code for both channels
  !     Currently it only will process the Mie channel.

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: calling prepare_primary... '
  CALL FLUSH (NULOUT) ! see portability remark above

  ! define meas_group_Mie and meas_group_Rayleigh to maintain compatibility with the standalone L2BP
  meas_group_Mie%channel    =  Mie_Channel
  meas_group_Mie%first_Meas = 1
  meas_group_Mie%last_Meas  = N_Meas
  nullify(meas_group_Mie%next_meas_group)

  meas_group_Rayleigh%channel    = Rayleigh_channel
  meas_group_Rayleigh%first_Meas = 1
  meas_group_Rayleigh%last_Meas  = N_Meas
  nullify(meas_group_Rayleigh%next_meas_group)

  ! Set up WorkingData for Mie processing
  call aeolus_l2bp_prepare_primary( AMD_pointer_array, &
     DAS_L2BP_Settings%L2B_AuxPar, WorkingData, error_flag )
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_prepare_primary")
        return
  END IF

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: calling l2bp_primary... '
  CALL FLUSH (NULOUT) ! see portability remark above

  ! Call L2B Mie retrievals
  call l2bp_primary( &
     WorkingData, DAS_RBC, &
     DAS_L2BP_Settings%L2B_AuxPar, channel=Mie_channel,&
     group_nr=1, &
     standalone_version=.false.,error_flag=error_flag )
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed l2bp_primary")
        return
  END IF

  ! Set up WorkingData for Rayleigh processing
  call aeolus_l2bp_prepare_primary( AMD_pointer_array, &
     DAS_L2BP_Settings%L2B_AuxPar, WorkingData, error_flag )
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_prepare_primary")
        return
  END IF

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: calling l2bp_primary... '
  CALL FLUSH (NULOUT) ! see portability remark above

  ! Call L2B Rayleigh retrievals
  call l2bp_primary( &
       WorkingData, DAS_RBC, &
       DAS_L2BP_Settings%L2B_AuxPar, channel=Mie_channel,&
       group_nr=1,&
       standalone_version=.false.,error_flag=error_flag )
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed l2bp_primary")
        return
  END IF

  ! JK: What seems missing here is a copy of the L2B datastructure to mdb_*_at_aeolus_2b arrays 
  !     (which seem not even implemented yet; The L2B structure is passed to aeolus_l2bp_ODB_Transfers
  !      but is never actually used)
  ! NOTE 2: after introducing the grouping, this needs to be done twice,
  ! once for the Mie retrievals and once for the Rayleigh retrievals

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: loading ODB from L2B_DS ... '
  CALL FLUSH (NULOUT) ! see portability remark above

  ! Loading of ODB from L2B datastructure.
  odb_to_L1B = .false.
  odb_to_AMD = .false.
  L2B_to_odb = .true.
  call aeolus_l2bp_ODB_Transfers(&
       JOBS, JMASTER, NFLEVG, RG, RMDI, ROBHDR, &
       aeolus_hdr_in_odb,  l1b_in_odb, amd_in_odb, l2b_in_odb, &
       ! MDB_LIST,&
       MDB_TSLOT_AT_INDEX , MDBDAT , MDBETM , MDBLAT , MDBLON , &
       !
       mdb_geoid_seprtn_at_aeolus_hdr , mdb_mie_gwdhls_at_aeolus_hdr   , mdb_mie_gwdhlswt_at_aeolus_hdr , &
       mdb_ray_gwdhls_at_aeolus_hdr   , mdb_ray_gwdhlswt_at_aeolus_hdr , &
       mdb_laser_wavlen_at_aeolus_hdr , mdb_mie_errquant_at_aeolus_hdr , mdb_ray_errquant_at_aeolus_hdr , &
       mdb_tripod_corrn_at_aeolus_hdr , mdb_mie_msmnsens_at_aeolus_hdr , mdb_mie_mszrfreq_at_aeolus_hdr , &
       mdb_mie_msrspesd_at_aeolus_hdr , mdb_mie_rpmnsens_at_aeolus_hdr , &
       mdb_ray_msmnsens_at_aeolus_hdr , mdb_ray_mszrfreq_at_aeolus_hdr , &
       mdb_ray_msrspesd_at_aeolus_hdr , mdb_ray_rpmnsens_at_aeolus_hdr , &
       mdb_dem_int_alt_at_aeolus_hdr  , &
       !
       mdb_azimuth_at_aeolus_1b        , mdb_channel_at_aeolus_1b        , &
       mdb_aeolus_bin1b_at_aeolus_1b   , mdb_aeolus_meas_at_aeolus_1b    , &
       mdb_lat_at_aeolus_1b            , mdb_lon_at_aeolus_1b            , &
       mdb_altitude_at_aeolus_1b       , mdb_aocs_los_veloc_at_aeolus_1b , &
       mdb_scat_ratio_at_aeolus_1b     , mdb_mie_ref_pulse_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
       mdb_raya_refpulse_at_aeolus_1b  , mdb_rayb_refpulse_at_aeolus_1b  , &
       mdb_mie_meas_data_at_aeolus_1b  , & ! Array of numACCDCols (=20) elements
       mdb_mie_usefulsig_at_aeolus_1b  , mdb_raya_usefulsig_at_aeolus_1b , mdb_rayb_usefulsig_at_aeolus_1b , &
       mdb_mie_snr_at_aeolus_1b        , mdb_raya_snr_at_aeolus_1b       , mdb_rayb_snr_at_aeolus_1b       , &
       !
       mdb_lev_at_aeolus_auxmet     , mdb_ptop_at_aeolus_auxmet    , mdb_pnom_at_aeolus_auxmet    , &
       mdb_ztop_at_aeolus_auxmet    , mdb_znom_at_aeolus_auxmet    , &
       mdb_u_at_aeolus_auxmet       , mdb_v_at_aeolus_auxmet       , &
       mdb_t_at_aeolus_auxmet       , mdb_rh_at_aeolus_auxmet      , &
       mdb_q_at_aeolus_auxmet       , mdb_cc_at_aeolus_auxmet      , &
       mdb_clwc_at_aeolus_auxmet    , mdb_ciwc_at_aeolus_auxmet    , &
       mdb_error_t_at_aeolus_auxmet , mdb_error_rh_at_aeolus_auxmet, &
       mdb_error_p_at_aeolus_auxmet , &
       error_flag, &
       L1B(1), AMD, L2B, &
       odb_to_L1B, odb_to_AMD, L2B_to_odb)

  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"failed aeolus_l2bp_ODB_Transfers(L2B)")
     return
  END IF

  ! Clearing of L1B, AMD and L2B datastructures, via "export"

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: unloading L1B ... '
  CALL FLUSH (NULOUT) ! see portability remark above

  call aeolus_l2bp_export_one_L1B_BRC( L1B(1), error_flag )
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_export_one_L1B_BRC")
        return
  END IF

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: unloading AMD ... '
  CALL FLUSH (NULOUT) ! see portability remark above

  call aeolus_l2bp_export_one_AMD_BRC( AMD, error_flag )
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_export_one_AMD_BRC")
        return
  END IF

  write (NULOUT,*) 'aeolus_l2bp_primary_ec: unloading L2B ... '
  CALL FLUSH (NULOUT) ! see portability remark above

  call aeolus_l2bp_export_L2B_data(L2B)
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_export_L2B_data")
        return
  END IF

  deallocate(L1B)
  deallocate(AMD_pointer_array)
  deallocate(meas_group_Mie)
  deallocate(meas_group_Rayleigh)

  return
  !  #]
end subroutine aeolus_l2bp_primary_ec
