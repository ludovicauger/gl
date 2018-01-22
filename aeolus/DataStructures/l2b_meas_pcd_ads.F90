module L2B_Meas_PCD_ADS
  !  #[ Documentation
  !
  !     a module to handle the L2B Product Confidence Data Annotation dataset
  !     as defined in AE-IF_ECMWF-L2BP-001 (L2B IODD), version ... 
  !     sec. ..., 
  !
  !===========================================================================
  ! NOTE:
  ! this L2B BRC PCD ADS set of datastructures reports all PCD results
  ! that are generated on the grid defined by the original L1B measurements.
  !===========================================================================
  !
  !  Written by J. de Kloe, KNMI 
  !  created:     29-11-2005
  !
  !  History
  !  05-Jan-2006 P. Poli        Implemented writing of PCD_ADS Uses L2B QC
  !                             parameter table from JdK v0.2 dd 03/01/2006
  !  10-Jan-2006 P. Poli        Added reading routines (NOT tested yet)
  !  30-Jan-2006 P. Poli        Added N_Meas, N_Obs_*_Actual
  !  23-Mar-2006 J. de Kloe     introduced *_to_write parameters, 
  !                             removed fillwithzero options, and
  !                             rearranged looping in read/write routines
  !  29-Mar-2006 J. de Kloe     added all AsciiWrite* routines
  !  26-Apr-2006 D. Tan         Remove Gross_Error_Probab. (IODD Draft 1.0D)
  !  29-Jun-2006 G.J. Marseille L1B_Rayleigh_Currupt => L1B_Rayleigh_Corrupt
  !  08-Mar-2007 J. de Kloe     reintroduced asciiwrite code from march-2006
  !                             and several clean-ups
  !  15-Mar-2007 J. de Kloe     added AsciiWrite routines
  !  15-Mar-2007 J. de Kloe     major cleanup, removing all todo's
  !  15-Mar-2007 J. de Kloe     removed use of SummaryVars
  !  20-Mar-2007 J. de Kloe     filling M_Meas now during initialisation
  !                             (as was already done in all other datasets)
  !  24-Jul-2007 J. de Kloe     added L1B_Invalid_Num_Mie_Peaks parameter
  !  16-Jan-2008 J. de Kloe     phase out integer kind i_ 
  !  29-May-2008 J. de Kloe     changed all print routines to point to the
  !                             asciiwrite routines
  !  29-May-2008 J. de Kloe     defined a first flag in the 
  !                             Obs_Mie_Bin_QC_Type data structure to store 
  !                             whether warmup pulses where used or not,
  !                             updated the AsciiWrite_Obs_Mie_Bin_QC
  !                             accordingly, and added little routines
  !                             SetFlags_Obs_Mie_Bin_QC to fill and
  !                             GetFlag_Obs_Mie_Bin_QC to retrieve this flag
  !  30-May-2008 J. de Kloe     defined a similar flag and routine/function
  !                             for the Rayleigh channel.
  !  19-Aug-2008 J. de Kloe     adapted to allow N_Obs_Rayleigh_to_write=0
  !                             or N_Obs_Mie_to_write during the 
  !                             writing stage
  !  07-Oct-2008 J. de Kloe     force input parameters of the btest(), 
  !                             bset() and bclr() functions
  !                             to have identical integer type, to prevent 
  !                             14 ANSI warnings on SUNOS
  !  10-Dec-2009 D. Tan         Allow N_Obs_Rayleigh_to_write=0 in 
  !                             routine write_rayl_classification_qc
  !  08-Jan-2010 J. de Kloe reorganised to have different 
  !                         bin_classiffication structures for mie
  !                         and rayleigh QC.
  !  25-Mar-2010 J. de Kloe implemented setting SNR_Threshold_failed bit
  !  01-Dec-2010 J. de Kloe added explicit initialisations of the 
  !                         error_flag in the AsciiWrite routines
  !  25-Jan-2011 J. de Kloe change the looping limits in 
  !                         AsciiWrite_Mie_Processing_QC and
  !                         AsciiWrite_Rayl_Processing_QC to print the
  !                         actual number of profiles in stead of the 
  !                         complete datastructure
  !  25-May-2011 J. de Kloe added Start_of_Obs_DateTime
  !                         to the L2B_PCD_ADS_type
  !  01-Sep-2011 J. de Kloe more consistent use of N_range_gates constant
  !  13-Sep-2011 J. de Kloe move L1B_Obs_Screening to its own type and 
  !                         store these on meas. level now to allow the
  !                         new grouping idea.
  !                         Also change counters for meas. and obs. from
  !                         IntAuc to IntAus to allow for the larger number
  !                         of measurements within the new groups
  !  21-Sep-2011 J. de Kloe add L1B_BRC_number and L1B_Meas_number
  !  22-Sep-2011 J. de Kloe remove last few warmup related lines of code
  !  23-Nov-2011 J. de Kloe move pcd data on AMD and wind results
  !                         to their own datasets (l2b_mie_wind_pcd_ads,
  !                         l2b_rayleigh_wind_pcd_ads and l2b_amd_pcd_ads),
  !                         and rename from l2b_pcd_ads to l2b_brc_pcd_ads.
  !  08-Dec-2011 J. de Kloe added L1B_Mie/Rayl_Bin_US_Invalid constants
  !  15-Feb-2012 J. de Kloe adapt to changes in l2bc_datastructure,
  !  16-Feb-2012 J. de kloe simplify Get_ByteSize* functions
  !  23-Feb-2012 J. de Kloe adapt to changes in l2bc_datastructure
  !  07-Mar-2012 J. de Kloe move L2B_AMD_Collocations_Type from l2b_amd_pcd
  !                         into this module, and some clean-ups
  !  08-Mar-2012 J. de Kloe rename from l2b_brc_pcd_ads to l2b_meas_pcd_ads
  !                         and restructured to measurement granularity
  !  21-Mar-2012 J. de Kloe add REALACC/ENDREALACC pair in AsciiWrite
  !  23-Mar-2012 J. de Kloe reduce REALACC accuracy for distance to 2
  !  20-Jun-2012 J. de Kloe fix a small typo in Matchup_Failed_timeanddistance
  !  03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !  02-Jun-2016 J. de Kloe add optical properties section
  !  15-Jun-2016 J. de Kloe reduce precision of backscatter_ratio test print
  !                         to allow the tests to pass on all compilers
  !  17-Aug-2017 J. de Kloe make sure Opt.Prop. results can be stored
  !                         on range bin level for each measurement
  !  #]
  !  #[ Modules used
  USE l2b_auxpar_datastructure, only: get_scat_ratio_method_text, &
                                      Scat_Ratio_Undefined
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       FAdoxy, c_bytelen_FAdoxy,   SetFAdoFull_or_Missing, &
       missing_indicator_FAdoxy, maxlen_FAdoxy_full, &
       IntAl, missing_indicator_IntAus, &
       IntAus, c_bytelen_IntAus,  maxlen_IntAus,  SetIntAus,  &
       IntAuc, c_bytelen_IntAuc, maxlen_IntAuc, SetIntAuc, &
       maxlen_IntAucFlags, SetIntAucFlags, SetIntAus_or_missing, &
       write_IntAs_to_bin_file,  read_IntAs_from_bin_file,  &
       write_IntAus_to_bin_file, read_IntAus_from_bin_file,  &
       write_IntAuc_to_bin_file, read_IntAuc_from_bin_file, &
       write_FAdoxy_to_bin_file, read_FAdoxy_from_bin_file, &
       write_SpareBytes_to_bin_file, read_SpareBytes_from_bin_file, &
       DateTimeType,Construct_KVT_DateTime, DateTimeMissing, &
       InitDateTime, maxlen_DateTime_KVT, c_bytelen_DateTime, &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file, &
       c_bytelen_Bool, c_bytelen_IntAc, IntAc, missing_indicator_IntAl, &
       missing_indicator_IntAc, c_bytelen_IntAl, maxlen_IntAl, maxlen_IntAc, &
       SetIntAl_or_missing, SetIntAc_or_missing, &
       Write_IntAl_to_bin_file, Write_IntAc_to_bin_file, &
       Write_Boolean_to_bin_file, Read_Boolean_from_bin_file, &
       Read_IntAl_from_bin_file, Read_IntAc_from_bin_file
       
  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_programming, error_allocate,&
                          error_writing_file
  USE LunManager, only: fileunit_stdout, get_filename
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ parameter and type definitions
  implicit none

  !---------------------------------------------------------------------
  !  #[ datastructures for storing the AMD Collocation result
  !---------------------------------------------------------------------
  TYPE L2B_AMD_Collocation_Type
     !  #[ see table ... in section ... of the iodd
     ! AMD profile that matches best with the current measurement
     ! both in distance and time
     integer(IntAus) :: matching_AMD_profile ! AMD profile number
     integer(IntAuc) :: matchup_QC           ! remembers reason for failure
     real(FAdoxy)    :: distance             ! [km]
     real(FAdoxy)    :: time_difference      ! [s]
     ! 1 spare byte
  END TYPE L2B_AMD_Collocation_Type

  ! possible values to be used inside the above enum type
  ! see table ... in section ... of the iodd

  integer, parameter :: Matchup_OK        = 0
  integer, parameter :: Matchup_Failed_dummyprofnr      = 1
  integer, parameter :: Matchup_Failed_timewindow       = 10
  integer, parameter :: Matchup_Failed_distance         = 11
  integer, parameter :: Matchup_Failed_timeanddistance  = 12
  integer, parameter :: Matchup_Failed_invalid_method   = 254
  integer, parameter :: Matchup_Undefined               = 255
  ! this is our missing value

  !  #]

  !  #]
  !---------------------------------------------------------------------
  !  #[ datastructures for L1B_Input_Screening
  !---------------------------------------------------------------------

  TYPE L1B_Obs_Screening_Type
     !  #[ new
     ! Obs screening stores a result for each L1B BRC
     integer(IntAuc) :: Obs_Screening
     ! these next 5 flags are to be defined later
     integer(IntAuc) :: Obs_Screening_Flags1
     integer(IntAuc) :: Obs_Screening_Flags2
     integer(IntAuc) :: Obs_Screening_Flags3
     integer(IntAuc) :: Obs_Screening_Flags4
     integer(IntAuc) :: Obs_Screening_Flags5
  END type L1B_Obs_Screening_Type
     !  #]

  TYPE L1B_Mie_Meas_Bin_Scr_Type
     !  #[ see table 21 in section 4.3.2 of the iodd
     integer(IntAuc) :: Bin_QC ! enum field, see possible values below
     integer(IntAuc) :: Bin_QC_Flags
  END TYPE L1B_Mie_Meas_Bin_Scr_Type

  ! possible values to be used inside the above enum type
  ! see table 22 in section 4.3.2 of the iodd
  integer(IntAuc), parameter :: L1B_Mie_Bin_OK               = 0
  integer(IntAuc), parameter :: L1B_Mie_Bin_Invalid          = 1
  integer(IntAuc), parameter :: L1B_Mie_Scattering_Ratio     = 2
  integer(IntAuc), parameter :: L1B_Mie_SNR                  = 3
  integer(IntAuc), parameter :: L1B_Mie_Bin_US_Invalid       = 4
  integer(IntAuc), parameter :: L1B_Mie_Bin_Contains_Surface = 50
  integer(IntAuc), parameter :: L1B_Mie_Contains_Surface_DEM = 51
  integer(IntAuc), parameter :: L1B_Mie_Bin_Below_Surface    = 52
  integer(IntAuc), parameter :: L1B_Mie_Below_Surface_DEM    = 53
  ! this is our missing value, its not defined in the iodd
  integer(IntAuc), parameter :: L1B_Mie_Bin_undefined        = 255
  !  #]

  TYPE L1B_Mie_Meas_Screening_Type
      !  #[ see table 19 in section 4.3.2 of the iodd
     integer(IntAuc) :: Meas_QC ! enum field, see possible values below
     integer(IntAuc) :: Meas_QC_Flags ! to be defined later
     TYPE(L1B_Mie_Meas_Bin_Scr_Type), &
          dimension(N_range_gates) :: Bin_Screening
     ! 1 spare byte
  END TYPE L1B_Mie_Meas_Screening_Type

  ! possible values to be used inside the above enum type
  ! see table 20 in section 4.3.2 of the iodd
  integer(IntAuc), parameter :: L1B_Mie_Meas_OK                  = 0
  integer(IntAuc), parameter :: L1B_Mie_Meas_Invalid_Ref_Pulses  = 1
  integer(IntAuc), parameter :: L1B_Mie_Avg_Laser_Freq_Offset    = 2
  integer(IntAuc), parameter :: L1B_Mie_Avg_UV_Energy            = 3
  integer(IntAuc), parameter :: L1B_Mie_Laser_Freq_Offset_Stdev  = 4
  integer(IntAuc), parameter :: L1B_Mie_UV_Energy_Stdev          = 5
  integer(IntAuc), parameter :: L1B_Mie_Vel_of_Att_Uncert_Error  = 6
  integer(IntAuc), parameter :: L1B_Mie_Mean_Emitted_Freq        = 7
  integer(IntAuc), parameter :: L1B_Mie_Emitted_Freq_Stdev       = 8
  integer(IntAuc), parameter :: L1B_Meas_Reference_Pulse_FWHM    = 9
  ! this is our missing value, its not defined in the iodd
  integer(IntAuc), parameter :: L1B_Mie_Meas_Undefined           = 255
  !  #]

  TYPE L1B_Rayl_Meas_Bin_Scr_Type
     !  #[ see table 25 in section 4.3.2 of the iodd
     integer(IntAuc) :: Bin_QC  ! enum field, see possible values below
     integer(IntAuc) :: Bin_QC_Flags
  END TYPE L1B_Rayl_Meas_Bin_Scr_Type

  ! possible values to be used inside the above type
  ! see table 26 in section 4.3.2 of the iodd
  integer(IntAuc), parameter :: L1B_Rayl_Bin_OK               = 0
  integer(IntAuc), parameter :: L1B_Rayl_Bin_Invalid          = 1
  integer(IntAuc), parameter :: L1B_Rayl_SNR_A                = 2
  integer(IntAuc), parameter :: L1B_Rayl_SNR_B                = 3
  integer(IntAuc), parameter :: L1B_Rayl_Bin_US_Invalid       = 4
  integer(IntAuc), parameter :: L1B_Rayl_Bin_Contains_Surface = 50
  integer(IntAuc), parameter :: L1B_Rayl_Contains_Surface_DEM = 51
  integer(IntAuc), parameter :: L1B_Rayl_Bin_Below_Surface    = 52
  integer(IntAuc), parameter :: L1B_Rayl_Below_Surface_DEM    = 53
  ! this is our missing value, its not defined in the iodd
  integer(IntAuc), parameter :: L1B_Rayl_Bin_undefined        = 255
  !  #]

  TYPE L1B_Rayl_Meas_Screening_Type
     !  #[ see table 23 in section 4.3.2 of the iodd
     integer(IntAuc) :: Meas_QC ! enum field, see possible values below
     integer(IntAuc) :: Meas_QC_Flags ! to be defined later
     TYPE(L1B_Rayl_Meas_Bin_Scr_Type), &
          dimension(N_range_gates) :: Bin_Screening
     ! 1 spare byte
  END TYPE L1B_Rayl_Meas_Screening_Type

  ! possible values to be used inside the above enum type
  ! see table 24 in section 4.3.2 of the iodd
  integer(IntAuc), parameter :: L1B_Rayl_Meas_OK               = 0
  integer(IntAuc), parameter :: L1B_Rayl_Meas_Invalid_Ref_Pls  = 1
  integer(IntAuc), parameter :: L1B_Rayl_Avg_Laser_Freq_Offset = 2
  integer(IntAuc), parameter :: L1B_Rayl_Avg_UV_Energy         = 3
  integer(IntAuc), parameter :: L1B_Rayl_Laser_Freq_Offs_Stdev = 4
  integer(IntAuc), parameter :: L1B_Rayl_UV_Energy_Stdev       = 5
  integer(IntAuc), parameter :: L1B_Rayl_Vel_of_Att_Uncert_Err = 6
  integer(IntAuc), parameter :: L1B_Rayl_Mean_Emitted_Freq     = 7
  integer(IntAuc), parameter :: L1B_Rayl_Emitted_Freq_Stdev    = 8
  ! this is our missing value, its not defined in the iodd
  integer(IntAuc), parameter :: L1B_Rayl_Meas_Undefined        = 255
  !  #]

! disabled for now, since we have no way to screen or verify this input
!  TYPE L1B_MRC_Screening_Type
     !  #[ see table 27 in section 4.3.2 of the iodd
!     integer(IntAuc) :: Calibration_Valid ! overall validity
!     ! others?
!     ! 5 spare bytes
!  END TYPE L1B_MRC_Screening_Type
!
!  ! possible values to be used inside the above type
!  ! see table [to be writtten] in section 4.3.2 of the iodd
!  integer(IntAuc), parameter :: L1B_MRC_Cal_OK        = 0
!  integer(IntAuc), parameter :: L1B_MRC_Cal_NotOK     = 1
!  ! this is our missing value, its not defined in the iodd
!  integer(IntAuc), parameter :: L1B_MRC_Cal_Undefined = 255
  !  #]

! disabled for now, since we have no way to screen or verify this input
!  TYPE L1B_RRC_Screening_Type
     !  #[ see table 28 in section 4.3.2 of the iodd
!     integer(IntAuc) :: Calibration_Valid ! overall validity
!     ! others?
!     ! 5 spare bytes
!  END TYPE L1B_RRC_Screening_Type
!
!  ! possible values to be used inside the above type
!  ! see table [to be writtten] in section 4.3.2 of the iodd
!  integer(IntAuc), parameter :: L1B_RRC_Cal_OK        = 0
!  integer(IntAuc), parameter :: L1B_RRC_Cal_NotOK     = 1
!  ! this is our missing value, its not defined in the iodd
!  integer(IntAuc), parameter :: L1B_RRC_Cal_Undefined = 255
  !  #]

! disabled for now, since we have no way to screen or verify this input
!  TYPE L1B_ZWC_Screening_Type
     !  #[ see table 29 in section 4.3.2 of the iodd
!     integer(IntAuc) :: Calibration_Valid ! overall validity
!     ! others?
!     ! 5 spare bytes
!  END TYPE L1B_ZWC_Screening_Type
!
!  ! possible values to be used inside the above type
!  ! see table [to be writtten] in section 4.3.2 of the iodd
!  integer(IntAuc), parameter :: L1B_ZWC_Cal_OK        = 0
!  integer(IntAuc), parameter :: L1B_ZWC_Cal_NotOK     = 1
!  ! this is our missing value, its not defined in the iodd
!  integer(IntAuc), parameter :: L1B_ZWC_Cal_Undefined = 255
  !  #]

! disabled for now, since we have no way to screen or verify this input
!  TYPE L1B_RBC_Screening_Type
     !  #[ see table 30 in section 4.3.2 of the iodd
!     integer(IntAuc) :: Calibration_Valid ! overall validity
!     ! others?
!     ! 5 spare bytes
!  END TYPE L1B_RBC_Screening_Type
!
!  ! possible values to be used inside the above type
!  ! see table [to be writtten] in section 4.3.2 of the iodd
!  integer(IntAuc), parameter :: L1B_RBC_Cal_OK        = 0
!  integer(IntAuc), parameter :: L1B_RBC_Cal_NotOK     = 1
!  ! this is our missing value, its not defined in the iodd
!  integer(IntAuc), parameter :: L1B_RBC_Cal_Undefined = 255
  !  #]

  TYPE L1B_Input_Screening_Type
     !  #[ see table 17 in section 4.3.2 of the iodd

     ! Obs. screening stores L1B BRC Obs level screening results
     ! on measurement level. This is needed because a L2B group
     ! no longer corresponds by definition to a L1B BRC
     TYPE(L1B_Obs_Screening_Type)       :: L1B_Obs_scr

     ! results for Mie and Rayleigheach L1B Measurements
     TYPE(L1B_Mie_Meas_Screening_Type)  :: Mie_Meas
     TYPE(L1B_Rayl_Meas_Screening_Type) :: Rayl_Meas
     
! disabled for now, since we have no way to screen or verify this input
! and even if we could these have a diffferent granularity, so have
! a dataset of their own (they are not reported on BRC/Meas level!)
!     TYPE(L1B_MRC_Screening_Type) :: MRC_Screening
!     TYPE(L1B_RRC_Screening_Type) :: RRC_Screening
!     TYPE(L1B_ZWC_Screening_Type) :: ZWC_Screening
!     TYPE(L1B_RBC_Screening_Type) :: RBC_Screening

     ! 20 spare bytes
  END TYPE L1B_Input_Screening_Type

  ! possible values to be used inside the above enum type
  ! file reading related
  ! see table 18 in section 4.3.2 of the iodd
  integer(IntAuc), parameter :: L1B_File_OK       = 0
  integer(IntAuc), parameter :: L1B_HDR_Corrupted = 1
  integer(IntAuc), parameter :: L1B_BRC_Corrupted = 2
  ! etc 
  ! laser related
  integer(IntAuc), parameter :: L1B_Laser_Freq_Unlocked   = 10
  integer(IntAuc), parameter :: L1B_Ref_Pulses_Unlocked   = 11
  integer(IntAuc), parameter :: L1B_Laser_Freq_Offset     = 12
  integer(IntAuc), parameter :: L1B_Laser_UV_Energy       = 13
  integer(IntAuc), parameter :: L1B_Laser_Freq_Offs_Stdev = 14
  integer(IntAuc), parameter :: L1B_Laser_UV_Energy_Stdev = 15
  integer(IntAuc), parameter :: L1B_Mie_Mean_Emit_Freq    = 16
  integer(IntAuc), parameter :: L1B_Mie_Emit_Freq_Stdev   = 17
  integer(IntAuc), parameter :: L1B_Rayl_Mean_Emit_Freq   = 18
  integer(IntAuc), parameter :: L1B_Rayl_Emit_Freq_Stdev  = 19
  ! etc
  ! satellite related
  integer(IntAuc), parameter :: L1B_Sat_Not_on_Target     = 20
  ! etc
  ! measurement related
  integer(IntAuc), parameter :: L1B_Mie_Corrupt             = 30 
  integer(IntAuc), parameter :: L1B_Rayleigh_Corrupt        = 31
  integer(IntAuc), parameter :: L1B_Mie_Ref_Pulses_Corrupt  = 32
  integer(IntAuc), parameter :: L1B_Rayl_Ref_Pulses_Corrupt = 33
  ! etc
  ! combinations
  integer(IntAuc), parameter :: L1B_Mie_Invalid_Meas        = 40
  integer(IntAuc), parameter :: L1B_Mie_Invalid_Ref_Pulses  = 41
  integer(IntAuc), parameter :: L1B_Rayl_Invalid_Meas       = 42
  integer(IntAuc), parameter :: L1B_Rayl_Invalid_Ref_Pulses = 43
  integer(IntAuc), parameter :: L1B_Invalid_Num_Mie_Peaks   = 44
  ! this is our missing value, its not defined in the iodd
  integer(IntAuc), parameter :: L1B_Obs_Scr_undefined       = 255
  ! etc
     !  #]
  !  #]
  !---------------------------------------------------------------------
  !  #[ datastructures for Mie_Classification_QC
  !---------------------------------------------------------------------
  TYPE L2B_Mie_Meas_Bin_Classific_Type
     !  #[ see table 38 in section 4.3.2 of the iodd
     integer(IntAuc) :: flag1
     integer(IntAuc) :: flag2
     real(FAdoxy)    :: L2B_Reliability
     real(FAdoxy)    :: backscatter_ratio
     integer(IntAuc) :: Applied_ScatRatio_Method
     ! 1 spare byte
  END TYPE L2B_Mie_Meas_Bin_Classific_Type
     !  #]
  TYPE Mie_Classification_QC_Type
     !  #[ see table 35 in section 4.3.2 of the iodd
     TYPE(L2B_Mie_Meas_Bin_Classific_Type), &
          dimension(N_range_gates) :: L2B_Mie_Meas_Bin_Classific
     ! 3 spare bytes
  END TYPE Mie_Classification_QC_Type
     !  #]
  !  #]
  !---------------------------------------------------------------------
  !  #[ datastructures for Rayl_Classification_QC
  !---------------------------------------------------------------------
  TYPE L2B_Rayl_Meas_Bin_Classif_Type
     !  #[ see table 42 in section 4.3.2 of the iodd
     integer(IntAuc) :: flag1
     integer(IntAuc) :: flag2
     real(FAdoxy)    :: L2B_Reliability
     real(FAdoxy)    :: backscatter_ratio
     integer(IntAuc) :: Applied_ScatRatio_Method
     ! 1 spare byte
  END TYPE L2B_Rayl_Meas_Bin_Classif_Type
     !  #]
  TYPE Rayl_Classification_QC_Type
     !  #[ see table 39 in section 4.3.2 of the iodd
     TYPE(L2B_Rayl_Meas_Bin_Classif_Type), &
          dimension(N_range_gates) :: L2B_Rayl_Meas_Bin_Classific
     ! 2 spare bytes
  END TYPE Rayl_Classification_QC_Type
     !  #]
  !  #]
  !---------------------------------------------------------------------
  !  #[ datastructure for Optical Properties Results
  
  ! Information taken from Rayleigh Channel as derived by the
  ! Iterative Optical Properties algorithm by G.J. Marseille
  TYPE Opt_Prop_Bin_Result_Type
     !  #[ new struct to store Opt.Prop. results
     real(FAdoxy) :: extinction_iterative       ! [1/m]
     real(FAdoxy) :: scattering_ratio_iterative ! [no unit]
     logical      :: Xtalk_detected
     integer(IntAl) :: layer_top    ! [m] from Geoid!
     integer(IntAl) :: layer_bottom ! [m] from Geoid!
     !integer :: layer_cost   ! Flag(r,3) = Flag_Cost
     !integer ::  layer_nbins  ! Flag(r,1) = nbins
     integer(IntAc) ::  layer_method ! Flag(r,2) = Flag_Method
     ! possible Flag values: -1=missing
     !  Flag(r,1) 1 upto 24
     !  Flag(r,2) Flag_Method = -1, 1 of 2
     !  Flag(r,3) Flag_Cost = 1 upto 99
     
     ! Note: these Opt.Prop. results are on Rayleigh group level
     !      FP_On_Upper_Bin_mean, FP_On_Upper_Bin_stdv
     ! so they are to be stored in the L2B_Grouping_ADS_type

     ! and 1spare byte
  END type Opt_Prop_Bin_Result_Type
  !  #]
  
  TYPE Opt_Prop_Result_Type
     !  #[ range bin array for Opt.Prop. results
     TYPE(Opt_Prop_Bin_Result_Type), &
          dimension(N_range_gates) :: Opt_Prop_Bin_Result
     ! 5 spare bytes
  END type Opt_Prop_Result_Type
  !  #]

  !  #]
  !---------------------------------------------------------------------

  TYPE L2B_MEAS_PCD_ADS_type 
     !  #[ see table 16 in section 4.3.2 of the iodd
     type(DateTimeType) :: Start_of_Obs_DateTime    ! UTC
     integer(IntAus) :: L1B_BRC_number  ! points to L1B BRC
     integer(IntAus) :: L1B_Meas_number ! points to L1B Meas within that BRC
     TYPE(L2B_AMD_Collocation_Type)    :: L2B_AMD_Collocation
     TYPE(L1B_Input_Screening_Type)    :: L1B_Input_Screening
     TYPE(Mie_Classification_QC_Type)  :: Mie_Classification_QC
     TYPE(Rayl_Classification_QC_Type) :: Rayl_Classification_QC
     TYPE(Opt_Prop_Result_Type)        :: Opt_Prop_Result
     ! 20 spare bytes
  END TYPE L2B_MEAS_PCD_ADS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  ! subroutines for the L2B_AMD_Collocation sub-datastructure
  !---------------------------------------------------------------------
  !  #[
  subroutine Init_L2B_AMD_Collocation(L2B_AMD_Collocation)
    !  #[
    TYPE(L2B_AMD_Collocation_Type), intent(out) :: L2B_AMD_Collocation

    L2B_AMD_Collocation%matching_AMD_profile = missing_indicator_IntAus
    L2B_AMD_Collocation%matchup_QC           = Matchup_Undefined
    L2B_AMD_Collocation%distance             = missing_indicator_FAdoxy
    L2B_AMD_Collocation%time_difference      = missing_indicator_FAdoxy

  end subroutine Init_L2B_AMD_Collocation
    !  #]
  subroutine Print_L2B_AMD_Collocation(L2B_AMD_Collocation,&
                                       prefix,error_flag)
    !  #[
    TYPE(L2B_AMD_Collocation_Type), &
                      intent(in)  :: L2B_AMD_Collocation ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_L2B_AMD_Colloc(L2B_AMD_Collocation,&
                    fileunit_stdout,prefix,error_flag)

  end subroutine Print_L2B_AMD_Collocation
    !  #]
  subroutine AsciiWrite_L2B_AMD_Colloc(L2B_AMD_Collocation,&
                                       fileunit,prefix,error_flag)
    !  #[
    TYPE(L2B_AMD_Collocation_Type), &
                      intent(in)  :: L2B_AMD_Collocation
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAus)      :: str_IntAus
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=256) :: matchup_QC_text

    error_flag = no_error

    call SetIntAus_or_missing(L2B_AMD_Collocation%matching_AMD_profile,&
         str_IntAus,error_flag)
    IF (error_flag .ne. no_error) return

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%matching_AMD_profile = "//trim(str_IntAus)

    matchup_QC_text = Matchup_QC_to_String(int(L2B_AMD_Collocation%matchup_QC))
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%matchup_QC = "//trim(matchup_QC_text)

    ! reduce accuracy since there is a difference of about 0.2%
    ! between our simple algorithm and the ee-cfi routine for
    ! calculating this distance
    write(fileunit,"(a)",err=999) "REALACC(2)"

    call SetFAdoFull_or_Missing(L2B_AMD_Collocation%distance,&
         str_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%distance = "//trim(str_FAdoxy)
    
    write(fileunit,"(a)",err=999) "ENDREALACC"
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L2B_AMD_Collocation%time_difference,&
         str_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%time_difference = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_AMD_Colloc: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_AMD_Colloc
    !  #]
  function Matchup_QC_to_String(matchup_QC) result(text)
    !  #[
    integer, intent(in) :: matchup_QC ! input
    character(len=256)  :: text ! result

    text(:) = ' '
    select case (matchup_QC)
    case(Matchup_OK)
       text = "Matchup_OK"
    case(Matchup_Failed_dummyprofnr)
       text = "Matchup_Failed_dummyprofnr"
    case(Matchup_Failed_timewindow)
       text = "Matchup_Failed_timewindow"
    case(Matchup_Failed_distance)
       text = "Matchup_Failed_distance"
    case(Matchup_Failed_timeanddistance)
       text = "Matchup_Failed_timeanddistance"
    case(Matchup_Failed_invalid_method)
       text = "Matchup_Failed_invalid_method"
    case(Matchup_Undefined)
       text = "Matchup_Undefined"
    case default
       text = "<UNKNOWN CODE>"
    end select

  end function Matchup_QC_to_String
    !  #]
  subroutine Write_L2B_AMD_Collocation(fileunit,L2B_AMD_Collocation,error_flag)
    !  #[
    !integer, intent(in)  :: fileunit ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_AMD_Collocation_Type), &
             intent(in)  :: L2B_AMD_Collocation ! input
    integer, intent(out) :: error_flag ! output

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_IntAus_to_bin_file(fileunit, &
         L2B_AMD_Collocation%matching_AMD_profile, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_AMD_Collocation%matchup_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         L2B_AMD_Collocation%distance, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         L2B_AMD_Collocation%time_difference, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 1 spare byte
    nr_spare_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,&
         "ABORTING subroutine Write_L2B_AMD_Collocation")
    return

  end subroutine Write_L2B_AMD_Collocation
    !  #]
  subroutine Read_L2B_AMD_Collocation(fileunit,&
                      L2B_AMD_Collocation,error_flag)
    !  #[
    !integer, intent(in)    :: fileunit ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_AMD_Collocation_Type), &
             intent(inout) :: L2B_AMD_Collocation ! input
    integer, intent(out)   :: error_flag  ! input

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call read_IntAus_from_bin_file(fileunit, &
         L2B_AMD_Collocation%matching_AMD_profile, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L2B_AMD_Collocation%matchup_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         L2B_AMD_Collocation%distance, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         L2B_AMD_Collocation%time_difference, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 1 spare byte
    nr_spare_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error, &
         "ABORTING subroutine Read_L2B_AMD_Collocation")
    return

  end subroutine Read_L2B_AMD_Collocation
    !  #]
  function GetByteSize_L2B_AMD_Colloc() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAus + &
                 c_bytelen_IntAuc + &
                 2*c_bytelen_FAdoxy + &
                 1 ! spare_byte


    ! typical sizes
    ! memory size = 4 +2 +2*8    = 22 bytes
    ! file   size = 2 +1 +2*8 +1 = 20 bytes
  end function GetByteSize_L2B_AMD_Colloc
    !  #]

  !  #]
  !---------------------------------------------------------------------
  ! subroutines for the L1B_Input_Screening sub-datastructure    
  !---------------------------------------------------------------------
  !  #[
  subroutine Init_L1B_Obs_Screening(L1B_Obs_scr)
    !  #[
    TYPE(L1B_Obs_Screening_Type), intent(out) :: L1B_Obs_scr ! output

    L1B_Obs_Scr%Obs_Screening        = L1B_Obs_Scr_undefined
    L1B_Obs_Scr%Obs_Screening_Flags1 = 0_IntAuc
    L1B_Obs_Scr%Obs_Screening_Flags2 = 0_IntAuc
    L1B_Obs_Scr%Obs_Screening_Flags3 = 0_IntAuc
    L1B_Obs_Scr%Obs_Screening_Flags4 = 0_IntAuc
    L1B_Obs_Scr%Obs_Screening_Flags5 = 0_IntAuc

  end subroutine Init_L1B_Obs_Screening
    !  #]
  subroutine AsciiWrite_L1B_Obs_screening(L1B_Obs_scr,&
                            fileunit,prefix,error_flag)
    !  #[
    TYPE(L1B_Obs_Screening_Type), intent(in)  :: L1B_Obs_scr   ! input
    integer,                      intent(in)  :: fileunit      ! input
    character(len=*),             intent(in)  :: prefix        ! input
    integer,                      intent(out) :: error_flag    ! output
   
    ! local variables
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags

    error_flag = no_error

    IF (L1B_Obs_Scr%Obs_Screening .eq. L1B_Obs_Scr_undefined) THEN
       str_IntAuc = "[mi]"
    ELSE
       call SetIntAuc(L1B_Obs_Scr%Obs_Screening,str_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Screening = "//trim(str_IntAuc)

    call SetIntAucFlags(L1B_Obs_Scr%Obs_Screening_Flags1,str_IntAucFlags,&
                        error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Screening_Flags1 = "//trim(str_IntAucFlags)

    call SetIntAucFlags(L1B_Obs_Scr%Obs_Screening_Flags2,str_IntAucFlags,&
                        error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Screening_Flags2 = "//trim(str_IntAucFlags)

    call SetIntAucFlags(L1B_Obs_Scr%Obs_Screening_Flags3,str_IntAucFlags,&
                        error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Screening_Flags3 = "//trim(str_IntAucFlags)

    call SetIntAucFlags(L1B_Obs_Scr%Obs_Screening_Flags3,str_IntAucFlags,&
                        error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Screening_Flags3 = "//trim(str_IntAucFlags)

    call SetIntAucFlags(L1B_Obs_Scr%Obs_Screening_Flags4,str_IntAucFlags,&
                        error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Screening_Flags4 = "//trim(str_IntAucFlags)

    call SetIntAucFlags(L1B_Obs_Scr%Obs_Screening_Flags5,str_IntAucFlags,&
                        error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Screening_Flags5 = "//trim(str_IntAucFlags)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_Obs_Screening: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_Obs_screening
    !  #]
  function GetByteSize_L1B_Obs_Screening() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 6*c_bytelen_IntAuc

    ! typical sizes
    ! memory size = 6*2 = 12 bytes
    ! file   size = 6*1 =  6 bytes
  end function GetByteSize_L1B_Obs_Screening
    !  #]
  subroutine Write_L1B_Obs_Screening(L1B_Obs_scr, fileunit, error_flag)
    !  #[
    TYPE(L1B_Obs_Screening_Type), intent(in) :: L1B_Obs_scr
    !integer,                      intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    integer,                      intent(out) :: error_flag    ! output

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags1, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags3, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags4, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags5, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Write_L1B_Obs_Screening")
    return

  end subroutine Write_L1B_Obs_Screening
    !  #]
  subroutine Read_L1B_Obs_Screening(fileunit, L1B_Obs_Scr, error_flag)
    !  #[
    !integer,                      intent(in)  :: fileunit    ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Obs_Screening_Type), intent(out) :: L1B_Obs_scr ! output
    integer,                      intent(out) :: error_flag  ! output

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags1, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags3, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags4, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L1B_Obs_Scr%Obs_Screening_Flags5, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Read_L1B_Inp_Screening")
    return

  end subroutine Read_L1B_Obs_Screening
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L1B_Mie_Meas_Bin_Scr(Bin_Scr)
    !  #[
    TYPE(L1B_Mie_Meas_Bin_Scr_Type), intent(out) :: Bin_Scr

    Bin_Scr%Bin_QC       = L1B_Mie_Bin_undefined
    Bin_Scr%Bin_QC_Flags = 0_IntAuc

  end subroutine Init_L1B_Mie_Meas_Bin_Scr
  !  #]
  subroutine Print_L1B_Mie_Meas_Bin_Scr(Bin_Scr,prefix,error_flag)
    !  #[
    TYPE(L1B_Mie_Meas_Bin_Scr_Type), intent(in)  :: Bin_Scr    ! input
    character(len=*),                intent(in)  :: prefix     ! input
    integer,                         intent(out) :: error_flag ! output

    call AsciiWrite_L1B_Mie_Meas_Bin_Scr(Bin_Scr,fileunit_stdout,&
                                         prefix,error_flag)

  end subroutine Print_L1B_Mie_Meas_Bin_Scr
    !  #]
  subroutine AsciiWrite_L1B_Mie_Meas_Bin_Scr(Bin_Scr,fileunit,&
                                             prefix,error_flag)
    !  #[
    TYPE(L1B_Mie_Meas_Bin_Scr_Type), intent(in)  :: Bin_Scr    ! input
    integer,                         intent(in)  :: fileunit   ! input
    character(len=*),                intent(in)  :: prefix     ! input
    integer,                         intent(out) :: error_flag ! output
    
    ! local variables
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags

    error_flag = no_error

    IF (Bin_Scr%Bin_QC .eq. L1B_Mie_Bin_undefined) THEN
       str_IntAuc = "[mi]"
    ELSE
       call SetIntAuc(Bin_Scr%Bin_QC,str_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    write(fileunit,"(a)",err=999) trim(prefix)//"%Bin_QC = "//trim(str_IntAuc)

    call SetIntAucFlags(Bin_Scr%Bin_QC_Flags,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) trim(prefix)//"%Bin_QC_Flags = "//&
         trim(str_IntAucFlags)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_Mie_Meas_BinScr: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_Mie_Meas_Bin_Scr
    !  #]
  function GetByteSize_L1B_Mie_MeasBin_Scr() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAuc ! 2 items in total

    ! typical sizes
    ! memory size = 2*2 = 4 bytes
    ! file   size = 2*1 = 2 bytes
  end function GetByteSize_L1B_Mie_MeasBin_Scr
    !  #]
  subroutine Write_L1B_Mie_Meas_Bin_Scr(Bin_Scr,fileunit,error_flag)
    !  #[
    !integer,                         intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Mie_Meas_Bin_Scr_Type), intent(in)  :: Bin_Scr
    integer,                         intent(out) :: error_flag 

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit,Bin_Scr%Bin_QC, &
         error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAuc_to_bin_file(fileunit,Bin_Scr%Bin_QC_Flags, &
         error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998  call logmsg(log_error,"ABORTING subroutine Write_L1B_Mie_Meas_Bin_Scr")
    return

  end subroutine Write_L1B_Mie_Meas_Bin_Scr
    !  #]
  subroutine Read_L1B_Mie_Meas_Bin_Scr(fileunit,Bin_Screening,error_flag)
    !  #[
    !integer,                         intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Mie_Meas_Bin_Scr_Type), intent(inout) :: Bin_Screening
    integer,                         intent(out)   :: error_flag

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit,Bin_Screening%Bin_QC,&
         error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit,Bin_Screening%Bin_QC_Flags,&
         error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L1B_Mie_Meas_Bin_Scr")
    return

  end subroutine Read_L1B_Mie_Meas_Bin_Scr
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L1B_Rayl_Meas_Bin_Scr(Bin_Scr)
    !  #[
    TYPE(L1B_Rayl_Meas_Bin_Scr_Type), intent(out) :: Bin_Scr

    Bin_Scr%Bin_QC       = L1B_Rayl_Bin_undefined
    Bin_Scr%Bin_QC_Flags = 0_IntAuc

  end subroutine Init_L1B_Rayl_Meas_Bin_Scr
  !  #]
  subroutine Print_L1B_Rayl_Meas_Bin_Scr(Bin_Scr,prefix,error_flag)
    !  #[
    TYPE(L1B_Rayl_Meas_Bin_Scr_Type), intent(in)  :: Bin_Scr    ! input
    character(len=*),                 intent(in)  :: prefix     ! input
    integer,                          intent(out) :: error_flag ! output

    call AsciiWrite_L1B_RaylMeasBin_Scr(Bin_Scr,fileunit_stdout,&
                                        prefix,error_flag)

  end subroutine Print_L1B_Rayl_Meas_Bin_Scr
    !  #]
  subroutine AsciiWrite_L1B_RaylMeasBin_Scr(Bin_Scr,fileunit,&
                                             prefix,error_flag)
    !  #[
    TYPE(L1B_Rayl_Meas_Bin_Scr_Type), intent(in)  :: Bin_Scr    ! input
    integer,                          intent(in)  :: fileunit   ! input
    character(len=*),                 intent(in)  :: prefix     ! input
    integer,                          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags

    error_flag = no_error

    IF (Bin_Scr%Bin_QC .eq. L1B_Rayl_Bin_undefined) THEN
       str_IntAuc = "[mi]"
    ELSE
       call SetIntAuc(Bin_Scr%Bin_QC,str_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    write(fileunit,"(a)",err=999) trim(prefix)//"%Bin_QC = "//trim(str_IntAuc)

    call SetIntAucFlags(Bin_Scr%Bin_QC_Flags,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) trim(prefix)//"%Bin_QC_Flags = "//&
         trim(str_IntAucFlags)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_RaylMeas_BinScr: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_RaylMeasBin_Scr
    !  #]
  function GetByteSize_L1B_RaylMeasBin_Scr() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAuc ! 2 items in total

    ! typical sizes
    ! memory size = 2*2 = 4 bytes
    ! file   size = 2*1 = 2 bytes
  end function GetByteSize_L1B_RaylMeasBin_Scr
    !  #]
  subroutine Write_L1B_Rayl_Meas_Bin_Scr(Bin_Screening,fileunit,error_flag)
    !  #[
    !integer,                          intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Rayl_Meas_Bin_Scr_Type), intent(in)  :: Bin_Screening
    integer,                          intent(out) :: error_flag 

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit,Bin_Screening%Bin_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAuc_to_bin_file(fileunit,Bin_Screening%Bin_QC_Flags, &
                                  error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L1B_Rayl_Meas_Bin_Scr")
    return

  end subroutine Write_L1B_Rayl_Meas_Bin_Scr
    !  #]
  subroutine Read_L1B_Rayl_Meas_Bin_Scr(fileunit,Bin_Screening,error_flag)
    !  #[
    !integer,                          intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Rayl_Meas_Bin_Scr_Type), intent(inout) :: Bin_Screening
    integer,                          intent(out)   :: error_flag

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit,Bin_Screening%Bin_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit,Bin_Screening%Bin_QC_Flags,&
                                   error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L1B_Rayl_Meas_Bin_Scr")
    return

  end subroutine Read_L1B_Rayl_Meas_Bin_Scr
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Mie_Meas_Screening(Mie_Meas)
    !  #[
    TYPE(L1B_Mie_Meas_Screening_Type), intent(out) :: Mie_Meas ! output

    ! local variable
    integer :: r

    Mie_Meas%Meas_QC         = L1B_Mie_Meas_Undefined
    Mie_Meas%Meas_QC_Flags   = 0_IntAuc

    DO r=1,N_Range_Gates
       call Init_L1B_Mie_Meas_Bin_Scr(Mie_Meas%Bin_Screening(r))
    END DO

  end subroutine Init_Mie_Meas_Screening
    !  #]
  subroutine Print_Mie_Meas_Screening(Mie_Meas,prefix,&
                                      PrintAll,error_flag)
    !  #[
    TYPE(L1B_Mie_Meas_Screening_Type), intent(in)  :: Mie_Meas   ! input
    character(len=*),                  intent(in)  :: prefix     ! input
    logical,                           intent(in)  :: PrintAll   ! input
    integer,                           intent(out) :: error_flag ! output

    call AsciiWrite_Mie_Meas_Screening(Mie_Meas,fileunit_stdout,prefix,&
                                       PrintAll,error_flag)

  end subroutine Print_Mie_Meas_Screening
    !  #]
  subroutine AsciiWrite_Mie_Meas_Screening(Mie_Meas,fileunit,prefix,&
                                           PrintAll,error_flag)
    !  #[
    TYPE(L1B_Mie_Meas_Screening_Type), intent(in)  :: Mie_Meas   ! input
    integer,                           intent(in)  :: fileunit   ! input
    character(len=*),                  intent(in)  :: prefix     ! input
    logical,                           intent(in)  :: PrintAll   ! input
    integer,                           intent(out) :: error_flag ! output

    ! local variables
    integer                           :: r,step
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=2)                  :: str_cntr

    error_flag = no_error

    IF (Mie_Meas%Meas_QC .eq. L1B_Mie_Meas_Undefined) THEN
       str_IntAuc = "[mi]"
    ELSE
       call SetIntAuc(Mie_Meas%Meas_QC,str_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    write(fileunit,"(a)",err=999) trim(prefix)//"%Meas_QC        = "//&
         trim(str_IntAuc)

    call SetIntAucFlags(Mie_Meas%Meas_QC_Flags,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) trim(prefix)//"%Meas_QC_Flags  = "//&
         trim(str_IntAucFlags)

    IF (PrintAll) THEN
       step=1
    ELSE
       step = N_Range_Gates-1
    END IF
    DO r=1,N_Range_Gates,step
       write(str_cntr,"(i2.2)",err=998) r
       call AsciiWrite_L1B_Mie_Meas_Bin_Scr(Mie_Meas%Bin_Screening(r),&
            fileunit,&
            trim(prefix)//"%Bin_Screening("//trim(str_cntr)//")",&
            error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Mie_Meas_Screening: could not convert counter r "//&
         " to a string ..")
    error_flag = error_writing_file
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Meas_Screening: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Meas_Screening
    !  #]
  function GetByteSize_Mie_Meas_Screening() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAuc + &
                 N_range_gates * GetByteSize_L1B_Mie_MeasBin_Scr() + &
                 1 ! spare_byte

    ! typical sizes
    ! memory size = 2*2 +24*4    = 100 bytes
    ! file   size = 2*1 +24*2 +1 =  51 bytes
  end function GetByteSize_Mie_Meas_Screening
    !  #]
  subroutine Write_L1B_Mie_Meas_Screening(Mie_Meas,fileunit,error_flag)
    !  #[
    !integer,                           intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Mie_Meas_Screening_Type), intent(in)  :: Mie_Meas
    integer,                           intent(out) :: error_flag 

    ! local variable
    integer :: r, nr_spare_bytes

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit,Mie_Meas%Meas_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit,Mie_Meas%Meas_QC_Flags, &
                                  error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    DO r=1,N_Range_Gates
       call Write_L1B_Mie_Meas_Bin_Scr(Mie_Meas%Bin_Screening(r), &
            fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    ! 1 spare byte
    nr_spare_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L1B_Mie_Meas_Screening")
    return

  end subroutine Write_L1B_Mie_Meas_Screening
    !  #]
  subroutine Read_L1B_Mie_Meas_Screening(fileunit,Mie_Meas,error_flag)
    !  #[
    !integer,                           intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Mie_Meas_Screening_Type), intent(inout) :: Mie_Meas
    integer,                           intent(out)   :: error_flag

    ! local variable
    integer :: r, nr_spare_bytes

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit,Mie_Meas%Meas_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit,Mie_Meas%Meas_QC_Flags,error_flag)
    IF (error_flag .ne. no_error) goto 998

    DO r=1,N_Range_Gates
      call Read_L1B_Mie_Meas_Bin_Scr(fileunit,Mie_Meas%Bin_Screening(r), &
                                     error_flag)
      IF (error_flag .ne. no_error) goto 998
    ENDDO

    ! 1 spare byte
    nr_spare_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L1B_Mie_Meas_Screening")
    return

  end subroutine Read_L1B_Mie_Meas_Screening
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Rayl_Meas_Screening(Rayl_Meas)
    !  #[
    TYPE(L1B_Rayl_Meas_Screening_Type), intent(out) :: Rayl_Meas ! output

    ! local variable
    integer :: r

    Rayl_Meas%Meas_QC         = L1B_Rayl_Meas_Undefined
    Rayl_Meas%Meas_QC_Flags   = 0_IntAuc

    DO r=1,N_Range_Gates
       call Init_L1B_Rayl_Meas_Bin_Scr(Rayl_Meas%Bin_Screening(r))
    END DO

  end subroutine Init_Rayl_Meas_Screening
    !  #]
  subroutine Print_Rayl_Meas_Screening(Rayl_Meas,prefix,&
                                       PrintAll,error_flag)
    !  #[
    TYPE(L1B_Rayl_Meas_Screening_Type), intent(in)  :: Rayl_Meas  ! input
    character(len=*),                   intent(in)  :: prefix     ! input
    logical,                            intent(in)  :: PrintAll   ! input
    integer,                            intent(out) :: error_flag ! output

    call AsciiWrite_Rayl_Meas_Screening(Rayl_Meas,fileunit_stdout,prefix,&
                                        PrintAll,error_flag)

  end subroutine Print_Rayl_Meas_Screening
    !  #]
  subroutine AsciiWrite_Rayl_Meas_Screening(Rayl_Meas,fileunit,prefix,&
                                            PrintAll,error_flag)
    !  #[
    TYPE(L1B_Rayl_Meas_Screening_Type), intent(in)  :: Rayl_Meas  ! input
    integer,                            intent(in)  :: fileunit   ! input
    character(len=*),                   intent(in)  :: prefix     ! input
    logical,                            intent(in)  :: PrintAll   ! input
    integer,                            intent(out) :: error_flag ! output

    ! local variables
    integer                           :: r,step
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=2)                  :: str_cntr

    error_flag = no_error

    IF (Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_Undefined) THEN
       str_IntAuc = "[mi]"
    ELSE
       call SetIntAuc(Rayl_Meas%Meas_QC,str_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    write(fileunit,"(a)",err=999) trim(prefix)//"%Meas_QC = "//trim(str_IntAuc)

    call SetIntAucFlags(Rayl_Meas%Meas_QC_Flags,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) trim(prefix)//"%Meas_QC_Flags = "//&
         trim(str_IntAucFlags)

    IF (PrintAll) THEN
       step=1
    ELSE
       step = N_Range_Gates-1
    END IF
    DO r=1,N_Range_Gates,step
       write(str_cntr,"(i2.2)",err=998) r
       call AsciiWrite_L1B_RaylMeasBin_Scr(Rayl_Meas%Bin_Screening(r),&
            fileunit,&
            trim(prefix)//"%Bin_Screening("//trim(str_cntr)//")",error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Rayl_Meas_Screening: could not convert the "//&
         "counter r to a string ..")
    error_flag = error_writing_file
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_Rayl_Meas_Screening: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rayl_Meas_Screening
    !  #]
  function GetByteSize_Rayl_Meas_Screening() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAuc + &
                 N_range_gates * GetByteSize_L1B_RaylMeasBin_Scr() + &
                 1 ! spare_byte

    ! typical sizes
    ! memory size = 2*2 +24*4    = 100 bytes
    ! file   size = 2*1 +24*2 +1 =  51 bytes
  end function GetByteSize_Rayl_Meas_Screening
    !  #]
  subroutine Write_L1B_Rayl_Meas_Screening(Rayl_Meas,fileunit,error_flag)
    !  #[
    !integer,                            intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Rayl_Meas_Screening_Type), intent(in)  :: Rayl_Meas
    integer,                            intent(out) :: error_flag 

    ! local variable
    integer :: r, nr_spare_bytes

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit,Rayl_Meas%Meas_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAuc_to_bin_file(fileunit,Rayl_Meas%Meas_QC_Flags, &
                                  error_flag)
    IF (error_flag .ne. no_error) goto 998

    DO r=1,N_Range_Gates
       call Write_L1B_Rayl_Meas_Bin_Scr(Rayl_Meas%Bin_Screening(r), &
            fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ENDDO

    ! 1 spare byte
    nr_spare_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L1B_Rayl_Meas_Screening")
    return

  end subroutine Write_L1B_Rayl_Meas_Screening
    !  #]
  subroutine Read_L1B_Rayl_Meas_Screening(fileunit,Rayl_Meas,error_flag)
    !  #[
    !integer,                            intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Rayl_Meas_Screening_Type), intent(inout) :: Rayl_Meas
    integer,                            intent(out)   :: error_flag

    ! local variable
    integer :: r, nr_spare_bytes

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit,Rayl_Meas%Meas_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit,Rayl_Meas%Meas_QC_Flags,error_flag)
    IF (error_flag .ne. no_error) goto 998

    DO r=1,N_Range_Gates
       call Read_L1B_Rayl_Meas_Bin_Scr(fileunit,Rayl_Meas%Bin_Screening(r), &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    ! 1 spare byte
    nr_spare_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L1B_Rayl_Meas_Screening")
    return

  end subroutine Read_L1B_Rayl_Meas_Screening
    !  #]
  !---------------------------------------------------------------------
!  subroutine Init_L1B_MRC_Screening(MRC_Screening)
    !  #[
!    TYPE(L1B_MRC_Screening_Type), intent(out) :: MRC_Screening
!
!    MRC_Screening%Calibration_Valid = L1B_MRC_Cal_Undefined
!
!  end subroutine Init_L1B_MRC_Screening
  !  #]
!  subroutine Print_L1B_MRC_Screening(MRC_Screening,prefix,error_flag)
    !  #[
!    TYPE(L1B_MRC_Screening_Type), intent(in)  :: MRC_Screening ! input
!    character(len=*),             intent(in)  :: prefix        ! input
!    integer,                      intent(out) :: error_flag    ! output
!
!    call AsciiWrite_L1B_MRC_Screening(MRC_Screening,fileunit_stdout,&
!                                      prefix,error_flag)
!
!  end subroutine Print_L1B_MRC_Screening
    !  #]
!  subroutine AsciiWrite_L1B_MRC_Screening(MRC_Screening,fileunit,&
!                                          prefix,error_flag)
    !  #[
!    TYPE(L1B_MRC_Screening_Type), intent(in)  :: MRC_Screening ! input
!    integer,                      intent(in)  :: fileunit      ! input
!    character(len=*),             intent(in)  :: prefix        ! input
!    integer,                      intent(out) :: error_flag    ! output
!
!    ! local variable
!    character(len=maxlen_IntAuc)      :: str_IntAuc
!
!    error_flag = no_error
!
!    if (MRC_Screening%Calibration_Valid .eq. L1B_MRC_Cal_Undefined) then
!       str_IntAuc = "[mi]"
!    else
!       call SetIntAuc(MRC_Screening%Calibration_Valid,str_IntAuc,error_flag)
!       IF (error_flag .ne. no_error) return
!    end if
!
!    write(fileunit,"(a)",err=999) trim(prefix)//"%Calibration_Valid = "//&
!                                  trim(str_IntAuc)
!
!    return
!
!999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_MRC_Screening: "//&
!         "error while writing to outputfile: "//trim(get_filename(fileunit)))
!    error_flag = error_writing_file
!    return
!
!  end subroutine AsciiWrite_L1B_MRC_Screening
    !  #]
!  function GetByteSize_L1B_MRC_Screening() result(c_bytesize)
    !  #[
!    integer :: c_bytesize ! result
!
!    c_bytesize = 1*c_bytelen_IntAuc + 5 ! spare_bytes
!    ! 1 item only for now
!
!    ! typical sizes
!    ! memory size = 2       bytes
!    ! file   size = 1+1 = 6 bytes
!  end function GetByteSize_L1B_MRC_Screening
    !  #]
!  subroutine Write_L1B_MRC_Screening(MRC_Screening,fileunit,error_flag)
    !  #[
!    integer,                        intent(in)  :: fileunit
!    TYPE(L1B_MRC_Screening_Type),   intent(in)  :: MRC_Screening
!    integer,                        intent(out) :: error_flag 
!
!    ! local variable
!    integer :: nr_spare_bytes
!
!    error_flag = no_error
!
!    call write_IntAuc_to_bin_file(fileunit,MRC_Screening%Calibration_Valid, &
!                                  error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    ! 5 spare bytes
!    nr_spare_bytes = 5
!    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Write_L1B_MRC_Screening")
!    return
!
!  end subroutine Write_L1B_MRC_Screening
    !  #]
!  subroutine Read_L1B_MRC_Screening(fileunit,MRC_Screening,error_flag)
    !  #[
!    integer,                       intent(in)  :: fileunit
!    TYPE(L1B_MRC_Screening_Type),  intent(inout) :: MRC_Screening
!    integer,                       intent(out) :: error_flag
!
!    ! local variable
!    integer :: nr_spare_bytes
!
!    error_flag = no_error
!
!    call read_IntAuc_from_bin_file(fileunit,MRC_Screening%Calibration_Valid, &
!                                   error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    ! 5 spare bytes
!    nr_spare_bytes = 5
!    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Read_L1B_MRC_Screening")
!    return
!
!  end subroutine Read_L1B_MRC_Screening
    !  #]
  !---------------------------------------------------------------------
!  subroutine Init_L1B_RRC_Screening(RRC_Screening)
    !  #[
!    TYPE(L1B_RRC_Screening_Type), intent(out) :: RRC_Screening
!
!    RRC_Screening%Calibration_Valid = L1B_RRC_Cal_Undefined
!
!  end subroutine Init_L1B_RRC_Screening
  !  #]
!  subroutine Print_L1B_RRC_Screening(RRC_Screening,prefix,error_flag)
    !  #[
!    TYPE(L1B_RRC_Screening_Type), intent(in)  :: RRC_Screening ! input
!    character(len=*),             intent(in)  :: prefix        ! input
!    integer,                      intent(out) :: error_flag    ! output
!
!    call AsciiWrite_L1B_RRC_Screening(RRC_Screening,fileunit_stdout,&
!                                      prefix,error_flag)
!
!  end subroutine Print_L1B_RRC_Screening
    !  #]
!  subroutine AsciiWrite_L1B_RRC_Screening(RRC_Screening,fileunit,&
!                                          prefix,error_flag)
    !  #[
!    TYPE(L1B_RRC_Screening_Type), intent(in)  :: RRC_Screening ! input
!    integer,                      intent(in)  :: fileunit      ! input
!    character(len=*),             intent(in)  :: prefix        ! input
!    integer,                      intent(out) :: error_flag    ! output
!
!    ! local variable
!    character(len=maxlen_IntAuc)      :: str_IntAuc
!
!    error_flag = no_error
!
!    if (RRC_Screening%Calibration_Valid .eq. L1B_RRC_Cal_Undefined) then
!       str_IntAuc = "[mi]"
!    else
!       call SetIntAuc(RRC_Screening%Calibration_Valid,str_IntAuc,error_flag)
!       IF (error_flag .ne. no_error) return
!    end if
!
!    write(fileunit,"(a)",err=999) trim(prefix)//"%Calibration_Valid = "//&
!                                  trim(str_IntAuc)
!
!    return
!
!999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_RRC_Screening: "//&
!         "error while writing to outputfile: "//trim(get_filename(fileunit)))
!    error_flag = error_writing_file
!    return
!
!  end subroutine AsciiWrite_L1B_RRC_Screening
    !  #]
!  function GetByteSize_L1B_RRC_Screening() result(c_bytesize)
    !  #[
!    integer :: c_bytesize ! result
!
!    c_bytesize = 1*c_bytelen_IntAuc + 5 ! spare_bytes
!    ! 1 item only for now
!
!    ! typical sizes
!    ! memory size = 2       bytes
!    ! file   size = 1+5 = 6 bytes
!  end function GetByteSize_L1B_RRC_Screening
    !  #]
!  subroutine Write_L1B_RRC_Screening(RRC_Screening,fileunit,error_flag)
    !  #[
!    integer,                        intent(in)  :: fileunit
!    TYPE(L1B_RRC_Screening_Type),   intent(in)  :: RRC_Screening
!    integer,                        intent(out) :: error_flag 
!
!    ! local variable
!    integer :: nr_spare_bytes
!
!    error_flag = no_error
!
!    call write_IntAuc_to_bin_file(fileunit,RRC_Screening%Calibration_Valid, &
!                                  error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    ! 5 spare bytes
!    nr_spare_bytes = 5
!    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Write_L1B_RRC_Screening")
!    return
!
!  end subroutine Write_L1B_RRC_Screening
    !  #]
!  subroutine Read_L1B_RRC_Screening(fileunit,RRC_Screening,error_flag)
    !  #[
!    integer,                       intent(in)    :: fileunit
!    TYPE(L1B_RRC_Screening_Type),  intent(inout) :: RRC_Screening
!    integer,                       intent(out)   :: error_flag
!
!    ! local variable
!    integer :: nr_spare_bytes
!
!    error_flag = no_error
!
!    call read_IntAuc_from_bin_file(fileunit,RRC_Screening%Calibration_Valid, &
!                                   error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    ! 5 spare bytes
!    nr_spare_bytes = 5
!    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Read_L1B_RRC_Screening")
!    return
!
!  end subroutine Read_L1B_RRC_Screening
    !  #]
  !---------------------------------------------------------------------
!  subroutine Init_L1B_ZWC_Screening(ZWC_Screening)
    !  #[
!    TYPE(L1B_ZWC_Screening_Type), intent(out) :: ZWC_Screening
!
!    ZWC_Screening%Calibration_Valid = L1B_ZWC_Cal_Undefined
!
!  end subroutine Init_L1B_ZWC_Screening
  !  #]
!  subroutine Print_L1B_ZWC_Screening(ZWC_Screening,prefix,error_flag)
    !  #[
!    TYPE(L1B_ZWC_Screening_Type), intent(in)  :: ZWC_Screening ! input
!    character(len=*),             intent(in)  :: prefix        ! input
!    integer,                      intent(out) :: error_flag    ! output
!
!    call AsciiWrite_L1B_ZWC_Screening(ZWC_Screening,fileunit_stdout,&
!                                      prefix,error_flag)
!
!  end subroutine Print_L1B_ZWC_Screening
    !  #]
!  subroutine AsciiWrite_L1B_ZWC_Screening(ZWC_Screening,fileunit,&
!                                          prefix,error_flag)
    !  #[
!    TYPE(L1B_ZWC_Screening_Type), intent(in)  :: ZWC_Screening ! input
!    integer,                      intent(in)  :: fileunit      ! input
!    character(len=*),             intent(in)  :: prefix        ! input
!    integer,                      intent(out) :: error_flag    ! output
!
!    ! local variable
!    character(len=maxlen_IntAuc)      :: str_IntAuc
!
!    error_flag = no_error
!
!    if (ZWC_Screening%Calibration_Valid .eq. L1B_ZWC_Cal_Undefined) then
!       str_IntAuc = "[mi]"
!    else
!       call SetIntAuc(ZWC_Screening%Calibration_Valid,str_IntAuc,error_flag)
!       IF (error_flag .ne. no_error) return
!    end if
!
!    write(fileunit,"(a)",err=999) trim(prefix)//"%Calibration_Valid = "//&
!                                  trim(str_IntAuc)
!
!    return
!
!999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_ZWC_Screening: "//&
!         "error while writing to outputfile: "//trim(get_filename(fileunit)))
!    error_flag = error_writing_file
!    return
!
!  end subroutine AsciiWrite_L1B_ZWC_Screening
    !  #]
!  function GetByteSize_L1B_ZWC_Screening() result(c_bytesize)
    !  #[
!    integer :: c_bytesize ! result
!
!    c_bytesize = 1*c_bytelen_IntAuc + 5 ! spare_bytes
!    ! 1 item only for now
!
!    ! typical sizes
!    ! memory size = 2       bytes
!    ! file   size = 1+5 = 6 bytes
!  end function GetByteSize_L1B_ZWC_Screening
    !  #]
!  subroutine Write_L1B_ZWC_Screening(ZWC_Screening,fileunit,error_flag)
    !  #[
!    integer,                      intent(in)  :: fileunit
!    TYPE(L1B_ZWC_Screening_Type), intent(in)  :: ZWC_Screening
!    integer,                      intent(out) :: error_flag 
!
!    ! local variable
!    integer :: nr_spare_bytes
!
!    error_flag = no_error
!
!    call write_IntAuc_to_bin_file(fileunit,ZWC_Screening%Calibration_Valid, &
!                                  error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    ! 5 spare bytes
!    nr_spare_bytes = 5
!    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Write_L1B_ZWC_Screening")
!    return
!
!  end subroutine Write_L1B_ZWC_Screening
    !  #]
!  subroutine Read_L1B_ZWC_Screening(fileunit,ZWC_Screening,error_flag)
    !  #[
!    integer,                       intent(in)    :: fileunit
!    TYPE(L1B_ZWC_Screening_Type),  intent(inout) :: ZWC_Screening
!    integer,                       intent(out)   :: error_flag
!
!    ! local variable
!    integer :: nr_spare_bytes
!
!    error_flag = no_error
!
!    call read_IntAuc_from_bin_file(fileunit,ZWC_Screening%Calibration_Valid, &
!                                   error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    ! 5 spare bytes
!    nr_spare_bytes = 5
!    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Read_L1B_ZWC_Screening")
!    return
!
!  end subroutine Read_L1B_ZWC_Screening
    !  #]
  !---------------------------------------------------------------------
!  subroutine Init_L1B_RBC_Screening(RBC_Screening)
    !  #[
!    TYPE(L1B_RBC_Screening_Type), intent(out) :: RBC_Screening
!
!    RBC_Screening%Calibration_Valid = L1B_RBC_Cal_Undefined
!
!  end subroutine Init_L1B_RBC_Screening
  !  #]
!  subroutine Print_L1B_RBC_Screening(RBC_Screening,prefix,error_flag)
    !  #[
!    TYPE(L1B_RBC_Screening_Type), intent(in)  :: RBC_Screening ! input
!    character(len=*),             intent(in)  :: prefix        ! input
!    integer,                      intent(out) :: error_flag    ! output
!
!    call AsciiWrite_L1B_RBC_Screening(RBC_Screening,fileunit_stdout,&
!                                      prefix,error_flag)
!
!  end subroutine Print_L1B_RBC_Screening
    !  #]
!  subroutine AsciiWrite_L1B_RBC_Screening(RBC_Screening,fileunit,&
!                                          prefix,error_flag)
    !  #[
!    TYPE(L1B_RBC_Screening_Type), intent(in)  :: RBC_Screening ! input
!    integer,                      intent(in)  :: fileunit      ! input
!    character(len=*),             intent(in)  :: prefix        ! input
!    integer,                      intent(out) :: error_flag    ! output
!
!    ! local variable
!    character(len=maxlen_IntAuc)      :: str_IntAuc
!
!    error_flag = no_error
!
!    if (RBC_Screening%Calibration_Valid .eq. L1B_RBC_Cal_Undefined) then
!       str_IntAuc = "[mi]"
!    else
!       call SetIntAuc(RBC_Screening%Calibration_Valid,str_IntAuc,error_flag)
!       IF (error_flag .ne. no_error) return
!    end if
!
!    write(fileunit,"(a)",err=999) trim(prefix)//"%Calibration_Valid = "//&
!                                  trim(str_IntAuc)
!
!    return
!
!999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_RBC_Screening: "//&
!         "error while writing to outputfile: "//trim(get_filename(fileunit)))
!    error_flag = error_writing_file
!    return
!
!  end subroutine AsciiWrite_L1B_RBC_Screening
    !  #]
!  function GetByteSize_L1B_RBC_Screening() result(c_bytesize)
    !  #[
!    integer :: c_bytesize ! result
!
!    c_bytesize = 1*c_bytelen_IntAuc + 5 ! spare_bytes
!    ! 1 item only for now
!
!    ! typical sizes
!    ! memory size = 2       bytes
!    ! file   size = 1+5 = 6 bytes
!  end function GetByteSize_L1B_RBC_Screening
    !  #]
!  subroutine Write_L1B_RBC_Screening(RBC_Screening,fileunit,error_flag)
    !  #[
!    integer,                        intent(in)  :: fileunit
!    TYPE(L1B_RBC_Screening_Type),   intent(in)  :: RBC_Screening
!    integer,                        intent(out) :: error_flag 
!
!    ! local variable
!    integer :: nr_spare_bytes
!
!    error_flag = no_error
!
!    call write_IntAuc_to_bin_file(fileunit,RBC_Screening%Calibration_Valid, &
!                                  error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    ! 5 spare bytes
!    nr_spare_bytes = 5
!    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Write_L1B_RBC_Screening")
!    return
!
!  end subroutine Write_L1B_RBC_Screening
    !  #]
!  subroutine Read_L1B_RBC_Screening(fileunit,RBC_Screening,error_flag)
    !  #[
!    integer,                       intent(in)    :: fileunit
!    TYPE(L1B_RBC_Screening_Type),  intent(inout) :: RBC_Screening
!    integer,                       intent(out)   :: error_flag
!
!    ! local variable
!    integer :: nr_spare_bytes
!
!    error_flag = no_error
!
!    call read_IntAuc_from_bin_file(fileunit,RBC_Screening%Calibration_Valid, &
!                                   error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    ! 5 spare bytes
!    nr_spare_bytes = 5
!    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Read_L1B_RBC_Screening")
!    return
!
!  end subroutine Read_L1B_RBC_Screening
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L1B_Input_Screening(L1B_Input_Scr)
    !  #[
    TYPE(L1B_Input_Screening_Type), &
         intent(out) :: L1B_Input_Scr ! output

    call Init_L1B_Obs_Screening(L1B_Input_Scr%L1B_Obs_scr)
    call Init_Mie_Meas_Screening(L1B_Input_Scr%Mie_Meas)
    call Init_Rayl_Meas_Screening(L1B_Input_Scr%Rayl_Meas)
    
    !call Init_L1B_MRC_Screening(L1B_Input_Scr%MRC_Screening)
    !call Init_L1B_RRC_Screening(L1B_Input_Scr%RRC_Screening)
    !call Init_L1B_ZWC_Screening(L1B_Input_Scr%ZWC_Screening)
    !call Init_L1B_RBC_Screening(L1B_Input_Scr%RBC_Screening)

  end subroutine Init_L1B_Input_Screening
    !  #]
  subroutine Print_L1B_Input_Screening(L1B_Input_Scr,&
                                       prefix,PrintAll,error_flag)
    !  #[
    TYPE(L1B_Input_Screening_Type), intent(in)  :: L1B_Input_Scr ! input
    character(len=*),               intent(in)  :: prefix        ! input
    logical,                        intent(in)  :: PrintAll      ! input
    integer,                        intent(out) :: error_flag    ! output

    call AsciiWrite_L1B_Input_Screening(L1B_Input_Scr,fileunit_stdout,&
                                        prefix,PrintAll,error_flag)

  end subroutine Print_L1B_Input_Screening
    !  #]
  subroutine AsciiWrite_L1B_Input_Screening(L1B_Input_Scr,fileunit,&
                                            prefix,PrintAll,error_flag)
    !  #[
    TYPE(L1B_Input_Screening_Type), intent(in)  :: L1B_Input_Scr ! input
    integer,                        intent(in)  :: fileunit      ! input
    character(len=*),               intent(in)  :: prefix        ! input
    logical,                        intent(in)  :: PrintAll      ! input
    integer,                        intent(out) :: error_flag    ! output

    error_flag = no_error
   
    call AsciiWrite_L1B_Obs_screening(L1B_Input_Scr%L1B_Obs_scr,&
         fileunit,trim(prefix)//"%L1B_Obs_scr",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Mie_Meas_Screening(L1B_Input_Scr%Mie_Meas,&
         fileunit,trim(prefix)//"%Mie_Meas",PrintAll,error_flag)
    IF (error_flag .ne. no_error) return
    
    call AsciiWrite_Rayl_Meas_Screening(L1B_Input_Scr%Rayl_Meas,&
         fileunit,trim(prefix)//"%Rayl_Meas",PrintAll,error_flag)
    IF (error_flag .ne. no_error) return
    
    !call AsciiWrite_L1B_MRC_Screening(L1B_Input_Scr%MRC_Screening,&
    !     fileunit,trim(prefix)//"%MRC_Screening",error_flag)
    !IF (error_flag .ne. no_error) return
    
    !call AsciiWrite_L1B_RRC_Screening(L1B_Input_Scr%RRC_Screening,&
    !     fileunit,trim(prefix)//"%RRC_Screening",error_flag)
    !IF (error_flag .ne. no_error) return
    
    !call AsciiWrite_L1B_ZWC_Screening(L1B_Input_Scr%ZWC_Screening,&
    !     fileunit,trim(prefix)//"%ZWC_Screening",error_flag)
    !IF (error_flag .ne. no_error) return

    !call AsciiWrite_L1B_RBC_Screening(L1B_Input_Scr%RBC_Screening,&
    !     fileunit,trim(prefix)//"%RBC_Screening",error_flag)
    !IF (error_flag .ne. no_error) return

  end subroutine AsciiWrite_L1B_Input_Screening
    !  #]
  function GetByteSize_L1B_Input_Screening() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = GetByteSize_L1B_Obs_Screening() + &
                 GetByteSize_Mie_Meas_Screening() + &
                 GetByteSize_Rayl_Meas_Screening() + &
                 20 ! spare_bytes


    !c_bytesize = GetByteSize_L1B_MRC_Screening() + &
    !             GetByteSize_L1B_RRC_Screening() + &
    !             GetByteSize_L1B_ZWC_Screening() + &
    !             GetByteSize_L1B_RBC_Screening() + 

    ! typical sizes
    ! memory size = 12 +100 +100     = 212 bytes
    ! file   size =  6 + 51 + 51 +20 = 128 bytes
  end function GetByteSize_L1B_Input_Screening
    !  #]
  subroutine Write_L1B_Inp_Screening(fileunit, &
             L1B_Input_Scr, error_flag)
    !  #[
    !integer, intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Input_Screening_Type), &
             intent(in)  :: L1B_Input_Scr   ! input
    integer, intent(out) :: error_flag      ! output

    ! local variables
    integer :: nr_spare_bytes

    call Write_L1B_Obs_Screening( &
         L1B_Input_Scr%L1B_Obs_scr, fileunit, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_L1B_Mie_Meas_Screening( &
         L1B_Input_Scr%Mie_Meas, fileunit, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call Write_L1B_Rayl_Meas_Screening( &
         L1B_Input_Scr%Rayl_Meas, fileunit, error_flag)
    IF (error_flag .ne. no_error) goto 998

    !call Write_L1B_MRC_Screening( &
    !     L1B_Input_Scr%MRC_Screening, fileunit,error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    !call Write_L1B_RRC_Screening( &
    !     L1B_Input_Scr%RRC_Screening, fileunit,error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    !call Write_L1B_ZWC_Screening( &
    !     L1B_Input_Scr%ZWC_Screening, fileunit,error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    !call Write_L1B_RBC_Screening( &
    !     L1B_Input_Scr%RBC_Screening, fileunit,error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    ! 20 spare bytes
    nr_spare_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Write_L1B_Inp_Screening")
    return

  end subroutine Write_L1B_Inp_Screening
    !  #]
  subroutine Read_L1B_Inp_Screening(fileunit, &
             L1B_Input_Scr, error_flag)
    !  #[
    !integer,                        intent(in)   :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L1B_Input_Screening_Type), intent(inout):: L1B_Input_Scr
    integer,                        intent(out)  :: error_flag

    ! local variable
    integer :: nr_spare_bytes

    !-----------------------------------
    ! reading the L1B_Input_Scr elements
    !-----------------------------------

    error_flag = no_error

    call Read_L1B_Obs_Screening(fileunit, &
         L1B_Input_Scr%L1B_Obs_scr, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_L1B_Mie_Meas_Screening(fileunit, &
         L1B_Input_Scr%Mie_Meas, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_L1B_Rayl_Meas_Screening(fileunit, &
         L1B_Input_Scr%Rayl_Meas, error_flag)
    IF (error_flag .ne. no_error) goto 998

    !call Read_L1B_MRC_Screening(fileunit, &
    !     L1B_Input_Scr%MRC_Screening, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    !call Read_L1B_RRC_Screening(fileunit, &
    !     L1B_Input_Scr%RRC_Screening, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    !call Read_L1B_ZWC_Screening(fileunit, &
    !     L1B_Input_Scr%ZWC_Screening, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    !call Read_L1B_RBC_Screening(fileunit, &
    !     L1B_Input_Scr%RBC_Screening, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    ! 20 spare bytes
    nr_spare_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L1B_Inp_Screening")
    return

  end subroutine Read_L1B_Inp_Screening
    !  #]

  !  #]
  !---------------------------------------------------------------------
  ! subroutines for the Mie_Classification_QC sub-datastructure    
  !---------------------------------------------------------------------
  !  #[
  subroutine Init_L2B_Mie_Meas_Bin_Classific(L2B_Mie_Meas_Bin_Classific)
    !  #[
    TYPE(L2B_Mie_Meas_Bin_Classific_Type), &
         intent(out) :: L2B_Mie_Meas_Bin_Classific
    
    L2B_Mie_Meas_Bin_Classific%flag1 = 0_IntAuc
    L2B_Mie_Meas_Bin_Classific%flag2 = 0_IntAuc
    L2B_Mie_Meas_Bin_Classific%L2B_Reliability = missing_indicator_FAdoxy
    L2B_Mie_Meas_Bin_Classific%backscatter_ratio = missing_indicator_FAdoxy
    L2B_Mie_Meas_Bin_Classific%Applied_ScatRatio_Method = Scat_Ratio_Undefined

  end subroutine Init_L2B_Mie_Meas_Bin_Classific
    !  #]
  subroutine Print_L2B_Mie_Meas_Bin_Class(L2B_Mie_Meas_Bin_Classific,&
                                          prefix,error_flag)
    !  #[
    TYPE(L2B_Mie_Meas_Bin_Classific_Type), &
                      intent(in)  :: L2B_Mie_Meas_Bin_Classific !input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_L2B_Mie_Meas_Bin_Cl(L2B_Mie_Meas_Bin_Classific,&
                                        fileunit_stdout,prefix,error_flag)

  end subroutine Print_L2B_Mie_Meas_Bin_Class
    !  #]
  subroutine AsciiWrite_L2B_Mie_Meas_Bin_Cl(L2B_Mie_Meas_Bin_Classific,&
                                            fileunit,prefix,error_flag)
    !  #[
    TYPE(L2B_Mie_Meas_Bin_Classific_Type), &
                      intent(in)  :: L2B_Mie_Meas_Bin_Classific
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=256)                :: Scat_Ratio_Method_Text

    error_flag = no_error

    call SetIntAucFlags(L2B_Mie_Meas_Bin_Classific%flag1,&
                        str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flag1                    = "//trim(str_IntAucFlags)

    call SetIntAucFlags(L2B_Mie_Meas_Bin_Classific%flag2,&
                        str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flag2                    = "//trim(str_IntAucFlags)

    ! the OptProp. algorithm to estimate backscatter_ratio has
    ! limited convergence, and is only reproducible upto 4 digits precision
    ! when run with identical input and different fortran compilers ...
    write(fileunit,"(a)",err=999) "REALACC(4)"

    call SetFAdoFull_or_Missing(L2B_Mie_Meas_Bin_Classific%L2B_Reliability,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_Reliability          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L2B_Mie_Meas_Bin_Classific%backscatter_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%backscatter_ratio        = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call Get_Scat_Ratio_Method_Text( &
            L2B_Mie_Meas_Bin_Classific%Applied_ScatRatio_Method,&
            Scat_Ratio_Method_Text,error_flag)

    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Applied_ScatRatio_Method = "//&
         trim(Scat_Ratio_Method_Text)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Mie_Meas_Bin_Classif "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Mie_Meas_Bin_Cl
    !  #]
  function GetByteSize_L2B_Mie_Meas_Bin_Cl() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 3*c_bytelen_IntAuc + &
                 2*c_bytelen_FAdoxy + 1 ! spare_byte
    ! 5 items in total

    ! typical sizes
    ! memory size = 3*2+2*8   = 22 bytes
    ! file   size = 3*1+2*8+1 = 20 bytes
  end function GetByteSize_L2B_Mie_Meas_Bin_Cl
    !  #]
  subroutine Write_L2B_Mie_Meas_Bin_Classif(fileunit, &
             L2B_Mie_Meas_Bin_Classific, error_flag)
    !  #[
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Mie_Meas_Bin_Classific_Type), &
             intent(in)  :: L2B_Mie_Meas_Bin_Classific
    integer, intent(out) :: error_flag 

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%flag1, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%flag2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%L2B_Reliability, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%backscatter_ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%Applied_ScatRatio_Method, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 1 spare byte
    nr_spare_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,&
                "ABORTING subroutine Write_L2B_Mie_Meas_Bin_Classific")
    return

  end subroutine Write_L2B_Mie_Meas_Bin_Classif
    !  #]
  subroutine Read_L2B_Mie_Meas_Bin_Classific(fileunit, &
             L2B_Mie_Meas_Bin_Classific, error_flag)
    !  #[
    !integer, intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Mie_Meas_Bin_Classific_Type), &
             intent(inout) :: L2B_Mie_Meas_Bin_Classific
    integer, intent(out)   :: error_flag 

    ! local variable
    integer :: nr_spare_bytes

    !------------------------------------------------
    ! reading the L2B_Mie_Meas_Bin_Classific elements
    !------------------------------------------------

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%flag1, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%flag2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%L2B_Reliability, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_FAdoxy_from_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%backscatter_ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Mie_Meas_Bin_Classific%Applied_ScatRatio_Method, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 1 spare byte
    nr_spare_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,&
                "ABORTING subroutine Read_L2B_Mie_Meas_Bin_Classific")
    return

  end subroutine Read_L2B_Mie_Meas_Bin_Classific
    !  #]
  !---------------------------------------------------------------------
  subroutine  Init_Mie_Classification_QC(Mie_Classification_QC)
    !  #[
    TYPE(Mie_Classification_QC_Type), &
         intent(out) :: Mie_Classification_QC ! output

    ! local variable
    integer :: r

    DO r=1,N_range_gates
       call Init_L2B_Mie_Meas_Bin_Classific(&
            Mie_Classification_QC%L2B_Mie_Meas_Bin_Classific(r))
    END DO

  end subroutine Init_Mie_Classification_QC
    !  #]
  subroutine Print_Mie_Classification_QC(Mie_Classification_QC,&
                                         prefix,PrintAll,error_flag)
    !  #[
    TYPE(Mie_Classification_QC_Type), &
                      intent(in)  :: Mie_Classification_QC ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_Mie_Classific_QC(Mie_Classification_QC,fileunit_stdout,&
                                     prefix,PrintAll,error_flag)

  end subroutine Print_Mie_Classification_QC
    !  #]
  subroutine AsciiWrite_Mie_Classific_QC(Mie_Classification_QC,fileunit,&
                                         prefix,PrintAll,error_flag)
    !  #[
    TYPE(Mie_Classification_QC_Type), intent(in)  :: Mie_Classification_QC
    integer,                          intent(in)  :: fileunit   ! input
    character(len=*),                 intent(in)  :: prefix     ! input
    logical,                          intent(in)  :: PrintAll   ! input
    integer,                          intent(out) :: error_flag ! output

    ! local variables
    integer          :: r,step
    character(len=2) :: str_cntr

    error_flag = no_error

    IF (PrintAll) THEN
       step=1
    ELSE
       step=N_range_gates-1
    END IF
    DO r=1,N_range_gates,step
       write(str_cntr,"(i2.2)",err=998) r
       call AsciiWrite_L2B_Mie_Meas_Bin_Cl(&
            Mie_Classification_QC%L2B_Mie_Meas_Bin_Classific(r),fileunit,&
            trim(prefix)//"%L2B_Mie_Meas_Bin_Classific("//&
            trim(str_cntr)//")",error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Mie_Classific_QC: "//&
         "could not convert the counter m to a string ...")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Classific_QC
    !  #]
  function GetByteSize_Mie_Classific_QC() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = N_range_gates*GetByteSize_L2B_Mie_Meas_Bin_Cl() + &
                 3 ! spare_bytes

    ! typical sizes
    ! memory size =  24*22    = 528 bytes
    ! file   size =  24*20 +3 = 483 bytes
  end function GetByteSize_Mie_Classific_QC
    !  #]
  subroutine Write_Mie_Classification_QC(fileunit, &
             Mie_Classification_QC, error_flag)
    !  #[
    !integer, intent(in) :: fileunit              ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Mie_Classification_QC_Type),&
             intent(in) :: Mie_Classification_QC ! input
    integer, intent(out):: error_flag            ! output

    ! local variable
    integer :: r,nr_spare_bytes

    error_flag = no_error
    
    DO r=1,N_range_gates
       call Write_L2B_Mie_Meas_Bin_Classif(fileunit, &
             Mie_Classification_QC%L2B_Mie_Meas_Bin_Classific(r), error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    ! 3 spare bytes
    nr_spare_bytes = 3
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_Mie_Classification_QC")
    return

  end subroutine Write_Mie_Classification_QC
    !  #]
  subroutine Read_Mie_Classification_QC(fileunit, &
             Mie_Classification_QC, error_flag)
    !  #[
    !integer,        intent(in)    :: fileunit              ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Mie_Classification_QC_Type),&
                    intent(inout) :: Mie_Classification_QC ! input
    integer,        intent(out)   :: error_flag            ! output

    ! local variable
    integer :: r,nr_spare_bytes

    error_flag = no_error

    DO r=1,N_range_gates
       call Read_L2B_Mie_Meas_Bin_Classific(fileunit, &
             Mie_Classification_QC%L2B_Mie_Meas_Bin_Classific(r), error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    ! 3 spare bytes
    nr_spare_bytes = 3
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Read_Mie_Classification_QC")
    return

  end subroutine Read_Mie_Classification_QC
    !  #]
  !  #]
  !---------------------------------------------------------------------
  ! subroutines for the Rayl_Classification_QC sub-datastructure    
  !---------------------------------------------------------------------
  !  #[
  subroutine Init_L2B_Rayl_Meas_Bin_Classif(L2B_Rayl_Meas_Bin_Classific)
    !  #[
    TYPE(L2B_Rayl_Meas_Bin_Classif_Type), &
         intent(out) :: L2B_Rayl_Meas_Bin_Classific
    
    L2B_Rayl_Meas_Bin_Classific%flag1 = 0
    L2B_Rayl_Meas_Bin_Classific%flag2 = 0
    L2B_Rayl_Meas_Bin_Classific%L2B_Reliability   = missing_indicator_FAdoxy
    L2B_Rayl_Meas_Bin_Classific%backscatter_ratio = missing_indicator_FAdoxy
    L2B_Rayl_Meas_Bin_Classific%Applied_ScatRatio_Method = Scat_Ratio_Undefined

  end subroutine Init_L2B_Rayl_Meas_Bin_Classif
    !  #]
  subroutine Print_L2B_Rayl_Meas_Bin_Classif(L2B_Rayl_Meas_Bin_Classific,&
                                             prefix,error_flag)
    !  #[
    TYPE(L2B_Rayl_Meas_Bin_Classif_Type), &
                      intent(in)  :: L2B_Rayl_Meas_Bin_Classific ! inp
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_L2B_Rayl_Meas_Bin_Cl(L2B_Rayl_Meas_Bin_Classific,&
                                         fileunit_stdout,prefix,error_flag)

  end subroutine Print_L2B_Rayl_Meas_Bin_Classif
    !  #]
  subroutine AsciiWrite_L2B_Rayl_Meas_Bin_Cl(L2B_Rayl_Meas_Bin_Classific,&
                                             fileunit,prefix,error_flag)
    !  #[
    TYPE(L2B_Rayl_Meas_Bin_Classif_Type), &
                      intent(in)  :: L2B_Rayl_Meas_Bin_Classific
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=256)                :: Scat_Ratio_Method_Text

    error_flag = no_error

    call SetIntAucFlags(L2B_Rayl_Meas_Bin_Classific%flag1,str_IntAucFlags,&
                        error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flag1 = "//trim(str_IntAucFlags)

    call SetIntAucFlags(L2B_Rayl_Meas_Bin_Classific%flag2,str_IntAucFlags,&
                        error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flag2 = "//trim(str_IntAucFlags)

    ! the OptProp. algorithm to estimate backscatter_ratio has
    ! limited convergence, and is only reproducible upto 4 digits precision
    ! when run with identical input and different fortran compilers ...
    write(fileunit,"(a)",err=999) "REALACC(4)"

    call SetFAdoFull_or_Missing(L2B_Rayl_Meas_Bin_Classific%L2B_Reliability,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_Reliability = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L2B_Rayl_Meas_Bin_Classific%backscatter_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%backscatter_ratio = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call Get_Scat_Ratio_Method_Text( &
            L2B_Rayl_Meas_Bin_Classific%Applied_ScatRatio_Method,&
            Scat_Ratio_Method_Text,error_flag)

    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Applied_ScatRatio_Method = "//&
         trim(Scat_Ratio_Method_Text)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Rayl_Meas_Bin_Classif "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Rayl_Meas_Bin_Cl
    !  #]
  function GetByteSize_L2B_Rayl_MeasBin_Cl() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 3*c_bytelen_IntAuc + &
                 2*c_bytelen_FAdoxy + 1 ! spare_byte
    ! 5 items in total

    ! typical sizes
    ! memory size = 3*2+2*8   = 22 bytes
    ! file   size = 3*1+2*8+1 = 20 bytes
  end function GetByteSize_L2B_Rayl_MeasBin_Cl
    !  #]
  subroutine Write_L2B_Rayl_Meas_Bin_Classif(fileunit, &
             L2B_Rayl_Meas_Bin_Classific, error_flag)
    !  #[
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Rayl_Meas_Bin_Classif_Type), &
             intent(in)  :: L2B_Rayl_Meas_Bin_Classific
    integer, intent(out) :: error_flag 

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%flag1, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%flag2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%L2B_Reliability, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%backscatter_ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%Applied_ScatRatio_Method, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 1 spare byte
    nr_spare_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,&
                "ABORTING subroutine Write_L2B_Rayl_Meas_Bin_Classif")
    return

  end subroutine Write_L2B_Rayl_Meas_Bin_Classif
    !  #]
  subroutine Read_L2B_Rayl_Meas_Bin_Classif(fileunit, &
             L2B_Rayl_Meas_Bin_Classific, error_flag)
    !  #[
    !integer, intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Rayl_Meas_Bin_Classif_Type), &
             intent(inout) :: L2B_Rayl_Meas_Bin_Classific
    integer, intent(out)   :: error_flag 

    ! local variable
    integer :: nr_spare_bytes

    !-------------------------------------------
    ! reading the L2B_Rayl_Meas_Bin_Classific elements
    !-------------------------------------------

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%flag1, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%flag2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%L2B_Reliability, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_FAdoxy_from_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%backscatter_ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Rayl_Meas_Bin_Classific%Applied_ScatRatio_Method, error_flag)
    IF (error_flag .ne. no_error) goto 998
 
    ! 1 spare byte
    nr_spare_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,&
                "ABORTING subroutine Read_L2B_Rayl_Meas_Bin_Classif")
    return

  end subroutine Read_L2B_Rayl_Meas_Bin_Classif
    !  #]
  !---------------------------------------------------------------------
  subroutine  Init_Rayl_Classification_QC(Rayl_Classification_QC)
    !  #[
    TYPE(Rayl_Classification_QC_Type), &
         intent(out) :: Rayl_Classification_QC ! output

    ! local variable
    integer :: r

    DO r=1,N_range_gates
       call Init_L2B_Rayl_Meas_Bin_Classif(&
            Rayl_Classification_QC%L2B_Rayl_Meas_Bin_Classific(r))
    END DO

  end subroutine Init_Rayl_Classification_QC
    !  #]
  subroutine Print_Rayl_Classification_QC(Rayl_Classification_QC,&
                                          prefix,PrintAll,error_flag)
    !  #[
    TYPE(Rayl_Classification_QC_Type), &
                      intent(in)  :: Rayl_Classification_QC ! inp
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_Rayl_Classific_QC(Rayl_Classification_QC,fileunit_stdout,&
                                      prefix,PrintAll,error_flag)

  end subroutine Print_Rayl_Classification_QC
    !  #]
  subroutine AsciiWrite_Rayl_Classific_QC(Rayl_Classification_QC,fileunit,&
                                          prefix,PrintAll,error_flag)
    !  #[
    TYPE(Rayl_Classification_QC_Type), intent(in)  :: Rayl_Classification_QC
    integer,                           intent(in)  :: fileunit   ! input
    character(len=*),                  intent(in)  :: prefix     ! input
    logical,                           intent(in)  :: PrintAll   ! input
    integer,                           intent(out) :: error_flag ! output


    ! local variables
    integer          :: r,step
    character(len=2) :: str_cntr

    error_flag = no_error

    ! get the size of the array
    IF (PrintAll) THEN
       step=1
    ELSE
       step=N_range_gates-1
    END IF
    DO r=1,N_range_gates,step
       write(str_cntr,"(i2.2)",err=998) r
       call AsciiWrite_L2B_Rayl_Meas_Bin_Cl(&
            Rayl_Classification_QC%L2B_Rayl_Meas_Bin_Classific(r),fileunit,&
            prefix=trim(prefix)//"%L2B_Rayl_Meas_Bin_Classific("//&
            trim(str_cntr)//")",error_flag=error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Rayl_Classific_QC: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rayl_Classific_QC
    !  #]
  function GetByteSize_Rayl_Classific_QC() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = N_range_gates*GetByteSize_L2B_Rayl_MeasBin_Cl() + &
                 2 ! spare_bytes

    ! typical sizes
    ! memory size = 24*22    = 528 bytes
    ! file   size = 24*20 +2 = 482 bytes
  end function GetByteSize_Rayl_Classific_QC
    !  #]
  subroutine Write_Rayl_Classification_QC(fileunit, &
             Rayl_Classification_QC, error_flag)
    !  #[
    !integer, intent(in) :: fileunit                 ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Rayl_Classification_QC_Type),&
             intent(in)  :: Rayl_Classification_QC  ! input
    integer, intent(out) :: error_flag              ! output

    ! local variable
    integer :: r,nr_spare_bytes

    error_flag = no_error

    DO r=1, N_range_gates
       call Write_L2B_Rayl_Meas_Bin_Classif(fileunit, &
            Rayl_Classification_QC%L2B_Rayl_Meas_Bin_Classific(r), error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    ! 2 spare bytes
    nr_spare_bytes = 2
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Write_Rayl_Classification_QC")
    return

  end subroutine Write_Rayl_Classification_QC
    !  #]
  subroutine Read_Rayl_Classification_QC(fileunit, &
             Rayl_Classification_QC, error_flag)
    !  #[
    !integer, intent(in)    :: fileunit               ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Rayl_Classification_QC_Type),&
             intent(inout) :: Rayl_Classification_QC ! input
    integer, intent(out)   :: error_flag             ! output

    ! local variable
    integer :: r,nr_spare_bytes

    error_flag = no_error

    DO r=1,N_range_gates
       call Read_L2B_Rayl_Meas_Bin_Classif(fileunit, &
            Rayl_Classification_QC%L2B_Rayl_Meas_Bin_Classific(r), error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    ! 2 spare bytes
    nr_spare_bytes = 2
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_Rayl_Classification_QC")
    return

  end subroutine Read_Rayl_Classification_QC
    !  #]
  !  #]
  !---------------------------------------------------------------------
  ! subroutines for the Opt_Prop_Result datastructure
  !---------------------------------------------------------------------
  !  #[
  subroutine Init_Opt_Prop_Bin_Result(Opt_Prop_Bin_Result)
    !  #[
    TYPE(Opt_Prop_Bin_Result_Type), intent(out) :: Opt_Prop_Bin_Result

    Opt_Prop_Bin_Result%extinction_iterative       = missing_indicator_FAdoxy
    Opt_Prop_Bin_Result%scattering_ratio_iterative = missing_indicator_FAdoxy
    Opt_Prop_Bin_Result%Xtalk_detected = .false.
    Opt_Prop_Bin_Result%layer_top      = missing_indicator_IntAl
    Opt_Prop_Bin_Result%layer_bottom   = missing_indicator_IntAl
    Opt_Prop_Bin_Result%layer_method   = missing_indicator_IntAc
    
  end subroutine Init_Opt_Prop_Bin_Result
    !  #]
  subroutine Print_Opt_Prop_Bin_Result(Opt_Prop_Bin_Result, prefix, error_flag)
    !  #[
    TYPE(Opt_Prop_Bin_Result_Type), intent(in) :: Opt_Prop_Bin_Result
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output
    
    call AsciiWrite_Opt_Prop_Bin_Result(Opt_Prop_Bin_Result, &
         fileunit_stdout, prefix, error_flag)
    
  end subroutine Print_Opt_Prop_Bin_Result
    !  #]
  subroutine AsciiWrite_Opt_Prop_Bin_Result(Opt_Prop_Bin_Result, &
                                            fileunit, prefix, error_flag)
    !  #[
    TYPE(Opt_Prop_Bin_Result_Type), intent(in) :: Opt_Prop_Bin_Result
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAl)       :: str_IntAl
    character(len=maxlen_IntAc)       :: str_IntAc

    write(fileunit,"(a)",err=999) "REALACC(12)"
    
    call SetFAdoFull_or_Missing(Opt_Prop_Bin_Result%extinction_iterative,&
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%extinction_iterative = "//trim(str_FAdoxy)//" [1/m]"
    
    call SetFAdoFull_or_Missing(Opt_Prop_Bin_Result%scattering_ratio_iterative,&
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%scattering_ratio_iterative = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    if (Opt_Prop_Bin_Result%Xtalk_detected) then
       write(fileunit,"(a)",err=999) trim(prefix)//"%Xtalk_detected = .true."
    else
       write(fileunit,"(a)",err=999) trim(prefix)//"%Xtalk_detected = .false."
    end if

    write(fileunit,"(a)",err=999) "REALACC(6)"
    
    call SetIntAl_or_Missing(Opt_Prop_Bin_Result%layer_top,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_top = "//trim(str_IntAl)//" [m]"
    
    call SetIntAl_or_Missing(Opt_Prop_Bin_Result%layer_bottom,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_bottom = "//trim(str_IntAl)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    call SetIntAc_or_Missing(Opt_Prop_Bin_Result%layer_method,&
                             str_IntAc, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_method = "//trim(str_IntAc)
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Opt_Prop_Bin_Result "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Opt_Prop_Bin_Result
    !  #]
  function GetByteSize_Opt_Prop_Bin_Result() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_FAdoxy + &
                 1*c_bytelen_Bool   + &
                 2*c_bytelen_IntAl  + &
                 1*c_bytelen_IntAc  + &
                 1 ! spare_byte
    
    ! 6 items in total

    ! typical sizes
    ! memory size = 2*8+1*4+2*4+1*1   = 29 bytes
    ! file   size = 2*8+1*1+2*4+1*1+1 = 27 bytes
  end function GetByteSize_Opt_Prop_Bin_Result
    !  #]
  subroutine write_Opt_Prop_Bin_Result(fileunit, Opt_Prop_Bin_Result, &
                                       error_flag)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit ! input
    TYPE(Opt_Prop_Bin_Result_Type), intent(in)  :: Opt_Prop_Bin_Result ! input
    integer,                    intent(out) :: error_flag ! output

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit, &
         Opt_Prop_Bin_Result%extinction_iterative, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         Opt_Prop_Bin_Result%scattering_ratio_iterative, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_Boolean_to_bin_file(fileunit, &
         Opt_Prop_Bin_Result%Xtalk_detected, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAl_to_bin_file(fileunit, &
         Opt_Prop_Bin_Result%layer_top, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAl_to_bin_file(fileunit, &
         Opt_Prop_Bin_Result%layer_bottom, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAc_to_bin_file(fileunit, &
         Opt_Prop_Bin_Result%layer_method, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 1 spare byte
    nr_spare_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,&
                "ABORTING subroutine write_Opt_Prop_Bin_Result")
    return
    
  end subroutine write_Opt_Prop_Bin_Result
    !  #]
  subroutine Read_Opt_Prop_Bin_Result(fileunit, Opt_Prop_Bin_Result, error_flag)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit ! input
    TYPE(Opt_Prop_Bin_Result_Type), intent(out) :: Opt_Prop_Bin_Result ! output
    integer,                    intent(out) :: error_flag ! output

    ! local variable
    integer :: nr_spare_bytes

    call read_FAdoxy_from_bin_file(fileunit, &
         Opt_Prop_Bin_Result%extinction_iterative, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Opt_Prop_Bin_Result%scattering_ratio_iterative, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_Boolean_from_bin_file(fileunit, &
         Opt_Prop_Bin_Result%Xtalk_detected, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAl_from_bin_file(fileunit, &
         Opt_Prop_Bin_Result%layer_top, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAl_from_bin_file(fileunit, &
         Opt_Prop_Bin_Result%layer_bottom, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAc_from_bin_file(fileunit, &
         Opt_Prop_Bin_Result%layer_method, error_flag)
    IF (error_flag .ne. no_error) goto 998
    

    ! 1 spare byte
    nr_spare_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_Opt_Prop_Bin_Result")
    return

  end subroutine Read_Opt_Prop_Bin_Result
    !  #]

  !---------------------------------------------------------------------
  subroutine  Init_Opt_Prop_Result(Opt_Prop_Result)
    !  #[
    TYPE(Opt_Prop_Result_Type), intent(out) :: Opt_Prop_Result ! output

    ! local variable
    integer :: r

    DO r=1,N_range_gates
       call Init_Opt_Prop_Bin_Result(Opt_Prop_Result%Opt_Prop_Bin_Result(r))
    END DO

  end subroutine Init_Opt_Prop_Result
    !  #]
  subroutine Print_Opt_Prop_Result(Opt_Prop_Result,prefix,PrintAll,error_flag)
    !  #[
    TYPE(Opt_Prop_Result_Type), &
                      intent(in)  :: Opt_Prop_Result ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_Opt_Prop_Result(Opt_Prop_Result,fileunit_stdout,&
                                      prefix,PrintAll,error_flag)

  end subroutine Print_Opt_Prop_Result
    !  #]
  subroutine AsciiWrite_Opt_Prop_Result(Opt_Prop_Result,fileunit,&
                                        prefix,PrintAll,error_flag)
    !  #[
    TYPE(Opt_Prop_Result_Type), intent(in)  :: Opt_Prop_Result
    integer,                    intent(in)  :: fileunit   ! input
    character(len=*),           intent(in)  :: prefix     ! input
    logical,                    intent(in)  :: PrintAll   ! input
    integer,                    intent(out) :: error_flag ! output


    ! local variables
    integer          :: r,step
    character(len=2) :: str_cntr

    error_flag = no_error

    ! get the size of the array
    IF (PrintAll) THEN
       step=1
    ELSE
       step=N_range_gates-1
    END IF
    DO r=1,N_range_gates,step
       write(str_cntr,"(i2.2)",err=998) r
       call AsciiWrite_Opt_Prop_Bin_Result(&
            Opt_Prop_Result%Opt_Prop_Bin_Result(r),fileunit,&
            prefix=trim(prefix)//"%Opt_Prop_Bin_Result("//&
            trim(str_cntr)//")",error_flag=error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Opt_Prop_Result: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Opt_Prop_Result
    !  #]
  function GetByteSize_Opt_Prop_Result() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = N_range_gates*GetByteSize_Opt_Prop_Bin_Result() + &
                 5 ! spare_bytes

    ! typical sizes
    ! memory size = 24*29    = 696 bytes
    ! file   size = 24*27 +5 = 653 bytes
  end function GetByteSize_Opt_Prop_Result
    !  #]
  subroutine Write_Opt_Prop_Result(fileunit, Opt_Prop_Result, error_flag)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Opt_Prop_Result_Type), intent(in)  :: Opt_Prop_Result  ! input
    integer, intent(out) :: error_flag       ! output

    ! local variable
    integer :: r,nr_spare_bytes

    error_flag = no_error

    DO r=1, N_range_gates
       call Write_Opt_Prop_Bin_Result(fileunit, &
            Opt_Prop_Result%Opt_Prop_Bin_Result(r), error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    ! 5 spare bytes
    nr_spare_bytes = 5
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Write_Opt_Prop_Result")
    return

  end subroutine Write_Opt_Prop_Result
    !  #]
  subroutine Read_Opt_Prop_Result(fileunit, Opt_Prop_Result, error_flag)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Opt_Prop_Result_Type), intent(inout) :: Opt_Prop_Result ! input
    integer, intent(out)   :: error_flag             ! output

    ! local variable
    integer :: r,nr_spare_bytes

    error_flag = no_error

    DO r=1,N_range_gates
       call Read_Opt_Prop_Bin_Result(fileunit, &
            Opt_Prop_Result%Opt_Prop_Bin_Result(r), error_flag)
       IF (error_flag .ne. no_error) goto 998
    END DO

    ! 5 spare bytes
    nr_spare_bytes = 5
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_Opt_Prop_Result")
    return

  end subroutine Read_Opt_Prop_Result
    !  #]

  !  #]
  !---------------------------------------------------------------------
  ! subroutines for the L2B_Meas_PCD_ADS datastructure    
  !---------------------------------------------------------------------
  !  #[
  subroutine Init_L2B_MEAS_PCD_ADS(L2B_MEAS_PCD_ADS)
    !  #[
    TYPE(L2B_MEAS_PCD_ADS_type), intent(out) :: L2B_MEAS_PCD_ADS ! output

    call InitDateTime(L2B_MEAS_PCD_ADS%Start_of_Obs_DateTime)

    ! these are filled during processing, so init them to zero
    L2B_MEAS_PCD_ADS%L1B_BRC_number  = 0
    L2B_MEAS_PCD_ADS%L1B_Meas_number = 0

    call Init_L2B_AMD_Collocation(L2B_MEAS_PCD_ADS%L2B_AMD_Collocation)
    call Init_L1B_Input_Screening(L2B_MEAS_PCD_ADS%L1B_Input_Screening)
    call Init_Mie_Classification_QC(L2B_MEAS_PCD_ADS%Mie_Classification_QC)
    call Init_Rayl_Classification_QC(L2B_MEAS_PCD_ADS%Rayl_Classification_QC)
    call Init_Opt_Prop_Result(L2B_MEAS_PCD_ADS%Opt_Prop_Result)
    
  end subroutine Init_L2B_MEAS_PCD_ADS
    !  #]
  subroutine Print_L2B_MEAS_PCD_ADS(L2B_MEAS_PCD_ADS,prefix,PrintAll,error_flag)
    !  #[
    TYPE(L2B_MEAS_PCD_ADS_type), intent(in)  :: L2B_MEAS_PCD_ADS ! input
    character(len=*),           intent(in)  :: prefix      ! input
    logical,                    intent(in)  :: PrintAll    ! input
    integer,                    intent(out) :: error_flag  ! output

    call AsciiWrite_L2B_MEAS_PCD_ADS(L2B_MEAS_PCD_ADS,fileunit_stdout,prefix,&
                                    PrintAll,error_flag)
    
  end subroutine Print_L2B_MEAS_PCD_ADS
    !  #]
  subroutine AsciiWrite_L2B_MEAS_PCD_ADS(L2B_MEAS_PCD_ADS,fileunit,prefix,&
                                        PrintAll,error_flag)
    !  #[
    TYPE(L2B_MEAS_PCD_ADS_type), intent(in) :: L2B_MEAS_PCD_ADS
    integer,                intent(in)  :: fileunit   ! input
    character(len=*),       intent(in)  :: prefix     ! input
    logical,                intent(in)  :: PrintAll   ! input
    integer,                intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAus) :: str_IntAus
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    if (DateTimeMissing(L2B_MEAS_PCD_ADS%start_of_obs_datetime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(L2B_MEAS_PCD_ADS%start_of_obs_datetime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call SetIntAus(L2B_MEAS_PCD_ADS%L1B_BRC_number,str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_BRC_number  = "//trim(str_IntAus)

    call SetIntAus(L2B_MEAS_PCD_ADS%L1B_Meas_number,str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Meas_number = "//trim(str_IntAus)

    call AsciiWrite_L2B_AMD_Colloc(&
         L2B_MEAS_PCD_ADS%L2B_AMD_Collocation,&
         fileunit,trim(prefix)//"%L2B_AMD_Collocation",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_L1B_Input_Screening(L2B_MEAS_PCD_ADS%L1B_Input_Screening,&
         fileunit,trim(prefix)//"%L1B_Input_Screening",PrintAll,error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Mie_Classific_QC(L2B_MEAS_PCD_ADS%Mie_Classification_QC,&
         fileunit,trim(prefix)//"%Mie_Classification_QC",PrintAll,error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Rayl_Classific_QC(L2B_MEAS_PCD_ADS%Rayl_Classification_QC,&
         fileunit,trim(prefix)//"%Rayl_Classification_QC",PrintAll,error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Opt_Prop_Result(L2B_MEAS_PCD_ADS%Opt_Prop_Result, &
         fileunit,trim(prefix)//"%Opt_Prop_Result", PrintAll, error_flag)
    IF (error_flag .ne. no_error) return
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_MEAS_PCD_ADS: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_MEAS_PCD_ADS
    !  #]
  function GetByteSize_L2B_MEAS_PCD_ADS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_DateTime + &
                 2*c_bytelen_IntAus + &
                 GetByteSize_L2B_AMD_Colloc() + &
                 GetByteSize_L1B_Input_Screening() + &
                 GetByteSize_Mie_Classific_QC() + &
                 GetByteSize_Rayl_Classific_QC() + &
                 GetByteSize_Opt_Prop_Result() + &
                 20 ! spare_bytes

    ! typical sizes
    ! memory size = 20 +2*4 +22 +212 +528 +528 +29     = 1347 bytes
    ! file   size = 12 +2*2 +20 +128 +483 +482 +27 +20 = 1176 bytes

  end function GetByteSize_L2B_MEAS_PCD_ADS
    !  #]
  subroutine Write_L2B_MEAS_PCD_ADS(fileunit,L2B_MEAS_PCD_ADS, error_flag)
    !  #[
    !integer,                    intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_MEAS_PCD_ADS_type), intent(in)  :: L2B_MEAS_PCD_ADS ! input
    integer,                    intent(out) :: error_flag      ! output

    ! local variables
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_DateTime_to_bin_file(fileunit, &
         L2B_MEAS_PCD_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAus_to_bin_file(fileunit, &
         L2B_MEAS_PCD_ADS%L1B_BRC_number,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAus_to_bin_file(fileunit, &
         L2B_MEAS_PCD_ADS%L1B_Meas_number,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_L2B_AMD_Collocation(fileunit, &
         L2B_MEAS_PCD_ADS%L2B_AMD_Collocation, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_L1B_Inp_Screening(fileunit, &
         L2B_MEAS_PCD_ADS%L1B_Input_Screening, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_Mie_Classification_QC(fileunit, &
         L2B_MEAS_PCD_ADS%Mie_Classification_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_Rayl_Classification_QC(fileunit, &
         L2B_MEAS_PCD_ADS%Rayl_Classification_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_Opt_Prop_Result(fileunit, &
         L2B_MEAS_PCD_ADS%Opt_Prop_Result, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_spare_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_MEAS_PCD_ADS")
    return

  end subroutine Write_L2B_MEAS_PCD_ADS
    !  #]
  subroutine Read_L2B_MEAS_PCD_ADS(fileunit,L2B_MEAS_PCD_ADS,error_flag)
    !  #[
    !integer,                    intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_MEAS_PCD_ADS_type), intent(inout) :: L2B_MEAS_PCD_ADS
    integer,                    intent(out)   :: error_flag

    ! local variables
    integer :: nr_spare_bytes
    character(len=maxlen_DateTime_KVT) :: DateTimeString

    error_flag = no_error

    call read_DateTime_from_bin_file(fileunit,&
                      L2B_MEAS_PCD_ADS%Start_of_Obs_DateTime,error_flag)

    if (DateTimeMissing(L2B_MEAS_PCD_ADS%Start_of_Obs_DateTime)) then
       DateTimeString = "[missing]"
    else
       DateTimeString = &
            Construct_KVT_DateTime(L2B_MEAS_PCD_ADS%Start_of_Obs_DateTime)
    end if
    call logmsg(log_info,"Read_L2B_MEAS_PCD_ADS: Start_of_Obs_DateTime is: "//&
                DateTimeString)

    call read_IntAus_from_bin_file(fileunit, &
         L2B_MEAS_PCD_ADS%L1B_BRC_number,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAus_from_bin_file(fileunit, &
         L2B_MEAS_PCD_ADS%L1B_Meas_number,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_L2B_AMD_Collocation(fileunit, &
         L2B_MEAS_PCD_ADS%L2B_AMD_Collocation,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_L1B_Inp_Screening(fileunit, &
         L2B_MEAS_PCD_ADS%L1B_Input_Screening, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_Mie_Classification_QC(fileunit, &
         L2B_MEAS_PCD_ADS%Mie_Classification_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_Rayl_Classification_QC(fileunit, &
         L2B_MEAS_PCD_ADS%Rayl_Classification_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_Opt_Prop_Result(fileunit, &
         L2B_MEAS_PCD_ADS%Opt_Prop_Result, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 20 spare bytes
    nr_spare_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_MEAS_PCD_ADS")
    return

  end subroutine Read_L2B_MEAS_PCD_ADS
    !  #]
  !  #]
  !---------------------------------------------------------------------
end module L2B_Meas_PCD_ADS
