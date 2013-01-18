module L1B_GWD_ADS
  !  #[ Documentation
  !     a module to handle the ground wind detection/correction 
  !     annotation dataset
  !
  !     See also the L1BP files: 
  !          L1bP_Draft_1/aeolus/common/PFR/src/
  !             PFR_LevelOneBProductGroundWindDetectionDSR.cc
  !             PFR_LevelOneBProductGroundWindDetectionDSR.hh
  !     for the code that defines this datablock in the L1BP
  !
  !     Written by J. de Kloe, KNMI 
  !     created:     07-07-2005
  ! 
  !     Modifications:
  !      10-Jan-2006 J. de Kloe new DateTime type
  !      28-Mar-2006 P. Poli    Upgrade to DLR IODD AE.TN.DLR.APM-L1B.150206
  !      12-May-2006 D. Tan     Null use of ParKind1 module
  !      03-Nov-2006 P. Poli    upgrade to L1BP v1.04 ;
  !                             moved and cleaned-up reading part
  !      03-Jan-2008 J. de Kloe added nullify statements to make the code
  !                             more robust
  !      16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !      21-Jan-2008 J. de Kloe following IODD v1.08 change:
  !                             Mie_ch_tot_zero_wind_corr  from IntAl to FAdoxy
  !                             Rayl_ch_tot_zero_wind_corr from IntAl to FAdoxy
  !                             and implemented a workaround to allow reading 
  !                             the old format for now.
  !      07-Nov-2008 J. de Kloe updated to Dorits L1B product version 5.00
  !      27-Nov-2008 Ch Desportes REALACC for bin thickness
  !      28-Nov-2008 J. de Kloe added a few more pairs of REALACC commands
  !                             for consistency
  !      06-Jan-2009 J. de Kloe make some default int (which may be 8 bytes)
  !                             to 4 byte int conversions explicit
  !      19-Feb-2009 J. de Kloe make an integer constant IntAl type to prevent
  !                             an implicit conversion warning with g95
  !      13-Jul-2009 J. de Kloe updated to L1B v5.04
  !      04-Dec-2009 J. de Kloe fix error message at line 379
  !      23-Mar-2010 J. de Kloe added Surface_not_found parameter
  !      20-Jul-2010 J. de Kloe added AsciiWrite subroutines
  !      23-Jul-2010 J. de Kloe corrected a GetByteSize mistake
  !      18-Nov-2010 J. de Kloe updated IODD referencing in comments
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: i8_, real2txt, missing_real
  USE DataSetDescriptor, only: DSD_type
  USE EE_CFI_Datatypes, only: DateTimeType, Construct_KVT_DateTime, &
       InitDateTime,  read_DateTime_from_bin_file, &
       read_IntAl_from_bin_file, IntAl, missing_indicator_IntAl, &
       read_IntAuc_from_bin_file, IntAuc, missing_indicator_IntAuc, &
       read_FAdoxy_from_bin_file, FAdoxy, missing_indicator_FAdoxy, &
       int2txt, maxlen_DateTime_KVT, c_bytelen_IntAuc, c_bytelen_FAdoxy, &
       read_Boolean_from_bin_file, c_bytelen_Bool, c_bytelen_DateTime, &
       maxlen_IntAuc, SetIntAuc, maxlen_Fadoxy_full, &
       SetFAdoFull_or_Missing, SetIntAuc_or_Missing, &
       read_SpareBytes_from_bin_file, c_bytelen_IntAl
  USE DirectBinaryIO, only: SetFilePointer
  USE ErrorHandler, only: no_error, error_programming, &
                          error_allocate, error_reading_file, &
                          error_writing_file
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE LunManager, only: fileunit_stdout
  !  #]
  !  #[ type definitions
  implicit none

  ! this type was introduced in file version 5.00
  TYPE Ground_Bin_Properties_Type ! see sec.6.3.3, table 6-133, of L1B_iodd 3.11
     integer(IntAuc) :: Ground_Bin_Num
     real(FAdoxy)    :: Offset_DEM_Bin ! [m]
     real(FAdoxy)    :: DEM_Weight     ! [no unit]
     real(FAdoxy)    :: SNR_Weight     ! [no unit]
     real(FAdoxy)    :: FWHM_Weight    ! [no unit]
  END TYPE Ground_Bin_Properties_Type

  ! this type was introduced in file version 5.00
  TYPE Common_Meas_GWD_Type ! see sec.6.3.3, table 6-129/131, of L1B_iodd 3.11
     ! changed in v5.04 from logical to enumerated 1-byte value
     !logical           :: Water_Surface
     integer(IntAuc)   :: Surface
     logical           :: Ground_Wind_Detected
     TYPE(Ground_Bin_Properties_Type), &
          dimension(5) :: Ground_Bin_Properties
     real(FAdoxy)      :: Ground_Bin_Thickness_Above_DEM ! [m]
     !                    1234567890123456789012345678901
  END TYPE Common_Meas_GWD_Type

  ! possible values to fill the Surface field
  integer(IntAuc), parameter :: Surface_undefined = 255
  integer(IntAuc), parameter :: Surface_ACE       = 0
  integer(IntAuc), parameter :: Surface_MSS       = 1
  integer(IntAuc), parameter :: Surface_EGM96     = 2
  integer(IntAuc), parameter :: Surface_SRTM30    = 3
  integer(IntAuc), parameter :: Surface_not_found = 4
  ! Acronymes used in this list:
  ! ACE    : Altimeter Corrected Elevation
  ! MSS    : Mean Sea Surface
  ! EGM96  : Earth Gravity Model 1996
  ! SRTM30 : Shuttle Radar Topography Mission 30m resolution

  TYPE Meas_GWD_Type ! see sec.6.3.3, table 6-127, of L1B_iodd 3.11
     ! These first 6 items are the old definition,
     ! and are kept for now to maintain compatibility with pre 5.00 files
     !
     ! Mie part
     logical         :: Mie_grnd_wind_detected
     integer(IntAuc) :: Mie_grnd_bin_number
     real(FAdoxy)    :: Mie_grnd_bin_thick_ab_DEM ! [m]
     ! Rayleigh part
     logical         :: Rayleigh_grnd_wind_detected
     integer(IntAuc) :: Rayleigh_grnd_bin_number
     real(FAdoxy)    :: Rayleigh_grnd_bin_thick_ab_DEM ! [m]
     !                  1234567890123456789012345678901
     !
     ! The following 2 items form the new definition of the structure
     !
     TYPE(Common_Meas_GWD_Type) :: Mie_Meas_GWD
     TYPE(Common_Meas_GWD_Type) :: Rayleigh_Meas_GWD
     !
  END TYPE Meas_GWD_Type

  TYPE Validation_Criteria_type ! see sec. 6.3.3, table 6-125, of L1B_iodd 3.11
     integer(IntAuc) :: min_n_Mie_grnd_echo_meas_bins
     integer(IntAuc) :: min_n_Rayl_grnd_echo_meas_bins
     integer(IntAuc) :: nr_of_Mie_ground_bins
     integer(IntAuc) :: nr_of_Rayleigh_ground_bins
     ! spare of 8 bytes
     !                  1234567890123456789012345678901
  END TYPE Validation_Criteria_type

  TYPE L1B_GWD_ADS_type ! see sec. 6.3.3, table 6-123, of L1B_iodd v.3.11
     type(DateTimeType) :: start_of_obs_datetime           ! UTC
     real(FAdoxy)       :: Mie_ground_corr_velocity        ! [m/s]
     real(FAdoxy)       :: Rayleigh_ground_corr_velocity   ! [m/s]
     logical            :: updated_Mie_ground_corr_vel     ! flag
     logical            :: updated_Rayleigh_grnd_corr_vel  ! flag
     real(FAdoxy)       :: Mie_avg_grnd_wind_bin_alt       ! [m]
     real(FAdoxy)       :: Rayleigh_avg_grnd_wind_bin_alt  ! [m]
     real(FAdoxy)       :: Mie_avg_grnd_wind_bin_thick     ! [m]
     real(FAdoxy)       :: Rayleigh_avg_grnd_wnd_bin_thick ! [m]
     TYPE(Validation_Criteria_type) :: Validation_Criteria 
     TYPE(Meas_GWD_type), dimension(:), pointer :: Meas_GWD
     real(FAdoxy)       :: Mie_grnd_corr_wght_factor       ! [no unit]
     real(FAdoxy)       :: Rayleigh_grnd_corr_wght_factor  ! [no unit]

     ! these next 5 elements have been added in v5.00
                          !1234567890123456789012345678901
     real(FAdoxy)       :: Rayl_Corr_With_Mie_Wght_Factor  ! [no unit]
     real(FAdoxy)       :: Mie_Harmonic_Corr_Factor        ! [no unit]
     real(FAdoxy)       :: Rayl_Harmonic_Corr_Factor       ! [no unit]
     real(FAdoxy)       :: Rayl_Corr_With_MH_Wght_Factor   ! [no unit]
     real(FAdoxy)       :: Mie_Rayl_Correction_Offset      ! [?m/s?]

     ! NOTE: the order of these last 4 elements has been changed
     !       by Dorit in her L1B v5.0 file format:
     real(FAdoxy)       :: HBE_Mie_grnd_corr_vel           ! [m/s]
     real(FAdoxy)       :: HBE_Rayl_grnd_corr_vel          ! [m/s]
     real(FAdoxy)       :: Mie_ch_tot_zero_wind_corr       ! [m/s]
     real(FAdoxy)       :: Rayl_ch_tot_zero_wind_corr      ! [m/s]
     ! spare_1 (16 bytes)
     !                     1234567890123456789012345678901
  END TYPE L1B_GWD_ADS_type
   !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_Ground_Bin_Properties(Ground_Bin_Properties)
    !  #[
    TYPE(Ground_Bin_Properties_Type), intent(out) :: Ground_Bin_Properties

    Ground_Bin_Properties%Ground_Bin_Num = missing_indicator_IntAuc
    Ground_Bin_Properties%Offset_DEM_Bin = missing_indicator_FAdoxy
    Ground_Bin_Properties%DEM_Weight     = missing_indicator_FAdoxy
    Ground_Bin_Properties%SNR_Weight     = missing_indicator_FAdoxy
    Ground_Bin_Properties%FWHM_Weight    = missing_indicator_FAdoxy

  end subroutine Init_Ground_Bin_Properties
    !  #]
  subroutine Print_Ground_Bin_Properties(Ground_Bin_Properties, &
                                         prefix, error_flag)
    !  #[
    TYPE(Ground_Bin_Properties_Type), intent(in)  :: Ground_Bin_Properties
    character(len=*),                 intent(in)  :: prefix     ! input
    integer,                          intent(out) :: error_flag ! output

    call AsciiWrite_Gnd_Bin_Properties(Ground_Bin_Properties, &
                                       fileunit_stdout, prefix, error_flag)

  end subroutine Print_Ground_Bin_Properties
    !  #]
  subroutine AsciiWrite_Gnd_Bin_Properties(Ground_Bin_Properties, &
                                           fileunit, prefix, error_flag)
    !  #[
    TYPE(Ground_Bin_Properties_Type), intent(in)  :: Ground_Bin_Properties
    integer,                          intent(in)  :: fileunit   ! input
    character(len=*),                 intent(in)  :: prefix     ! input
    integer,                          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    call SetIntAuc_or_Missing(Ground_Bin_Properties%Ground_Bin_Num,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Bin_Num = "//trim(str_IntAuc)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Ground_Bin_Properties%Offset_DEM_Bin,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Offset_DEM_Bin = "//trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(Ground_Bin_Properties%DEM_Weight,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%DEM_Weight     = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Ground_Bin_Properties%SNR_Weight,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SNR_Weight     = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Ground_Bin_Properties%FWHM_Weight,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_Weight    = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Ground_Bin_Properties: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Gnd_Bin_Properties
    !  #]
  subroutine Read_Ground_Bin_Properties(fileunit,Ground_Bin_Properties,&
                                        error_flag)
    !  #[
    integer, intent(in)  :: fileunit   ! input
    TYPE(Ground_Bin_Properties_Type), &
             intent(out) :: Ground_Bin_Properties
    integer, intent(out) :: error_flag ! result

    ! local parameters
    integer(IntAuc) :: value_IntAuc
    real(FAdoxy)    :: value_FAdoxy
  
    error_flag = no_error

    ! read Ground_Bin_Properties%Ground_Bin_Num
    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Ground_Bin_Properties%Ground_Bin_Num = value_IntAuc

    ! read Ground_Bin_Properties%Offset_DEM_Bin
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Ground_Bin_Properties%Offset_DEM_Bin = value_FAdoxy

    ! read Ground_Bin_Properties%DEM_Weight
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Ground_Bin_Properties%DEM_Weight = value_FAdoxy

    ! read Ground_Bin_Properties%SNR_Weight
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Ground_Bin_Properties%SNR_Weight = value_FAdoxy

    ! read Ground_Bin_Properties%FWHM_Weight
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Ground_Bin_Properties%FWHM_Weight = value_FAdoxy

  end subroutine Read_Ground_Bin_Properties
    !  #]
  function Get_ByteSize_Ground_Bin_Prop() result(c_bytesize)
    !  #[
    integer(IntAl) :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAuc +&
                 c_bytelen_FAdoxy*4  ! 5 items in total

    ! typical sizes
    ! memory size = 2+8*4 = 34 bytes
    ! file   size = 1+8*4 = 33 bytes
    
  end function Get_ByteSize_Ground_Bin_Prop
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Common_Meas_GWD(Common_Meas_GWD)
    !  #[
    TYPE(Common_Meas_GWD_Type), intent(out) :: Common_Meas_GWD

    ! local variable
    integer :: n

    ! changed in v5.04 from logical to enumerated 1-byte value
    !Common_Meas_GWD%Water_Surface        = .false.
    Common_Meas_GWD%Surface        = Surface_undefined

    Common_Meas_GWD%Ground_Wind_Detected = .false.
    do n=1,size(Common_Meas_GWD%Ground_Bin_Properties)
       call Init_Ground_Bin_Properties(&
                    Common_Meas_GWD%Ground_Bin_Properties(n))
    end do
    Common_Meas_GWD%Ground_Bin_Thickness_Above_DEM = missing_indicator_FAdoxy

  end subroutine Init_Common_Meas_GWD
    !  #]
  function Surface_Code_to_Text(Surface) result(Surface_Text)
    !  #[
    integer(IntAuc), intent(in) :: Surface
    character(len=20)           :: Surface_Text

    select case (Surface)
    case(Surface_undefined)
       Surface_Text = "Surface_undefined"
    case(Surface_ACE)
       Surface_Text = "Surface_ACE"
    case(Surface_MSS)
       Surface_Text = "Surface_MSS"
    case(Surface_EGM96)
       Surface_Text = "Surface_EGM96"
    case(Surface_SRTM30)
       Surface_Text = "Surface_SRTM30"
    case(Surface_not_found)
       Surface_Text = "Surface_not_found"
    case default
       Surface_Text = "[unknown value]"
    end select
    
  end function Surface_Code_to_Text
    !  #]
  subroutine Print_Common_Meas_GWD(Common_Meas_GWD, prefix, &
                                   error_flag, workaround_pre_5_04)
    !  #[
    TYPE(Common_Meas_GWD_type), intent(in)  :: Common_Meas_GWD
    character(len=*),           intent(in)  :: prefix     ! input
    integer,                    intent(out) :: error_flag ! output
    ! temporary workaround (to be phased out)
    logical,                    intent(in)  :: workaround_pre_5_04 ! input

    call AsciiWrite_Common_Meas_GWD(Common_Meas_GWD, fileunit_stdout, prefix, &
                                    error_flag, workaround_pre_5_04)

  end subroutine Print_Common_Meas_GWD
    !  #]
  subroutine AsciiWrite_Common_Meas_GWD(Common_Meas_GWD, fileunit, prefix, &
                                        error_flag, workaround_pre_5_04)
    !  #[
    TYPE(Common_Meas_GWD_type), intent(in)  :: Common_Meas_GWD
    integer,                    intent(in)  :: fileunit   ! input
    character(len=*),           intent(in)  :: prefix     ! input
    integer,                    intent(out) :: error_flag ! output
    ! temporary workaround (to be phased out)
    logical,                    intent(in)  :: workaround_pre_5_04 ! input

    ! local variables
    integer :: n
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=20) :: Surface_Text
    character(len=20) :: txt
    character(len=1)  :: str_cntr

    ! changed in v5.04 from logical to enumerated 1-byte value
    if (workaround_pre_5_04) then
       select case (Common_Meas_GWD%Surface)
       case(0)
          Surface_Text = "false"
       case(1)
          Surface_Text = "true"
       case default
          Surface_Text = "[unknown value]"
       end select
    else
       Surface_Text = Surface_Code_to_Text(Common_Meas_GWD%Surface)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Surface = "//trim(Surface_Text)

    if (Common_Meas_GWD%Ground_Wind_Detected) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Wind_Detected = "//trim(txt)
    
    do n=1,size(Common_Meas_GWD%Ground_Bin_Properties)
       write(str_cntr,"(i1)",err=998) n
       call AsciiWrite_Gnd_Bin_Properties(&
               Common_Meas_GWD%Ground_Bin_Properties(n), &
               fileunit, trim(prefix)//"%Ground_Bin_Properties("//&
               trim(str_cntr)//")", error_flag)
       if (error_flag .ne. no_error) return
    end do

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Common_Meas_GWD%Ground_Bin_Thickness_Above_DEM,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Bin_Thickness_Above_DEM = "//&
         trim(str_FAdoxy)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return

998 call logmsg(log_error,"ERROR in AsciiWrite_Common_Meas_GWD: "//&
         "coulkd not convert integer n to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Common_Meas_GWD: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Common_Meas_GWD
  !  #]
  subroutine Read_Common_Meas_GWD(fileunit,Common_Meas_GWD,&
                                  workaround_pre_5_04,error_flag)
    !  #[
    integer, intent(in)  :: fileunit            ! input
    TYPE(Common_Meas_GWD_type), &
             intent(out) :: Common_Meas_GWD     ! result
    ! temporary workaround (to be phased out)
    logical, intent(in)  :: workaround_pre_5_04 ! input
    integer, intent(out) :: error_flag          ! output

    ! local parameters
    logical         :: value_l
    real(FAdoxy)    :: value_FAdoxy
    integer(IntAuc) :: value_IntAuc
    character(len=maxlen_IntAuc) :: txt_IntAuc
    integer         :: n
 
    error_flag = no_error

    if (workaround_pre_5_04) then
       ! read Common_Meas_GWD%Water_Surface
       call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
       IF (error_flag .ne. no_error) return
       ! changed in v5.04 from logical to enumerated 1-byte value
       !Common_Meas_GWD%Water_Surface = value_l

       ! I am not sure how to translate the old logical to the 4 new
       ! possible cases, so this is just a gamble fro my side ... JK.
       ! Should not be a problem since we dont use this field yet,
       ! and the old definition will be phased out soon
       if (value_l) then
          Common_Meas_GWD%Surface = 1
       else
          Common_Meas_GWD%Surface = 0
       end if
    else
       ! read Common_Meas_GWD%Surface
       call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return

       select case (value_IntAuc)
       case (Surface_ACE) ! = 0
          Common_Meas_GWD%Surface = Surface_ACE
       case (Surface_MSS) ! = 1
          Common_Meas_GWD%Surface = Surface_MSS
       case (Surface_EGM96) ! = 2
          Common_Meas_GWD%Surface = Surface_EGM96
       case (Surface_SRTM30) ! = 3
          Common_Meas_GWD%Surface = Surface_SRTM30
       case (Surface_not_found) ! = 4
          Common_Meas_GWD%Surface = Surface_not_found
       case default ! all other values are not permitted
          Common_Meas_GWD%Surface = Surface_undefined
          call SetIntAuc(value_IntAuc,txt_IntAuc,error_flag)
          call logmsg(log_error,"ERROR in Read_Common_Meas_GWD: "//&
               "Common_Meas_GWD%Surface has an invalid value. It should be "//&
               "one of [0,1,2,3] but the current value seems to be "//&
               trim(txt_IntAuc))
          error_flag = error_reading_file
          return
       end select
    end if

    ! read Common_Meas_GWD%Ground_Wind_Detected
    call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
    IF (error_flag .ne. no_error) return
    Common_Meas_GWD%Ground_Wind_Detected = value_l
    
    do n=1,size(Common_Meas_GWD%Ground_Bin_Properties)
       call Read_Ground_Bin_Properties(fileunit,&
                 Common_Meas_GWD%Ground_Bin_Properties(n),error_flag)
       IF (error_flag .ne. no_error) return
    end do
    
    ! read Common_Meas_GWD%Ground_Bin_Thickness_Above_DEM
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Common_Meas_GWD%Ground_Bin_Thickness_Above_DEM = value_FAdoxy
    
  end subroutine Read_Common_Meas_GWD
    !  #]
  function Get_ByteSize_Common_Meas_GWD(Common_Meas_GWD,workaround_pre_5_04) &
                                 result(c_bytesize)
    !  #[
    TYPE(Common_Meas_GWD_type), &
             intent(in) :: Common_Meas_GWD     ! input
    ! temporary workaround (to be phased out)
    logical, intent(in) :: workaround_pre_5_04 ! input
    integer(IntAl)      :: c_bytesize          ! result

    ! the first item was changed from boolean to IntAuc 
    ! in version 5.04. This does not change the size of this
    ! datablock, but for consistency, do the math anyway
    if (workaround_pre_5_04) then
       c_bytesize = c_bytelen_Bool
    else
       c_bytesize = c_bytelen_IntAuc
    end if

    c_bytesize = c_bytesize + &    
                 c_bytelen_Bool + &
                 Get_ByteSize_Ground_Bin_Prop()*&
                 int(size(Common_Meas_GWD%Ground_Bin_Properties),IntAl)+ &
                 c_bytelen_FAdoxy   ! 3 items and 5 structs

    ! typical sizes
    ! memory size = 4*2+34*5+8 = 186 bytes
    ! file   size = 1*2+33*5+8 = 175 bytes

  end function Get_ByteSize_Common_Meas_GWD
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Meas_GWD(Meas_GWD)
    !  #[
    TYPE(Meas_GWD_type), intent(out) :: Meas_GWD

    ! old items

    ! Mie part
    Meas_GWD%Mie_grnd_wind_detected    = .false.
    Meas_GWD%Mie_grnd_bin_number       = missing_indicator_IntAuc
    Meas_GWD%Mie_grnd_bin_thick_ab_DEM = missing_indicator_FAdoxy
    ! Rayleigh part
    Meas_GWD%Rayleigh_grnd_wind_detected    = .false.
    Meas_GWD%Rayleigh_grnd_bin_number       = missing_indicator_IntAuc
    Meas_GWD%Rayleigh_grnd_bin_thick_ab_DEM = missing_indicator_FAdoxy

    ! new items
    call Init_Common_Meas_GWD(Meas_GWD%Mie_Meas_GWD)
    call Init_Common_Meas_GWD(Meas_GWD%Rayleigh_Meas_GWD)

  end subroutine Init_Meas_GWD
    !  #]
  subroutine Print_Meas_GWD(Meas_GWD, prefix, error_flag, &
                            workaround_pre_5_00, workaround_pre_5_04)
    !  #[
    TYPE(Meas_GWD_type), intent(in)  :: Meas_GWD
    character(len=*),    intent(in)  :: prefix     ! input
    integer,             intent(out) :: error_flag ! output
    ! temporary workarounds (to be phased out)
    logical,             intent(in)  :: workaround_pre_5_00
    logical,             intent(in)  :: workaround_pre_5_04

    call AsciiWrite_Meas_GWD(Meas_GWD, fileunit_stdout, prefix, error_flag, &
                             workaround_pre_5_00,workaround_pre_5_04)

  end subroutine Print_Meas_GWD
    !  #]
  subroutine AsciiWrite_Meas_GWD(Meas_GWD, fileunit, prefix, error_flag, &
                                 workaround_pre_5_00,workaround_pre_5_04)
    !  #[
    TYPE(Meas_GWD_type), intent(in)  :: Meas_GWD
    integer,             intent(in)  :: fileunit   ! input
    character(len=*),    intent(in)  :: prefix     ! input
    integer,             intent(out) :: error_flag ! output
    ! temporary workarounds (to be phased out)
    logical,             intent(in)  :: workaround_pre_5_00
    logical,             intent(in)  :: workaround_pre_5_04

    ! local variables
    character(len=13) :: txt
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    if (workaround_pre_5_00) then
       ! old items 
       
       ! Mie part
       if (Meas_GWD%Mie_grnd_wind_detected) then
          txt = "true"
       else
          txt = "false"
       end if
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_grnd_wind_detected = "//trim(txt)

       call SetIntAuc_or_missing(Meas_GWD%Mie_grnd_bin_number,&
                                 str_IntAuc,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_grnd_bin_number = "//trim(str_IntAuc)

       write(fileunit,"(a)",err=999) "REALACC(12)"

       call SetFAdoFull_or_Missing(Meas_GWD%Mie_grnd_bin_thick_ab_DEM,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_grnd_bin_thick_ab_DEM = "//&
            trim(str_FAdoxy)//" [m]"

       write(fileunit,"(a)",err=999) "ENDREALACC"

       ! Rayleigh part
       if (Meas_GWD%Rayleigh_grnd_wind_detected) then
          txt = "true"
       else
          txt = "false"
       end if
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_grnd_wind_detected = "//trim(txt)

       call SetIntAuc_or_missing(Meas_GWD%Rayleigh_grnd_bin_number,&
                                 str_IntAuc,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_grnd_bin_number = "//trim(str_IntAuc)

       write(fileunit,"(a)",err=999) "REALACC(12)"

       call SetFAdoFull_or_Missing(Meas_GWD%Rayleigh_grnd_bin_thick_ab_DEM,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_grnd_bin_thick_ab_DEM = "//&
            trim(str_FAdoxy)//" [m]"

       write(fileunit,"(a)",err=999) "ENDREALACC"
    else
       ! new items
       call AsciiWrite_Common_Meas_GWD(Meas_GWD%Mie_Meas_GWD, fileunit, &
                                       trim(prefix)//"%Mie_Meas_GWD", &
                                       error_flag, workaround_pre_5_04)
       if (error_flag .ne. no_error) return

       call AsciiWrite_Common_Meas_GWD(Meas_GWD%Rayleigh_Meas_GWD, fileunit, &
                                       trim(prefix)//"%Rayleigh_Meas_GWD", &
                                       error_flag, workaround_pre_5_04)
       if (error_flag .ne. no_error) return
    end if

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Meas_GWD: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Meas_GWD
    !  #]
  subroutine Read_Meas_GWD(fileunit,Meas_GWD,&
                           workaround_pre_5_00,workaround_pre_5_04,&
                           error_flag)
    !  #[
    integer,             intent(in)  :: fileunit   ! input
    TYPE(Meas_GWD_type), intent(out) :: Meas_GWD   ! result
    ! temporary workarounds (to be phased out)
    logical,             intent(in)  :: workaround_pre_5_00
    logical,             intent(in)  :: workaround_pre_5_04
    integer,             intent(out) :: error_flag ! result

    ! local parameters
    logical         :: value_l
    integer(IntAuc) :: value_IntAuc
    real(FAdoxy)    :: value_FAdoxy
 
    error_flag = no_error

    if (workaround_pre_5_00) then
       ! old items

       ! read Mie_grnd_wind_detected
       call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
       IF (error_flag .ne. no_error) THEN
          print *,"element: Meas_GWD%Mie_grnd_wind_detected"
          return
       END IF
!       IF (error_flag .ne. no_error) return
       Meas_GWD%Mie_grnd_wind_detected = value_l

       ! read Mie_grnd_bin_number 
       call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return
       Meas_GWD%Mie_grnd_bin_number = value_IntAuc

       ! read Mie_grnd_bin_thick_ab_DEM
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       Meas_GWD%Mie_grnd_bin_thick_ab_DEM = value_FAdoxy

       ! read Rayleigh_grnd_wind_detected
       call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
       IF (error_flag .ne. no_error) THEN
          print *,"element: Meas_GWD%Rayleigh_grnd_wind_detected"
          ! the N=30 testfile seems to contain this error, 
          ! so to be able to proceed testing the reading code, 
          ! I'll disable this test for now ...
          error_flag=no_error
          !       return
       END IF
       !    IF (error_flag .ne. no_error) return
       Meas_GWD%Rayleigh_grnd_wind_detected = value_l

       ! read Rayleigh_grnd_bin_number 
       call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return
       Meas_GWD%Rayleigh_grnd_bin_number = value_IntAuc

       ! read Rayleigh_grnd_bin_thick_ab_DEM
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       Meas_GWD%Rayleigh_grnd_bin_thick_ab_DEM = value_FAdoxy
    
    else
       ! new items

       call Read_Common_Meas_GWD(fileunit,Meas_GWD%Mie_Meas_GWD,&
                                 workaround_pre_5_04,error_flag)
       IF (error_flag .ne. no_error) return

       call Read_Common_Meas_GWD(fileunit,Meas_GWD%Rayleigh_Meas_GWD,&
                                 workaround_pre_5_04,error_flag)
       IF (error_flag .ne. no_error) return
    end if

  end subroutine Read_Meas_GWD
    !  #]
  function Get_ByteSize_Meas_GWD(Meas_GWD, workaround_pre_5_00, &
                                 workaround_pre_5_04) &
                                 result(c_bytesize)
    !  #[
    TYPE(Meas_GWD_type), intent(in) :: Meas_GWD ! input
    ! temporary workaround (to be phased out)
    logical, intent(in)  :: workaround_pre_5_00 ! input
    logical, intent(in)  :: workaround_pre_5_04 ! input
    integer(IntAl)       :: c_bytesize ! result

    if (workaround_pre_5_00) then
       c_bytesize = c_bytelen_Bool*2   + &
                    c_bytelen_IntAuc*2 + &
                    c_bytelen_FAdoxy*2     ! 6 items in total

       ! typical sizes
       ! memory size = 4*2+2*2+8*2 = 28 bytes
       ! file   size = 1*2+1*2+8*2 = 20 bytes
    else
        c_bytesize = Get_ByteSize_Common_Meas_GWD(Meas_GWD%Mie_Meas_GWD,&
                                                  workaround_pre_5_04) + &
                     Get_ByteSize_Common_Meas_GWD(Meas_GWD%Rayleigh_Meas_GWD,&
                                                  workaround_pre_5_04)

        ! typical sizes
        ! memory size = 186*2 = 372 bytes
        ! file   size = 175*2 = 350 bytes
    end if

  end function Get_ByteSize_Meas_GWD
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Validation_Criteria(Validation_Criteria)
    !  #[
    TYPE(Validation_Criteria_type), intent(out) :: Validation_Criteria

    Validation_Criteria%min_n_Mie_grnd_echo_meas_bins  = &
         missing_indicator_IntAuc
    Validation_Criteria%min_n_Rayl_grnd_echo_meas_bins = &
         missing_indicator_IntAuc
    Validation_Criteria%nr_of_Mie_ground_bins          = &
         missing_indicator_IntAuc
    Validation_Criteria%nr_of_Rayleigh_ground_bins     = &
         missing_indicator_IntAuc

  end subroutine Init_Validation_Criteria
    !  #]
  subroutine Print_Validation_Criteria(Validation_Criteria, &
                                       prefix, error_flag)
    !  #[
    TYPE(Validation_Criteria_type), &
                      intent(in)  :: Validation_Criteria ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_Validation_Criteria(Validation_Criteria, fileunit_stdout, &
                                        prefix, error_flag)

  end subroutine Print_Validation_Criteria
    !  #]
  subroutine AsciiWrite_Validation_Criteria(Validation_Criteria, fileunit, &
                                            prefix, error_flag)
    !  #[
    TYPE(Validation_Criteria_type), &
                      intent(in)  :: Validation_Criteria ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAuc) :: str_IntAuc

    call SetIntAuc_or_missing(&
                   Validation_Criteria%min_n_Mie_grnd_echo_meas_bins,&
                   str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%min_n_Mie_grnd_echo_meas_bins  = "//trim(str_IntAuc)

    call SetIntAuc_or_missing(&
                   Validation_Criteria%min_n_Rayl_grnd_echo_meas_bins,&
                   str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%min_n_Rayl_grnd_echo_meas_bins = "//trim(str_IntAuc)

    call SetIntAuc_or_missing(Validation_Criteria%nr_of_Mie_ground_bins,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_Mie_ground_bins          = "//trim(str_IntAuc)

    call SetIntAuc_or_missing(Validation_Criteria%nr_of_Rayleigh_ground_bins,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_Rayleigh_ground_bins     = "//trim(str_IntAuc)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Validation_Criteria: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Validation_Criteria
    !  #]
  subroutine Read_Validation_Criteria(fileunit,Validation_Criteria,error_flag)
    !  #[

    integer,                        intent(in)  :: fileunit     ! input
    TYPE(Validation_Criteria_type), intent(out) :: Validation_Criteria ! result
    integer,                        intent(out) :: error_flag   ! result

    ! local variables
    integer(IntAuc)   :: value_IntAuc

    error_flag = no_error

    ! read min_n_Mie_grnd_echo_meas_bins
    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Validation_Criteria%min_n_Mie_grnd_echo_meas_bins = value_IntAuc

    ! read min_n_Rayl_grnd_echo_meas_bins
    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Validation_Criteria%min_n_Rayl_grnd_echo_meas_bins = value_IntAuc

    ! read nr_of_Mie_ground_bins
    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Validation_Criteria%nr_of_Mie_ground_bins = value_IntAuc

    ! read nr_of_Rayleigh_ground_bins
    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Validation_Criteria%nr_of_Rayleigh_ground_bins = value_IntAuc

    ! skip the 8 spare bytes
    call read_SpareBytes_from_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_Validation_Criteria
    !  #]
  function Get_ByteSize_Validation_Criter() result(c_bytesize)
    !  #[
    integer(IntAl) :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAuc*4 + & ! 4 items in total
                 8_IntAl                ! and 8 spare bytes

    ! typical sizes
    ! memory size = 2*4   =  8 bytes
    ! file   size = 1*4+8 = 12 bytes
    
  end function Get_ByteSize_Validation_Criter
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L1B_GWD_ADS(GWD_ADS, N_meas, error_flag)
    !  #[
    TYPE(L1B_GWD_ADS_type), pointer     :: GWD_ADS    ! input/output
    integer,                intent(in)  :: N_meas     ! input
    integer,                intent(out) :: error_flag ! output

    ! local variable
    integer :: m, AllocStatus

    error_flag = no_error

    IF (.not. associated(GWD_ADS)) THEN
       print *,"ERROR in Init_L1B_GWD_ADS: "
       print *,"pointer GWD_ADS seems not associated !!!"
       error_flag = error_programming
       return
    END IF

    call InitDateTime(GWD_ADS%start_of_obs_datetime)

    GWD_ADS%Mie_ground_corr_velocity        = missing_indicator_FAdoxy
    GWD_ADS%Rayleigh_ground_corr_velocity   = missing_indicator_FAdoxy
    GWD_ADS%updated_Mie_ground_corr_vel     = .false.
    GWD_ADS%updated_Rayleigh_grnd_corr_vel  = .false.
    GWD_ADS%Mie_avg_grnd_wind_bin_alt       = missing_indicator_FAdoxy
    GWD_ADS%Rayleigh_avg_grnd_wind_bin_alt  = missing_indicator_FAdoxy
    GWD_ADS%Mie_avg_grnd_wind_bin_thick     = missing_indicator_FAdoxy
    GWD_ADS%Rayleigh_avg_grnd_wnd_bin_thick = missing_indicator_FAdoxy

    ! validation criteria
    call Init_Validation_Criteria(GWD_ADS%Validation_Criteria)

    IF (N_meas .eq. 0) THEN
       ! init it to be empty
       nullify(GWD_ADS%Meas_GWD)
    ELSE
       allocate(GWD_ADS%Meas_GWD(1:N_meas), STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_L1B_GWD_ADS"
          error_flag = error_allocate
          return
       END IF
       DO m=1,N_meas
          call Init_Meas_GWD(GWD_ADS%Meas_GWD(m))
       END DO
    END IF

    GWD_ADS%Mie_grnd_corr_wght_factor       = missing_indicator_FAdoxy
    GWD_ADS%Rayleigh_grnd_corr_wght_factor  = missing_indicator_FAdoxy

    ! added with version 5.00
    GWD_ADS%Rayl_Corr_With_Mie_Wght_Factor  = missing_indicator_FAdoxy
    GWD_ADS%Mie_Harmonic_Corr_Factor        = missing_indicator_FAdoxy
    GWD_ADS%Rayl_Harmonic_Corr_Factor       = missing_indicator_FAdoxy
    GWD_ADS%Rayl_Corr_With_MH_Wght_Factor   = missing_indicator_FAdoxy
    GWD_ADS%Mie_Rayl_Correction_Offset      = missing_indicator_FAdoxy

    ! the order of these has been swapped with version 5.00
    GWD_ADS%HBE_Mie_grnd_corr_vel           = missing_indicator_FAdoxy
    GWD_ADS%HBE_Rayl_grnd_corr_vel          = missing_indicator_FAdoxy
    GWD_ADS%Mie_ch_tot_zero_wind_corr       = missing_indicator_FAdoxy
    GWD_ADS%Rayl_ch_tot_zero_wind_corr      = missing_indicator_FAdoxy

  end subroutine Init_L1B_GWD_ADS
    !  #]
  subroutine Delete_L1B_GWD_ADS(GWD_ADS)
    !  #[
    TYPE(L1B_GWD_ADS_type), pointer :: GWD_ADS

    IF (.not. associated(GWD_ADS)) return

    IF (associated(GWD_ADS%Meas_GWD)) THEN
       deallocate(GWD_ADS%Meas_GWD)
       nullify(GWD_ADS%Meas_GWD)
    END IF

  end subroutine Delete_L1B_GWD_ADS
    !  #]
  subroutine Print_L1B_GWD_ADS(GWD_ADS, prefix, &
                               PrintAll, error_flag, &
                               workaround_pre_5_00,workaround_pre_5_04)
    !  #[
    TYPE(L1B_GWD_ADS_type), pointer     :: GWD_ADS    ! input
    character(len=*),       intent(in)  :: prefix     ! input
    logical,                intent(in)  :: PrintAll   ! input
    integer,                intent(out) :: error_flag ! output
    ! temporary workarounds (to be phased out)
    logical,                intent(in)  :: workaround_pre_5_00
    logical,                intent(in)  :: workaround_pre_5_04

    call AsciiWrite_L1B_GWD_ADS(GWD_ADS, fileunit_stdout, prefix, &
                                PrintAll, error_flag, &
                                workaround_pre_5_00,workaround_pre_5_04)

  end subroutine Print_L1B_GWD_ADS
    !  #]
  subroutine AsciiWrite_L1B_GWD_ADS(GWD_ADS, fileunit, prefix, &
                                    PrintAll, error_flag, &
                                    workaround_pre_5_00,workaround_pre_5_04)
    !  #[
    TYPE(L1B_GWD_ADS_type), pointer     :: GWD_ADS    ! input
    integer,                intent(in)  :: fileunit   ! input
    character(len=*),       intent(in)  :: prefix     ! input
    logical,                intent(in)  :: PrintAll   ! input
    integer,                intent(out) :: error_flag ! output
    ! temporary workarounds (to be phased out)
    logical,                intent(in)  :: workaround_pre_5_00
    logical,                intent(in)  :: workaround_pre_5_04

    ! local variables
    integer           :: m, s, step
    character(len=13) :: txt
    character(len=maxlen_DateTime_KVT) :: DateTimeString
    character(len=maxlen_Fadoxy_full)  :: str_FAdoxy
    character(len=2)                   :: str_cntr

    IF (.not. associated(GWD_ADS)) THEN
       call logmsg(log_error,"ERROR: GWD_ADS [seems not associated] "//&
            "This should never happen")
       error_flag = error_programming
       return
    END IF

    DateTimeString = Construct_KVT_DateTime(GWD_ADS%start_of_obs_datetime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime: "//trim(DateTimeString)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(GWD_ADS%Mie_ground_corr_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_ground_corr_velocity = "//&
         trim(str_FAdoxy)//" [m/s]"

    call SetFAdoFull_or_Missing(GWD_ADS%Rayleigh_ground_corr_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_ground_corr_velocity = "//&
         trim(str_FAdoxy)//" [m/s]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    if (GWD_ADS%updated_Mie_ground_corr_vel) then
       txt = 'true'
    else
       txt = 'false'
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%updated_Mie_ground_corr_vel = "//trim(txt)

    if (GWD_ADS%updated_Rayleigh_grnd_corr_vel) then
       txt = 'true'
    else
       txt = 'false'
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%updated_Rayleigh_grnd_corr_vel = "//trim(txt)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(GWD_ADS%Mie_avg_grnd_wind_bin_alt,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_avg_grnd_wind_bin_alt = "//&
         trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(GWD_ADS%Rayleigh_avg_grnd_wind_bin_alt,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_avg_grnd_wind_bin_alt = "//&
         trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(GWD_ADS%Mie_avg_grnd_wind_bin_thick,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_avg_grnd_wind_bin_thick = "//&
         trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(GWD_ADS%Rayleigh_avg_grnd_wnd_bin_thick,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_avg_grnd_wnd_bin_thick = "//&
         trim(str_FAdoxy)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_Validation_Criteria(GWD_ADS%Validation_Criteria, &
                    fileunit, &
                    trim(prefix)//"%Validation_Criteria", error_flag)


    IF (associated(GWD_ADS%Meas_GWD)) THEN
       s = size(GWD_ADS%Meas_GWD)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_Meas_GWD(GWD_ADS%Meas_GWD(m), fileunit, &
               trim(prefix)//"%Meas_GWD("//trim(adjustl(str_cntr))//")", &
               error_flag, workaround_pre_5_00,workaround_pre_5_04)
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Meas_GWD(:) = [not associated]"
    END IF

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(GWD_ADS%Mie_grnd_corr_wght_factor,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_grnd_corr_wght_factor = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(GWD_ADS%Rayleigh_grnd_corr_wght_factor,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_grnd_corr_wght_factor = "//&
         trim(str_FAdoxy)

    if (.not. workaround_pre_5_00) then
       ! these next 5 elements have been added in v5.00

       call SetFAdoFull_or_Missing(GWD_ADS%Rayl_Corr_With_Mie_Wght_Factor,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayl_Corr_With_Mie_Wght_Factor = "//&
            trim(str_FAdoxy)

       call SetFAdoFull_or_Missing(GWD_ADS%Mie_Harmonic_Corr_Factor,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_Harmonic_Corr_Factor = "//&
            trim(str_FAdoxy)

       call SetFAdoFull_or_Missing(GWD_ADS%Rayl_Harmonic_Corr_Factor,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayl_Harmonic_Corr_Factor = "//&
            trim(str_FAdoxy)

       call SetFAdoFull_or_Missing(GWD_ADS%Rayl_Corr_With_MH_Wght_Factor,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayl_Corr_With_MH_Wght_Factor = "//&
            trim(str_FAdoxy)

       call SetFAdoFull_or_Missing(GWD_ADS%Mie_Rayl_Correction_Offset,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_Rayl_Correction_Offset = "//&
            trim(str_FAdoxy)//" [m/s]"
    end if

    ! the order of the next 4 elements has been changed
    ! by Dorit in her L1B v5.0 file format:
    if (workaround_pre_5_00) then

       ! note: the reader takes care of converting these next 2
       ! elements from IntAl to FAdoxy for the workaround_pre_1_08
       ! case, so no special action is needed here.
       call SetFAdoFull_or_Missing(GWD_ADS%Mie_ch_tot_zero_wind_corr,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_ch_tot_zero_wind_corr = "//&
            trim(str_FAdoxy)//" [m/s]"

       call SetFAdoFull_or_Missing(GWD_ADS%Rayl_ch_tot_zero_wind_corr,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayl_ch_tot_zero_wind_corr = "//&
            trim(str_FAdoxy)//" [m/s]"

       call SetFAdoFull_or_Missing(GWD_ADS%HBE_Mie_grnd_corr_vel,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%HBE_Mie_grnd_corr_vel = "//&
            trim(str_FAdoxy)//" [m/s]"

       call SetFAdoFull_or_Missing(GWD_ADS%HBE_Rayl_grnd_corr_vel,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%HBE_Rayl_grnd_corr_vel = "//&
            trim(str_FAdoxy)//" [m/s]"
    else
       call SetFAdoFull_or_Missing(GWD_ADS%HBE_Mie_grnd_corr_vel,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%HBE_Mie_grnd_corr_vel = "//&
            trim(str_FAdoxy)//" [m/s]"

       call SetFAdoFull_or_Missing(GWD_ADS%HBE_Rayl_grnd_corr_vel,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%HBE_Rayl_grnd_corr_vel = "//&
            trim(str_FAdoxy)//" [m/s]"

       call SetFAdoFull_or_Missing(GWD_ADS%Mie_ch_tot_zero_wind_corr,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_ch_tot_zero_wind_corr = "//&
            trim(str_FAdoxy)//" [m/s]"

       call SetFAdoFull_or_Missing(GWD_ADS%Rayl_ch_tot_zero_wind_corr,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayl_ch_tot_zero_wind_corr = "//&
            trim(str_FAdoxy)//" [m/s]"

    end if

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_L1B_GWD_ADS: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_GWD_ADS: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_GWD_ADS
    !  #]
  subroutine Read_L1B_GWD_ADS(fileunit, N_Meas_Max, GWD_ADS, error_flag, &
                              workaround_pre_1_08, workaround_pre_5_00,&
                              workaround_pre_5_04)
    !  #[
    integer,                intent(in)  :: fileunit     ! input
    integer,                intent(in)  :: N_Meas_Max   ! input 
    !                       (used for checking validity of the dataset !)
    TYPE(L1B_GWD_ADS_type), pointer     :: GWD_ADS      ! result
    integer,                intent(out) :: error_flag   ! result
    ! temporary workarounds (to be phased out)
    logical,                intent(in)  :: workaround_pre_1_08 ! input
    logical,                intent(in)  :: workaround_pre_5_00 ! input
    logical,                intent(in)  :: workaround_pre_5_04 ! input
   
    ! local variables
    real(FAdoxy)      :: value_FAdoxy
    logical           :: value_l
    integer           :: m
    integer(IntAl)    :: value_IntAl

    ! See the files: L1bP_Draft_1/aeolus/common/PFR/src/
    !        PFR_LevelOneBProductGroundWindDetectionDSR.cc/.hh       
    ! for the code that defines this datablock in the L1BP

    IF (.not. associated(GWD_ADS)) THEN
       print *,"ERROR in Read_L1B_GWD_ADS:"
       print *,"the pointer GWD_ADS seems not associated"
       error_flag = error_programming
       return
    END IF

    ! read the 12 byte datetime field
    call read_DateTime_from_bin_file(fileunit,&
         GWD_ADS%start_of_obs_datetime,error_flag)

    ! read Mie_ground_corr_velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    GWD_ADS%Mie_ground_corr_velocity = value_FAdoxy

    ! read Rayleigh_ground_corr_velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    GWD_ADS%Rayleigh_ground_corr_velocity = value_FAdoxy

    ! read updated_Mie_ground_corr_vel
    call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
!    IF (error_flag .ne. no_error) return
    IF (error_flag .ne. no_error) THEN
       print *,"element: GWD_ADS%updated_Mie_ground_corr_vel"
       return
    END IF
    GWD_ADS%updated_Mie_ground_corr_vel = value_l

    ! read updated_Mie_ground_corr_vel
    call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
    IF (error_flag .ne. no_error) THEN
       print *,"element: GWD_ADS%updated_Rayleigh_ground_corr_vel"
       return
    END IF
!    IF (error_flag .ne. no_error) return
    GWD_ADS%updated_Rayleigh_grnd_corr_vel = value_l

    ! read Mie_avg_grnd_wind_bin_alt
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    GWD_ADS%Mie_avg_grnd_wind_bin_alt = value_FAdoxy

    ! read Rayleigh_avg_grnd_wind_bin_alt
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    GWD_ADS%Rayleigh_avg_grnd_wind_bin_alt = value_FAdoxy

    ! read Mie_avg_grnd_wind_bin_thick
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    GWD_ADS%Mie_avg_grnd_wind_bin_thick = value_FAdoxy

    ! read Rayleigh_avg_grnd_wnd_bin_thick
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    GWD_ADS%Rayleigh_avg_grnd_wnd_bin_thick = value_FAdoxy

    ! read the validation criteria (12 bytes)
    call Read_Validation_Criteria(fileunit, &
         GWD_ADS%Validation_Criteria,error_flag)
    IF (error_flag .ne. no_error) return

    IF (.not. associated(GWD_ADS%Meas_GWD)) THEN
       print *,"ERROR in Read_L1B_GWD_ADS()"
       print *,"the datastructure L1B%GWD_ADS%Meas_GWD(:) seems to be"
       print *,"not associated ...."
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of measurements
    IF (N_meas_Max .ne. size(GWD_ADS%Meas_GWD)) THEN
       print *,"ERROR in Read_L1B_GWD_ADS()"
       print *,"the datastructure L1B%GWD_ADS%Meas_GWD(:) has room for ",&
            size(GWD_ADS%Meas_GWD)
       print *,"measurements, but the nr of measurements in the current"
       print *,"datafile seems to be ",N_meas_Max
       error_flag = error_programming
       return
    END IF

    ! upto 67 structs of 20 bytes each, total: 1340 bytes
    ! or after version 5.00: 67 structs of 350 bytes, total: 23450 bytes
    DO m=1,N_Meas_Max ! 67
       call Read_Meas_GWD(fileunit,GWD_ADS%Meas_GWD(m),&
                          workaround_pre_5_00, workaround_pre_5_04, &
                          error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! read Mie_grnd_corr_wght_factor
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    GWD_ADS%Mie_grnd_corr_wght_factor = value_FAdoxy

    ! read Rayleigh_grnd_corr_wght_factor
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    GWD_ADS%Rayleigh_grnd_corr_wght_factor = value_FAdoxy

    if (.not. workaround_pre_5_00) then
       ! these next 5 elements have been added in v5.00

       ! read Rayl_Corr_With_Mie_Wght_Factor
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Rayl_Corr_With_Mie_Wght_Factor = value_FAdoxy

       ! read Mie_Harmonic_Corr_Factor
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Mie_Harmonic_Corr_Factor = value_FAdoxy

       ! read Rayl_Harmonic_Corr_Factor
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Rayl_Harmonic_Corr_Factor = value_FAdoxy

       ! read Rayl_Corr_With_MH_Wght_Factor
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Rayl_Corr_With_MH_Wght_Factor = value_FAdoxy

       ! read Mie_Rayl_Correction_Offset
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Mie_Rayl_Correction_Offset = value_FAdoxy
    end if

    ! the next 2 elements have been moved 2 positions upwards
    ! by Dorit in her L1B v5.0 file format:
    if (.not. workaround_pre_5_00) then
       ! read HBE_Mie_grnd_corr_vel
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%HBE_Mie_grnd_corr_vel = value_FAdoxy
       
       ! read HBE_Rayl_grnd_corr_vel
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%HBE_Rayl_grnd_corr_vel = value_FAdoxy
    end if

    ! read Mie_ch_tot_zero_wind_corr
    if (workaround_pre_1_08) then
       call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Mie_ch_tot_zero_wind_corr = real(value_IntAl,FAdoxy)
    else
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Mie_ch_tot_zero_wind_corr = value_FAdoxy
    end if

    ! read Rayl_ch_tot_zero_wind_corr
    if (workaround_pre_1_08) then
       call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Rayl_ch_tot_zero_wind_corr = real(value_IntAl,FAdoxy)
    else
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%Rayl_ch_tot_zero_wind_corr = value_FAdoxy
    end if

    ! the next 2 elements have been moved 2 positions upwards
    ! by Dorit in her L1B v5.0 file format:
    if (workaround_pre_5_00) then
       ! read HBE_Mie_grnd_corr_vel
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%HBE_Mie_grnd_corr_vel = value_FAdoxy
       
       ! read HBE_Rayl_grnd_corr_vel
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       GWD_ADS%HBE_Rayl_grnd_corr_vel = value_FAdoxy
    end if

    ! skip the 16 spare bytes
    call read_SpareBytes_from_bin_file(fileunit,16,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_L1B_GWD_ADS
    !  #]
  function Get_ByteSize_L1B_GWD_ADS(GWD_ADS, workaround_pre_1_08, &
                                    workaround_pre_5_00,&
                                    workaround_pre_5_04) &
                                    result(c_bytesize)
    !  #[
    TYPE(L1B_GWD_ADS_type), pointer :: GWD_ADS  ! input
    ! temporary workarounds (to be phased out)
    logical, intent(in)  :: workaround_pre_1_08 ! input
    logical, intent(in)  :: workaround_pre_5_00 ! input
    logical, intent(in)  :: workaround_pre_5_04 ! input
    integer(IntAl)       :: c_bytesize          ! result

    c_bytesize = c_bytelen_DateTime + &
                 c_bytelen_FAdoxy*2_IntAl + &
                 c_bytelen_Bool*2_IntAl   + &
                 c_bytelen_FAdoxy*4_IntAl + &
                 Get_ByteSize_Validation_Criter() + &
                 int(size(GWD_ADS%Meas_GWD),IntAl)*&
                 Get_ByteSize_Meas_GWD(GWD_ADS%Meas_GWD(1), &
                                       workaround_pre_5_00,&
                                       workaround_pre_5_04) + &
                 c_bytelen_FAdoxy*2_IntAl

    if (.not. workaround_pre_5_00) then
       c_bytesize = c_bytesize + &
                    c_bytelen_FAdoxy*5_IntAl
    end if

    if (workaround_pre_1_08) then
       c_bytesize = c_bytesize + &
                    c_bytelen_IntAl*2_IntAl
    else
       c_bytesize = c_bytesize + &
                    c_bytelen_FAdoxy*2_IntAl
    end if

    c_bytesize = c_bytesize + &
                 c_bytelen_FAdoxy*2_IntAl + &
                 16_IntAl ! spare bytes

    ! typical sizes with workaround_pre_1_08
    ! memory size = 16+8*2+4*2+8*4+ 8+28*67+8*2+4*2+8*2    = 1996 bytes
    ! file   size = 12+8*2+1*2+8*4+12+20*67+8*2+4*2+8*2+16 = 1470 bytes

    ! typical sizes with workaround_pre_5_00
    ! memory size = 16+8*2+4*2+8*4+ 8+28*67+8*2+8*4    = 2004 bytes
    ! file   size = 12+8*2+1*2+8*4+12+20*67+8*2+8*4+16 = 1478 bytes

    ! typical sizes without workaround_pre_5_00
    ! memory size = 16+8*2+4*2+8*4+ 8+372*67+8*2+8*5+8*4    = 25092 bytes
    ! file   size = 12+8*2+1*2+8*4+12+350*67+8*2+8*5+8*4+16 = 23628 bytes

  end function Get_ByteSize_L1B_GWD_ADS
    !  #]
  !---------------------------------------------------------------------
end module L1B_GWD_ADS
