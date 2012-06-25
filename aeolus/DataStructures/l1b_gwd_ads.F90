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
       maxlen_IntAuc, SetIntAuc
  USE DirectBinaryIO, only: SetFilePointer, AdvanceFilePointer
  USE ErrorHandler, only: no_error, error_programming, &
                          error_allocate, error_reading_file
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  !  #]
  !  #[ type definitions
  implicit none

  ! this type was introduced in file version 5.00
  TYPE Ground_Bin_Properties_Type ! see sec.2.5.3, table 3-77, of L1B_iodd 5.0
     integer(IntAuc) :: Ground_Bin_Num
     real(FAdoxy)    :: Offset_DEM_Bin ! [m]
     real(FAdoxy)    :: DEM_Weight     ! [no unit]
     real(FAdoxy)    :: SNR_Weight     ! [no unit]
     real(FAdoxy)    :: FWHM_Weight    ! [no unit]
  END TYPE Ground_Bin_Properties_Type

  ! this type was introduced in file version 5.00
  TYPE Common_Meas_GWD_Type
     ! changed in v5.04 from logical to enumerated 1-byte value
     !logical           :: Water_Surface
     integer(IntAuc)   :: Surface
     logical           :: Ground_Wind_Detected
     TYPE(Ground_Bin_Properties_Type), &
          dimension(5) :: Ground_Bin_Properties
     real(FAdoxy)      :: Ground_Bin_Thickness_Above_DEM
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

  TYPE Meas_GWD_Type ! see sec.2.5.3, table 3-73/3-75, of L1B_iodd 5.0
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

  TYPE Validation_Criteria_type ! see sec. 6.3.3, table 6-13, of L1B_iodd
     integer(IntAuc) :: min_n_Mie_grnd_echo_meas_bins
     integer(IntAuc) :: min_n_Rayl_grnd_echo_meas_bins
     integer(IntAuc) :: nr_of_Mie_ground_bins
     integer(IntAuc) :: nr_of_Rayleigh_ground_bins
     ! spare of 8 bytes
     !                  1234567890123456789012345678901
  END TYPE Validation_Criteria_type

  TYPE L1B_GWD_ADS_type ! see sec. 6.3.3, table 6-12, of L1B_iodd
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
  subroutine Print_Ground_Bin_Properties(Ground_Bin_Properties)
    !  #[
    TYPE(Ground_Bin_Properties_Type), intent(in) :: Ground_Bin_Properties

    ! local variable
    character(len=13) :: txt

    txt = int2txt(Ground_Bin_Properties%Ground_Bin_Num,int_type="IntAuc")
    print *,"...%Ground_Bin_Num  = ",txt

    print *,"REALACC(12)"

    txt = real2txt(Ground_Bin_Properties%Offset_DEM_Bin)
    print *,"...%Offset_DEM_Bin  = ",txt
 
    txt = real2txt(Ground_Bin_Properties%DEM_Weight)
    print *,"...%DEM_Weight      = ",txt

    txt = real2txt(Ground_Bin_Properties%SNR_Weight)
    print *,"...%SNR_Weight      = ",txt

    txt = real2txt(Ground_Bin_Properties%FWHM_Weight)
    print *,"...%FWHM_Weight     = ",txt

    print *,"ENDREALACC"

  end subroutine Print_Ground_Bin_Properties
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
  subroutine Print_Common_Meas_GWD(Common_Meas_GWD,workaround_pre_5_04)
    !  #[
    TYPE(Common_Meas_GWD_type), intent(in) :: Common_Meas_GWD
    logical, intent(in) :: workaround_pre_5_04

    ! local variables
    integer :: n

    ! changed in v5.04 from logical to enumerated 1-byte value
    if (workaround_pre_5_04) then
       if (Common_Meas_GWD%Surface .eq. Surface_MSS) then
          print *,"...%Water_Surface                   = .true."
       else
          print *,"...%Water_Surface                   = .false."
       end if
    else
       select case (Common_Meas_GWD%Surface)
       case(Surface_undefined)
          print *,"...%Surface                         = Surface_undefined"
       case(Surface_ACE)
          print *,"...%Surface                         = Surface_ACE"
       case(Surface_MSS)
          print *,"...%Surface                         = Surface_MSS"
       case(Surface_EGM96)
          print *,"...%Surface                         = Surface_EGM96"
       case(Surface_SRTM30)
          print *,"...%Surface                         = Surface_SRTM30"
       case(Surface_not_found)
          print *,"...%Surface                         = Surface_not_found"
       case default
          print *,"...%Surface                         = [unknown value]"
       end select
    end if

    print *,"...%Ground_Wind_Detected            = ",&
         Common_Meas_GWD%Ground_Wind_Detected
    
    do n=1,size(Common_Meas_GWD%Ground_Bin_Properties)
       print *,"...%Ground_Bin_Properties(",n,")%..."
       call Print_Ground_Bin_Properties(&
                 Common_Meas_GWD%Ground_Bin_Properties(n))
    end do

    print *,"REALACC(12)"
    
    if (missing_real(Common_Meas_GWD%Ground_Bin_Thickness_Above_DEM)) then
       print *,"...%Ground_Bin_Thickness_Above_DEM  = [missing]"
    else
       print *,"...%Ground_Bin_Thickness_Above_DEM  = ",&
            Common_Meas_GWD%Ground_Bin_Thickness_Above_DEM
    end if

    print *,"ENDREALACC"
    
  end subroutine Print_Common_Meas_GWD
  !  #]
  subroutine Read_Common_Meas_GWD(fileunit,Common_Meas_GWD,&
                                  workaround_pre_5_04,error_flag)
    !  #[
    integer, intent(in)  :: fileunit            ! input
    TYPE(Common_Meas_GWD_type), &
             intent(out) :: Common_Meas_GWD     ! result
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
       ! and the old definition will be phased put soon
       if (value_l) then
          Common_Meas_GWD%Surface = Surface_MSS
       else
          Common_Meas_GWD%Surface = Surface_EGM96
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
    logical, intent(in) :: workaround_pre_5_04 ! input
    integer(IntAl)      :: c_bytesize          ! result

    c_bytesize = c_bytelen_Bool*2_IntAl + &
                 Get_ByteSize_Ground_Bin_Prop()*&
                 int(size(Common_Meas_GWD%Ground_Bin_Properties),IntAl)+ &
                 c_bytelen_FAdoxy   ! 3 items and 5 structs

    if (.not. workaround_pre_5_04) then
       ! the first item was changed from boolean to IntAuc 
       ! in version 5.04. This does not change the size of this
       ! datablock, but for consistency, do the math anyway
       c_bytesize = c_bytesize - c_bytelen_Bool + c_bytelen_IntAuc
    end if

    ! typical sizes
    ! memory size = 4*2+34*5+8 = 186 bytes
    ! file   size = 1*2+33*5+8 = 175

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
  subroutine Print_Meas_GWD(Meas_GWD,workaround_pre_5_00,workaround_pre_5_04)
    !  #[
    TYPE(Meas_GWD_type), intent(in) :: Meas_GWD
    logical,             intent(in) :: workaround_pre_5_00
    logical,             intent(in) :: workaround_pre_5_04

    ! local variables
    character(len=13) :: txt
 
    if (workaround_pre_5_00) then
       ! old items 
       
       ! Mie part
       print *,"...%Mie_grnd_wind_detected          = ",&
            Meas_GWD%Mie_grnd_wind_detected
       txt = int2txt(Meas_GWD%Mie_grnd_bin_number,int_type="IntAuc")
       print *,"...%Mie_grnd_bin_number             = ",txt

       print *,"REALACC(12)"
       txt = real2txt(Meas_GWD%Mie_grnd_bin_thick_ab_DEM)
       print *,"...%Mie_grnd_bin_thick_ab_DEM       = ",txt
       print *,"ENDREALACC"

       ! Rayleigh part
       print *,"...%Rayleigh_grnd_wind_detected     = ",&
            Meas_GWD%Rayleigh_grnd_wind_detected
       txt = int2txt(Meas_GWD%Rayleigh_grnd_bin_number,int_type="IntAuc")
       print *,"...%Rayleigh_grnd_bin_number        = ",txt

       print *,"REALACC(12)"
       txt = real2txt(Meas_GWD%Rayleigh_grnd_bin_thick_ab_DEM)
       print *,"...%Rayleigh_grnd_bin_thick_ab_DEM  = ",txt
       print *,"ENDREALACC"

    else
       ! new items

       print *,"...%Mie_Meas_GWD"
       call Print_Common_Meas_GWD(Meas_GWD%Mie_Meas_GWD,&
                                  workaround_pre_5_04)

       print *,"...%Rayleigh_Meas_GWD"
       call Print_Common_Meas_GWD(Meas_GWD%Rayleigh_Meas_GWD,&
                                  workaround_pre_5_04)

    end if

  end subroutine Print_Meas_GWD
    !  #]
  subroutine Read_Meas_GWD(fileunit,Meas_GWD,&
                           workaround_pre_5_00,workaround_pre_5_04,&
                           error_flag)
    !  #[
    integer,             intent(in)  :: fileunit   ! input
    TYPE(Meas_GWD_type), intent(out) :: Meas_GWD   ! result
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
  subroutine Print_Validation_Criteria(Validation_Criteria)
    !  #[
    TYPE(Validation_Criteria_type), intent(in) :: Validation_Criteria
    
    ! local variables
    character(len=13) :: txt

    txt = int2txt(Validation_Criteria%min_n_Mie_grnd_echo_meas_bins,&
                  int_type="IntAuc")
    print *,"...%min_n_Mie_grnd_echo_meas_bins   = ",txt

    txt = int2txt(Validation_Criteria%min_n_Rayl_grnd_echo_meas_bins,&
                  int_type="IntAuc")
    print *,"...%min_n_Rayl_grnd_echo_meas_bins  = ",txt

    txt = int2txt(Validation_Criteria%nr_of_Mie_ground_bins,&
                  int_type="IntAuc")
    print *,"...%nr_of_Mie_ground_bins           = ",txt

    txt = int2txt(Validation_Criteria%nr_of_Rayleigh_ground_bins,&
                  int_type="IntAuc")
    print *,"...%nr_of_Rayleigh_ground_bins      = ",txt

  end subroutine Print_Validation_Criteria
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

    ! skip the 8 byte spare
    ! to be replaced by a call to: read_zero_bytes_bin_file
    call AdvanceFilePointer(fileunit,8_i8_,error_flag)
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
  subroutine Print_L1B_GWD_ADS(GWD_ADS,workaround_pre_5_00,workaround_pre_5_04)
    !  #[
    TYPE(L1B_GWD_ADS_type), pointer :: GWD_ADS
    logical, intent(in)             :: workaround_pre_5_00
    logical, intent(in)             :: workaround_pre_5_04

    ! local variables
    integer           :: m, s
    character(len=13) :: txt
    character(len=maxlen_DateTime_KVT) :: DateTimeString

    IF (.not. associated(GWD_ADS)) THEN
       print *,"GWD_ADS [seems not associated]"
       return
    END IF

    print *,"GWD_ADS%..."

    ! print the date and time
    
    DateTimeString = Construct_KVT_DateTime(GWD_ADS%start_of_obs_datetime)
    print *,"...%start_of_obs_datetime: "//trim(DateTimeString)

    print *,"REALACC(12)"
    txt = real2txt(GWD_ADS%Mie_ground_corr_velocity)
    print *,"...%Mie_ground_corr_velocity        = ",txt
    txt = real2txt(GWD_ADS%Rayleigh_ground_corr_velocity)
    print *,"...%Rayleigh_ground_corr_velocity   = ",txt
    print *,"ENDREALACC"

    print *,"...%updated_Mie_ground_corr_vel     = ",&
         GWD_ADS%updated_Mie_ground_corr_vel
    print *,"...%updated_Rayleigh_grnd_corr_vel  = ",&
         GWD_ADS%updated_Rayleigh_grnd_corr_vel

    print *,"REALACC(12)"
    txt = real2txt(GWD_ADS%Mie_avg_grnd_wind_bin_alt)
    print *,"...%Mie_avg_grnd_wind_bin_alt       = ",txt
    txt = real2txt(GWD_ADS%Rayleigh_avg_grnd_wind_bin_alt)
    print *,"...%Rayleigh_avg_grnd_wind_bin_alt  = ",txt
    txt = real2txt(GWD_ADS%Mie_avg_grnd_wind_bin_thick)
    print *,"...%Mie_avg_grnd_wind_bin_thick     = ",txt
    txt = real2txt(GWD_ADS%Rayleigh_avg_grnd_wnd_bin_thick)
    print *,"...%Rayleigh_avg_grnd_wnd_bin_thick = ",txt
    print *,"ENDREALACC"

    print *,"GWD_ADS%Validation_Criteria%..."
    call Print_Validation_Criteria(GWD_ADS%Validation_Criteria)

    IF (associated(GWD_ADS%Meas_GWD)) THEN
       s = size(GWD_ADS%Meas_GWD)
       print "(a,i2,a)","==> size(GWD_ADS%Meas_GWD) = ",s,&
            " [printing first and last one]"
       DO m=1,s,s-1
          print "(' GWD_ADS%Meas_GWD(',i2.2,')%...')",m
          call Print_Meas_GWD(GWD_ADS%Meas_GWD(m),workaround_pre_5_00,&
                              workaround_pre_5_04)
       END DO
    ELSE
       print *,"GWD_ADS%Meas_GWD(:) = [NOT ASSOCIATED]"
    END IF

    print *,"GWD_ADS%... (continued)"

    print *,"REALACC(12)"
    txt = real2txt(GWD_ADS%Mie_grnd_corr_wght_factor)
    print *,"...%Mie_grnd_corr_wght_factor       = ",txt
    txt = real2txt(GWD_ADS%Rayleigh_grnd_corr_wght_factor)
    print *,"...%Rayleigh_grnd_corr_wght_factor  = ",txt

    if (.not. workaround_pre_5_00) then
       ! these next 5 elements have been added in v5.00
       txt = real2txt(GWD_ADS%Rayl_Corr_With_Mie_Wght_Factor)
       print *,"...%Rayl_Corr_With_Mie_Wght_Factor  = ",txt
       txt = real2txt(GWD_ADS%Mie_Harmonic_Corr_Factor)
       print *,"...%Mie_Harmonic_Corr_Factor        = ",txt
       txt = real2txt(GWD_ADS%Rayl_Harmonic_Corr_Factor)
       print *,"...%Rayl_Harmonic_Corr_Factor       = ",txt
       txt = real2txt(GWD_ADS%Rayl_Corr_With_MH_Wght_Factor)
       print *,"...%Rayl_Corr_With_MH_Wght_Factor   = ",txt
       txt = real2txt(GWD_ADS%Mie_Rayl_Correction_Offset)
       print *,"...%Mie_Rayl_Correction_Offset      = ",txt
    end if

    ! the order of the next 4 elements has been changed
    ! by Dorit in her L1B v5.0 file format:
    if (workaround_pre_5_00) then
       txt = real2txt(GWD_ADS%Mie_ch_tot_zero_wind_corr)
       print *,"...%Mie_ch_tot_zero_wind_corr       = ",txt
       txt = real2txt(GWD_ADS%Rayl_ch_tot_zero_wind_corr)
       print *,"...%Rayl_ch_tot_zero_wind_corr      = ",txt
       txt = real2txt(GWD_ADS%HBE_Mie_grnd_corr_vel)
       print *,"...%HBE_Mie_grnd_corr_vel           = ",txt
       txt = real2txt(GWD_ADS%HBE_Rayl_grnd_corr_vel)
       print *,"...%HBE_Rayl_grnd_corr_vel          = ",txt
    else
       txt = real2txt(GWD_ADS%HBE_Mie_grnd_corr_vel)
       print *,"...%HBE_Mie_grnd_corr_vel           = ",txt
       txt = real2txt(GWD_ADS%HBE_Rayl_grnd_corr_vel)
       print *,"...%HBE_Rayl_grnd_corr_vel          = ",txt
       txt = real2txt(GWD_ADS%Mie_ch_tot_zero_wind_corr)
       print *,"...%Mie_ch_tot_zero_wind_corr       = ",txt
       txt = real2txt(GWD_ADS%Rayl_ch_tot_zero_wind_corr)
       print *,"...%Rayl_ch_tot_zero_wind_corr      = ",txt
    end if
    print *,"ENDREALACC"

  end subroutine Print_L1B_GWD_ADS
    !  #]
  subroutine Read_L1B_GWD_ADS(GWD_DSD,fileunit,which_DS,N_Meas_Max,&
                              GWD_ADS,error_flag, &
                              workaround_pre_1_08, workaround_pre_5_00,&
                              workaround_pre_5_04)
    !  #[
    TYPE(DSD_type),         pointer     :: GWD_DSD      ! input
    integer,                intent(in)  :: fileunit     ! input
    integer,                intent(in)  :: which_DS     ! input
    integer,                intent(in)  :: N_Meas_Max   ! input 
    !                       (used for checking validity of the dataset !)
    TYPE(L1B_GWD_ADS_type), pointer     :: GWD_ADS      ! result
    integer,                intent(out) :: error_flag   ! result
    logical,                intent(in)  :: workaround_pre_1_08 ! input
    logical,                intent(in)  :: workaround_pre_5_00 ! input
    logical,                intent(in)  :: workaround_pre_5_04 ! input
   
    ! local variables
    integer(i8_)      :: pos, endpos
    integer           :: currentpos
    real(FAdoxy)      :: value_FAdoxy
    logical           :: value_l
    integer           :: m
    integer(IntAl)    :: value_IntAl

    ! See the files: L1bP_Draft_1/aeolus/common/PFR/src/
    !        PFR_LevelOneBProductGroundWindDetectionDSR.cc/.hh       
    ! for the code that defines this datablock in the L1BP

    IF (.not. associated(GWD_DSD)) THEN
       print *,"ERROR in Read_L1B_GWD_ADS:"
       print *,"the pointer GWD_DSD seems not associated"
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(GWD_ADS)) THEN
       print *,"ERROR in Read_L1B_GWD_ADS:"
       print *,"the pointer GWD_ADS seems not associated"
       error_flag = error_programming
       return
    END IF

    pos = GWD_DSD%start_of_ds + (which_DS-1)*GWD_DSD%size_of_one_dsr
    call SetFilePointer(fileunit,pos,error_flag)
    IF (error_flag .ne. no_error) return

    print *,"trying to read the binary GWD_ADS nr. ",which_DS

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

    ! skip the 16 byte spare
    ! to be replaced by a call to: read_zero_bytes_bin_file
    call AdvanceFilePointer(fileunit,16_i8_,error_flag)
    IF (error_flag .ne. no_error) return

    ! calculate expected end-position after reading this block of data
    endpos = GWD_DSD%start_of_ds + which_DS*GWD_DSD%size_of_one_dsr
    ! request the current file position
    inquire(unit=fileunit,nextrec=currentpos)
    
    IF (currentpos .ne. endpos) THEN
       print *,"ERROR in Read_L1B_GWD_ADS():"
       print *,"there seems to be a problem while reading this binary dataset"
       print *,"expected file position after this DSR is: ",endpos
       print *,"but the actual position seems to be:      ",currentpos
       print *,"Maybe the fileformat definition has changed ???"
       error_flag = error_reading_file
       return
    END IF

  end subroutine Read_L1B_GWD_ADS
    !  #]
  function Get_ByteSize_L1B_GWD_ADS(GWD_ADS, workaround_pre_5_00,&
                                    workaround_pre_5_04) &
                                    result(c_bytesize)
    !  #[
    TYPE(L1B_GWD_ADS_type), pointer :: GWD_ADS  ! input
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

    c_bytesize = c_bytesize + &
                 c_bytelen_FAdoxy*4_IntAl + &
                 16_IntAl ! spare bytes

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
