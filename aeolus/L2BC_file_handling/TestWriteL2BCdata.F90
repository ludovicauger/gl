program TestWriteL2BCdata
  !  #[ Documentation
  !     a test program for the WriteL2BCdata module
  !     written by: J. de Kloe (KNMI)
  !     created:     02-09-2005
  !
  ! Modifications:
  !   11-Oct-2005 J. de Kloe  MPH/SPH improved.
  !   01-Dec-2005 P. Poli     Interfaced with WriteL2Bfile
  !   19-Dec-2005 J. de Kloe  small correction on the allocatable array
  !   11-Jan-2006 J. de Kloe  removed a not used USE statement
  !   12-May-2006 D. Tan      Null use of ParKind1 module
  !   25-Oct-2006 D. Tan      introduce L2C_flag
  !   15-Mar-2007 J. de Kloe  removed use of SummaryVars
  !   15-Mar-2007 J. de Kloe  added option to test with N_Obs_* = 0
  !   16-Mar-2007 J. de Kloe  added option to generate a product file
  !                           without any datasets in it
  !   19-Mar-2007 J. de Kloe  reduced some numbers to limit the size of
  !                           the testfiles. (*.TXT file reduced from 62MB
  !                           to 1.1 MB !!!)
  !   27-Mar-2007 J. de Kloe  added -200BRC commandline option to allow
  !                           generation of a 200 BRC testfile
  !   28-Mar-2007 D. Tan      Pass L2C_Flag to Fill_L2BC_SPH.
  !                           Increase "actual" values for 200BRC file.
  !   04-Apr-2007 J. de Kloe  clean up of USE FixedHeader
  !   07-Jun-2007 J. de Kloe  added two int() calls convert int types
  !   13-Jun-2007 J. de Kloe  adapted to changed parameterlist of the
  !                           WriteL2BCfile routine
  !   30-Jul-2007 J. de Kloe  adapt to changed interface of Fill_FH_Items
  !   30-Jul-2007 J. de Kloe  adapted to changed Fill_L2BC_MPH routine
  !   03-Sep-2007 P. Poli     introduce L2BC_Headers, change L2BC_DataType 
  !                           to L2BC_BRC_DataType and L2BC_HDR_DataType
  !   10-Oct-2007 J. de Kloe  adapted to use FH_Default_Fields
  !   18-Oct-2007 J. de Kloe  adapted to use MPH_Default_Fields
  !   14-Nov-2007 J. de Kloe  made timestep 8 bytes and subtracted a 
  !                           millisecond to make the result more portable
  !   07-Dec-2007 J. de Kloe  adapted to changed FH/MPH interface
  !   16-Jan-2008 J. de Kloe  phase out integer kind i_
  !   25-Feb-2008 J. de Kloe  corrected filling of mph%ref_doc field
  !   26-Feb-2008 D. Tan      modified  filling of mph%ref_doc,
  !                           more comments
  !   12-Mar-2008 J. de Kloe  adapted to changed interface of DirectBinaryIO
  !   15-Jun-2009 J. de Kloe  added an initialisation to prevent a warning
  !                           for the gfortran compiler
  !   30-Mar-2011 J. de Kloe  set log level to debug
  !   30-Mar-2011 J. de Kloe  phase out use of Empty_L2BC_BinaryDatasets
  !   06-Apr-2011 J. de Kloe  remove some unused 'use' references
  !   01-Sep-2011 J. de Kloe  adapted to interface changes
  !   21-Sep-2011 J. de Kloe  phase out the last few warmup related fields
  !                           and rework M_Meas/N_meas handling
  !   22-Sep-2011 J. de Kloe  adapt to 64-bit default integers
  !   15-Nov-2011 J. de Kloe  fill N_Meas_in_group fields
  !   24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  !   28-Feb-2012 J. de Kloe  adapted to reorganised L2B format
  !   01-Mar-2012 J. de Kloe  make compatible to 8-byte default integers
  !   15-Mar-2012 J. de Kloe  adapt to changes in Fill_L2BC_SPH
  !   18-Apr-2012 J. de Kloe  update to the new CM situation
  !   19-Apr-2012 J. de Kloe  add proper L2C_flag handling
  !   02-Nov-2012 J. de Kloe  remove unused use imports
  !   27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !   04-Nov-2014 J. de Kloe  adapt to new baseline field in mph
  !
  !  #]
  !  #[ Modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2BC_DS_Settings, only:   Set_Default_L2BCds_Settings, &
                                Get_Cmdline_Options_L2BCds,  &
                                Print_L2BCds_Settings, &
                                set_L2BC_string
  USE L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType, &
       Init_L2BC_HDR_DataStructure, Init_L2BC_BRC_DataStructure, &
       Allocate_L2BC_BRC_DataStructure, Delete_L2BC_HDR_DataStructure, &
       Delete_L2BC_BRC_DataStructure, &
       GetStatisticsL2BMie, GetStatisticsL2CMie, &
       GetStatisticsL2BRayleigh, GetStatisticsL2CRayleigh, &
       Fill_L2BC_FH, Fill_Remaining_L2BC_MPH_Items, &
       Fill_L2B_SPH, Fill_L2C_SPH, &
       Print_L2B_Rayleigh_hlos_profile, &
       Print_L2B_Mie_hlos_profile
  USE FixedHeader,  only: systemstr_LOCAL_MET_INST, &
                          maxlen_system, maxlen_creator, &
                          maxlen_creator_version, maxlen_notes, &
                          maxlen_file_class, maxlen_file_description, &
                          maxlen_file_version
  USE MainProductHeader, only: maxlen_Software_Ver, maxlen_Baseline
  USE WriteL2BCdata, only: InitWriteL2BCfileModule, WriteL2BCfile

  !USE Compiler_Features, only: newline
  USE ErrorHandler, only: no_error !, error_allocate
  USE Numerics, only: r8_
  USE EE_CFI_Datatypes, only: IntAl, &
                              DateTimeType, SetDateTime, IncrementDateTime
  !                           IntAs, IntAuc, IntAus, &
  USE Logging, only: Init_Logging,logmsg, catch_error !,log_error
  USE AeolusConstants, only: software_ProcName, software_version, &
                             Ref_Doc_L2BC
  !  #]
  !  #[ local variables and parameters

  implicit none

  integer            :: error_flag, i
  TYPE(L2BC_BRC_DataType) :: L2BC
  TYPE(L2BC_HDR_DataType) :: L2BC_Headers
  logical            :: ZeroObs_flag
  logical            :: Empty_flag
  logical            :: BRC200_flag

  ! used to fill FH
  type(DateTimeType) :: DateTimeStart
  type(DateTimeType) :: DateTimeStop
  real(r8_)          :: timestep

  character(len=maxlen_file_description) :: File_Description ! maxlen=32
  character(len=maxlen_file_version)    :: File_Version ! maxlen=4
  character(len=maxlen_system)          :: System     ! maxlen=19
  character(len=maxlen_creator)         :: Creator    ! maxlen=40
  character(len=maxlen_creator_version) :: Creator_Version ! maxlen=12
  character(len=maxlen_notes)           :: Notes      ! maxlen=32
  character(len=maxlen_file_class)      :: File_Class ! maxlen=4
  character(len=maxlen_Software_Ver)    :: software_version_mph ! maxlen=14
  character(len=maxlen_Baseline)        :: Baseline ! maxlen=4

  ! used to fill Mie_MDS, Rayleigh_MDS
  integer :: Num_BRC, NumMieWindResults, NumRayleighWindResults
  integer :: NumMieProfiles, NumRayleighProfiles, NumAMDprofiles
  integer :: N_Meas, NumMieGroups, NumRayleighGroups

  real(r8_)        :: Sat_Track
  logical          :: L2C_flag
  character(len=3) :: L2BC_string
  integer(IntAl)   :: lat_start,lat_stop,lon_start,lon_stop

  integer :: Num_Valid_Clear_Mie_Profiles
  integer :: Num_Valid_Clear_Rayleigh_Prof
  integer :: Num_Valid_Cloud_Mie_Profiles
  integer :: Num_Valid_Cloud_Rayleigh_Prof
  integer :: Num_Invalid_Clear_Mie_Profiles
  integer :: Num_Invalid_Clear_Rayleigh_Prof
  integer :: Num_Invalid_Cloud_Mie_Profiles
  integer :: Num_Invalid_Cloud_Rayleigh_Prof
  
  integer :: Num_Profiles_Surface_Mie
  integer :: Num_Profiles_Surface_Ray
  
  integer :: Num_Valid_Clear_Winds_L2B_Mie
  integer :: Num_Valid_Clear_Winds_L2B_Ray
  integer :: Num_Valid_Cloud_Winds_L2B_Mie
  integer :: Num_Valid_Cloud_Winds_L2B_Ray
  integer :: Num_Invalid_Clear_Winds_L2B_Mie
  integer :: Num_Invalid_Clear_Winds_L2B_Ray
  integer :: Num_Invalid_Cloud_Winds_L2B_Mie
  integer :: Num_Invalid_Cloud_Winds_L2B_Ray

  ! L2C parameters
  integer :: Num_Valid_Clear_Winds_L2C_Mie
  integer :: Num_Valid_Clear_Winds_L2C_Ray
  integer :: Num_Valid_Cloud_Winds_L2C_Mie
  integer :: Num_Valid_Cloud_Winds_L2C_Ray
  integer :: Num_Invalid_Clear_Winds_L2C_Mie
  integer :: Num_Invalid_Clear_Winds_L2C_Ray
  integer :: Num_Invalid_Cloud_Winds_L2C_Mie
  integer :: Num_Invalid_Cloud_Winds_L2C_Ray

  !  #]
  !  #[ program code

  print *,"starting TestWriteL2BCdata"

  ! init
  call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)
  call catch_error(error_flag,"Init_Logging")

  !*** command line settings ***
  call Set_Default_L2BCds_Settings(L2C_flag, ZeroObs_flag, Empty_flag, &
                                   BRC200_flag)

  call Get_Cmdline_Options_L2BCds(L2C_flag, error_flag, &
                                  ZeroObs_flag, Empty_flag, BRC200_flag)
  call catch_error(error_flag,"Get_Cmdline_Options_L2BCds")

  ! print the settings defined in Set_L2BCds_Settings
  ! and any changes added to them by the command line options
  call Print_L2BCds_Settings(L2C_flag, ZeroObs_flag, Empty_flag, BRC200_flag)

  !*** initialisations ***
  ! Initialize the L2BC_string
  L2BC_string=set_L2BC_string(L2C_flag)
  baseline         = '0001'

  ! Initialize the WriteL2BCdata module 
  error_flag = no_error
  call InitWriteL2BCfileModule(error_flag=error_flag)
  call catch_error(error_flag,"InitWriteL2BCfileModule")

  ! use the commandline switch -200BRC to produce a 200 BRC example
  ! test file with 5 observations per channel and 67 measurements per BRC
  IF (BRC200_flag) THEN
     Num_BRC                = 200
     NumMieGroups           = Num_BRC
     NumRayleighGroups      = Num_BRC
     NumMieWindResults      = 20
     NumRayleighWindResults = 120
     NumMieProfiles         = 5
     NumRayleighProfiles    = 7
     NumAMDprofiles         = 12
     N_Meas                 = 67
  ELSE
     ! a small test file for use in our automatic test suite
     ! make sure all numbers are different here, which makes
     ! the chance higher of catching mistakes in our read/write
     ! routines (because some data sets are identical, like the 
     ! mie and rayleigh profile datasets!)
     Num_BRC                = 2
     NumMieGroups           = 3
     NumRayleighGroups      = 4
     NumMieWindResults      = 5
     NumRayleighWindResults = 6
     NumMieProfiles         = 7
     NumRayleighProfiles    = 8
     NumAMDprofiles         = 9
     N_Meas                 = 10
  END IF

  IF (ZeroObs_flag) THEN
     ! this enables testing of empty datasets, which is needed, because for
     ! example due to instrument malfunctioning one channel may be 
     ! absent in the input data.
     NumMieWindResults = 0
     NumRayleighWindResults = 0
     NumMieProfiles = 0
     NumRayleighProfiles = 0
  END IF

  IF (Empty_flag) THEN
     Num_BRC                = 0
     NumMieGroups           = 0
     NumRayleighGroups      = 0
     NumMieWindResults      = 0
     NumRayleighWindResults = 0
     NumMieProfiles         = 0
     NumRayleighProfiles    = 0
     NumAMDprofiles         = 0
     N_Meas                 = 0
  END IF
 
  print *,'TestWriteL2BCdata:'

  call Init_L2BC_BRC_DataStructure(L2BC)
  IF (.not. Empty_flag) THEN
     call Allocate_L2BC_BRC_DataStructure(L2BC,N_meas, &
              NumMieGroups, NumRayleighGroups, &
              NumMieWindResults, NumRayleighWindResults, &
              NumMieProfiles, NumRayleighProfiles, &
              NumAMDprofiles, error_flag,L2C_flag=L2C_flag)
     call catch_error(error_flag,"Allocate_L2BC_BRC_DataStructure")
  END IF
  
  print *,'TestWriteL2BCdata: initialized L2BC'
  
  IF (.not. Empty_flag) THEN
     do i=1,size(L2BC%Rayleigh_Wind_Profile_MDS)
        call Print_L2B_Rayleigh_hlos_profile(L2BC,&
             L2BC%Rayleigh_Wind_Profile_MDS(i),&
             error_flag)
     end do
     do i=1,size(L2BC%Mie_Wind_Profile_MDS)
        call Print_L2B_Mie_hlos_profile(L2BC,&
             L2BC%Mie_Wind_Profile_MDS(i),&
             error_flag)
     end do
  END IF
  
  ! Handle Headers
  print *,'TestWriteL2BCdata: initializing L2BC_Headers'

  call Init_L2BC_HDR_DataStructure(L2BC_Headers, error_flag)
  
  call SetDateTime(DateTimeStart,2001,03,12,12,34,56.0_r8_)
  timestep = 123.999_r8_ ! 2 minutes 3 seconds  999 milliseconds   
  ! NOTE: use a value just below 124 to make sure the ceil() returns
  ! with 124 If you give 124.0 here, the ceil() used to get
  ! FH%Validity_Period%Validity_Stop might return with 125
  ! due to machine inaccuracy ! (And this makes the result not portable!)
  
  DateTimeStop = DateTimeStart
  call IncrementDateTime(DateTimeStop,timestep)
  
  IF (L2C_flag) THEN 
     File_Description(:) = "Level 2C Product"
  ELSE
     File_Description(:) = "Level 2B Product"
  END IF
  
  ! hardcoded the processor name and version, as suggested in SPR 28
  ! note: for the main processor this is coded in l2b_proc_settings.F90
  !       in subroutine Init_L2B_Proc_Settings
  Notes = trim(L2BC_string)//"_processor, version: "//software_version
  
  File_Version     = "0001"
  System           = systemstr_LOCAL_MET_INST
  Creator          = software_ProcName
  Creator_Version  = software_version
  File_Class       = "TEST"
  
  call Fill_L2BC_FH(L2BC_Headers, &
                    File_Description, File_Version, &
                    System, Creator, Creator_Version, &
                    Notes, File_Class, &
                    DateTimeStart, DateTimeStop, &
                    error_flag,L2C_flag=L2C_flag)
  call catch_error(error_flag,"Fill_L2BC_FH")
  
  ! copy to ensure correct string length
  software_version_mph = software_version
  
  ! fill the L2B MPH
  call Fill_Remaining_L2BC_MPH_Items(L2BC_Headers%MPH, L2BC_Headers%FH,&
                  System, Ref_Doc_L2BC, software_version_mph, &
                  Baseline, DateTimeStart, DateTimeStop, &
                  error_flag, L2C_flag=L2C_flag)
  call catch_error(error_flag,"Fill_Remaining_L2BC_MPH_Items")
  
  print *,'TestWriteL2BCdata: initialized L2BC_Headers'
  print *,'=========================================='

  lat_start =  5*1000000 ! in Microdegrees
  lat_stop  =  6*1000000 ! in Microdegrees
  lon_start = 55*1000000 ! in Microdegrees
  lon_stop  = 56*1000000 ! in Microdegrees

  
  IF (.not. Empty_flag) THEN
     ! this call yields no usefull numbers, since everything is
     ! missing in the current dummy dataset !
     call GetStatisticsL2BMie(L2BC,                 &
          Num_Valid_Clear_Mie_Profiles, Num_Valid_Cloud_Mie_Profiles, &
          Num_Invalid_Clear_Mie_Profiles, Num_Invalid_Cloud_Mie_Profiles, &
          Num_Profiles_Surface_Mie, Num_Valid_Clear_Winds_L2B_Mie, &
          Num_Valid_Cloud_Winds_L2B_Mie, Num_Invalid_Clear_Winds_L2B_Mie, &
          Num_Invalid_Cloud_Winds_L2B_Mie, error_flag)
     call catch_error(error_flag,"GetStatisticsL2BMie")

     IF (L2C_flag) THEN 
        call GetStatisticsL2CMie(L2BC,&
             Num_Valid_Clear_Winds_L2C_Mie, Num_Valid_Cloud_Winds_L2C_Mie, &
             Num_Invalid_Clear_Winds_L2C_Mie, Num_Invalid_Cloud_Winds_L2C_Mie, &
             error_flag)
        call catch_error(error_flag,"GetStatisticsL2CMie")
     END IF

     IF (.not. ZeroObs_flag) THEN
        ! override, because otherwise they are all zero
        Num_Valid_Clear_Mie_Profiles    = 1
        Num_Valid_Cloud_Mie_Profiles    = 2
        Num_Invalid_Clear_Mie_Profiles  = 3
        Num_Invalid_Cloud_Mie_Profiles  = 4
        Num_Profiles_Surface_Mie        = 5
        Num_Valid_Clear_Winds_L2B_Mie   = 11
        Num_Valid_Cloud_Winds_L2B_Mie   = 22
        Num_Invalid_Clear_Winds_L2B_Mie = 33
        Num_Invalid_Cloud_Winds_L2B_Mie = 44

        IF (L2C_flag) THEN 
           Num_Valid_Clear_Winds_L2C_Mie   = 51
           Num_Valid_Cloud_Winds_L2C_Mie   = 52
           Num_Invalid_Clear_Winds_L2C_Mie = 53
           Num_Invalid_Cloud_Winds_L2C_Mie = 54
        END IF
     END IF

     ! this call yields no usefull numbers, since everything is
     ! missing in the current dummy dataset !
     call GetStatisticsL2BRayleigh(L2BC,            &
          Num_Valid_Clear_Rayleigh_Prof, Num_Valid_Cloud_Rayleigh_Prof, &
          Num_Invalid_Clear_Rayleigh_Prof, Num_Invalid_Cloud_Rayleigh_Prof, &
          Num_Profiles_Surface_Ray, Num_Valid_Clear_Winds_L2B_Ray, &
          Num_Valid_Cloud_Winds_L2B_Ray, Num_Invalid_Clear_Winds_L2B_Ray, &
          Num_Invalid_Cloud_Winds_L2B_Ray, error_flag)
     call catch_error(error_flag,"GetStatisticsL2BRayleigh")

     IF (L2C_flag) THEN 
        call GetStatisticsL2CRayleigh(L2BC,&
             Num_Valid_Clear_Winds_L2C_Ray, Num_Valid_Cloud_Winds_L2C_Ray, &
             Num_Invalid_Clear_Winds_L2C_Ray, Num_Invalid_Cloud_Winds_L2C_Ray, &
             error_flag)
     END IF

     IF (.not. ZeroObs_flag) THEN
        ! override, because otherwise they are all zero
        Num_Valid_Clear_Rayleigh_Prof   = 6
        Num_Valid_Cloud_Rayleigh_Prof   = 7
        Num_Invalid_Clear_Rayleigh_Prof = 8
        Num_Invalid_Cloud_Rayleigh_Prof = 9
        Num_Profiles_Surface_Ray        = 10
        Num_Valid_Clear_Winds_L2B_Ray   = 55
        Num_Valid_Cloud_Winds_L2B_Ray   = 66
        Num_Invalid_Clear_Winds_L2B_Ray = 77
        Num_Invalid_Cloud_Winds_L2B_Ray = 88

        IF (L2C_flag) THEN 
           Num_Valid_Clear_Winds_L2C_Ray   = 91
           Num_Valid_Cloud_Winds_L2C_Ray   = 92
           Num_Invalid_Clear_Winds_L2C_Ray = 93
           Num_Invalid_Cloud_Winds_L2C_Ray = 94
        END IF
     END IF
  ELSE
     ! init all of them to zero
     Num_Valid_Clear_Mie_Profiles    = 0
     Num_Valid_Cloud_Mie_Profiles    = 0
     Num_Invalid_Clear_Mie_Profiles  = 0
     Num_Invalid_Cloud_Mie_Profiles  = 0
     Num_Profiles_Surface_Mie        = 0
     Num_Valid_Clear_Winds_L2B_Mie   = 0
     Num_Valid_Cloud_Winds_L2B_Mie   = 0
     Num_Invalid_Clear_Winds_L2B_Mie = 0
     Num_Invalid_Cloud_Winds_L2B_Mie = 0
     
     IF (L2C_flag) THEN 
        Num_Valid_Clear_Winds_L2C_Mie   = 0
        Num_Valid_Cloud_Winds_L2C_Mie   = 0
        Num_Invalid_Clear_Winds_L2C_Mie = 0
        Num_Invalid_Cloud_Winds_L2C_Mie = 0
     END IF
     
     ! init all of them to zero
     Num_Valid_Clear_Rayleigh_Prof   = 0
     Num_Valid_Cloud_Rayleigh_Prof   = 0
     Num_Invalid_Clear_Rayleigh_Prof = 0
     Num_Invalid_Cloud_Rayleigh_Prof = 0
     Num_Profiles_Surface_Ray        = 0
     Num_Valid_Clear_Winds_L2B_Ray   = 0
     Num_Valid_Cloud_Winds_L2B_Ray   = 0
     Num_Invalid_Clear_Winds_L2B_Ray = 0
     Num_Invalid_Cloud_Winds_L2B_Ray = 0
     
     IF (L2C_flag) THEN 
        Num_Valid_Clear_Winds_L2C_Ray   = 0
        Num_Valid_Cloud_Winds_L2C_Ray   = 0
        Num_Invalid_Clear_Winds_L2C_Ray = 0
        Num_Invalid_Cloud_Winds_L2C_Ray = 0
     END IF
  END IF
  
  Sat_Track = 0.0

  print *,"filling L2BC%SPH"
  call Fill_L2B_SPH(L2BC_Headers, N_Meas, &
       NumMieGroups, NumRayleighGroups, NumMieWindResults, &
       NumRayleighWindResults, NumMieProfiles, NumRayleighProfiles, &
       NumAMDprofiles, &
       lat_start, lat_stop, lon_start, lon_stop, &
       Sat_Track, &
       Num_Valid_Clear_Mie_Profiles, Num_Valid_Clear_Rayleigh_Prof, &
       Num_Valid_Cloud_Mie_Profiles, Num_Valid_Cloud_Rayleigh_Prof, &
       Num_Invalid_Clear_Mie_Profiles, Num_Invalid_Clear_Rayleigh_Prof, &
       Num_Invalid_Cloud_Mie_Profiles, Num_Invalid_Cloud_Rayleigh_Prof, &
       Num_Profiles_Surface_Mie, Num_Profiles_Surface_Ray, &
       Num_Valid_Clear_Winds_L2B_Mie, Num_Valid_Clear_Winds_L2B_Ray, &
       Num_Valid_Cloud_Winds_L2B_Mie, Num_Valid_Cloud_Winds_L2B_Ray, &
       Num_Invalid_Clear_Winds_L2B_Mie, Num_Invalid_Clear_Winds_L2B_Ray, &
       Num_Invalid_Cloud_Winds_L2B_Mie, Num_Invalid_Cloud_Winds_L2B_Ray, &
       error_flag)
  call catch_error(error_flag,"Fill_L2B_SPH")

  IF (L2C_flag) THEN 
     call Fill_L2C_SPH(L2BC_Headers, &
          Num_Valid_Clear_Winds_L2C_Mie, Num_Valid_Clear_Winds_L2C_Ray, &
          Num_Valid_Cloud_Winds_L2C_Mie, Num_Valid_Cloud_Winds_L2C_Ray, &
          Num_Invalid_Clear_Winds_L2C_Mie, Num_Invalid_Clear_Winds_L2C_Ray, &
          Num_Invalid_Cloud_Winds_L2C_Mie, Num_Invalid_Cloud_Winds_L2C_Ray, &
          error_flag)
     call catch_error(error_flag,"Fill_L2C_SPH")
  END IF

  print *,'TestWriteL2BCdata: calling WriteL2BCfile'
  call WriteL2BCfile(L2BC_Headers, L2BC, &
                     L2BCresultdir     = "./", &
                     L1Bfilename       = "[Undefined]", &
                     NWPfilename       = "[Undefined]", &
                     RBCfilename       = "[Undefined]", &
                     CLMfilename       = "[Undefined]", &
                     CALfilename       = "[Undefined]", &
                     Paramfilename     = "[Undefined]", &
                     error_flag        = error_flag, &
                     Param2Cfilename   = "[Undefined]", &
                     L2C_flag          = L2C_flag)
  call catch_error(error_flag,"WriteL2BCfile")

  ! clean the used memory
  call Delete_L2BC_BRC_DataStructure(L2BC)
  call Delete_L2BC_HDR_DataStructure(L2BC_Headers)

  print *,"done writing "//L2BC_string//" test datafile"

  !  #]
end program TestWriteL2BCdata
