program TestWriteAuxCaldata
  !  #[ Documentation
  !     a test program for the WriteAuxCaldata module
  !     written by: J. de Kloe
  !     created:    06-Jul-2011
  !
  !     Modifications:
  !     06-Jul-2011  J. de Kloe  Initial version
  !     02-Nov-2012  J. de Kloe  remove unused use imports
  !
  !  #]
  !  #[ Modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE WriteAuxCaldata, only: InitWriteAuxCalfileModule, &
       WriteAuxCalfile, Fill_AuxCal_Headers
  USE AuxCal_DataStructure, only: AuxCal_DataType, Init_AuxCal_DataStructure, &
       Delete_AuxCal_DataStructure, Init_CAL_DS, Fill_CAL_DS_with_Dummy_data
  USE FixedHeader,  only: systemstr_LOCAL_MET_INST, maxlen_file_class, &
                          maxlen_system
  USE MainProductHeader, only: maxlen_Proc_Stage, maxlen_Proc_Center

!  USE Compiler_Features, only: newline
  USE ErrorHandler, only: no_error, error_allocate
  USE Logging, only: program_abort
  USE Numerics, only: r8_
  USE EE_CFI_Datatypes, only: IntAus, PrintDateTime, SetDateTime, &
                              FAdoxy, &
                              DateTimeType,Construct_KVT_DateTime, &
                              maxlen_datetime_kvt, IncrementDateTime
  !                            IntAl, &
  !  #]
  !  #[ local variables and parameters

  implicit none

  ! used to fill the FH
  character(len=maxlen_file_class) :: file_class
  TYPE(DateTimeType)               :: validity_start_datetime
  TYPE(DateTimeType)               :: validity_stop_datetime
  character(maxlen_datetime_kvt)   :: text_datetime
  real(r8_)                        :: validity_period 
  integer                          :: file_version
  character(len=maxlen_system)     :: system

  ! used to fill the MPH
  character(len=maxlen_Proc_Stage)    :: proc_stage
  character(len=maxlen_Proc_Center)   :: proc_center
  logical            :: product_err
  ! used to fill the SPH
  integer(IntAus)   :: Num_P
  integer(IntAus)   :: Num_T
  integer(IntAus)   :: Num_fd
  integer(IntAus)   :: Num_FP
  real(r8_)        :: P_min  ! in [Pa]
  real(r8_)        :: P_max  ! in [Pa]
  real(r8_)        :: T_min  ! in [K]
  real(r8_)        :: T_max  ! in [K]
  real(FAdoxy)     :: fd_min
  real(FAdoxy)     :: fd_max

  integer            :: error_flag, AllocStatus
  TYPE(AuxCal_DataType) :: AuxCal

  !  #]
  !  #[ program code
  print *,"starting TestWriteAuxCaldata"

  !*** initialisations ***
  error_flag = no_error

!  call InitWriteAuxCalfileModule(error_flag)
  call InitWriteAuxCalfileModule(standalone_version=.true.,&
                                 error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitWriteAuxCalfileModule()")

  call Init_AuxCal_DataStructure(AuxCal,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AuxCal_DataStructure()")

  allocate(AuxCal%CAL_DS,STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"TestWriteAuxCaldata")

  ! specify the dimensions of the look-up table
  Num_P  =  104
  Num_T  =  201
  Num_fd =   61
  Num_FP = 1201

  ! allocate and initialise the whole structure
  call Init_CAL_DS(AuxCal%CAL_DS, Num_P, Num_T, Num_fd, Num_FP,&
                   error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_CAL_DS")

  ! fill the datastruct with dummy data
  call Fill_CAL_DS_with_Dummy_data(AuxCal%CAL_DS,error_flag)

  ! set some test values for FH input
  file_class   = "TEST"
  file_version = 1
  system       = systemstr_LOCAL_MET_INST
  call SetDateTime(validity_start_datetime,2001,03,12,12,34,56.0_r8_)
  validity_period = 1._r8_*365*24*60*60 - 0.001_r8_ ! 1 year in seconds
  ! NOTE: subtract 1 millisecond to make sure the ceil() rounds
  ! in the intended way. The ceil() used to get
  ! FH%Validity_Period%Validity_Stop might return with 1 second more
  ! due to machine inaccuracy ! (And this makes the result not portable!)

  validity_stop_datetime = validity_start_datetime
  call IncrementDateTime(validity_stop_datetime,validity_period)

  ! set some test values for MPH input
  ! proc_stage might be: N (near-real-time), R (reprocessing) or T (test)
  proc_stage  = "T"     ! indicating this is a only testfile
  proc_center = system(1:maxlen_Proc_Center)
                        ! the location where this file was produced
                        ! Copy (possibly truncated) of FixedHeader system
                        ! new requirement in spr 28
  product_err = .false. ! no errors in this test product

  ! set some test values for SPH input
  P_min          = 1013._r8_! in [Pa]
  P_max          = 1013._r8_! in [Pa]
  T_min          =  273._r8_! in [K]
  T_max          =  273._r8_! in [K]
  fd_min         =    0._r8_ ! in [Mhz]
  fd_max         =    0._r8_ ! in [Mhz]

  ! some test prints
  call PrintDateTime(validity_start_datetime)
  text_datetime = Construct_KVT_DateTime(validity_start_datetime)
  print *,"validity_start_datetime:KVT formatted = ",trim(text_datetime)

  call Fill_AuxCal_Headers(AuxCal, &
       file_class, &                                       ! FH inputs
       validity_start_datetime, validity_stop_datetime,  & ! FH inputs
       file_version, system, &                             ! FH inputs
       proc_stage, proc_center, product_err, &             ! MPH inputs
       Num_P, Num_T, Num_fd, Num_FP, &                     ! SPH inputs
       P_min, P_max, T_min, T_max, fd_min, fd_max, &       ! SPH inputs
       error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Fill_AuxCal_Headers()")

  print *,'TestWriteAuxCaldata: calling WriteAuxCalfile'
  call WriteAuxCalfile(AuxCal, error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"WriteAuxCalfile")

  call Delete_AuxCal_DataStructure(AuxCal)

  print *,"done writing AuxCal test datafile"
  !  #]
end program TestWriteAuxCaldata
