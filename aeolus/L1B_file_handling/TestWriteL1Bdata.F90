program TestWriteL1Bdata
  !  #[ Documentation
  !     a test program for the WriteL1Bdata module
  !     written by: J. de Kloe (KNMI)
  !     created:     05-Apr-2011
  !
  ! Modifications:
  !   05-Apr-2011 J. de Kloe initial version, based on TestWriteL2BCdata.F90
  !   12-Apr-2011 J. de Kloe adapt to 64-bit architecture
  !   16-May-2011 J. de Kloe add AbsOrbitNumber parameter to Fill_L1B_FH call
  !   16-May-2011 J. de Kloe tiny compatibility fix in timestep definition
  !   20-Jun-2012 J. de Kloe adapt to changed interfaces
  !   22-Aug-2012 J. de Kloe remove no longer needed use statement
  !   27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !   23-Feb-2015 M. Rennie  small change for v6.04 file format
  !   03-Mar-2015 J. de Kloe  adapt to changed DSD list in L1B v6.04
  !
  !  #]
  !  #[ Modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, &
                               L1B_BRC_DataType, &
                               Init_L1B_HDR_DataStructure, &
                               Init_L1B_BRC_DataStructure, &
                               Allocate_L1B_BRC_DataStructure, &
                               Delete_L1B_HDR_DataStructure, &
                               Delete_L1B_BRC_DataStructure, &
                               !Fill_Remaining_L1B_MPH_Items, &
                               Fill_L1B_FH !, Fill_L1B_SPH
  USE FixedHeader,  only: systemstr_LOCAL_MET_INST, &
                          maxlen_system, maxlen_creator, &
                          maxlen_creator_version, maxlen_notes, &
                          maxlen_file_class, maxlen_file_description, &
                          maxlen_file_version, systemstr_LOCAL_MET_INST
  USE MainProductHeader, only: maxlen_Software_Ver
  USE WriteL1Bdata, only: InitWriteL1BfileModule, WriteL1Bfile

  USE Compiler_Features, only: newline
  USE ErrorHandler, only: no_error, error_allocate
  USE Numerics, only: r8_
  USE EE_CFI_Datatypes, only: IntAl, IntAul, &
                              DateTimeType, SetDateTime, IncrementDateTime, &
                              SetIntAl
  !                            IntAs, IntAuc, IntAus, 
  USE Logging, only: Init_Logging,logmsg,log_error,program_abort
  USE AeolusConstants, only: software_ProcName, software_version, &
                             Ref_Doc_L1B
  !  #]
  !  #[ local variables and parameters

  implicit none

  integer            :: error_flag, AllocStatus
  TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B
  TYPE(L1B_HDR_DataType),               pointer :: L1B_Headers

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
  character(len=6)                      :: AbsOrbitNumber ! 6-digit-integer

  logical            :: first_brc
  integer            :: NF_Order,N_Meas,N_Range_Gates
  integer            :: iBRC, Num_BRC, NumFreqStepsMRC, NumFreqStepsRRC
  !real(r8_)          :: Sat_Track
  !integer(IntAl)     :: lat_start,lat_stop,lon_start,lon_stop
  !integer(IntAuc)    :: M_Mie0
  !integer(IntAuc)    :: M_Rayleigh0
  !integer(IntAus) :: Num_Valid_Mie_Profiles,        Num_Valid_Rayleigh_Profiles
  !integer(IntAus) :: Num_Clear_Mie_Profiles,        Num_Clear_Rayleigh_Profiles
  !integer(IntAus) :: Num_Cloud_Mie_Profiles,        Num_Cloud_Rayleigh_Profiles
  !integer(IntAus) :: Num_Mie_Prof_Warm_Pulses,      Num_Rayleigh_Prof_Warm_Pulses
  !integer(IntAus) :: Num_Profiles_Surface_Mie,      Num_Profiles_Surface_Ray
  !integer(IntAus) :: Num_Valid_Obs_Prof_L1B_Mie,    Num_Valid_Obs_Prof_L1B_Ray
  !integer(IntAus) :: Num_Valid_Meas_Prof_L1B_Mie,   Num_Valid_Meas_Prof_L1B_Ray
  !integer(IntAus) :: Num_Valid_Obs_Bins_L1B_Mie,    Num_Valid_Obs_Bins_L1B_Ray
  !integer(IntAus) :: Num_Valid_Meas_Bins_L1B_Mie,   Num_Valid_Meas_Bins_L1B_Ray
  !integer(IntAus) :: Num_Invalid_Meas_Prof_L1B_Mie, Num_Invalid_Meas_Prof_L1B_Ray
  !integer(IntAus) :: Num_Invalid_Meas_Prof_L2B_Mie, Num_Invalid_Meas_Prof_L2B_Ray
  !integer(IntAus) :: Num_Invalid_Meas_Bins_L1B_Mie, Num_Invalid_Meas_Bins_L1B_Ray
  !integer(IntAus) :: Num_Invalid_Meas_Bins_L2B_Mie, Num_Invalid_Meas_Bins_L2B_Ray
  !integer(IntAus) :: Num_Valid_Obs_L2B_Mie,         Num_Valid_Obs_L2B_Ray
  !  #]
  !  #[ program code

  print *,"starting TestWriteL1Bdata"

  ! init
  nullify(L1B_Headers)

  call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")

  ! Initialize the WriteL1Bdata module 
  error_flag = no_error
  call InitWriteL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitWriteL1BfileModule")

  ! a small test file for use in our automatic test suite
  Num_BRC            =  2
  NF_Order           =  4
  N_meas             = 14
  N_Range_Gates      = 24
  NumFreqStepsMRC    = 40
  NumFreqStepsRRC    = 40

  allocate(L1B(Num_BRC),stat=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"TestWriteL1Bdata")

  do iBRC=1,Num_BRC
     print *,'TestWriteL1Bdata: Processing BRC # ',iBRC,' =============='

     call Init_L1B_BRC_DataStructure(L1B(iBRC))

     first_brc = .false.
     if (iBRC .eq. 1) first_brc = .true.

     call Allocate_L1B_BRC_DataStructure(L1B(iBRC), &
             int(NF_Order,IntAul), N_meas, N_range_gates, first_brc, &
             NumFreqStepsMRC, NumFreqStepsRRC, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Allocate_L1B_BRC_DataStructure()")

     if (first_brc) then
        ! the writer double checks this value with the one defined in the sph
        ! for consistency, so make sure this one is defined, even if we
        ! leave all other fields undefined/missing for now.
        L1B(iBRC)%Cal_ADS%L1B_Char_Data%HBE_Char_Data%NF_Order = NF_Order
     end if

     print *,'TestWriteL1Bdata: initialized L1B(',iBRC,')'

     IF (iBRC .eq. 1) THEN
        !  #[ Handle Headers
        print *,'TestWriteL1Bdata: initializing L1B_Headers'

        allocate(L1B_Headers)
        call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Init_L1B_HDR_DataStructure")

        call SetDateTime(DateTimeStart,2011,4,6,12,18,21.0_r8_)
        timestep = 123.9991_r8_ ! 2 minutes 3 seconds  999 milliseconds   

        ! NOTE: use a value just below 124 to make sure the ceil() returns
        ! with 124 If you give 124.0 here, the ceil() used to get
        ! FH%Validity_Period%Validity_Stop might return with 125
        ! due to machine inaccuracy ! (And this makes the result not portable!)

        ! NOTE2: use .9991 in stead of .999 to define the microseconds
        ! to ensure the floor() rounding in Create_EE_CFI_Filename
        ! in fixedheader.F90 used to fill the SensingPeriodDuration
        ! will yield the correct value for different compilers!

        DateTimeStop = DateTimeStart
        call IncrementDateTime(DateTimeStop,timestep)

        File_Description = "Level 1B Product"
        File_Version     = "0001"
        System           = systemstr_LOCAL_MET_INST
        Creator          = software_ProcName
        Creator_Version  = software_version
        Notes            = "Room for some"//newline//"additional remarks"
        File_Class       = "TEST"
        AbsOrbitNumber   = "999999"

        call Fill_L1B_FH(L1B_Headers, &
                         File_Description, File_Version, &
                         System, Creator, Creator_Version, &
                         Notes, File_Class, &
                         DateTimeStart, DateTimeStop, &
                         AbsOrbitNumber, error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted Fill_L1B_FH")
           call program_abort(error_flag,"Fill_L1B_FH")
        END IF

        ! copy to ensure correct string length (maxlen=14)
        !software_version_mph = software_version

        ! hardcoded for now. We cannot yet insert the L2BP software version
        ! here because the L1B reader uses this string to activate
        ! certain workarounds for older L1B product file formats.
        software_version_mph = 'ADM_L1bP/5.07'
        ! TODO: change to the line above as soon as we have removed
        ! all workarounds that look at the software version string.
        ! (the namespace declaration in the first line of the HDR
        !  file should be sufficient to determine the file version!)

        ! fill a few items in the MPH
        L1B_Headers%MPH%Product      = L1B_Headers%FH%File_Name
        L1B_Headers%MPH%Product_Err  = '0'
        L1B_Headers%MPH%Ref_Doc      = Ref_Doc_L1B
        L1B_Headers%MPH%software_ver = software_version_mph
        L1B_Headers%MPH%Proc_Center  = systemstr_LOCAL_MET_INST
        ! note: according to SPR 28 
        ! <Proc_Center> should be identical to <System> in the fixed header

        ! fill a few items in the SPH
        ! (needed to allow the reader to allocate the needed arrays)
        !L1B_Headers%SPH%N_Max        = N_meas   ! IntAl
        !L1B_Headers%SPH%N_Max_Actual = N_meas   ! IntAl
        !L1B_Headers%SPH%NF_Order     = NF_Order ! IntAl

        call SetIntAl(int(N_meas,IntAl),&
                      L1B_Headers%SPH%N_Max, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"SetIntAl")
        call SetIntAl(int(N_meas,IntAl),&
                      L1B_Headers%SPH%N_Max_Actual, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"SetIntAl")

        ! the writer double checks this value with the one defined in the sph
        ! for consistency, so make sure this one is defined, even if we
        ! leave all other fields undefined/missing for now.
        call SetIntAl(int(NF_Order,IntAl), &
                      L1B_Headers%SPH%NF_Order, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"SetIntAl")



        print *,'TestWriteL1Bdata: initialized L1B_Headers'
        !  #]
     ENDIF

  enddo

  print *,'TestWriteL1Bdata: finished processing BRCs'
  print *,'=========================================='

  !lat_start =  5*1000000 ! in Microdegrees
  !lat_stop  =  6*1000000 ! in Microdegrees
  !lon_start = 55*1000000 ! in Microdegrees
  !lon_stop  = 56*1000000 ! in Microdegrees

  !print *,"filling L2BC%SPH"
  !call Fill_L2BC_SPH(L2BC_Headers, Num_BRC, &
  !     lat_start, lat_stop, lon_start, lon_stop, &
  !     Sat_Track, &
  !     N_Obs_Mie_to_write, N_Obs_Rayleigh_to_write, N_Meas_to_write, &
  ! ...
  !     error_flag)
  !IF (error_flag .ne. no_error) THEN
  !   call logmsg(log_error,"aborted Fill_L1B_SPH")
  !   call program_abort(error_flag,"Fill_L1B_SPH")
  !END IF

  print *,'TestWriteL1Bdata: calling WriteL1Bfile'
  call WriteL1Bfile(Num_BRC, L1B_Headers, L1B, &
                    L1Bresultdir       = "./", &
                    L1Afilename        = "[Undefined]", &
                    MRCfilename        = "[Undefined]", &
                    RRCfilename        = "[Undefined]", &
                    ZWCfilename        = "[Undefined]", &
                    Paramfilename      = "[Undefined]", &
                    SatCharfilename    = "[Undefined]", &
                    OrbitScenfilename  = "[Undefined]", &
                    DEMfilename        = "[Undefined]", &
                    GeoidModelfilename = "[Undefined]", &
                    HBEfilename        = "[Undefined]", &
                    RDBfilename        = "[Undefined]", &
                    DCMZfilename       = "[Undefined]", &
                    error_flag         = error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"WriteL1Bfile")

  ! clean the used memory
  DO iBRC=1,size(L1B)
     call Delete_L1B_BRC_DataStructure(L1B(iBRC))
  END DO
  deallocate(L1B)
  call Delete_L1B_HDR_DataStructure(L1B_Headers)
  deallocate(L1B_Headers)

  print *,"done writing L1B test datafile"

  !  #]
end program TestWriteL1Bdata
