module LiteDataModule
  !  #[ Description:
  !     A module to
  !     -read ascii files holding Lite data, to be used for testing the L2BP 
  !     -the file holds the following data:
  !           lvl_start lvl_end    : rangebin definition 
  !           beta_mol signal      : mol. backscatter and local laser signal
  !           obs_mie obs_rayleigh : observed molecular and aerosol backscatter
  !           layer_extinction     : extinciton for this rangebin
  !   
  ! created:       17-11-2005, by: J. de Kloe, KNMI
  !
  ! Modifications:
  !     26-Jan-2006 J. de Kloe     added abs() to suppress the -0.00 values 
  !                                for obs_signal that are in the test datafile
  !     12-May-2006 D. Tan         Null use of ParKind1 module
  !     20-Jul-2006 J. de Kloe     added subr. Get_Nr_available_BRCs()
  !     05-Oct-2006 J. de Kloe     adapted to the new WorkingData structure
  !     03-Nov-2006 J. de Kloe     added dummy filling for datetime fields
  !     26-Jun-2007 J. de Kloe     added some prints for dummy variables that
  !                                are read from file but never used, to 
  !                                suppress warnings issued by g95
  !     16-Jan-2008 J. de Kloe     phase out integer kind i_
  !     17-Jul-2008 J. de Kloe     make some constants double precision (r8_)
  !     06-Jan-2010 J. de Kloe     added some (commented out) code to enable
  !                                phasing out this module
  !     01-Sep-2011 J. de Kloe     adapted to interface changes
  !     01-Dec-2011 J. de Kloe     adapted to changes in workingdata
  !     04-Jan-2012 J. de Kloe     adapted to changes in workingdata
  !     26-Jan-2012 J. de Kloe     adapted to changes in workingdata
  !     08-Mar-2012 J. de Kloe     adapted to interface changes
  !     03-Nov-2015 G.J. Marseille implement Fill_WorkingData_With_LIPASdata
  !     06-Nov-2015 J. de Kloe     several clean-ups and renames
  ! 
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  ! a routine to define the globally used L2B data struct
  USE Working_DataStructure, only: WorkingDataType, &
       WD_MieRangeGateType       => MieRangeGateType, &
       WD_RayleighRangeGateType  => RayleighRangeGateType 
  USE L2B_Meas_PCD_ADS, only: L1B_Rayl_Bin_OK, L1B_Mie_Bin_OK, &
       L1B_Rayl_Meas_Undefined, L1B_Mie_Meas_Undefined 
  USE EE_CFI_Datatypes, only: SetDateTime, IntAus
  ! support modules
  USE numerics, only: r8_, missing_indicator_real, missing_real
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  USE LunManager, only: get_lun, free_lun
  USE ErrorHandler, only: no_error, error_opening_file, error_reading_file,&
                          error_phased_out
  USE AeolusConstants, only: N_range_gates
  USE Logging, only: logmsg, log_info

  ! for debugging only
  ! USE Working_DataStructure, only: PrintRayleighRangeGate

  !  #]
  !  #[ Parameter/Variable/Type declarations
  implicit none

  ! make all module contents private, unless explicitely stated otherwise
  private

  ! the default verbosity setting is Error (as silent as possible)
  integer, private, save :: LocalVerbosity = VerbosityError

  !  #]
  !  #[ Module interface
  ! specify which routines are public, so are part of the interface
  ! to this module
  ! public parameters
  ! -
  ! public types
  ! -
  ! public functions/subroutines
  public :: Fill_WorkingData_With_LIPASdata, Fill_WorkingData_With_Lite_old, &
            AddDummyLatLonData, get_dimensions, Check_is_LIPAS
  !  #]
contains
  !------------------
  subroutine get_dimensions(filename, nr_of_BRCs_in_file, &
       nr_of_measurements_in_file, nr_of_range_gates_in_file, error_flag)
    !  #[
    character(len=*), intent(in)  :: filename                   ! input
    integer,          intent(out) :: nr_of_BRCs_in_file         ! output
    integer,          intent(out) :: nr_of_measurements_in_file ! output
    integer,          intent(out) :: nr_of_range_gates_in_file  ! output
    integer,          intent(out) :: error_flag                 ! output

    ! local variables
    character(len=10)  :: dummyline
    integer            :: ios, fileunit

    ! init
    error_flag = no_error

    ! open the input file
    if (LocalVerbosity >= VerbosityReport) &
         print *,"opening file: ",trim(filename)

    fileunit = get_lun()
    open(unit=fileunit,file=filename,status="old",&
         action="read",form="FORMATTED",ERR=99)
    
    ! read the first 2 lines to extract the nr_BRCs_available

    ! the 1st line contains some comments
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98

    ! the 2nd line contains the nr of measurements and
    ! the nr of ranges per measurement
    read(fileunit,*,iostat=ios) nr_of_BRCs_in_file, &
                                nr_of_measurements_in_file, &
                                nr_of_range_gates_in_file
    IF (ios .ne. 0) goto 98

    close(unit=fileunit)
    call free_lun(fileunit)

    return

98  print *,"ERROR: while reading input file: ",trim(filename)
    print *,"dummyline = ",trim(dummyline)
    error_flag = error_reading_file
    return

99  print *,"ERROR: unable to open input file: ",trim(filename)
    error_flag = error_opening_file
    return

  end subroutine get_dimensions
    !  #]
  subroutine Check_is_LIPAS(filename, is_LIPAS, error_flag)
    !  #[
    character(len=*), intent(in)  :: filename   ! input
    logical,          intent(out) :: is_LIPAS   ! outpur
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=256)  :: dummyline
    integer             :: ios, fileunit

    ! init
    error_flag = no_error

    ! open the input file
    fileunit = get_lun()
    open(unit=fileunit,file=filename,status="old",&
         action="read",form="FORMATTED",ERR=99)
    
    ! read the first 4 lines
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98
    !print *,"dummyline: ["//trim(dummyline)//"]"
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98
    !print *,"dummyline: ["//trim(dummyline)//"]"
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98
    !print *,"dummyline: ["//trim(dummyline)//"]"
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98
    !print *,"dummyline: ["//trim(dummyline)//"]"

    close(unit=fileunit)
    call free_lun(fileunit)

    is_LIPAS = .false.
    if (index(dummyline, "photon_count_in_16_bins") .gt. 0) is_LIPAS = .true.

    return

98  print *,"ERROR: while reading input file: ",trim(filename)
    print *,"dummyline = ",trim(dummyline)
    error_flag = error_reading_file
    return

99  print *,"ERROR: unable to open input file: ",trim(filename)
    error_flag = error_opening_file
    return

  end subroutine Check_is_LIPAS
    !  #]
  subroutine Fill_WorkingData_With_LIPASdata(WorkingData, filename, &
                             read_which_BRC, nr_BRCs_available, error_flag)
    !  #[

    TYPE(WorkingDataType), intent(inout) :: WorkingData       ! input/output
    character(len=*),      intent(in)    :: filename          ! input
    integer,               intent(in)    :: read_which_BRC    ! input
    integer,               intent(out)   :: nr_BRCs_available ! output
    integer,               intent(out)   :: error_flag        ! output

    ! local variables
    integer                 :: brc,p,a_r,a_m,N_meas,ios
    integer                 :: nr_of_BRCs_in_file
    integer                 :: nr_of_measurements_per_brc
    integer                 :: nr_of_range_gates_in_file
    character(len=10)       :: dummyline
    real(r8_), dimension(32) :: data
    real(r8_)               :: nodata
    TYPE(WD_MieRangeGateType),      pointer :: WD_MieRangeGate 
    TYPE(WD_RayleighRangeGateType), pointer :: WD_RayleighRangeGate 
    integer                 :: fileunit

    ! init
    error_flag = no_error
    nodata = -9999._r8_

    call logmsg(log_info, 'start Fill_WorkingData_With_Lite_Data')

    ! open the input file
    call logmsg(log_info, "opening file: "//trim(filename))

    fileunit = get_lun()
    open(unit=fileunit,file=filename,status="old",&
         action="read",form="FORMATTED",ERR=99)
    
    ! read the first 2 lines to extract the nr_BRCs_available

    ! the 1st line contains some comments
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98

    ! the 2nd line contains the nr of measurements and
    ! the nr of ranges per measurement
    read(fileunit,*,iostat=ios) nr_of_BRCs_in_file, &
                                nr_of_measurements_per_brc, &
                                nr_of_range_gates_in_file
    IF (ios .ne. 0) goto 98

    ! the 3rd and 4th line line contain some info
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98

    nr_BRCs_available = nr_of_BRCs_in_file

    ! this would only be needed in case header is repeated for
    ! each BRC and reread in the BRC loop below
    ! but this is not the case for this ascii file
    
    !rewind(fileunit)

    !  #[ sanity check on the input data

    IF (read_which_BRC .gt. nr_BRCs_available) THEN
       print *,"ERROR reading backscatter data:"
       print *,"it is not possible to read the ",read_which_BRC,"th BRC"
       print *,"since this file only holds ",nr_BRCs_available," BRCs."
       error_flag = error_reading_file
       return
    END IF

    IF (read_which_BRC .lt. 1) THEN
       print *,"ERROR reading backscatter data:"
       print *,"it is not possible to read the ",read_which_BRC,"th BRC"
       print *,"This number should always above 0"
       error_flag = error_reading_file
       return
    END IF

    ! check if they coincide with the values set by the initialisation
    IF (nr_of_measurements_per_brc .ne. &
         size(WorkingData%Meas_Level_Data) ) THEN
       IF (nr_of_measurements_per_brc .gt. &
            size(WorkingData%Meas_Level_Data)) THEN
          print *,"WARNING in ReadMeasData:"
          print *,"the WorkingData datastructure was initialised for using"
          print *,"nr_of_measurements = ",&
               size(WorkingData%Meas_Level_Data)
          print *,"measurement profiles, but this file "
          print *,"contains: ",nr_of_measurements_per_brc," measurements !!!"
          print *,"excess measurement data will be skipped ..."
       ELSE
          print *,"ERROR in ReadMeasData:"
          print *,"the WorkingData datastructure was initialised for using"
          print *,"nr_of_measurements = ",&
               size(WorkingData%Meas_Level_Data)
          print *,"measurement profiles, but this file only seems"
          print *,"to contain: ",nr_of_measurements_per_brc," measurements !!!"
          
          error_flag = error_reading_file
          return
       END IF
    END IF

    IF ( nr_of_range_gates_in_file .lt. N_range_gates) THEN
       IF (LocalVerbosity >= VerbosityWarn) THEN
          print *,"WARNING in ReadMeasData:"
          print *,"the Mie measurement datastructure was initialised for using"
          print *,"nr_of_range_gates = ",N_range_gates
          print *,"range gates per profile, but this file only seems"
          print *,"to contain: ",nr_of_range_gates_in_file,&
                  " range gates per profile !!!"
          print *,"the remaining range gates will contain missing values !"
       END IF
    ELSE
       IF ( nr_of_range_gates_in_file .gt. N_range_gates) THEN
          print *,"ERROR in ReadMeasData:"
          print *,"the Mie measurement datastructure was initialised for using"
          print *,"nr_of_range_gates = ",N_range_gates
          print *,"range gates per profile, but this file seems"
          print *,"to contain: ",nr_of_range_gates_in_file,&
                  " range gates per profile !!!"
          print *,"There is not enough room to store all this data in "
          print *,"the WorkingData data structure !!!"
          error_flag = error_reading_file
          return
       END IF
    END IF

    IF ( nr_of_range_gates_in_file .lt. N_range_gates) THEN
       IF (LocalVerbosity >= VerbosityWarn) THEN
          print *,"WARNING in ReadMeasData:"
          print *,"the Rayleigh measurement datastructure was initialised for"
          print *,"using nr_of_range_gates = ",N_range_gates
          print *,"range gates per profile, but this file only seems"
          print *,"to contain: ",nr_of_range_gates_in_file,&
                  " range gates per profile !!!"
          print *,"the remaining range gates will contain missing values !"
       END IF
    ELSE
       IF ( nr_of_range_gates_in_file .gt. N_range_gates) THEN
          print *,"ERROR in ReadMeasData:"
          print *,"the Rayleigh measurement datastructure was initialised for"
          print *,"using nr_of_range_gates = ",N_range_gates
          print *,"range gates per profile, but this file seems"
          print *,"to contain: ",nr_of_range_gates_in_file,&
                  " range gates per profile !!!"
          print *,"There is not enough room to store all this data in "
          print *,"the WorkingData data structure !!!"
          error_flag = error_reading_file
          return
       END IF
    END IF

    !  #]

    ! now the data section starts
    brc_loop: DO brc=1,nr_BRCs_available

       print *,"reading Fabry-Perot and Fizeau data for brc: ",brc

       N_meas = size(WorkingData%Meas_Level_Data)

       meas_loop: DO p=1,nr_of_measurements_per_brc
          !  #[ read the Rayleigh data

          rangegate_loop1: DO a_r=1,nr_of_range_gates_in_file
             data(:) = 0

             read(fileunit,*,iostat=ios) data(1:14)
             IF (ios .ne. 0) goto 98

             !print *,"data = ", data(1:14)
             
             ! skip remaining data if measurements array is too small
             ! in the WorkingData datastructure.
             IF (p .le. N_meas) THEN
                ! point to this RangeGate for shorter notation
                WD_RayleighRangeGate => WorkingData%Meas_Level_Data(p)%&
                                               RayleighMeas%RangeGate(a_r)

                ! copy the data into the "WorkingData" datastructure and
                ! round the altitudes to integer numbers to prevent the checks
                ! below to fail in case of numerical inaccuracies
                WD_RayleighRangeGate%alt_bottom_from_geoid = &
                        1._r8_*nint(data(3))
                WD_RayleighRangeGate%alt_top_from_geoid = &
                        1._r8_*nint(data(4))
                
                if (abs(data(5)-nodata) .lt. 1) then
                   WD_RayleighRangeGate%Useful_Signal_Channel_A = missing_indicator_real
                else
                   WD_RayleighRangeGate%Useful_Signal_Channel_A = data(5)
                endif
                if (abs(data(6)-nodata) .lt. 1) then   
                   WD_RayleighRangeGate%Useful_Signal_Channel_B = missing_indicator_real
                else
                   WD_RayleighRangeGate%Useful_Signal_Channel_B = data(6)
                endif
                if (abs(data(7)-nodata) .lt. 1) then   
                   WD_RayleighRangeGate%satRange_bottom = missing_indicator_real
                else
                   WD_RayleighRangeGate%satRange_bottom = data(7)
                endif
                if (abs(data(8)-nodata) .lt. 1) then   
                   WD_RayleighRangeGate%IncAngle_bottom = missing_indicator_real
                else
                   WD_RayleighRangeGate%IncAngle_bottom = data(8)
                endif
                if (abs(data(9)-nodata) .lt. 1) then   
                   WD_RayleighRangeGate%AziAngle = missing_indicator_real
                else
                   WD_RayleighRangeGate%AziAngle = data(9)
                endif
                if (abs(data(10)-nodata) .lt. 1) then   
                   WD_RayleighRangeGate%P = missing_indicator_real
                else
                   WD_RayleighRangeGate%P = data(10)
                endif
                if (abs(data(11)-nodata) .lt. 1) then   
                   WD_RayleighRangeGate%T = missing_indicator_real
                else
                   WD_RayleighRangeGate%T = data(11)
                endif
                if (abs(data(12)-nodata) .lt. 1) then   
                   WD_RayleighRangeGate%u = missing_indicator_real
                else
                   WD_RayleighRangeGate%u = data(12)
                endif
                if (abs(data(13)-nodata) .lt. 1) then   
                   WD_RayleighRangeGate%v = missing_indicator_real
                else
                   WD_RayleighRangeGate%v = data(13)
                endif
                ! GJM 7/7/2015. Apparently w (vertical wind) is not part of the AUX_MET
                !if (abs(data(14)-nodata) .lt. 1) then   
                !   WD_RayleighRangeGate%w = missing_indicator_real
                !else
                !   WD_RayleighRangeGate%w = data(14)
                !endif

                ! take missing values into account
                ! (typically happens if we are below the orography)
                IF ( WD_RayleighRangeGate%Useful_Signal_Channel_A .le. -0.5_r8_ .or. &
                     WD_RayleighRangeGate%Useful_Signal_Channel_B .le. -0.5_r8_) THEN
                   WD_RayleighRangeGate%Useful_Signal_Channel_A = &
                        missing_indicator_real
                   WD_RayleighRangeGate%Useful_Signal_Channel_B = &
                        missing_indicator_real
                END IF

                ! all data from the input file are assumed correct.
                ! (lipas always fills the A/B channel with data, even if we are below orography)
                WorkingData%Meas_Level_Data(p)%&
                     L1B_Input_Screening%Rayl_Meas%&
                     Bin_Screening(a_r)%Bin_QC = L1B_Rayl_Bin_OK

                ! just to be sure, check on missing anyway
                if ( missing_real(WD_RayleighRangeGate%Useful_Signal_Channel_A) .or. &
                     missing_real(WD_RayleighRangeGate%Useful_Signal_Channel_B)      ) then
                   WorkingData%Meas_Level_Data(p)%&
                        L1B_Input_Screening%Rayl_Meas%&
                        Bin_Screening(a_r)%Bin_QC = L1B_Rayl_Meas_Undefined
                END IF

                ! fill the Rayleigh obs_signal_level with the sum of the A and B channel signals
                ! WARNING: this is wrong! Both channels probably need a different scaling (calibration)
                ! factor to get a correct answer. This is only done here to have some numbers
                ! ready to be printed in the TestLiteDataModule.F90 test program
                WD_RayleighRangeGate%obs_signal_level = &
                     WD_RayleighRangeGate%Useful_Signal_Channel_A + &
                     WD_RayleighRangeGate%Useful_Signal_Channel_B

                !call PrintRayleighRangeGate(WD_RayleighRangeGate, "WD_RayleighRangeGate", error_flag)
                !stop 1
             END IF
          END DO rangegate_loop1
          !  #]
          !  #[ read the Mie data

          rangegate_loop2: DO a_m=1,nr_of_range_gates_in_file
             read(fileunit,*,iostat=ios) data(1:32)
             IF (ios .ne. 0) goto 98

             ! skip remaining data if measurements array is too small
             ! in the WorkingData datastructure.
             IF (p .le. N_meas) THEN
                ! point to this RangeGate for shorter notation
                WD_MieRangeGate => WorkingData%Meas_Level_Data(p)%&
                                         MieMeas%RangeGate(a_m)

                ! copy the data into the "WorkingData" datastructure and
                ! round the altitudes to integer numbers to prevent the checks
                ! below to fail in case of numerical inaccuracies
                WD_MieRangeGate%alt_bottom_from_geoid = &
                     1._r8_*nint(data(3))
                WD_MieRangeGate%alt_top_from_geoid = &
                     1._r8_*nint(data(4))
                WD_MieRangeGate%spectrometer_count = int(data(5:24), IntAus)
                if (abs(data(25)-nodata) .lt. 1) then
                   WD_MieRangeGate%satRange_bottom = missing_indicator_real
                else
                   WD_MieRangeGate%satRange_bottom = data(25)
                endif
                if (abs(data(26)-nodata) .lt. 1) then
                   WD_MieRangeGate%IncAngle_bottom = missing_indicator_real
                else
                   WD_MieRangeGate%IncAngle_bottom = data(26)
                endif
                if (abs(data(27)-nodata) .lt. 1) then
                   WD_MieRangeGate%AziAngle = missing_indicator_real
                else
                   WD_MieRangeGate%AziAngle = data(27)
                endif
                if (abs(data(28)-nodata) .lt. 1) then
                   WD_MieRangeGate%P = missing_indicator_real
                else
                   WD_MieRangeGate%P = data(28)
                endif
                if (abs(data(29)-nodata) .lt. 1) then
                   WD_MieRangeGate%T = missing_indicator_real
                else
                   WD_MieRangeGate%T = data(29)
                endif
                if (abs(data(30)-nodata) .lt. 1) then
                   WD_MieRangeGate%u = missing_indicator_real
                else
                   WD_MieRangeGate%u = data(30)
                endif
                if (abs(data(31)-nodata) .lt. 1) then
                   WD_MieRangeGate%v = missing_indicator_real
                else
                   WD_MieRangeGate%v = data(31)
                endif
                ! GJM 7/7/2015. Apparently w (vertical wind) is not part of the AUX_MET
                !if (abs(data(32)-nodata) .lt. 1) then
                !   WD_MieRangeGate%W = missing_indicator_real
                !else
                !   WD_MieRangeGate%W = data(32)
                !endif

                ! all data from the input file are assumed correct.
                ! (lipas always fills the 16 accd bins with data, even if we are below orography)
                WorkingData%Meas_Level_Data(p)%L1B_Input_Screening%Mie_Meas%&
                        Bin_Screening(a_m)%Bin_QC = L1B_Mie_Bin_OK
 
                ! fill the Mie obs_signal_level with the sum of 16 accd bin signals
                ! WARNING: this is wrong! All corrections (offsets and scalings) applied in
                ! hlos_retrieval Process_Mie_Observations routine are skipped here.
                ! This is only done here to have some numbers
                ! ready to be printed in the TestLiteDataModule.F90 test program
                WD_MieRangeGate%obs_signal_level = sum(data(5:24))
                
             END IF
          END DO rangegate_loop2
          !  #]
       END DO meas_loop

       IF (brc .eq. read_which_BRC) exit brc_loop
       
       if (LocalVerbosity >= VerbosityReport) &
            print *,"requested BRC not yet reached, "//&
            "reading the next from the input file..."

    END DO brc_loop

    print*,'finished reading Rayleigh and Mie data'

    close(unit=fileunit)
    call free_lun(fileunit)

    if (LocalVerbosity >= VerbosityReport) THEN
       print *,"Successfully loaded BRC ",read_which_BRC," from file ",trim(filename)
       print *,"done reading data"
    END if

    return

98  print *,"ERROR: while reading input file: ",trim(filename)
    print *,"dummyline = ",trim(dummyline)
    error_flag = error_reading_file
    return

99  print *,"ERROR: unable to open input file: ",trim(filename)
    error_flag = error_opening_file
    return

  end subroutine Fill_WorkingData_With_LIPASdata
    !  #]

  ! old subroutine Fill_WorkingData_With_Lite_Data
  subroutine Fill_WorkingData_With_Lite_old(WorkingData, filename, &
                      read_which_BRC, nr_BRCs_available, error_flag)
    !  #[

    TYPE(WorkingDataType), intent(inout) :: WorkingData       ! input/output
    character(len=*),      intent(in)    :: filename          ! input
    integer,               intent(in)    :: read_which_BRC    ! input
    integer,               intent(out)   :: nr_BRCs_available ! output
    integer,               intent(out)   :: error_flag        ! output

    ! local variables
    integer                 :: brc,p,a_r,a_m,N_meas,ios
    integer                 :: nr_of_BRCs_in_file
    integer                 :: nr_of_measurements_in_file
    integer                 :: nr_of_range_gates_in_file
    character(len=10)       :: dummyline
    real(r8_), dimension(7) :: data
    TYPE(WD_MieRangeGateType),      pointer :: WD_MieRangeGate 
    TYPE(WD_RayleighRangeGateType), pointer :: WD_RayleighRangeGate 
    integer                 :: fileunit

    ! TODO: activate this code before permanently removing this code

    ! disabled
    !print *,"Sorry, use of LITE data will be phased out."
    !print *,"please adapt your code to use some other data in stead"
    !error_flag = error_phased_out
    !return

    ! init
    error_flag = no_error

    call logmsg(log_info, 'Start Fill_WorkingData_With_Lite_Data')

    ! open the input file
    call logmsg(log_info, "opening file: "//trim(filename))

    fileunit = get_lun()
    open(unit=fileunit,file=filename,status="old",&
         action="read",form="FORMATTED",ERR=99)
    
    ! read the first 2 lines to extract the nr_BRCs_available

    ! the 1st line contains some comments
    read(fileunit,"(a)",iostat=ios) dummyline
    IF (ios .ne. 0) goto 98

    ! the 2nd line contains the nr of measurements and
    ! the nr of ranges per measurement
    read(fileunit,*,iostat=ios) nr_of_BRCs_in_file, &
                                nr_of_measurements_in_file, &
                                nr_of_range_gates_in_file
    IF (ios .ne. 0) goto 98

    nr_BRCs_available = nr_of_BRCs_in_file

    ! needed because the header is repeated for
    ! each BRC and reread in the BRC loop below

    rewind(fileunit)

    !  #[ sanity check on the input data

    IF (read_which_BRC .gt. nr_BRCs_available) THEN
       print *,"ERROR reading backscatter data:"
       print *,"it is not possible to read the ",read_which_BRC,"th BRC"
       print *,"since this file only holds ",nr_BRCs_available," BRCs."
       error_flag = error_reading_file
       return
    END IF

    IF (read_which_BRC .lt. 1) THEN
       print *,"ERROR reading backscatter data:"
       print *,"it is not possible to read the ",read_which_BRC,"th BRC"
       print *,"This number should always above 0"
       error_flag = error_reading_file
       return
    END IF

    ! check if they coincide with the values set by the initialisation
    IF (nr_of_measurements_in_file .ne. &
         size(WorkingData%Meas_Level_Data) ) THEN
       IF (nr_of_measurements_in_file .gt. &
            size(WorkingData%Meas_Level_Data)) THEN
          print *,"WARNING in ReadMeasData:"
          print *,"the WorkingData datastructure was initialised for using"
          print *,"nr_of_measurements = ",&
               size(WorkingData%Meas_Level_Data)
          print *,"measurement profiles, but this file "
          print *,"contains: ",nr_of_measurements_in_file," measurements !!!"
          print *,"excess measurement data will be skipped ..."
       ELSE
          print *,"ERROR in ReadMeasData:"
          print *,"the WorkingData datastructure was initialised for using"
          print *,"nr_of_measurements = ",&
               size(WorkingData%Meas_Level_Data)
          print *,"measurement profiles, but this file only seems"
          print *,"to contain: ",nr_of_measurements_in_file," measurements !!!"
          
          error_flag = error_reading_file
          return
       END IF
    END IF

    IF ( nr_of_range_gates_in_file .lt. N_range_gates) THEN
       IF (LocalVerbosity >= VerbosityWarn) THEN
          print *,"WARNING in ReadMeasData:"
          print *,"the Mie measurement datastructure was initialised for using"
          print *,"nr_of_range_gates = ",N_range_gates
          print *,"range gates per profile, but this file only seems"
          print *,"to contain: ",nr_of_range_gates_in_file,&
               " range gates per profile !!!"
          print *,"the remaining range gates will contain missing values !"
       END IF
    ELSE
       IF ( nr_of_range_gates_in_file .gt. N_range_gates) THEN
          print *,"ERROR in ReadMeasData:"
          print *,"the Mie measurement datastructure was initialised for using"
          print *,"nr_of_range_gates = ",N_range_gates
          print *,"range gates per profile, but this file seems"
          print *,"to contain: ",nr_of_range_gates_in_file,&
               " range gates per profile !!!"
          print *,"There is not enough room to store all this data in "
          print *,"the WorkingData data structure !!!"
          error_flag = error_reading_file
          return
       END IF
    END IF

    IF ( nr_of_range_gates_in_file .lt. N_range_gates) THEN
       IF (LocalVerbosity >= VerbosityWarn) THEN
          print *,"WARNING in ReadMeasData:"
          print *,"the Rayleigh measurement datastructure was initialised for"
          print *,"using nr_of_range_gates = ",N_range_gates
          print *,"range gates per profile, but this file only seems"
          print *,"to contain: ",nr_of_range_gates_in_file,&
               " range gates per profile !!!"
          print *,"the remaining range gates will contain missing values !"
       END IF
    ELSE
       IF ( nr_of_range_gates_in_file .gt. N_range_gates) THEN
          print *,"ERROR in ReadMeasData:"
          print *,"the Rayleigh measurement datastructure was initialised for"
          print *,"using nr_of_range_gates = ",N_range_gates
          print *,"range gates per profile, but this file seems"
          print *,"to contain: ",nr_of_range_gates_in_file,&
               " range gates per profile !!!"
          print *,"There is not enough room to store all this data in "
          print *,"the WorkingData data structure !!!"
          error_flag = error_reading_file
          return
       END IF
    END IF

    !  #]

    brc_loop: DO brc=1,nr_BRCs_available

       print *,"reading backscatter data for brc: ",brc
    
       ! the 1st line contains some comments
       read(fileunit,"(a)",iostat=ios) dummyline
       IF (ios .ne. 0) goto 98

       ! the 2nd line contains the nr of measurements and
       ! the nr of ranges per measurement
       read(fileunit,*,iostat=ios) nr_of_BRCs_in_file, &
                                   nr_of_measurements_in_file, &
                                   nr_of_range_gates_in_file
       IF (ios .ne. 0) goto 98

       ! the 1st line in the brc-block contains some comments
       read(fileunit,"(a)",iostat=ios) dummyline
       IF (ios .ne. 0) goto 98

       N_meas = size(WorkingData%Meas_Level_Data)

       meas_loop: DO p=1,nr_of_measurements_in_file 
          !  #[ read the Rayleigh data

          rangegate_loop1: DO a_r=1,nr_of_range_gates_in_file
             read(fileunit,*,iostat=ios) data(1:7)
             IF (ios .ne. 0) goto 98

             ! skip remaining data if measurements array is too small
             ! in the WorkingData datastructure.
             IF (p .le. N_meas) THEN
                ! point to this RangeGate for shorter notation
                WD_RayleighRangeGate => WorkingData%Meas_Level_Data(p)%&
                                            RayleighMeas%RangeGate(a_r)

                ! copy the data into the "WorkingData" datastructure and
                ! round the altitudes to integer numbers to prevent the checks
                ! below to fail in case of numerical inaccuracies
                WD_RayleighRangeGate%alt_bottom_from_geoid = &
                     1._r8_*nint(data(1))
                WD_RayleighRangeGate%alt_top_from_geoid = &
                     1._r8_*nint(data(2))
                WD_RayleighRangeGate%obs_signal_level = data(6)

                ! take missing values into account
                ! (typically happens if we are below the orography)
                IF (WD_RayleighRangeGate%obs_signal_level .le. -0.5_r8_) THEN
                   WD_RayleighRangeGate%obs_signal_level = &
                        missing_indicator_real
                ELSE
                   WorkingData%Meas_Level_Data(p)%&
                        L1B_Input_Screening%Rayl_Meas%&
                        Bin_Screening(a_r)%Bin_QC = L1B_Rayl_Bin_OK
                END IF

                ! suppress the -0.00 values that are in the test datafile
                WD_RayleighRangeGate%obs_signal_level = &
                     abs(WD_RayleighRangeGate%obs_signal_level)

             END IF
          END DO rangegate_loop1
          !  #]
          !  #[ read the Mie data
          rangegate_loop2: DO a_m=1,nr_of_range_gates_in_file
             read(fileunit,*,iostat=ios) data(1:7)
             IF (ios .ne. 0) goto 98

             ! skip remaining data if measurements array is too small
             ! in the WorkingData datastructure. 
             IF (p .le. N_meas) THEN
                ! point to this RangeGate for shorter notation
                WD_MieRangeGate => WorkingData%Meas_Level_Data(p)%&
                                         MieMeas%RangeGate(a_m)

                ! copy the data into the "WorkingData" datastructure and
                ! round the altitudes to integer numbers to prevent the checks
                ! below to fail in case of numerical inaccuracies
                WD_MieRangeGate%alt_bottom_from_geoid = &
                     1._r8_*nint(data(1))
                WD_MieRangeGate%alt_top_from_geoid = &
                     1._r8_*nint(data(2))
                WD_MieRangeGate%obs_signal_level     = data(5)
                
                ! take missing values into account
                ! (typically happens if we are below the orography)
                IF (WD_MieRangeGate%obs_signal_level .le. -0.5_r8_) THEN
                     WD_MieRangeGate%obs_signal_level = missing_indicator_real
                ELSE
                   WorkingData%Meas_Level_Data(p)%L1B_Input_Screening%Mie_Meas%&
                        Bin_Screening(a_m)%Bin_QC = L1B_Mie_Bin_OK
                END IF

                ! suppress the -0.00 values that are in the test datafile
                WD_MieRangeGate%obs_signal_level = &
                     abs(WD_MieRangeGate%obs_signal_level)

             END IF
          END DO rangegate_loop2
          !  #]
       END DO meas_loop

       IF (brc .eq. read_which_BRC) exit brc_loop
       
       if (LocalVerbosity >= VerbosityReport) &
            print *,"requested BRC not yet reached, "//&
            "reading the next from the input file..."
    END DO brc_loop

    close(unit=fileunit)
    call free_lun(fileunit)

    if (LocalVerbosity >= VerbosityReport) THEN
       print *,"Successfully loaded BRC ",read_which_BRC," from file ",trim(filename)
       print *,"done reading data"
    END if

    return

98  print *,"ERROR: while reading input file: ",trim(filename)
    print *,"dummyline = ",trim(dummyline)
    error_flag = error_reading_file
    return

99  print *,"ERROR: unable to open input file: ",trim(filename)
    error_flag = error_opening_file
    return

  end subroutine Fill_WorkingData_With_Lite_old
    !  #]
  subroutine AddDummyLatLonData(WorkingData)
    !  #[
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output

    ! local variables
    integer   :: p,a
    TYPE(WD_MieRangeGateType), pointer      :: MieRangeGate 
    TYPE(WD_RayleighRangeGateType), pointer :: RayleighRangeGate 
    real(r8_) :: lat_start, lat_step
    real(r8_) :: lon_start, lon_step

    ! init
    lat_start = 55.0_r8_
    lon_start = 5.0_r8_
    lat_step = 0.6_r8_ * 1._r8_/111._r8_ ! 111 km/degree, so 1./111. degree/km
    lon_step = 0.8_r8_ * 1._r8_/111._r8_ ! 111 km/degree, so 1./111. degree/km
    DO p=1,size(WorkingData%Meas_Level_Data)
       ! set the datetime stamp such that collocation will be successfull
       call SetDateTime(WorkingData%Meas_Level_Data(p)%&
                        meas_centroid_datetime,&
                        2004,12,01,0,0,0._r8_)
       ! 01-DEC-2004 00:00:00.000000
       DO a=1,N_range_gates
          ! point to this RangeGate for shorter notation
          MieRangeGate => WorkingData%Meas_Level_Data(p)%MieMeas%RangeGate(a)
          ! copy the data into the "L2B" datastructure
          MieRangeGate%lat      = lat_start + (p-1)*lat_step
          MieRangeGate%lon      = lon_start + (p-1)*lon_step

          ! point to this RangeGate for shorter notation
          RayleighRangeGate => WorkingData%Meas_Level_Data(p)%&
                                    RayleighMeas%RangeGate(a)
          ! copy the data into the "L2B" datastructure
          RayleighRangeGate%lat = lat_start + (p-1)*lat_step
          RayleighRangeGate%lon = lon_start + (p-1)*lon_step
       END DO

    END DO

    return

  end subroutine AddDummyLatLonData
    !  #]  
  !------------------
end module LiteDataModule

