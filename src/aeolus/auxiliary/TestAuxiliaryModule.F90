program TestAuxiliaryModule
  !  #[ Description:
  !     This little program tests the AuxiliaryModule
  !     which is:
  !     -a temporary replacement for the module at ECMWF
  !      which retrieves the real NWP and auxiliary data
  !  #]
  !  #[ Modifications:
  !      J. de Kloe,   01-Apr-2005:  Original version.
  !      D. Tan    ,   26-Aug-2005:  Write 19 profiles to EE files with
  !                                  profile number used as version number
  !      J. de Kloe,   01-Sep-2005:  moved some datastructs to FixedHeader
  !     12-May-2006  D. Tan       Null use of ParKind1 module
  !     17-Aug-2006  P. Poli      Removed obsolete variables
  !     17-Apr-2007  D. Tan       Remove call to writeauxmetdata - phased out.
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  ! define the default integer and real to be used by the module
  USE Numerics, only: i_, r_, r8_
  ! define some parameters for verbosity control
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  ! define a module to handle errors and program aborts
  USE ErrorHandler, only: no_error, program_abort

  ! define profile type and a function to fill it with data
  USE AuxiliaryModule, only: profile_type, GetAuxiliaryData, &
       TestPrintAuxiliaryData, DeallocAuxiliaryData, &
       InitAuxiliaryModule

  !  #]
  !  #[ Parameter/Variable/Type declarations
  implicit none

  integer(i_)        :: num_profiles_to_skip  ! nr of profiles to skip
  integer(i_)        :: num_profiles_in_file  ! nr of profiles in_file
  integer(i_)        :: nprofiles  ! nr of profiles read
  integer(i_)        :: error_flag ! to be able to report errors in subroutines
  TYPE(profile_type), dimension(:), pointer :: profiles
  character(len=256) :: in_file ! filename to read aux ODB data from
! not used add the moment
!  character(len=256) :: knmi_file ! filename to read aux KNMI data from
  !  #]
  !  #[ The program code

  call InitAuxiliaryModule(error_flag,ChoosenVerbosity=VerbosityError)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitAuxiliaryModule")

  ! define some dummy testdata
  in_file = "./infile.dat"
!  knmi_file="./KNMI_19940910_200010_02_112_000012.asc"

num_profiles_in_file = 19

do num_profiles_to_skip = 0, ( num_profiles_in_file - 1 )

  ! call the get_aux routine to request the NWP data
  call GetAuxiliaryData( &
                         in_file,             & ! input
                         num_profiles_to_skip,& ! input
                         nprofiles,profiles,  & ! output
                         error_flag) !,          & ! output
!                         knmi_file=knmi_file, &
!                         num_knmi_profiles_to_skip_in=3+num_profiles_to_skip)

  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"get_auxiliary_data")

  ! print the result
!  print *,"test result:"
!  print *,"nprofiles = ",nprofiles
!  call TestPrintAuxiliaryData(profiles)

  ! free allocated memory when done
  nprofiles = nprofiles + 1 ! change it to test the check on nprofiles

  print *,"first deallocation call"
  call DeallocAuxiliaryData(profiles)

  print *,"second deallocation call"
  ! call it again to test the robustness
  call DeallocAuxiliaryData(profiles)

end do ! num_profiles_to_skip
  !  #]
end program TestAuxiliaryModule
