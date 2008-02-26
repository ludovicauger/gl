program TestAMD_DataStructure
  !  #[ Description
  !     a simple test program to test the AMD_DataStructure module
  !     created:     11-07-2005, by: D. Tan, ECMWF
  !     based on:    TestAMD_DataStructure by Jos de Kloe, KNMI.
  !
  !     Modifications
  !      31-Jan-2006 D. Tan      Original version
  !      12-May-2006 D. Tan      Null use of ParKind1 module
  !
  !  #]
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AMD_Datastructure
  USE ErrorHandler, only: no_error, program_abort

  implicit none

  TYPE(AMD_DataType) :: AMD
  integer(i_)        :: error_flag
  integer(i_), parameter :: N_model_levels         = 60

  print *,"test AMD_DataStructure"

  call Init_AMD_DataStructure(AMD, N_model_levels, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_DataStructure")
  print *,"structure is initialised"

  call Delete_AMD_DataStructure(AMD)
  print *,"structure is deleted"

end program TestAMD_DataStructure
