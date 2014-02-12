program Test_AuxCal_DataStructure
  !  #[ Description
  !     a simple test program to test the AuxCal_DataStructure module
  !     created:     06-Jul-2011, by: J. de Kloe
  !
  !  Modifications:
  !  06-Jul-2011 J. de Kloe  Initial version
  !  23-Feb-2012 J. de Kloe  adapt to small interface adjustment
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AuxCal_DataStructure
  USE EE_CFI_Datatypes, only: IntAl, IntAs
  USE Logging, only: program_abort
  USE ErrorHandler, only: no_error, error_allocate
  !  #]
  !  #[ variables
  implicit none

  TYPE(Cal_Coeff_Mie_type)    :: Cal_Coeff_Mie
  TYPE(Cal_Coeff_Ray_PT_type) :: Cal_Coeff_Ray_PT
  TYPE(Cal_Coeff_Ray_P_type)  :: Cal_Coeff_Ray_P
  TYPE(Cal_Coeff_Ray_type)    :: Cal_Coeff_Ray
  TYPE(CAL_DS_type)           :: CAL_DS
  TYPE(AuxCal_DataType)       :: AuxCal

  integer                  :: error_flag, AllocStatus
  integer(IntAus)          :: Num_P, Num_T, Num_fd, Num_FP
  integer                  :: c_bytesize
  !  #]
  !  #[ code to test the Cal_Coeff_Mie_type
  print *,"---------------------------"
  print *,"testing: Cal_Coeff_Mie_type"

  Num_fd = 61
  call Init_Cal_Coeff_Mie(Cal_Coeff_Mie, Num_fd, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Cal_Coeff_Mie")

  call Print_Cal_Coeff_Mie(Cal_Coeff_Mie,"Cal_Coeff_Mie",PrintAll=.false.,&
                           error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_Cal_Coeff_Mie")

  c_bytesize = GetByteSize_Cal_Coeff_Mie(Cal_Coeff_Mie)
  print *,"GetByteSize_Cal_Coeff_Mie(Cal_Coeff_Mie) = ",c_bytesize

  call Delete_Cal_Coeff_Mie(Cal_Coeff_Mie)
  !  #]
  !  #[ code to test the Cal_Coeff_Ray_PT_type
  print *,"---------------------------"
  print *,"testing: Cal_Coeff_Ray_PT_type"

  Num_fd = 61
  call Init_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT, Num_fd, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Cal_Coeff_Ray_PT")

  call Print_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT,"Cal_Coeff_Ray_PT",&
                             PrintAll=.false., error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_Cal_Coeff_Ray_PT")

  c_bytesize = GetByteSize_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT)
  print *,"GetByteSize_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT) = ",c_bytesize

  call Delete_Cal_Coeff_Ray_PT(Cal_Coeff_Ray_PT)
  !  #]
  !  #[ code to test the Cal_Coeff_Ray_P_type
  print *,"---------------------------"
  print *,"testing: Cal_Coeff_Ray_P_type"

  Num_T = 201 ! 161
  Num_fd = 61
  call Init_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P, Num_T, Num_fd, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Cal_Coeff_Ray_P")

  call Print_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P,"Cal_Coeff_Ray_P",&
                             PrintAll=.false., error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_Cal_Coeff_Ray_P")

  c_bytesize = GetByteSize_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P)
  print *,"GetByteSize_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P) = ",c_bytesize

  call Delete_Cal_Coeff_Ray_P(Cal_Coeff_Ray_P)
  !  #]
  !  #[ code to test the Cal_Coeff_Ray_type
  print *,"---------------------------"
  print *,"testing: Cal_Coeff_Ray_type"

  Num_P = 104 !  23
  Num_T = 201 ! 161
  Num_fd = 61
  call Init_Cal_Coeff_Ray(Cal_Coeff_Ray, Num_P, Num_T, Num_fd, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Cal_Coeff_Ray")

  call Print_Cal_Coeff_Ray(Cal_Coeff_Ray,"Cal_Coeff_Ray",PrintAll=.false.,&
                           error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_Cal_Coeff_Ray")

  c_bytesize = GetByteSize_Cal_Coeff_Ray(Cal_Coeff_Ray)
  print *,"GetByteSize_Cal_Coeff_Ray(Cal_Coeff_Ray) = ",c_bytesize

  call Delete_Cal_Coeff_Ray(Cal_Coeff_Ray)
  !  #]
  !  #[ code to test the RBC_DS_type
  print *,"--------------------------"
  print *,"testing: AuxCal_DS_type"

  Num_P  = 104 !  23
  Num_T  = 201 ! 161
  Num_fd = 61
  Num_FP = 1201

  call Init_CAL_DS(CAL_DS, Num_P, Num_T, Num_fd, Num_FP, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_CAL_DS")

  ! WARNING: PrintAll=.true. will generate about 57 MB ascii output !!!
  call Print_CAL_DS(CAL_DS,"CAL_DS",PrintAll=.false.,error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_CAL_DS")

  c_bytesize = GetByteSize_CAL_DS(CAL_DS)
  print *,"GetByteSize_CAL_DS(CAL_DS) = ",c_bytesize

  call Delete_CAL_DS(CAL_DS)
  !  #]
  !  #[ code to test the RBC_DataStructure
  print *,"testing: AuxCal_DataStructure"

  Num_P  =  31 ! 104 !  23
  Num_T  = 161 ! 201
  Num_fd = 61
  Num_FP = 1201

  call Init_AuxCal_DataStructure(AuxCal, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AuxCal_DataStructure")
  print *,"structure is initialised"

  allocate(AuxCal%CAL_DS,STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"Test_AuxCal_DataStructure")

  call Init_CAL_DS(AuxCal%CAL_DS, Num_P, Num_T, Num_fd, Num_FP, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_CAL_DS")

  call Print_AuxCal_DataStructure(AuxCal, "AuxCal", PrintAll=.false.,&
                                   error_flag= error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_AuxCal_DataStructure")

  c_bytesize = GetByteSize_AuxCal_DataStr_KVT(AuxCal)
  print *,"GetByteSize_AuxCal_DataStr_KVT(AuxCal) = ",c_bytesize

  call Delete_AuxCal_DataStructure(AuxCal)
  print *,"structure is deleted"
  !  #]
end program Test_AuxCal_DataStructure
