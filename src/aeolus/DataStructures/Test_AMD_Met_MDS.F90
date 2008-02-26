program TestAMD_Met_MDS
  !  #[ Description
  !     a simple test program to test the AMD_Met_MDS module
  !     created:     01-Feb-2006, by: D. Tan, ECMWF
  !     based on:    Test_L2B_Rayleigh_MDS by Jos de Kloe, KNMI.
  !
  !     Modifications
  !      D. Tan     01-Feb-2006 Original version
  !      D. Tan     02-Feb-2006 Change IntAs to IntAus for Num_Model_Layers.
  !      12-May-2006  D. Tan       Null use of ParKind1 module
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AMD_Met_MDS, only: AMD_Met_MDS_type, Init_AMD_Met_MDS, &
                              Print_AMD_Met_MDS, Delete_AMD_Met_MDS,&
                              GetByteSize_Met_Layer, &
                              GetByteSize_AMD_Met_MDS
  USE EE_CFI_Datatypes, only: IntAs, IntAl, IntAus
  USE Numerics, only: i_
  USE ErrorHandler, only: no_error  
!  USE L2B_SummaryVarsMod, only: L2B_SummaryVars_Type, Init_L2B_SummaryVars

  !  #]
  !  #[ variables
  implicit none
  TYPE(AMD_Met_MDS_type), pointer :: test_AMD_Met_MDS
  integer(i_) :: error_flag
!  TYPE(L2B_SummaryVars_Type)       :: L2B_SummaryVars

  integer(IntAl) :: c_bytesize
  !  #]
  !  #[ program code
  nullify(test_AMD_Met_MDS)

!  call Init_AMD_SummaryVars(AMD_SummaryVars,error_flag)
!  IF (error_flag .ne. no_error) THEN
!     print *,"error reported by Init_AMD_SummaryVars"
!     stop
!  ENDIF

  print *,"first try, before allocating this MDS"
  print *,"(this should trigger an error...)"
  call Init_AMD_Met_MDS(test_AMD_Met_MDS, &
                             0_IntAus, &
                             error_flag)
!DT: AMD_SummaryVars not passed
  if (error_flag .ne. no_error) then
     print *,"error reported by Init_AMD_Met_MDS():"
     print *,"error_flag = ",error_flag
  endif

  call print_AMD_Met_MDS(test_AMD_Met_MDS, error_flag)
  if (error_flag .ne. no_error) then
     print *,"error reported by Print_AMD_Met_MDS():"
     print *,"error_flag = ",error_flag
  endif

  allocate(test_AMD_Met_MDS)

  print *,"next try, after allocating this MDS"

  call Init_AMD_Met_MDS(test_AMD_Met_MDS, &
!AMD_SummaryVars, &
                             60_IntAus, error_flag)
!                             91_IntAus, error_flag)
  if (error_flag .ne. no_error) then
     print *,"error reported by Init_AMD_Mie_Met_MDS():"
     print *,"error_flag = ",error_flag
  endif

  call print_AMD_Met_MDS(test_AMD_Met_MDS, error_flag, &
                              PrintAll=.false.)
  if (error_flag .ne. no_error) then
     print *,"error reported by Print_AMD_Met_MDS():"
     print *,"error_flag = ",error_flag
  endif

  print *,"reporting size:"

  c_bytesize = GetByteSize_Met_Layer()
  print *,"c_bytesize for AMD_Met_Layer = ",c_bytesize

  c_bytesize = GetByteSize_AMD_Met_MDS(test_AMD_Met_MDS)
  print *,"c_bytesize for AMD_Met_MDS = ",c_bytesize

  print *,"done"

  call Delete_AMD_Met_MDS(test_AMD_Met_MDS)
  deallocate(test_AMD_Met_MDS)
  !  #]
end program TestAMD_Met_MDS
