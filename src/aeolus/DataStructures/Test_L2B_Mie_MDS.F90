program TestL2B_Mie_MDS
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_Mie_MDS, only: L2B_Mie_MDS_type, Init_L2B_Mie_MDS, &
                         Print_L2B_Mie_MDS, Delete_L2B_Mie_MDS,&
                         Get_ByteSize_L2B_Mie_Height_Bin, &
                         Get_ByteSize_L2B_Mie_Profile, &
                         Get_ByteSize_L2B_Mie_MDS
  USE EE_CFI_Datatypes, only: IntAs, IntAl, IntAuc
  USE Numerics, only: i_
  USE ErrorHandler, only: no_error  
!  USE L2B_SummaryVarsMod, only: L2B_SummaryVars_Type, Init_L2B_SummaryVars
  !  #]
  !  #[ variables
  implicit none
  TYPE(L2B_Mie_MDS_type), pointer :: test_L2B_Mie_MDS
  integer(i_) :: error_flag
!  TYPE(L2B_SummaryVars_Type)       :: L2B_SummaryVars

  integer(IntAl) :: c_bytesize
  !  #]
  !  #[ program code
  nullify(test_L2B_Mie_MDS)

!  call Init_L2B_SummaryVars(L2B_SummaryVars,error_flag)
!  IF (error_flag .ne. no_error) THEN
!     print *,"error reported by Init_L2B_SummaryVars"
!     stop
!  ENDIF

  print *,"first try, before allocating this MDS"
  print *,"(this should trigger an error...)"
  call Init_L2B_Mie_MDS(test_L2B_Mie_MDS, &
                             0_IntAs, 0_IntAs, 0_IntAs, &
                             error_flag)
  if (error_flag .ne. no_error) then
     print *,"error reported by Init_L2B_Mie_MDS():"
     print *,"error_flag = ",error_flag
  endif

  call print_L2B_Mie_MDS(test_L2B_Mie_MDS, error_flag)
  if (error_flag .ne. no_error) then
     print *,"error reported by Print_L2B_Mie_MDS():"
     print *,"error_flag = ",error_flag
  endif

  allocate(test_L2B_Mie_MDS)

  print *,"next try, after allocating this MDS"

  call Init_L2B_Mie_MDS(test_L2B_Mie_MDS, &
                             67_IntAs, 5_IntAs, 24_IntAs, error_flag)
!                             77_IntAs, 5_IntAs, 24_IntAs, error_flag)
!                             27_IntAs, 5_IntAs, 18_IntAs, error_flag)
  if (error_flag .ne. no_error) then
     print *,"error reported by Init_L2B_Mie_MDS():"
     print *,"error_flag = ",error_flag
  endif

  call print_L2B_Mie_MDS(test_L2B_Mie_MDS, error_flag, &
                              PrintAll=.true.)
  if (error_flag .ne. no_error) then
     print *,"error reported by Print_L2B_Mie_MDS():"
     print *,"error_flag = ",error_flag
  endif

  print *,"Setting N-Obs_Actual to 1:"
  test_L2B_Mie_MDS%N_Obs_Mie_Actual=1_IntAs
  
  call print_L2B_Mie_MDS(test_L2B_Mie_MDS, error_flag, &
                              PrintAll=.true.)
  if (error_flag .ne. no_error) then
     print *,"error reported by Print_L2B_Mie_MDS():"
     print *,"error_flag = ",error_flag
  endif

  print *,"reporting size:"

  c_bytesize = Get_ByteSize_L2B_Mie_Height_Bin()
  print *,"c_bytesize for Mie_Height_Bin = ",c_bytesize

  c_bytesize = Get_ByteSize_L2B_Mie_Profile(test_L2B_Mie_MDS%Mie_Profile(1))
  print *,"c_bytesize for Mie_Profile = ",c_bytesize

  c_bytesize = Get_ByteSize_L2B_Mie_MDS(test_L2B_Mie_MDS,67_IntAuc,5_IntAuc)
  print *,"c_bytesize for Mie_MDS = ",c_bytesize

  print *,"done"

  call Delete_L2B_Mie_MDS(test_L2B_Mie_MDS)
  deallocate(test_L2B_Mie_MDS)
  !  #]
end program TestL2B_Mie_MDS
