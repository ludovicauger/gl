program Test_L2B_AuxPar_DataStructure
  !  #[ Description
  !     a simple test program to test the l2b_auxpar_datastructure module
  !     created by: J. de Kloe, KNMI
  !
  !     Modifications:
  !       16-Jan-2008 J. de Kloe phase out integer kind i_
  !       02-Jun-2016 J. de Kloe add some actual tests on the profiles
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE EE_CFI_Datatypes, only: FAdoxy
  USE FixedHeader, only: Init_FH
  USE MainProductHeader, only: Init_MPH
  USE L2B_AuxPar_SPH, only: Init_L2B_AuxPar_SPH
  USE L2B_AuxPar_DataStructure, only: Init_L2B_AuxPar, Delete_L2B_AuxPar, &
       Print_L2B_AuxPar, L2B_AuxPar_Type, &
       Init_FH_Default_Fields, Init_MPH_Default_Fields, &
       Init_WVM_Params, Init_Screening_Params, Get_Threshold_Profile_SR_Mie
  USE ProfileInterpolate, only: profile_type, interpolate
  USE ErrorHandler, only: no_error
  USE Logging, only: program_abort, log_error, logmsg
  !  #]
  !  #[ variables
  implicit none
  TYPE(L2B_AuxPar_Type) :: test_L2B_AuxPar_GADS
  integer               :: error_flag, count, i, AllocStatus
  TYPE(profile_type)    :: Threshold_Profile_SR_Mie
  real(FAdoxy) :: val
  !  #]
  !  #[ program code

  !  #[ allocate and init everything to missing
  call Init_L2B_AuxPar(test_L2B_AuxPar_GADS,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L2B_AuxPar")

  allocate(test_L2B_AuxPar_GADS%FH, &
           test_L2B_AuxPar_GADS%MPH, &
           test_L2B_AuxPar_GADS%SPH, &
           test_L2B_AuxPar_GADS%Data, &
           stat=AllocStatus)
  if (AllocStatus .ne. 0) then
     call logmsg(log_error,"ALLOCATION ERROR ... ")
     call program_abort(error_flag, "Test_L2B_AuxPar_DataStructure")
  end if

  call Init_FH(test_L2B_AuxPar_GADS%FH, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag, "Init_FH")

  call Init_MPH(test_L2B_AuxPar_GADS%MPH, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag, "Init_SPH")

  call Init_L2B_AuxPar_SPH(test_L2B_AuxPar_GADS%SPH, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag, "Init_L2B_AuxPar_SPH")

  call Init_FH_Default_Fields(test_L2B_AuxPar_GADS%Data%FH_Default_Fields)
  call Init_MPH_Default_Fields(test_L2B_AuxPar_GADS%Data%MPH_Default_Fields)
  call Init_WVM_Params(test_L2B_AuxPar_GADS%Data%WVM_Params)
  call Init_Screening_Params(test_L2B_AuxPar_GADS%Data%Screening_Params)
  !  #]
  !  #[ insert a dummy threshold profile to test it
  count=4
  allocate(test_L2B_AuxPar_GADS%Data%WVM_Params%&
           Classification_Params%Threshold_SR_Mie(count), stat=AllocStatus)
  IF (AllocStatus .ne. 0) THEN
  call logmsg(log_error,"ALLOCATION ERROR ... ")
     call program_abort(error_flag, "Test_L2B_AuxPar_DataStructure")
  END IF

  DO i=1,count
     test_L2B_AuxPar_GADS%Data%WVM_Params%&
          Classification_Params%Threshold_SR_Mie(i)%Threshold_Value = i**2
     test_L2B_AuxPar_GADS%Data%WVM_Params%&
          Classification_Params%Threshold_SR_Mie(i)%Altitude = i ! [km]
  END DO
  !  #]
  ! do a test print
  call Print_L2B_AuxPar(test_L2B_AuxPar_GADS, &
                        "test_L2B_AuxPar_GADS", error_flag)

  ! get a threshold profile
  call Get_Threshold_Profile_SR_Mie(test_L2B_AuxPar_GADS%Data%WVM_Params%&
           Classification_Params, Threshold_Profile_SR_Mie, error_flag)

  print *,"REALACC(12)"
  DO i=1,count+1
     val = interpolate(Threshold_Profile_SR_Mie, wanted_z=i*1.e3_FAdoxy)
     print *,"Altitude: ", i*1.e3_FAdoxy, " value: ", val
  END DO
  val = interpolate(Threshold_Profile_SR_Mie, wanted_z=1200.0_FAdoxy)
  print *,"Altitude: ", 1200.0_FAdoxy, " value: ", val
  print *,"ENDREALACC"
  
  ! delete everything
  call Delete_L2B_AuxPar(test_L2B_AuxPar_GADS)

  print *,"done"

  !  #]
end program Test_L2B_AuxPar_DataStructure
