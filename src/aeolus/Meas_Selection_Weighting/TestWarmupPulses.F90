program TestWarmupPulses
  !  #[ Description:
  !
  ! A test program to test the module warmuppulses.F90
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications: 
  !   17-jul-2008 J. de Kloe  initial version
  !   23-Oct-2008 J. de Kloe  adapted to changed InitWorkingdata call
  !   27-Oct-2008 J. de Kloe  adapted interface of Init_L1B_BRC_DataStructure
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE WarmupPulses, only: CheckWarmupPulsesUsed
  USE L1B_DataStructure,  only: L1B_BRC_DataType, Init_L1B_BRC_DataStructure,&
                                Delete_L1B_BRC_DataStructure
  USE L1B_PCD_ADS, only: Init_L1B_PCD_ADS, Delete_L1B_PCD_ADS
  USE Working_DataStructure, only: WorkingDataType, InitWorkingData, &
                                   DeleteWorkingData
  USE EE_CFI_Datatypes,  only: IntAs, IntAul
  ! support modules
  USE ErrorHandler, only: no_error, program_abort
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ variables
  implicit none

  TYPE(L1B_BRC_DataType) :: L1B
  TYPE(WorkingDataType)  :: WorkingData
  integer        :: error_flag, m
  integer        :: first_pulse_in_meas, last_pulse_in_meas
  integer        :: unused_pulses, num_warmup_pulses
  integer(IntAs) :: N_Meas, N_Pulses
  integer(IntAs) :: N_Obs_Mie_max, N_Obs_Rayleigh_max
  character(len=256) :: text,text2
  !  #]
  !  #[ initialise
  print *,"testing subroutine CheckWarmupPulsesUsed:"
  error_flag = no_error

  N_Meas             = 20
  N_Pulses           = 50
  N_Obs_Mie_max      = 1 ! not used for this test, so dummy value
  N_Obs_Rayleigh_max = 1 ! not used for this test, so dummy value

  ! note that the only number from this L1B_BRC dataset used for this
  ! test is: L1B%PCD_ADS%npulses
  call Init_L1B_BRC_DataStructure(L1B, NF_Order=0_IntAul, &
                                  error_flag=error_flag, &
                                  use_PCD_dataset=.true.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_BRC_DataStructure")

  ! input numbers are default integers here!
  call Init_L1B_PCD_ADS(L1B%PCD_ADS, int(N_meas), &
                        int(N_range_gates), error_flag)   
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_PCD_ADS")

  ! fill the numbers that will be used inside CheckWarmupPulsesUsed()
  L1B%PCD_ADS%nmeas   = N_Meas
  L1B%PCD_ADS%npulses = N_Pulses

  ! alle getallen zijn IntAs
  call InitWorkingData(WorkingData, N_range_gates, N_Meas, N_Pulses, &
                       N_Obs_Mie_max, N_Obs_Rayleigh_max, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitWorkingData")
  !  #]
  !  #[ the actual test
  call CheckWarmupPulsesUsed(L1B,WorkingData, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"CheckWarmupPulsesUsed")
  ! print the results
  unused_pulses     = 1005-N_Meas*N_Pulses
  num_warmup_pulses = N_Meas*N_Pulses-700
  if (num_warmup_pulses <0) num_warmup_pulses=0
  print *,"not used pulses:   ",unused_pulses
  print *,"num_warmup_pulses: ",num_warmup_pulses
  WarmupCheckMeasLoop: DO m=1,N_meas
     text  = ""
     text2 = ""
     write(text,"(a,i2.2)") "Measurement #",m
     if (WorkingData%MieMeas(m)%WarmupPulsesUsed) then
        text = trim(text)//" did use warmup pulses"
     else
        text = trim(text)//" did NOT use warmup pulses"
     end if
     first_pulse_in_meas = 1005-(N_Meas-m+1)*N_Pulses+1
     last_pulse_in_meas  = 1005-(N_Meas-m  )*N_Pulses 
     write(text2,"(a,i4,a,i4)") "; pulses used: ",first_pulse_in_meas,&
                                " upto ",       last_pulse_in_meas
     print *,trim(text)//trim(text2)
  END DO WarmupCheckMeasLoop
  !  #]
  !  #[ cleaning up
  call DeleteWorkingData(WorkingData)
  call Delete_L1B_PCD_ADS(L1B%PCD_ADS)
  call Delete_L1B_BRC_DataStructure(L1B)
  !  #]
end program TestWarmupPulses
