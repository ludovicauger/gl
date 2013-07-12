module warmuppulses
  !  #[ Description:

  ! A module to
  ! -determine whether a measurement has used warmup-pulses
  !  or not, to allow the classification step to deselect
  !  measurements that have used them.
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications: 
  !   17-jul-2008 J. de Kloe  initial version
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure,  only: L1B_BRC_DataType
  USE Working_DataStructure, only: WorkingDataType
  !USE EE_CFI_Datatypes,  only: IntAl, IntAs, IntAus, &
  !                       FAdoxy_to_IntAl,  FAdoxy_to_IntAs,  &
  !                       FAdoxy_to_IntAul, FAdoxy_to_IntAus, &
  !                       FAdoxy, missing_indicator_IntAul, &
  !                       SetFadoFull_or_Missing
  ! support modules
  !USE Numerics, only: r8_, &
  !                    int_to_real8, intarr_to_real8arr, &
  !                    missing_indicator_real_r8, missing_real,&
  !                    missing_indicator_integer, missing_int
  USE ErrorHandler, only: no_error
  USE AeolusConstants, only: N_range_gates
  !USE Logging, only: logmsg, log_warn
  !  #]
  !  #[ Parameter/Variable/Type declarations
  implicit none
  !  #]
  !  #[ Module interface

  ! all routines/functions are public unless stated otherwise below
  ! private section empty

  !  #]
contains
  !-------------
  subroutine CheckWarmupPulsesUsed(L1B,WorkingData, error_flag)
    !  #[
    TYPE(L1B_BRC_DataType), intent(in)    :: L1B         ! input
    TYPE(WorkingDataType),  intent(inout) :: WorkingData ! to store the result
    integer,                intent(out)   :: error_flag  ! output

    ! local variables
    integer :: m, N_meas, N_Pulses
    integer :: unused_pulses, num_warmup_pulses
    integer :: last_warmup_pulse, first_pulse_in_meas

    ! init
    error_flag = no_error

    ! determnine whether any warm-up pulses have
    ! been used, or not.
    ! This is needed to allow classification to discard warmup pulses 
    ! below a certain altitude.

    ! example: 
    ! total nr of pulses is always 1005.
    ! if N=20, P=50 (20 meas of 50 pulses)
    ! then 20*50=1000 pulses are used.
    ! The last 700 are nominal, so the first 1000-700=300
    ! where warmup pulses (and the first 5 where not used at all).
    ! The example values given as comment are for N=20, P=50

    ! warning: N_Meas and N_Pulses may in principle vary from
    ! BRC to BRC. Therefore we need to do this checking for warmup pulses
    ! inside the loop over the L1B BRC's, and store the result in the
    ! working data structure
    
    ! currently N_range_gates is imported from the AeolusConstants module
    ! although it is also stored in:
    ! N_range_gates = WorkingData%nr_of_range_gates
    ! (this only may become relevant for future missions, in case
    !  this number becomes adjustable)

    N_meas = WorkingData%nr_of_measurements
    ! alternative source for this number
    !N_meas = size(L1B%Geoloc_ADS%Meas_AOCS)

    N_Pulses = L1B%PCD_ADS%npulses

    ! see how many warmup pulses could possibly be used
    unused_pulses     = 1005-N_Meas*N_Pulses ! example: 5
    num_warmup_pulses = N_Meas*N_Pulses-700  ! example: 300
    if (num_warmup_pulses <0) num_warmup_pulses=0

    ! NOTE that in case num_warmup_pulses==0 this actually points
    ! to the last unused pulse, in which case the check below will
    ! never be true, so that doesn't hurt
    last_warmup_pulse = unused_pulses+num_warmup_pulses ! example: 305

    ! now loop over all L1B Measurements and bins
    ! to check whether any warm-up pulses have been used, or not.
    WarmupCheckMeasLoop: DO m=1,N_meas
       first_pulse_in_meas = 1005-(N_Meas-m+1)*N_Pulses+1 ! example for m=1:  6
       !last_pulse_in_meas = 1005-(N_Meas-m  )*N_Pulses   ! example for m=1: 55
       if (first_pulse_in_meas .le. last_warmup_pulse) then
          ! warmup were used !
          ! store the result in workingdata
          WorkingData%MieMeas(     m)%WarmupPulsesUsed = .true.
          WorkingData%RayleighMeas(m)%WarmupPulsesUsed = .true.
       end if
    END DO WarmupCheckMeasLoop

  end subroutine CheckWarmupPulsesUsed
    !  #]
  !-------------
end module warmuppulses
