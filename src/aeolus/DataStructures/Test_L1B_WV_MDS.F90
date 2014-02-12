program Test_L1B_WV_MDS
  !  #[ Description
  !     a simple test program to test the L1B_WV_MDS module
  !     created: 04-Aug-2005, by: J. de Kloe, KNMI
  !
  ! Modifications:
  !  12-May-2006  D. Tan       Null use of ParKind1 module
  !  17-Oct-2007  J. de Kloe   added a nullify statement
  !  16-Jan-2008  J. de Kloe   phase out integer kind i_ 
  !  18-Nov-2010  J. de Kloe   adapt to changed interface of l1b_wv_mds
  !  07-Jul-2011  J. de Kloe   remove workarounds to read old L1B file versions
  !
  !  #]

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_WV_MDS
  USE ErrorHandler, only: no_error
  USE Logging, only: program_abort

  implicit none

  integer :: error_flag
  integer, parameter :: N_meas = 67
  integer, parameter :: N_range_gates = 24
  TYPE(L1B_WV_MDS_type), pointer :: WV_MDS

  nullify(WV_MDS)

  print *,"testing L1B_WV_MDS"
  allocate(WV_MDS)

  print *,"initialising"
  call Init_L1B_WV_MDS(WV_MDS, N_meas, N_range_gates, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_WV_MDS")

  print *,"printing datastructure: "
  call Print_L1B_WV_MDS(WV_MDS,"WV_MDS",.false.,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_L1B_WV_MDS")

  print *,"deleting"
  call Delete_L1B_WV_MDS(WV_MDS)

  deallocate(WV_MDS)
  print *,"test ended succesfull"

end program Test_L1B_WV_MDS
