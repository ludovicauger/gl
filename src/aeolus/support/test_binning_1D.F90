program test_binning_1D
  !  #[ Description
  !--------------------------------------------
  ! test the 1D binning routines in binning.F90
  !
  ! Modifications:
  ! 24-01-2006 Jur Vogelzang  Original version
  !
  !--------------------------------------------
  !  #]
  !  #[ modules used
  use lunmanager, only: get_lun, free_lun
  use numerics, only: r8_
  use binning, only: binned_1D_data_type, init_1d_bin, add_to_1D_bin,&
                     sum_1D_bins, write_1D_bin, read_1D_bin, print_1D_bin, &
                     close_1D_bin
  use errorhandler, only: no_error, program_abort1
  !  #]
  !  #[ variables and parameters
  implicit none

  ! bin definition
  integer,          parameter :: NrBins = 5
  real(r8_),        parameter :: MinBin = 0.0_r8_
  real(r8_),        parameter :: MaxBin = 5.0_r8_
  character(len=*), parameter :: testfile = 'test_binning_1D.dat'

  type(binned_1D_data_type) :: bin1,bin2 ! Bin structs

  integer   :: fileunit ! File unit for I/O
  integer   :: i        ! Index
  integer   :: error_flag
  real(r8_) :: x        ! Variable to be binned
  !  #]
  !  #[ program code
  print *,'Program test_binning_1D '

  ! Initialise bin1 and fill it with the numbers -1.0 to 6.0 in steps of 0.5
  call init_1D_bin(bin1,NrBins,MinBin,MaxBin,error_flag,debug=.true.)
  if (error_flag .ne. no_error) &
       call program_abort1(error_flag,"init_1D_bin")

  DataLoop1: do i=-2,12
     x = 0.5_r8_*i
     call add_to_1D_bin(bin1,x)
  enddo Dataloop1

  print *,' '
  print *,'Bin1: Binning -1.0 to 6.0 with step 0.5 in bin'
  print *,'      with range [0,5] and bin size 1'
  call print_1D_bin(bin1)

  ! Initialise bin2 and fill it with the numbers -0.9 to 4.5 in steps of 0.3
  call init_1D_bin(bin2,NrBins,MinBin,MaxBin,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort1(error_flag,"init_1D_bin")

  DataLoop2: do i=-3,15
     x = 0.3_r8_*i
     call add_to_1D_bin(bin2,x)
  enddo Dataloop2

  print *,' '
  print *,'Bin2: Binning -0.9 to 4.5 with step 0.3 in bin'
  print *,'      with range [0,5] and bin size 1'
  call print_1D_bin(bin2)

  ! Write bin1 and bin2 on tape lun and read them in again in reverse order
  fileunit = get_lun()
  open(unit=fileunit,file=testfile,status='replace',action='write')
  call write_1D_bin(bin1,fileunit,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort1(error_flag,"write_1D_bin")
  call write_1D_bin(bin2,fileunit,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort1(error_flag,"write_1D_bin")
  close(fileunit,status='keep')

  call close_1D_bin(bin1)
  call close_1D_bin(bin2)

  open(unit=fileunit,file=testfile,status='old',action='read')
  call read_1D_bin(bin2,fileunit,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort1(error_flag,"read_1D_bin")
  call read_1D_bin(bin1,fileunit,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort1(error_flag,"read_1D_bin")
  close(fileunit, status='delete')
  call free_lun(fileunit)

  print *,' '
  print *,'Bin1 <--> Bin2 by writing on file and reading in again'

  print *,' '
  print *,'Bin1: Binning -1.0 to 6.0 with step 0.5 in bin'
  print *,'      with range [0,5] and bin size 1'
  call print_1D_bin(bin1)

  print *,' '
  print *,'Bin2: Binning -0.9 to 4.5 with step 0.3 in bin'
  print *,'      with range [0,5] and bin size 1'
  call print_1D_bin(bin2)

  ! Merge bin2 into bin1
  call sum_1D_bins(bin1,bin2,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort1(error_flag,"sum_1D_bin")

  print *,' '
  print *,'Bin2 merged into Bin1'
  print *,' '
  print *,'Bin1:'
  call print_1D_bin(bin1)

  call close_1D_bin(bin1)
  call close_1D_bin(bin2)

  print *,' '
  print *,'test_binning_1D finished successfull'
  !  #]
end program test_binning_1D
