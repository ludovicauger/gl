program GenerateTestAccdCounts
  !  #[ Description
  !---------------------------------------------------
  ! purpose: a program to generate test data (accd counts)
  !          to enable testing the MieResponse module
  !          
  !    Written by:  Jos de Kloe.
  !    created:     28-Jan-2008
  !
  !    Modifications
  !    -------------
  !    30-JAN-2008  D. Tan     Remove sqrt from parameter
  !    31-JAN-2008  D. Tan     Add one IntAus type conversion
  !    25-Aug-2008  J. de Kloe moved some functions/subroutines to a new
  !                            module, to enable reusing them
  !---------------------------------------------------
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE EE_CFI_Datatypes, only: IntAus, IntAuc, FAdoxy, maxval_IntAus
  USE numerics, only: r8_
  USE random_gaussian, only: init_random_nr_generator, gaussian_rnd_nr
  USE gaussian_module, only: gaussian
  !  #]
  !  #[ variables
  implicit none 

  integer(IntAuc), parameter :: numACCDCols        = 20
  integer(IntAuc), parameter :: numUsefulACCDCols  = 16
  integer(IntAuc), parameter :: firstUsefulACCDCol = 3
  integer(IntAus), dimension(numACCDCols) :: AccdInt
  real(FAdoxy),   dimension(numACCDCols) :: AccdReal
  real(FAdoxy) :: pixel_location
  integer :: i
  !  #]
  !  #[ definition of testcase 2
  !character(len=*), parameter :: case_text = "no noise, zero wind"
  !real(FAdoxy), parameter :: BackgroundLevel = 1580._r8_
  !real(FAdoxy), parameter :: NoiseLevel      =    0._r8_
  !real(FAdoxy), parameter :: PeakHeight      = 1400._r8_ ! above background
  !real(FAdoxy), parameter :: PeakWidth       =    0.5_r8_
  !real(FAdoxy), parameter :: PeakOffset      =    0.0_r8_
  !real(FAdoxy) :: pixel_location
  !  #]
  !  #[ definition of testcase 3
  !character(len=*), parameter :: case_text = "noise, zero wind"
  !real(FAdoxy), parameter :: BackgroundLevel = 1580._r8_
  !real(FAdoxy), parameter :: NoiseLevel      =   44._r8_
  !real(FAdoxy), parameter :: PeakHeight      = 1400._r8_ ! above background
  !real(FAdoxy), parameter :: PeakWidth       =    1.4_r8_
  !real(FAdoxy), parameter :: PeakOffset      =    0.0_r8_
  !  #]
  !  #[ definition of testcase 4
  !character(len=*), parameter :: case_text = "noise, nonzero wind"
  !real(FAdoxy), parameter :: BackgroundLevel = 1580._r8_
  !real(FAdoxy), parameter :: NoiseLevel      =   44._r8_
  !real(FAdoxy), parameter :: PeakHeight      = 1400._r8_ ! above background
  !real(FAdoxy), parameter :: PeakWidth       =    1.4_r8_
  !real(FAdoxy), parameter :: PeakOffset      =    2.5_r8_
  !  #]
  !  #[ definition of testcase 5
  !character(len=*), parameter :: case_text = "no noise, zero wind, overflow"
  !real(FAdoxy), parameter :: BackgroundLevel = 1580._r8_
  !real(FAdoxy), parameter :: NoiseLevel      =    0._r8_
  !real(FAdoxy), parameter :: PeakHeight      = 280000._r8_ ! above background
  !real(FAdoxy), parameter :: PeakWidth       =    1.4_r8_
  !real(FAdoxy), parameter :: PeakOffset      =    0._r8_
  !  #]
  !  #[ definition of testcase 6
  character(len=*), parameter :: case_text = "noise, nonzero wind, overflow"
  real(FAdoxy), parameter :: BackgroundLevel = 1580._r8_
  real(FAdoxy), parameter :: NoiseLevel      =   22._r8_
  real(FAdoxy), parameter :: PeakHeight      = 280000._r8_ ! above background
  real(FAdoxy), parameter :: PeakWidth       =    1.4_r8_
  real(FAdoxy), parameter :: PeakOffset      =    2.3_r8_
  !  #]
  !  #[ calc accd counts
  ! set the background level
  AccdReal(:) = BackgroundLevel
  
  call init_random_nr_generator(975123,219)

  do i=firstUsefulACCDCol,firstUsefulACCDCol+numUsefulACCDCols-1
     ! add some noise
     AccdReal(i) = AccdReal(i) + NoiseLevel*gaussian_rnd_nr()
     ! add the peak
     pixel_location = real(i,r8_)-10.5_r8_
     AccdReal(i) = AccdReal(i) + &
                   PeakHeight*gaussian(pixel_location,PeakOffset,PeakWidth)
     ! convert to 2 byte unsigned integer 
     ! to simulate storage in a L1B datafile
     AccdInt(i)  = int(AccdReal(i),IntAus)
     if (AccdInt(i) .gt. maxval_IntAus) &
          AccdInt(i) = modulo(AccdInt(i),maxval_IntAus+1_IntAus)
  end do
  !  #]
  !  #[ print results
  print *,"case: "//trim(case_text)
  print "(20(i5,1x))",(AccdInt(i),i=1,numACCDCols)
  !  #]
end program GenerateTestAccdCounts
