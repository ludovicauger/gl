program main

  use stats_aggregator_mod
  use ifsobs_abort_mod

  implicit none

  type(stats_aggregator)       :: mystats
  type(stats_aggregator)       :: mystats2
  real(kind=jprl)              :: a(4)
  real(kind=jprl)              :: random(100)
  integer(kind=jpin)           :: expected_n
  real(kind=jprl)              :: expected_mean
  real(kind=jprl)              :: expected_var
  real(kind=jprl)              :: expected_std
  real(kind=jprl), parameter   :: tolerance = 1E-14
  logical                      :: pass
  integer(kind=jpin)           :: i
  real(kind=jprl), allocatable :: z(:)

  write(0,*) 'Starting : Unit tests for stats_aggregator'

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 1. Test that scalar aggregator works
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %aggregate with scalar values:'
  pass = .true.

  ! Put some scalar values into the aggregator
  call mystats%aggregate(1.0_jprl)
  call mystats%aggregate(2.0_jprl)
  call mystats%aggregate(3.0_jprl)
  call mystats%aggregate(4.0_jprl)

  expected_n    = 4_jpin
  expected_mean = 2.5_jprl
  expected_var  = 1.25_jprl

  if (mystats%n /= expected_n)         pass = .false.
  if (mystats%mean() /= expected_mean) pass = .false.
  if (mystats%var() /= expected_var)   pass = .false.

  if (pass) then
     write(0,*) '      PASSED: successfully calculated n, mean and variance using aggregation of scalar values'
  else
     write(0,*) 'FAIL: Output statistics not as expected.'
     write(0,*) ' %n      : expected ',expected_n,', got : ',mystats%n
     write(0,*) ' %mean() : expected ',expected_mean,', got : ',mystats%mean()
     write(0,*) ' %var()  : expected ',expected_var,', got : ',mystats%var()
     call ifsobs_abort()
  endif
  
  call mystats%reset()

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 2. Test that vector aggregator works
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %aggregate with array of values:'

  ! Put an array of values into the aggregator
  a(1) = 1.0_jprl
  a(2) = 2.0_jprl
  a(3) = 3.0_jprl
  a(4) = 4.0_jprl

  call mystats%aggregate(a)

  if (mystats%n /= expected_n)         pass = .false.
  if (mystats%mean() /= expected_mean) pass = .false.
  if (mystats%var() /= expected_var)   pass = .false.

  if (pass) then
     write(0,*) '      PASSED: successfully calculated n, mean and variance using aggregation from array of values'
  else
     write(0,*) 'FAIL: Output statistics not as expected.'
     write(0,*) ' %n      : expected ',expected_n,', got : ',mystats%n
     write(0,*) ' %mean() : expected ',expected_mean,', got : ',mystats%mean()
     write(0,*) ' %var()  : expected ',expected_var,', got : ',mystats%var()
     call ifsobs_abort()
  endif

  call mystats%reset()

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 3. Test with random numbers
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %n %mean() %std() %var() output as expected using random numbers:'

  call random_number(random)

  expected_n = size(random)
  expected_mean = sum(random) / size(random)
  expected_var = sum((random - expected_mean)**2) / real(expected_n,jprl)
  expected_std = sqrt(expected_var)

  ! First the scalar case
  do i=1,size(random)
     call mystats%aggregate(random(i))
  enddo

  if (mystats%n /= expected_n)                         pass = .false.
  if (abs(mystats%mean() - expected_mean) > tolerance) pass = .false.
  if (abs(mystats%var() - expected_var) > tolerance)   pass = .false.
  if (abs(mystats%std() - expected_std) > tolerance)   pass = .false.

  if (pass) then
     write(0,*) '      PASSED: successfully calculated statistics from random numbers (within floating point tolerances) ; scalar'
  else
     write(0,*) 'FAIL: Output statistics not as expected.'
     write(0,*) ' %n      : expected ',expected_n,', got : ',mystats%n
     write(0,*) ' %mean() : expected ',expected_mean,', got : ',mystats%mean()
     write(0,*) ' %var()  : expected ',expected_var,', got : ',mystats%var()
     write(0,*) ' %std()  : expected ',expected_std,', got : ',mystats%std()
     call ifsobs_abort()
  endif

  call mystats%reset()

  ! Now the vector case
  call mystats%aggregate(random)

  if (mystats%n /= expected_n)                         pass = .false.
  if (abs(mystats%mean() - expected_mean) > tolerance) pass = .false.
  if (abs(mystats%var() - expected_var) > tolerance)   pass = .false.
  if (abs(mystats%std() - expected_std) > tolerance)   pass = .false.

  if (pass) then
     write(0,*) '      PASSED: successfully calculated statistics from random numbers (within floating point tolerances) ; vector'
  else
     write(0,*) 'FAIL: Output statistics not as expected.'
     write(0,*) ' %n      : expected ',expected_n,', got : ',mystats%n
     write(0,*) ' %mean() : expected ',expected_mean,', got : ',mystats%mean()
     write(0,*) ' %var()  : expected ',expected_var,', got : ',mystats%var()
     write(0,*) ' %std()  : expected ',expected_std,', got : ',mystats%std()
     call ifsobs_abort()
  endif

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 4. Test combining aggregators; aggregation of aggregators
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing aggregation of stats_aggregator objects:'

  call mystats%reset()
  call mystats2%reset()

  call random_number(random)
  random = random - 0.5_jprl

  call mystats%aggregate(random)
  call mystats2%aggregate(-random)
  call mystats%aggregate(mystats2)

  ! Combined mean of random(:) and -random(:) should be zero
  if(mystats%mean() /= 0.0_jprl) pass = .false.

  if (pass) then
     write(0,*) '      PASSED: successfully combined two stats_aggregator objects'
  else
     write(0,*) 'FAIL: Output statistics not as expected.'
     write(0,*) '  Expected mean : 0.0, but got ',mystats%mean()
     call ifsobs_abort()
  endif

  ! Test with another sample dataset, this time with different number of values inside each
  call mystats%reset()
  call mystats2%reset()

  ! Fill some values into mystats2
  call mystats2%aggregate(1.0_jprl)
  call mystats2%aggregate(2.0_jprl)
  call mystats2%aggregate(3.0_jprl)
  
  ! Fill a single value into mystats
  call mystats%aggregate(4.0_jprl)

  ! Combine the two stats_aggregators
  call mystats%aggregate(mystats2)

  expected_n    = 4_jpin
  expected_mean = 2.5_jprl
  expected_var  = 1.25_jprl

  if (mystats%n /= expected_n)         pass = .false.
  if (mystats%mean() /= expected_mean) pass = .false.
  if (mystats%var() /= expected_var)   pass = .false.

  if (pass) then
     write(0,*) '      PASSED: successfully combined two stats_aggregators of uneven length and got expected results.'
  else
     write(0,*) 'FAIL: Output statistics not as expected.'
     write(0,*) ' %n      : expected ',expected_n,', got : ',mystats%n
     write(0,*) ' %mean() : expected ',expected_mean,', got : ',mystats%mean()
     write(0,*) ' %var()  : expected ',expected_var,', got : ',mystats%var()
     call ifsobs_abort()
  endif


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 5. Test %serialize and %deserialize
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %serialize and %deserialize:'
  
  if(mystats%n == 0)then  ! Ensure there is data in the aggregator or the test be invalid
      write(0,*) "PROGRAMMING ERROR: no data in the stats_aggregator"
      write(0,*) "  Please modify the test application to ensure that data is in there."
      call ifsobs_abort()
  endif

  z = mystats%serialize()
  call mystats2%deserialize(z)
  deallocate(z)

  if(mystats%n /= mystats2%n)           pass = .false.
  if(mystats%mean() /= mystats2%mean()) pass = .false.
  if(mystats%std() /= mystats2%std())   pass = .false.
  if(mystats%var() /= mystats2%var())   pass = .false.

  if (pass) then
     write(0,*) '      PASSED: successful use of %serialize and %deserialize with the stats_aggregator'
  else
     write(0,*) 'FAIL: %serialize and %deserialize was not successful. Output not as expected'
     write(0,*) ' %n      : expected ',mystats%n,', got : ',mystats2%n
     write(0,*) ' %mean() : expected ',mystats%mean(),', got : ',mystats2%mean()
     write(0,*) ' %var()  : expected ',mystats%var(),', got : ',mystats2%var()
     write(0,*) ' %std()  : expected ',mystats%std(),', got : ',mystats2%std()
     call ifsobs_abort()
  endif
  
end program main
