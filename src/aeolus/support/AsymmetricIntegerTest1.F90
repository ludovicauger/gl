program AsymmetricIntegerTest

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics
  implicit none

  integer(i1_) :: int1
  integer(i2_) :: int2
  integer(i4_) :: int4
  integer(i8_) :: int8

  ! test 1 byte integers
  int1 = -huge(int1)-1
  print *,"int1       = ",int1
  print *,"abs(int1)  = ",abs(int1)
  print *,"huge(int1) = ",huge(int1)

  ! test 2 byte integers
  int2 = -huge(int2)-1
  print *,"int2       = ",int2
  print *,"abs(int2)  = ",abs(int2)
  print *,"huge(int2) = ",huge(int2)

  ! test 4 byte integers
  int4 = -huge(int4)-1
  print *,"int4       = ",int4
  print *,"abs(int4)  = ",abs(int4)
  print *,"huge(int4) = ",huge(int4)

  ! test 8 byte integers
  int8 = -huge(int8)-1
  print *,"int8       = ",int8
  print *,"abs(int8)  = ",abs(int8)
  print *,"huge(int8) = ",huge(int8)

end program AsymmetricIntegerTest
