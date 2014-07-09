!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Fortran module defining the kind of reals for the l95 and qg model

module kinds
  use, intrinsic :: iso_c_binding
  implicit none

  private
  public kind_real
  
  integer, parameter :: kind_real=c_double
end module kinds
