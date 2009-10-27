module YOMLUN_IFSAUX

  ! a dummy module to make it possible to compile the routines in this dir.

  ! to allow compiling the files in the external directory
  ! the following values have been added
  ! (NOTE that the provided value may differ from what is used inside
  !  the ECMWF IFS build system, so these numbers should never
  !  actually be used !!!)

  integer, parameter :: NULOUT = 6 ! guessed to be stdout
  integer, parameter :: NULERR = 0 ! guessed to be stderr

end module YOMLUN_IFSAUX
