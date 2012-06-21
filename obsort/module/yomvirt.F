      MODULE yomvirt
c
c..   To hold data structures for virtual PE handling
c
c     Sami Saarinen, ECMWF, 20/1/1998
c

      implicit none

      integer :: vnproc
      integer :: vnprocA
      integer :: vnprocB

      logical :: is_virtual
      logical :: forced_virtual

      integer :: nrrpes         ! No. of "round-robin" virtual PEs

c--   My round robin (virtual) PEs
      integer, allocatable :: myrrpe(:)  ! Length = nrrpes
      
c--   Direct access to a myrrpe() element
      integer, allocatable :: nrridx(:)  ! Length = vnproc

c--   A truth table to tell whether particular virtual-PE# is mine
      logical, allocatable :: is_myrrpe(:) ! Length = vnproc + 1

      END MODULE yomvirt
