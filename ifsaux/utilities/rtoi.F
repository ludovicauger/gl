      SUBROUTINE rtoi(real_v, int_v, n)
!
!**** SUBROUTINE rtoi - To convert from 64-bit REAL to INTEGER
!
!        S.Saarinen     ECMWF     27/6/95
!
!**   INTERFACE
!     ---------
!
!        CALL rtoi(real_v, int_v, n)
!     WHERE:
!           real_v = 64-bit REAL-vector (INPUT) of n elements
!                    each holding one integer value
!           int_v  = Integer vector (OUTPUT) of n elements:
!                    Only 32-bit range is accepted i.e.
!                    [-2147483648 ... 2147483647] which is the same as
!                    [-2**31 ... 2**31 - 1]
!           n      = length of the vectors
!
!
!-----------------------------------------------------------------------
!
      implicit none
      integer n
!-- The following MUST be 64-bit REALs [i.e. REAL(8) on Fortran-90]
      real(kind=8)  real_v(n)
      integer int_v(n)
      integer i

      do i=1,n
!J       int_v(i) = min(max(-2147483647,int(real_v(i))),2147483647)
         int_v(i) = int(min(max(-2000000000.0,real_v(i)),2000000000.0))
      enddo

      return
      END
