      SUBROUTINE itor(int_v, real_v, n)
!
!**** SUBROUTINE itor - To convert from INTEGER to 64-bit REAL
!
!        S.Saarinen     ECMWF     27/6/95
!
!**   INTERFACE
!     ---------
!
!        CALL itor(int_v, real_v, n)
!     WHERE:
!           int_v  = Integer vector (INPUT) of n elements:
!                    Only 32-bit range is accepted i.e.
!                    [-2147483648 ... 2147483647] which is the same as
!                    [-2**31 ... 2**31 - 1]
!           real_v = 64-bit REAL-vector (OUTPUT) of n elements
!                    each holding one integer value after conversion
!           n      = length of the vectors
!
!
!-----------------------------------------------------------------------
!
      USE PARKIND1, ONLY : JPIM
      implicit none
      INTEGER(KIND=JPIM) :: n
!-- The following MUST be 64-bit REALs [i.e. REAL(8) on Fortran-90]
      REAL(KIND=8) :: real_v(n)
      INTEGER(KIND=JPIM) :: int_v(n)
      INTEGER(KIND=JPIM) :: i

      do i=1,n
         real_v(i) = min(max(-2147483647_JPIM,int_v(i)),2147483647_JPIM)
      enddo

      return
      ENDSUBROUTINE itor
