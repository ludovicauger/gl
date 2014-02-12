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
      USE PARKIND1, ONLY : JPIM
      implicit none
      INTEGER(KIND=JPIM) :: n
!-- The following MUST be 64-bit REALs [i.e. REAL(8) on Fortran-90]
      REAL(KIND=8) :: real_v(n)
      INTEGER(KIND=JPIM) :: int_v(n)
      INTEGER(KIND=JPIM) :: i

      do i=1,n
!J       int_v(i) = min(max(-2147483647,int(real_v(i))),2147483647)
        int_v(i)=int(min(max(-2000000000.0_8,real_v(i)),2000000000.0_8))
      enddo

      return
      ENDSUBROUTINE rtoi
