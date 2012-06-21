SUBROUTINE itor(kint_v, preal_v, kl)

!**** SUBROUTINE itor - To convert from INTEGER to 64-bit REAL

!        S.Saarinen     ECMWF     27/6/95                                  

!**   INTERFACE                                                                 
!     ---------                                                                 

!        CALL itor(kint_v, preal_v, kl)
!     WHERE:
!           kint_v  = Integer vector (INPUT) of n elements:
!                    Only 32-bit range is accepted i.e.
!                    [-2147483647 ... 2147483647] which is the same as
!                    [-2**31 + 1 ... 2**31 - 1]
!           preal_v = 64-bit REAL-vector (OUTPUT) of n elements
!                    each holding one integer value after conversion
!           kl      = length of the vectors


!-----------------------------------------------------------------------        


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM) :: kl
!-- The following MUST be 64-bit REALs [i.e. REAL(8) on Fortran-90]
REAL(KIND=JPRB) ::    preal_v(kl)
INTEGER(KIND=JPIM) :: kint_v(kl)
INTEGER(KIND=JPIM) :: j
do j=1,kl
  preal_v(j) = min(max(-2147483647,kint_v(j)),2147483647)
enddo
END SUBROUTINE itor



