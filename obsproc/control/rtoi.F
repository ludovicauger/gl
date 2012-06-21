      SUBROUTINE rtoi(preal_v, kint_v, kl)

!**** SUBROUTINE rtoi - To convert from 64-bit REAL to INTEGER

!        S.Saarinen     ECMWF     27/6/95                                  

!**   INTERFACE                                                                 
!     ---------                                                                 

!        CALL rtoi(preal_v, kint_v, kl)
!     WHERE:
!           preal_v = 64-bit REAL-vector (INPUT) of n elements
!                     each holding one integer value
!           kint_v  = Integer vector (OUTPUT) of n elements:
!                     Only 32-bit range is accepted i.e.
!                     [-2147483647 ... 2147483647] which is the same as
!                     [-2**31 + 1 ... 2**31 - 1]
!           kl      = length of the vectors


!-----------------------------------------------------------------------        

      implicit none
      integer kl
!-- The following MUST be 64-bit REALs [i.e. REAL(8) on Fortran-90]
      real    preal_v(kl)
      integer kint_v(kl)
      integer j
      do j=1,kl
        kint_v(j) = min(max(-2147483647,int(preal_v(j))),2147483647)
      enddo
      END SUBROUTINE rtoi


