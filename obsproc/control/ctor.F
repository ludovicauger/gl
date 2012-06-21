      SUBROUTINE ctor(cDChar_v, Preal_v, Kl)

!**** SUBROUTINE ctor - To convert from CHAR to 64-bit REAL

!        S.Saarinen     ECMWF     27/6/95                                  

!**   INTERFACE                                                                 
!     ---------                                                                 

!        CALL ctor(cdChar_v, Preal_v, Kl)
!     WHERE:
!           cDChar_v = A character-string (INPUT) which contains the
!                      the ASCII-chars to be converted
!           Preal_v  = 64-bit REAL-vector (OUTPUT) of n elements
!                      each holding one ASCII-value [0..255]
!                      of a character after conversion
!           Kl       = length of the REAL-vector and character-string


!-----------------------------------------------------------------------        

      implicit none
      integer Kl
!-- The following MUST be 64-bit REALs [i.e. REAL(8) on Fortran-90]
#ifdef F90
!     real(8) Preal_v(Kl)
      real    Preal_v(Kl)
#else
!     real*8  Preal_v(Kl)
      real    Preal_v(Kl)
#endif
      character*(*) cDChar_v
      integer j
      do j=1,Kl
        Preal_v(j) = ichar(cdChar_v(j:j))
      enddo
      END SUBROUTINE ctor


