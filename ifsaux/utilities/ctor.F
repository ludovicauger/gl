      SUBROUTINE ctor(cDChar_v, Preal_v, K)
!
!**** SUBROUTINE ctor - To convert from CHAR to 64-bit REAL
!
!        S.Saarinen     ECMWF     27/6/95
!
!**   INTERFACE
!     ---------
!
!        CALL ctor(cdChar_v, Preal_v, K)
!     WHERE:
!           cDChar_v = A character-string (INPUT) which contains the
!                      the ASCII-chars to be converted
!           Preal_v  = 64-bit REAL-vector (OUTPUT) of n elements
!                      each holding one ASCII-value [0..255]
!                      of a character after conversion
!           K        = length of the REAL-vector and character-string
!
!
!-----------------------------------------------------------------------
!
      implicit none
      integer K
!-- The following MUST be 64-bit REALs [i.e. REAL(8) on Fortran-90]
!#ifdef F90
!      real(8) Preal_v(K)
!#else
      real(kind=8)  Preal_v(K)
!#endif
      character*(*) cDChar_v
      integer i

      do i=1,K
         Preal_v(i) = ichar(cdChar_v(i:i))
      enddo
      END
