SUBROUTINE RMC0(PX,KDLSUR,KFFT)

!**** *RMC0*  - Fill imaginary part of the 0 spectral
!               coefficient to 0 in the case that FFT is skipped
!               because vector lenght is 1

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *RMC0

!        Explicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None


!     Reference.
!     ----------

!     Author.
!     -------
!        Jozef Vivoda, SHMI

!     Modifications.
!     --------------
!        Original : 99-06-04
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB

IMPLICIT NONE
REAL(KIND=JPRB)    ::  PX(*)
INTEGER(KIND=JPIM) ::  KDLSUR,KFFT,II,INDX

!* set imaginary part of 0 spectral coefficient to 0

DO II=1,KFFT
  INDX=(II-1)*KDLSUR+2
  PX(INDX)=_ZERO_
ENDDO

RETURN
END SUBROUTINE RMC0
