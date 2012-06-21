      SUBROUTINE FFT99(PX,PWORK,PTRIGS,KFAX,KDLON,KS)

!**** *FFT99* - FOURIER TRANSFORMATIONS
!               INTERFACE TO FFT992 OR RFFTMLT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *FFT99(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KDLON,KFFT,KS)

!        Explicit arguments :
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   FFT992
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-12-10
!        R. El Khatib 01-03-2006 : change to FFT992.
!     ------------------------------------------------------------------


      IMPLICIT LOGICAL(L)

      INTEGER KFAX(19)
      REAL(KIND=8) PX(KDLON+2),PTRIGS(KDLON+2)
      REAL(KIND=8) PWORK((KDLON+2)*64)

      CALL FFT992(PX,PTRIGS,KFAX,1,KDLON+2,KDLON,1,KS)

      RETURN
      END SUBROUTINE FFT99
