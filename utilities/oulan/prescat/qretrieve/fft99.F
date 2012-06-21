      SUBROUTINE FFT99(PX,PWORK,PTRIGS,KFAX,KDLON,KS)

!**** *FFT99* - FOURIER TRANSFORMATIONS
!               INTERFACE TO FFT991 OR RFFTMLT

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

!     Externals.   FFT991,RFFTMLT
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
!     ------------------------------------------------------------------


      IMPLICIT LOGICAL(L)

      INTEGER KFAX(19)
      REAL(KIND=8) PX(KDLON+2),PTRIGS(KDLON+2)
      REAL(KIND=8) PWORK((KDLON+2)*64)

      CALL FFT991(PX,PWORK,PTRIGS,KFAX,1,KDLON+2,KDLON,1,KS)

      RETURN
      END SUBROUTINE FFT99
