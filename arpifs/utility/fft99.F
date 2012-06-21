      SUBROUTINE FFT99(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)

!**** *FFT99* - FOURIER TRANSFORMATIONS
!               INTERFACE TO FFT991, FFT992 OR RFFTMLT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *FFT99(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)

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
!        Clive Temperton 98-01-22 : option to call FFT992
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NFFTCR, LNEWFFT
      USE YOMFFT   , ONLY : NFFTW

      IMPLICIT LOGICAL(L)

      INTEGER KFAX(19)
      REAL PX(KDLSUR*KFFT),PTRIGS(KLOEN*NFFTCR)
      REAL PWORK(KDLSUR*NFFTW*NFFTCR)

      IF(KFFT.GT.0)THEN
        IF(NFFTCR.EQ.1)THEN
          IF (LNEWFFT) THEN
            CALL FFT992(PX,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)
          ELSE
            CALL FFT991(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)
          ENDIF
        ELSEIF(NFFTCR.EQ.2)THEN
          DO JLOT=1,KFFT/NFFTW+1
            IFFTL=(JLOT-1)*NFFTW+1
            IFFTH=MIN(JLOT*NFFTW,KFFT)
            IZ=IFFTH-IFFTL+1
            IF(IZ.LE.0)GOTO 110
            IA=1+(IFFTL-1)*KDLSUR
            CALL RFFTMLT(PX(IA),PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,IZ,KS)
  110       continue
          ENDDO
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE FFT99
