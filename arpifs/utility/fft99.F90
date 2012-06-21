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
!        Jozef Vivoda    99-06-04 : treting for vector lenght 1 (RMC0)
!        Jozef Vivoda    00-04-17 : dirty fix of RMC0 in cy22 (reshaped fields)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NFFTCR, LNEWFFT
USE YOMFFT   , ONLY : NFFTW


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDLSUR
INTEGER_M :: KFFT
INTEGER_M :: KLOEN
INTEGER_M :: KS
INTEGER_M :: KX



INTEGER_M :: KFAX(19)
REAL_B :: PX(KDLSUR*KFFT),PTRIGS(KLOEN*NFFTCR)
REAL_B :: PWORK(KDLSUR*NFFTW*NFFTCR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IFFTH, IFFTL, IZ, JLOT

! transform if number of vectors more than 0 and lenght of vector more than 1
IF(KFFT > 0 .AND. KLOEN > 1)THEN
  IF(NFFTCR == 1)THEN
    IF (LNEWFFT) THEN
      CALL FFT992(PX,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)
    ELSE
      CALL FFT991(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)
    ENDIF
  ELSEIF(NFFTCR == 2)THEN
    DO JLOT=1,KFFT/NFFTW+1
      IFFTL=(JLOT-1)*NFFTW+1
      IFFTH=MIN(JLOT*NFFTW,KFFT)
      IZ=IFFTH-IFFTL+1
      IF(IZ <= 0)GOTO 110
      IA=1+(IFFTL-1)*KDLSUR
      CALL RFFTMLT(PX(IA),PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,IZ,KS)
      110 continue
    ENDDO
  ENDIF
!*jv ELSEIF( KFFT > 0 .AND. KLOEN == 1 )THEN
!*jv CALL RMC0(PX,KDLSUR,KFFT)
ENDIF

RETURN
END SUBROUTINE FFT99
