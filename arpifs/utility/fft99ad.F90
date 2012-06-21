SUBROUTINE FFT99AD(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)

!**** *FFT99AD* - ADJOINT FOURIER TRANSFORMATIONS
!               INTERFACE TO FFT991, FFT992 OR RFFTMLT
!               CHANGE OF METRIC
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
!        Clive Temperton 98-01-22 : Option to call FFT992
!        =99-03-29= Deborah Salmond  JUMP in FFT changed to 1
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
REAL_B :: PX(KX*KLOEN),PTRIGS(KLOEN*NFFTCR)
REAL_B :: PWORK(KLOEN*NFFTW*NFFTCR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IFFTH, IFFTL, IS, IZ, JFFT, JLON, JLOT


IF(KS == 1)THEN
  DO JLON=1,KLOEN
!OCL NOVREC
    DO JFFT=1,KFFT
      PX((JLON-1)*KX+JFFT)=PX((JLON-1)*KX+JFFT)*KLOEN
    ENDDO
  ENDDO
ENDIF

IS=-1*KS
IF(KFFT > 0)THEN
  IF(NFFTCR == 1)THEN
    IF (LNEWFFT) THEN
      CALL FFT992(PX,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,IS)
    ELSE
      CALL FFT991(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,IS)
    ENDIF
  ELSEIF(NFFTCR == 2)THEN
    DO JLOT=1,KFFT/NFFTW+1
      IFFTL=(JLOT-1)*NFFTW+1
      IFFTH=MIN(JLOT*NFFTW,KFFT)
      IZ=IFFTH-IFFTL+1
      IF(IZ <= 0)GOTO 110
      IA=1+(IFFTL-1)*KDLSUR
      CALL RFFTMLT(PX(IA),PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,IZ,IS)
      110 continue
    ENDDO
  ENDIF
ENDIF

IF(KS == -1)THEN
  DO JLON=1,KLOEN
!OCL NOVREC
    DO JFFT=1,KFFT
      PX((JLON-1)*KX+JFFT)=PX((JLON-1)*KX+JFFT)/KLOEN
    ENDDO
  ENDDO
ENDIF


RETURN
END SUBROUTINE FFT99AD
