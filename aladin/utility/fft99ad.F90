SUBROUTINE FFT99AD(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)

!**** *FFT99AD* - ADJOINT FOURIER TRANSFORMATIONS
!               INTERFACE TO FFT991 OR RFFTMLT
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
!        Modified : 95-08-07 for ALADIN change of the metric
!        Modified : 99-12-15 C. Fischer - salmondisation (with Mr Radnoti)
!                            kdlsur becomes a stride in memory (=1)
!                            and we use kloen+3 for dimensioning
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NFFTCR   ,LELAM   ,LNEWFFT
USE YOMFFT   , ONLY : NFFTW


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDLSUR
INTEGER_M :: KFFT
INTEGER_M :: KLOEN
INTEGER_M :: KS
INTEGER_M :: KX



INTEGER_M :: KFAX(19)
REAL_B :: PX(KX*(KLOEN+3)),PTRIGS(KLOEN*NFFTCR)
REAL_B :: PWORK((KLOEN+3)*NFFTW*NFFTCR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IFFTH, IFFTL, IS, IZ, JFFT, JLON, JLOT

!     LOCAL REAL SCALARS
REAL_B :: ZNORM



IF (.NOT.LELAM) THEN

!       ARPEGE CASE:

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

ELSE

!      ALADIN CASE:

  IF(KS == -1)THEN
    DO JLON=1,1
      DO JFFT=1,KFFT
        PX((JLON-1)*KX+JFFT)=_TWO_*PX((JLON-1)*KX+JFFT)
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
        IF(IZ <= 0)GOTO 210
        IA=1+(IFFTL-1)*KDLSUR
        CALL RFFTMLT(PX(IA),PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,IZ,IS)
        210 continue
      ENDDO
    ENDIF
  ENDIF

  IF (KS == 1) THEN
    ZNORM=_TWO_*REAL(KLOEN,JPRB)
    DO JLON=1,1
      DO JFFT=1,KFFT
        PX((JLON-1)*KX+JFFT)=(ZNORM/_TWO_)*PX((JLON-1)*KX+JFFT)
      ENDDO
    ENDDO

    DO JLON=3,KLOEN+1
      DO JFFT=1,KFFT
        PX((JLON-1)*KX+JFFT)=ZNORM*PX((JLON-1)*KX+JFFT)
      ENDDO
    ENDDO
  ENDIF


  IF(KS == -1)THEN
    ZNORM=_ONE_/(_TWO_*REAL(KLOEN,JPRB))
    DO JLON=1,KLOEN
      DO JFFT=1,KFFT
        PX((JLON-1)*KX+JFFT)=ZNORM*PX((JLON-1)*KX+JFFT)
      ENDDO
    ENDDO
  ENDIF

ENDIF

RETURN
END SUBROUTINE FFT99AD
