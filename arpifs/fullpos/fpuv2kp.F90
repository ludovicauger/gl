SUBROUTINE FPUV2KP(KRESOL,PSPBFP)

!**** *FPUV2KP*  - CONVERT (U,V) INTO (PSI,KHI) - FULL POS

!     PURPOSE.
!     --------
!        To transforms wind into stream function and velocity potential 
!        (via vorticity and divergence).

!**   INTERFACE.
!     ----------
!       *CALL* *FPUV2KP*

!        EXPLICIT ARGUMENTS
!        --------------------
!          KRESOL : Resolution indicator
!          PSPBFP : spectral data arrray

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below.

!     METHOD.
!     -------
!        See documentation about FULL-POS.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 07-Aug-2012 from SPOS

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMAFN   , ONLY : TFP_KHI  ,TFP_PSI
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN ,MYSFSET

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KRESOL
REAL(KIND=JPRB), INTENT(INOUT) :: PSPBFP(:,:)

LOGICAL :: LLPSIKHI, LLETRANS
INTEGER(KIND=JPIM) :: JDOM, JSE, J, IJ, JL, ISPB, ISPEC2, ISMAX
REAL(KIND=JPRB),    ALLOCATABLE :: ZLAPIN(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: INVALUE(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
INTERFACE
#include "trans_inq.h"
END INTERFACE

#include "abor1.intfb.h"

#include "updtrans.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPUV2KP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    INQUIRIES
!              ----------

CALL UPDTRANS(KRESOL,LLETRANS)
ISPEC2=SIZE(PSPBFP,DIM=2)

DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  LLPSIKHI=(IJ == TFP_KHI%ICOD .OR. IJ == TFP_PSI%ICOD)
  IF (LLPSIKHI) EXIT
ENDDO

!*       2.    COMPUTATION OF PSI AND KHI
!              --------------------------

IF (LLPSIKHI) THEN

  IF (LLETRANS) THEN
    CALL ABOR1('FPUV2KP : COMPUTATION OF PSI/KHI NOT YET SUPPORTED IN LAM GEOMETRY')
  ELSE
    CALL TRANS_INQ(KRESOL=KRESOL,KSMAX=ISMAX)
    ALLOCATE(ZLAPIN(-1:ISMAX+2),INVALUE(ISPEC2))
    CALL TRANS_INQ(KRESOL=KRESOL,PLAPIN=ZLAPIN(-1:ISMAX+2),KNVALUE=INVALUE(:))
  ENDIF

  ISPB=1
  DO J=1,NFPOSDYN
    IJ=NFPTRDYN(J)
    IF (QFPTYPE%ISF(IJ) > 0) THEN
      DO JL=1,QFPTYPE%ILEV(IJ)
        IF (QFPTYPE%ISET(JL,IJ)==MYSFSET) THEN
!CDIR NOVECTOR
          DO JDOM=1,QFPTYPE%ISPD(JL,IJ)
            IF (IJ == TFP_KHI%ICOD .OR. IJ == TFP_PSI%ICOD) THEN
              DO JSE=1,ISPEC2
                PSPBFP(ISPB,JSE) = PSPBFP(ISPB,JSE)*ZLAPIN(INVALUE(JSE))
              ENDDO
            ENDIF
            ISPB=ISPB+1
          ENDDO
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  IF (ISPB-1 /= SIZE(PSPBFP,DIM=1)) CALL ABOR1('FPUV2KP:INTERNAL ERROR IN ISPB')

  DEALLOCATE(ZLAPIN,INVALUE)

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPUV2KP',1,ZHOOK_HANDLE)
END SUBROUTINE FPUV2KP
