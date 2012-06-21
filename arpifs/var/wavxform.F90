SUBROUTINE WAVXFORM (KSCALE,PSPA3,PSPA2)

!     *WAVXFORM*      - Multiscale ("wavelet") decomposition

!     Purpose.
!     --------
!           Perform the spectral-space part of the wavelet transform

!**   Interface.
!     ----------
!        *CALL* *WAVXFORM (KSCALE,PSPA3,PSPA2)

!        Explicit arguments :
!        --------------------
!               KSCALE : "scale" index
!               PSPA3  : input and output - organized like SPA3
!               PSPA2  : input and output - organized like SPA2

!           For KSCALE.LE.N_WAVELET_SCALES, PSPA3 and PSPA2 are
!           converted to spectral-space detail coefficients.

!           For KSCALE.GT.N_WAVELET_SCALES, PSPA3 and PSPA2 are
!           converted to spectral-space structure coefficients for the
!           coarsest scale.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 1998/05/12
!        Modified : 
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NUMP     ,&
                      &NFLSUR   ,NS3D     ,NS2D
USE YOMMP    , ONLY : MYLEVS   ,NPSP
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMWAVELET,ONLY : N_WAVELET_SCALES,   WAVELET_FILTERS


IMPLICIT NONE

INTEGER_M,INTENT(IN)    :: KSCALE
REAL_B,   INTENT(INOUT) :: PSPA3(NFLSUR,NSPEC2,NS3D)
REAL_B,   INTENT(INOUT) :: PSPA2(NSPEC2,NS2D)

INTEGER_M :: JN,JFIE,JLEV,JMLOC,JIR,IM,ISP
REAL_B :: ZFILT(0:NSMAX)

!     1.    Calculate the filter coefficients
!           ---------------------------------

IF (KSCALE > N_WAVELET_SCALES) THEN
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT(WAVELET_FILTERS(JN,N_WAVELET_SCALES)) ! s_L
  ENDDO
ELSEIF (KSCALE == 1) THEN
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT( (_ONE_-WAVELET_FILTERS(JN,KSCALE)) )   ! d_1
  ENDDO
ELSE
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT( (_ONE_-WAVELET_FILTERS(JN,KSCALE))&
     &*WAVELET_FILTERS(JN,KSCALE-1))        ! d_p
  ENDDO
ENDIF

!     2.    Apply the Filter
!           ----------------

DO JFIE=1,NS3D
  DO JLEV=1,NFLEVL
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JIR=0,1
        DO JN=IM,NSMAX
          ISP =NASM0 (IM)+(JN-IM)*2+JIR
          PSPA3(JLEV,ISP,JFIE) = PSPA3(JLEV,ISP,JFIE)*ZFILT(JN)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JFIE=1,NS2D
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JIR=0,1
        DO JN=IM,NSMAX
          ISP =NASM0 (IM)+(JN-IM)*2+JIR
          PSPA2(ISP,JFIE) = PSPA2(ISP,JFIE)*ZFILT(JN)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDIF

RETURN
END SUBROUTINE WAVXFORM
