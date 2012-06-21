SUBROUTINE EPRFI1BAD(KM,PFFT,KSTART,KDIM,PSPEC,KFIRST,KLAST)

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EPRFI1BAD* Prepare spectral fields for inverse meridional FFT - adjoint

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1BAD(...)*

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPEC  - spectral array
!                              KFIRST - first field
!                              KLAST  - last field


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT: from eprfi1b of ALADIN

!     Modifications.
!     --------------
!           Original: 96-08-12
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KSTART,KDIM,KM,KFIRST,KLAST
REAL_B :: PFFT(KDIM,NDGLSUR)
REAL_B :: PSPEC(:,:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JFLD, JN


!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------


DO JN=1,NCPL2M(KM),2
  INM=NESM0(KM)+2*(JN-1)
!DIR$ IVDEP
  DO JFLD=KFIRST,KLAST
    IR=2*(JFLD-KFIRST)+1
    II=IR+1
    PSPEC(JFLD,INM  ) =  PFFT(KSTART-1+IR,JN  )
    PSPEC(JFLD,INM+1) =  PFFT(KSTART-1+IR,JN+1)
    PSPEC(JFLD,INM+2) =  PFFT(KSTART-1+II,JN  )
    PSPEC(JFLD,INM+3) =  PFFT(KSTART-1+II,JN+1)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EPRFI1BAD
