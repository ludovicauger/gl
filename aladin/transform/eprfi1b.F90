SUBROUTINE EPRFI1B(KM,PFFT,KSTART,KDIM,PSPEC,KFIRST,KLAST)

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EPRFI1B* - Prepare spectral fields for inverse meridional FFT

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1B(...)*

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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Patrick Le Moigne: from prfi1b of Arpege/IFS. CNRM/GMAP/EXT

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KM,KFIRST,KLAST,KSTART,KDIM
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
  DO JFLD=KFIRST,KLAST
    IR=2*(JFLD-KFIRST)+1
    II=IR+1
    PFFT(IR+KSTART-1,JN)  =  PSPEC(JFLD,INM  )
    PFFT(IR+KSTART-1,JN+1)  =  PSPEC(JFLD,INM+1)
    PFFT(II+KSTART-1,JN)  =  PSPEC(JFLD,INM+2)
    PFFT(II+KSTART-1,JN+1)  =  PSPEC(JFLD,INM+3)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EPRFI1B
