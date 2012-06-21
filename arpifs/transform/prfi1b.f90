SUBROUTINE PRFI1B(KM,PIA,PSPEC,KFIRST,KLAST)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NLEI1
USE YOMLAP   , ONLY : NLCM     ,NASM0

#ifdef DOC

!**** *PRFI1* - Prepare spectral fields for inverse Legendre transform

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!        and put them in an order suitable for the inverse Legendre           .
!        tranforms.The ordering is from NSMAX to KM for better conditioning.
!        Elements 1,2 and NLCM(KM)+1 are zeroed in preparation for computing
!        u,v and derivatives in spectral space.

!**   Interface.
!     ----------
!        *CALL* *PRFI1B(...)*

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PIA    - spectral components for transform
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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-25
!        Modified : 91-01-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        R. El Khatib : 94-08-02 Replace number of fields by indexes of the
!                       first and last field
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KM,KFIRST,KLAST
REAL_B :: PIA(NLEI1,2*(KLAST-KFIRST+1))
REAL_B :: PSPEC(:,:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, J, JFLD


!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------


DO J=1,NLCM(KM)
  INM=NASM0(KM)+(NLCM(KM)-J)*2
!DIR$ IVDEP
!OCL NOVREC
  DO JFLD=KFIRST,KLAST
    IR=2*(JFLD-KFIRST)+1
    II=IR+1
    PIA(J+2,IR)=PSPEC(JFLD,INM  )
    PIA(J+2,II)=PSPEC(JFLD,INM+1)
  ENDDO
ENDDO

DO J=1,2*(KLAST-KFIRST+1)
  PIA(1,J)=_ZERO_
  PIA(2,J)=_ZERO_
  PIA(NLCM(KM)+3,J)=_ZERO_
ENDDO


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFI1B
