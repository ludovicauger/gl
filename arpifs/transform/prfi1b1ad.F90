SUBROUTINE PRFI1B1AD(KM,PIA,PSPEC)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NLEI1
USE YOMLAP   , ONLY : NLCM     ,NASM0

#ifdef DOC

!**** *PRFI1BAD* - Prepare spectral fields for inverse Legendre transform

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!        and put them in an order suitable for the inverse Legendre           .
!        tranforms.The ordering is from NSMAX to KM for better conditioning.
!        Elements 1,2 and NLCM(KM)+1 are zeroed in preparation for computing
!        u,v and derivatives in spectral space.

!**   Interface.
!     ----------
!        *CALL* *PRFI1BAD(...)*

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PIA    - spectral components for transform
!                              PSPEC  - spectral array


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
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KM
REAL_B :: PIA(NLEI1,2)
REAL_B :: PSPEC(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, J


!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------


IR=1
II=IR+1
DO J=1,NLCM(KM)
  INM=NASM0(KM)+(NLCM(KM)-J)*2
  PSPEC(INM)  =PSPEC(INM)   + PIA(J+2,IR)
  PSPEC(INM+1)=PSPEC(INM+1) + PIA(J+2,II)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFI1B1AD


