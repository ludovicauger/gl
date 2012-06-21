SUBROUTINE PREPSNM(KM,KMLOC,PEPSNM)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NTMAX
USE YOMLAP   , ONLY : REPSNM
USE YOMLEG   , ONLY : NPMT

#ifdef DOC

!**** *PREPSNM* - Prepare REPSNM for wavenumber KM

!     Purpose.
!     --------
!        Copy the REPSNM values for specific zonal wavenumber M
!     to work array

!**   Interface.
!     ----------
!        CALL PREPSNM(...)

!        Explicit arguments :  KM - zonal wavenumber
!        -------------------   KMLOC - local zonal wavenumber
!                              PEPSNM - REPSNM for zonal
!                                      wavenumber KM

!        Implicit arguments :  Common YOMLEG
!        --------------------

!     Method.
!     -------


!     Reference.
!     ----------


!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        Modified : 97-01-29 M.Hamrud - cleaning/F90

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KM,KMLOC
REAL_B, INTENT(OUT) :: PEPSNM(0:NTMAX+2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JN


!     ------------------------------------------------------------------

!*       1.       COPY REPSNM.
!                 ------------


IF (KM > 0) THEN
  PEPSNM(0:KM-1) = _ZERO_
ENDIF

DO JN=KM,NTMAX+2
  PEPSNM(JN) = REPSNM(NPMT(KM)+KMLOC-KM+JN)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PREPSNM


