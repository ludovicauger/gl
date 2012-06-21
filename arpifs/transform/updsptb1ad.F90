SUBROUTINE UPDSPTB1AD(KM,POA,PSPEC)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NLED4
USE YOMLAP   , ONLY : NLTN     ,NATM0

#ifdef DOC

!**** *UPDSPTB1AD* - Update spectral tendencies after direct Legendre transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!        from values in POA (tendencies--> truncation NTMAX)

!**   Interface.
!     ----------
!        CALL UPDSPTB1AD(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  POA - work array
!                              PSPEC - spectral array

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        D. Giard * METEO-FRANCE * , from UPDSPTB,UPDSPBAD

!     Modifications.
!     --------------
!        Original : 93-04-05
!        Modified : 95-09-06 D. Giard : reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KM
REAL_B :: POA(NLED4,2)
REAL_B :: PSPEC(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JN


!     ------------------------------------------------------------------

!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------

DO JN=2,NLTN(KM)
  INM=NATM0(KM)+(NLTN(JN)-KM)*2
  IR=1
  II=IR+1
  POA(JN,IR)= PSPEC(INM  )
  POA(JN,II)= PSPEC(INM+1)
  PSPEC(INM  )= _ZERO_
  PSPEC(INM+1)= _ZERO_
ENDDO
POA(1,1)= _ZERO_

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE UPDSPTB1AD
