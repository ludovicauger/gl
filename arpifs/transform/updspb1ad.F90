SUBROUTINE UPDSPB1AD(KM,POA,PSPEC)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX    ,NLED4
USE YOMLAP   , ONLY : NLTN     ,NASM0

#ifdef DOC

!**** *UPDSPB1AD* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        To update a spectral array for a fixed zonal wave-number
!        from values in POA.

!**   Interface.
!     ----------
!        CALL UPDSPBAD(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  
!                              POA - work array
!                              PSPEC - spectral array

!        Implicit arguments :  The spectral arrays of the model.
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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-02
!        D. Giard : 93-04-05 see UPDSPB
!        L. Isaksen : 95-01-10 Fill top of triangle with zeroes
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KM
REAL_B :: POA(NLED4,2)
REAL_B :: PSPEC(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JN


!     ------------------------------------------------------------------

!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------

DO JN=NLTN(NSMAX),NLTN(KM)
  INM=NASM0(KM)+(NLTN(JN)-KM)*2
  IR=1
  II=IR+1
  POA(JN,IR)=PSPEC(INM)
  POA(JN,II)=PSPEC(INM+1)
  PSPEC(INM)  =_ZERO_
  PSPEC(INM+1)=_ZERO_
ENDDO
DO JN=1,NLTN(NSMAX)-1
  IR=1
  II=IR+1
  POA(JN,IR)=_ZERO_
  POA(JN,II)=_ZERO_
ENDDO
DO JN=NLTN(KM)+1,NLED4
  IR=1
  II=IR+1
  POA(JN,IR)=_ZERO_
  POA(JN,II)=_ZERO_
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE UPDSPB1AD
