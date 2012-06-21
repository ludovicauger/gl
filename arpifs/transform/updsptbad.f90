SUBROUTINE UPDSPTBAD(KM,KFIELD,POA,PSPEC)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NLED4
USE YOMLAP   , ONLY : NLTN     ,NATM0

#ifdef DOC

!**** *UPDSPTBAD* - Update spectral tendencies after direct Legendre transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!        from values in POA (tendencies--> truncation NTMAX)

!**   Interface.
!     ----------
!        CALL UPDSPTBAD(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
!                              KFIELD - number of fields
!                              POA - work array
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
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KM,KFIELD
REAL_B :: POA(NLED4,2*KFIELD)
REAL_B :: PSPEC(:,:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JFLD, JN


!     ------------------------------------------------------------------

!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------

DO JN=2,NLTN(KM)
  INM=NATM0(KM)+(NLTN(JN)-KM)*2
!DIR$ IVDEP
!OCL NOVREC
  DO JFLD=1,KFIELD
    IR=2*(JFLD-1)+1
    II=IR+1
    POA(JN,IR)=PSPEC(JFLD,INM)
    POA(JN,II)=PSPEC(JFLD,INM+1)
    PSPEC(JFLD,INM)  =_ZERO_
    PSPEC(JFLD,INM+1)=_ZERO_
  ENDDO
ENDDO
DO JFLD=1,2*KFIELD
  POA(1,JFLD)=_ZERO_
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE UPDSPTBAD
