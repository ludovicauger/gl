SUBROUTINE EUPDSPB0AD(KM,KFIRST,KLAST,POA,KDIM,PSPEC)

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M   ,NESM0G

#ifdef DOC

!**** *EUPDSPB0* - Update spectral arrays after direct FFT transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPB(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
!                              KFIRST - first field
!                              KLAST  - last field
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
!        Patrick Le Moigne, CNRM/GMAP: from UPDSPB of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!        Modified : 98-11-21 R. El Khatib Replace NCPL2MG by NCPL2M
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KDIM,KM,KFIRST,KLAST
REAL_B   ,INTENT(OUT) :: POA(KDIM,NDGLSUR)
REAL_B   ,INTENT(IN)  :: PSPEC(:,:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JFLD, JN


!     ------------------------------------------------------------------

!*       0.    NOTE.
!              -----


!*       1.    UPDATE SPECTRAL FIELDS.


DO JN=1,NCPL2M(KM),2
  INM=NESM0G(KM)+(JN-1)*2
!DIR$ IVDEP
  DO JFLD=KFIRST,KLAST
    IR=2*(JFLD-KFIRST)+1
    II=IR+1
    POA(IR,JN)    =PSPEC(JFLD,INM)
    POA(IR,JN+1)  =PSPEC(JFLD,INM+1)
    POA(II,JN)    =PSPEC(JFLD,INM+2)
    POA(II,JN+1)  =PSPEC(JFLD,INM+3)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EUPDSPB0AD
