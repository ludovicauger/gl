SUBROUTINE EUPDSPB(KM,KFIRST,KLAST,POA,KSTART,KDIM,PSPEC)

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EUPDSPB* - Update spectral arrays after direct FFT transform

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KM,KFIRST,KLAST,KSTART,KDIM
REAL_B   ,INTENT(IN)  :: POA(KDIM,NDGLSUR)
REAL_B   ,INTENT(OUT) :: PSPEC(:,:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JFLD, JN


!     ------------------------------------------------------------------

!*       0.    NOTE.
!              -----


!*       1.    UPDATE SPECTRAL FIELDS.


DO JN=1,NCPL2M(KM),2
  INM=NESM0(KM)+(JN-1)*2
!DIR$ IVDEP
!OCL NOVREC
  DO JFLD=KFIRST,KLAST
    IR=2*(JFLD-KFIRST)+1
    II=IR+1
    PSPEC(JFLD,INM)    =POA(IR+KSTART-1,JN)
    PSPEC(JFLD,INM+1)  =POA(IR+KSTART-1,JN+1)
    PSPEC(JFLD,INM+2)  =POA(II+KSTART-1,JN)
    PSPEC(JFLD,INM+3)  =POA(II+KSTART-1,JN+1)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EUPDSPB
