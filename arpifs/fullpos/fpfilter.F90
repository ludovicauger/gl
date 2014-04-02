SUBROUTINE FPFILTER(KRESOL,KFPCMAX)

!**** *FPFILTER*  - SET UP POST-PROCESSING SPECTRAL FILTER

!     PURPOSE.
!     --------
!        To initialize the profile of the spectral post-processing filter

!**   INTERFACE.
!     ----------
!       *CALL* *FPFILTER*

!        EXPLICIT ARGUMENTS
!        --------------------
!          KRESOL : resolution indicator for the spectral transforms 
!          KFPCMAX: maximum truncation for the post-processing

!       IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 29-May-2013 from SUFPF

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El khatib 03-03-15 read/write filtering matrixes
!      K. Yessad (Nov 2010): minor cleanings
!    P.Marguinaud : 10-Oct-2013 : Fix INI3WRFP arguments
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPDOM
USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,RFPBED   ,RFPLTF   ,LFPFIL   ,&
 & LFPBED  ,RFPSEL
USE YOMMP0   , ONLY : NPROC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KRESOL
INTEGER(KIND=JPIM), INTENT(IN) :: KFPCMAX

LOGICAL :: LLETRANS
INTEGER(KIND=JPIM) :: J, JN, ISMAX, IMSMAX, ISPEC2
INTEGER(KIND=JPIM), ALLOCATABLE :: INVALUE(:), IMVALUE(:)

REAL(KIND=JPRB) :: ZK

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trans_inq.h"
#include "etrans_inq.h"

#include "updtrans.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NCMAX=>YRDIM%NCMAX)
IF (LHOOK) CALL DR_HOOK('FPFILTER',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL UPDTRANS(KRESOL,LLETRANS)
IF (LLETRANS) THEN
  CALL ETRANS_INQ(KRESOL=KRESOL,KSMAX=ISMAX,KSPEC2=ISPEC2,KMSMAX=IMSMAX)
ELSE
  CALL TRANS_INQ(KRESOL=KRESOL,KSMAX=ISMAX,KSPEC2=ISPEC2)
ENDIF

!*       4.    COMPUTE FILTER
!              --------------

IF (LLETRANS) THEN

  ALLOCATE(INVALUE(ISPEC2),IMVALUE(ISPEC2))
  CALL ETRANS_INQ(KRESOL=KRESOL,KNVALUE=INVALUE(:),KMVALUE=IMVALUE(:))
  ALLOCATE(RFPFIL(ISPEC2,NFPDOM))
!   Gaussian filter
  DO J=1,NFPDOM
    IF (LFPFIL(J)) THEN
      ZK=-0.5_JPRB*RFPLTF/REAL(MIN(ISMAX,IMSMAX,NFMAX(J))**2,JPRB)
      DO JN=1,ISPEC2
        RFPFIL(JN,J)=EXP(ZK*((REAL(INVALUE(JN),JPRB)**2)+(REAL(IMVALUE(JN),JPRB)**2)))
      ENDDO
    ENDIF
  ENDDO
  DEALLOCATE(INVALUE,IMVALUE)

ELSE

  ALLOCATE(RFPFIL(0:KFPCMAX,NFPDOM))
  IF (LFPBED) THEN
!   Low-pass (aka "THX") filter
    DO J=1,NFPDOM
      IF (LFPFIL(J)) THEN
        ZK=EXP(-RFPBED*RFPSEL(J))
        DO JN=0,KFPCMAX
          RFPFIL(JN,J)=0.5_JPRB*(1.0_JPRB-TANH(ZK*REAL(JN-NFMAX(J),JPRB)))
        ENDDO
      ENDIF
    ENDDO
  ELSE
!   Gaussian filter
    DO J=1,NFPDOM
      IF (LFPFIL(J)) THEN
        ZK=-0.5_JPRB*RFPLTF/REAL(MIN(KFPCMAX,NFMAX(J))**2,JPRB)
        DO JN=0,KFPCMAX
          RFPFIL(JN,J)=EXP(ZK*REAL(JN,JPRB)**2)
        ENDDO
      ENDIF
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPFILTER',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE FPFILTER

