MODULE EVDTUV_MOD
CONTAINS
SUBROUTINE EVDTUV(KM,KFIELD,KFLDPTR,PVOR,PDIV,PU,PV,PSPMEANU,PSPMEANV)

#include "tsmbkind.h"

USE TPM_DIM
USE TPM_FIELDS
USE TPMALD_FIELDS
USE TPMALD_GEO
USE TPMALD_DISTR
#ifdef DOC

!**** *VDTUV* - Compute U,V in  spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the winds
!        from vorticity and divergence.

!**   Interface.
!     ----------
!        CALL VDTUV(...)

!        Explicit arguments :  KM -zonal wavenumber (input-c)
!        --------------------  KFIELD - number of fields (input-c)
!                              KFLDPTR - fields pointers
!                              PEPSNM - REPSNM for wavenumber KM (input-c)
!                              PVOR(NLEI1,2*KFIELD) - vorticity (input)
!                              PDIV(NLEI1,2*KFIELD) - divergence (input)
!                              PU(NLEI1,2*KFIELD)   - u wind (output)
!                              PV(NLEI1,2*KFIELD)   - v wind (output)
!        Organisation within NLEI1:
!        NLEI1 = NSMAX+4+mod(NSMAX+4+1,2)
!                        overdimensioning
!        1        : n=NSMAX+2
!        2        : n=NSMAX+1
!        3        : n=NSMAX
!        .        :
!        .        :
!        NSMAX+3  : n=0
!        NSMAX+4  : n=-1

!        Implicit arguments :  Eigenvalues of inverse Laplace operator
!        --------------------  from YOMLAP

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-02-01 From VDTUV in IFS CY22R1
!        01-08-27 : R. El Khatib Fix for NPROMATR /= 0
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KM, KFIELD
REAL_B,    INTENT(IN)  :: PVOR(:,:),PDIV(:,:)
REAL_B,    INTENT(OUT) :: PU  (:,:),PV  (:,:)

INTEGER_M, OPTIONAL, INTENT(IN) :: KFLDPTR(:)
REAL_B,    OPTIONAL, INTENT(IN) :: PSPMEANU(:),PSPMEANV(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, IJ, IR, J, JN, ISMAX, IN, IFLD

!     LOCAL REAL SCALARS
REAL_B :: ZKM
REAL_B :: ZN(-1:R%NTMAX+3)
REAL_B :: ZLAPIN(-1:R%NSMAX+2)
REAL_B :: ZIN
ZKM=REAL(KM,JPRB)*GALD%EXWN
DO J=1,2*KFIELD
  DO JN=1,DALD%NCPL2M(KM),2
      IN = (JN-1)/2
      ZIN = REAL(IN,JPRB)*GALD%EYWN
      PU(JN  ,J) = -ZIN*PVOR(JN+1,J)
      PU(JN+1,J) =  ZIN*PVOR(JN,J)
      PV(JN  ,J) = -ZIN*PDIV(JN+1,J)
      PV(JN+1,J) =  ZIN*PDIV(JN,J)
  ENDDO
ENDDO
DO J=1,KFIELD
     IR = 2*J-1
     II = IR+1
     DO JN=1,DALD%NCPL2M(KM)
       IJ=(JN-1)/2
       PU(JN,IR)= FALD%RLEPINM(DALD%NPME(KM)+IJ)*(-ZKM*PDIV(JN,II)-PU(JN,IR))
       PU(JN,II)= FALD%RLEPINM(DALD%NPME(KM)+IJ)*( ZKM*PDIV(JN,IR)-PU(JN,II))
       PV(JN,IR)= FALD%RLEPINM(DALD%NPME(KM)+IJ)*(-ZKM*PVOR(JN,II)+PV(JN,IR))
       PV(JN,II)= FALD%RLEPINM(DALD%NPME(KM)+IJ)*( ZKM*PVOR(JN,IR)+PV(JN,II))
    ENDDO
ENDDO
IF (KM == 0) THEN
  IF (PRESENT(KFLDPTR)) THEN
    DO J = 1, KFIELD
      IR = 2*J-1
      IFLD=KFLDPTR(J)
      PU(1,IR)=PSPMEANU(IFLD)
      PV(1,IR)=PSPMEANV(IFLD)
    ENDDO
  ELSE
    DO J = 1, KFIELD
      IR = 2*J-1
      PU(1,IR)=PSPMEANU(J)
      PV(1,IR)=PSPMEANV(J)
    ENDDO
  ENDIF
ENDIF

END SUBROUTINE EVDTUV
END MODULE EVDTUV_MOD
