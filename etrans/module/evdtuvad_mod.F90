MODULE EVDTUVAD_MOD
CONTAINS
SUBROUTINE EVDTUVAD(KM,KFIELD,KFLDPTR,PVOR,PDIV,PU,PV,PSPMEANU,PSPMEANV)

#include "tsmbkind.h"

USE TPM_DIM
USE TPM_FIELDS

USE TPMALD_FIELDS
USE TPMALD_GEO
USE TPMALD_DISTR

#ifdef DOC

!**** *EVDTUVAD* - Compute U,V in  spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the winds
!        from vorticity and divergence.

!**   Interface.
!     ----------
!        CALL EVDTUVAD(...)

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
!        Original : 00-02-01 From VDTUVAD in IFS CY22R1
!        01-08-27 : R. El Khatib Fix for NPROMATR /= 0
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN)    :: KM,KFIELD
REAL_B,    INTENT(INOUT) :: PVOR(:,:),PDIV(:,:)
REAL_B,    INTENT(INOUT) :: PU  (:,:),PV  (:,:)

INTEGER_M, OPTIONAL, INTENT(IN)  :: KFLDPTR(:)
REAL_B,    OPTIONAL, INTENT(OUT) :: PSPMEANU(:),PSPMEANV(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, IJ, IR, J, JN, ISMAX, IFLD

INTEGER_M :: IN

!     LOCAL REAL SCALARS
REAL_B :: ZKM
REAL_B :: ZN(-1:R%NTMAX+3)
REAL_B :: ZLAPIN(-1:R%NSMAX+2)

REAL_B :: ZIN


!     ------------------------------------------------------------------

IF (KM == 0) THEN
  IF (PRESENT(KFLDPTR)) THEN
    DO J = 1, KFIELD
      IR = 2*J-1
      IFLD=KFLDPTR(J)
      PSPMEANU(IFLD)=PU(1,IR)
      PSPMEANV(IFLD)=PV(1,IR)
    ENDDO
  ELSE
    DO J = 1, KFIELD
      IR = 2*J-1
      PSPMEANU(J)=PU(1,IR)
      PSPMEANV(J)=PV(1,IR)
    ENDDO
  ENDIF
ENDIF

ZKM=REAL(KM,JPRB)*GALD%EXWN
DO J=1,KFIELD
    IR = 2*J-1
    II = IR+1
    DO JN=1,DALD%NCPL2M(KM)
       IJ=(JN-1)/2
       PDIV(JN,II)=PDIV(JN,II)-ZKM*FALD%RLEPINM(DALD%NPME(KM)+IJ)*PU(JN,IR)
       PU(JN,IR)=-FALD%RLEPINM(DALD%NPME(KM)+IJ)*PU(JN,IR)

       PDIV(JN,IR)=PDIV(JN,IR)+ZKM*FALD%RLEPINM(DALD%NPME(KM)+IJ)*PU(JN,II)
       PU(JN,II)=-FALD%RLEPINM(DALD%NPME(KM)+IJ)*PU(JN,II)

       PVOR(JN,II)=PVOR(JN,II)-ZKM*FALD%RLEPINM(DALD%NPME(KM)+IJ)*PV(JN,IR)
       PV(JN,IR)=FALD%RLEPINM(DALD%NPME(KM)+IJ)*PV(JN,IR)

       PVOR(JN,IR)=PVOR(JN,IR)+ZKM*FALD%RLEPINM(DALD%NPME(KM)+IJ)*PV(JN,II)
       PV(JN,II)=FALD%RLEPINM(DALD%NPME(KM)+IJ)*PV(JN,II)

    ENDDO
ENDDO

DO J=1,2*KFIELD
    DO JN=1,DALD%NCPL2M(KM),2
      IN = (JN-1)/2
      ZIN = REAL(IN,JPRB)*GALD%EYWN
      PVOR(JN+1,J) = PVOR(JN+1,J)-ZIN*PU(JN  ,J)
      PVOR(JN  ,J) = PVOR(JN  ,J)+ZIN*PU(JN+1,J)
      PDIV(JN+1,J) = PDIV(JN+1,J)-ZIN*PV(JN  ,J)
      PDIV(JN  ,J) = PDIV(JN  ,J)+ZIN*PV(JN+1,J)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE EVDTUVAD
END MODULE EVDTUVAD_MOD
