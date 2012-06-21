MODULE ESPNSDE_MOD
CONTAINS
SUBROUTINE ESPNSDE(KM,KF_SCALARS,PF,PNSD)

#include "tsmbkind.h"

USE TPM_GEN
USE TPM_DIM
USE TPM_FIELDS
USE TPM_TRANS
USE TPMALD_DISTR
USE TPMALD_GEO

#ifdef DOC

!**** *SPNSDE* - Compute North-South derivative in spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the North-south derivative

!**   Interface.
!     ----------
!        CALL SPNSDE(...)

!        Explicit arguments :
!        -------------------- 
!        KM -zonal wavenumber (input-c)
!        PEPSNM - REPSNM for wavenumber KM (input-c)
!        PF  (NLEI1,2*KF_SCALARS) - input field (input)
!        PNSD(NLEI1,2*KF_SCALARS) - N-S derivative (output)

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

!        Implicit arguments :  YOMLAP
!        --------------------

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
!        Original : 00-02-01 From SPNSDE in IFS CY22R1

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KM,KF_SCALARS
REAL_B,    INTENT(IN)  :: PF(:,:)
REAL_B,    INTENT(OUT) :: PNSD(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJ, ISKIP, J, JN,II,IN
REAL_B    :: ZIN

!     ------------------------------------------------------------------

!*       1.    COMPUTE NORTH SOUTH DERIVATIVE.
!              -------------------------------


!*       1.1      COMPUTE



DO JN=1,DALD%NCPL2M(KM),2
  IN =(JN-1)/2
  ZIN = REAL(IN,JPRB)*GALD%EYWN 
  DO J=1,2*KF_SCALARS
      PNSD(JN  ,J) = -ZIN*PF(JN+1,J)
      PNSD(JN+1,J) =  ZIN*PF(JN,J)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE ESPNSDE
END MODULE ESPNSDE_MOD
