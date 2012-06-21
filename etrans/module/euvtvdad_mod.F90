MODULE EUVTVDAD_MOD
CONTAINS
SUBROUTINE EUVTVDAD(KM,KMLOC,KFIELD,PU,PV,PVOR,PDIV,PSPMEANU,PSPMEANV)

!**** *EUVTVDAD* - Compute vor/div from u and v in spectral space

!     Purpose.
!     --------
!        To compute vorticity and divergence from u and v in spectral
!       space. Input u and v from KM to NTMAX+1, output vorticity and
!       divergence from KM to NTMAX.

!**   Interface.
!     ----------
!        CALL EUVTVDAD()

!        Explicit arguments :  KM - zonal wave-number
!        --------------------  KFIELD - number of fields (levels)
!                              PEPSNM - REPSNM for wavenumber KM
!                              PU - u wind component for zonal
!                                   wavenumber KM
!                              PV - v wind component for zonal
!                                   wavenumber KM
!                              PVOR - vorticity for zonal
!                                     wavenumber KM
!                              PDIV - divergence for zonal
!                                     wavenumber KM


!     Method.  See ref.
!     -------

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        D. Giard : NTMAX instead of NSMAX
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE TPM_DIM
USE TPM_FIELDS
USE TPM_DISTR

USE TPMALD_GEO
USE TPMALD_DISTR
USE MPL_MODULE

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN)  :: KFIELD
INTEGER_M, INTENT(IN)  :: KM

INTEGER_M, INTENT(IN)  :: KMLOC

REAL_B, INTENT(IN)     :: PVOR(:,:),PDIV(:,:)

REAL_B, OPTIONAL, INTENT(INOUT)    :: PSPMEANU(:),PSPMEANV(:)

REAL_B, INTENT(INOUT)  :: PU  (:,:),PV  (:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, IN, IR, J, JN, ITMAX

!     LOCAL REAL SCALARS
REAL_B :: ZKM
REAL_B :: ZN(-1:R%NTMAX+3)

REAL_B :: ZSPU(2*KFIELD)
REAL_B :: ZIN
INTEGER_M :: JA,ITAG,ILEN

!     ------------------------------------------------------------------

 
IF (NPRTRW > 1 .AND. KFIELD > 0) THEN
   IF (KM == 0) THEN
     ZSPU(1:KFIELD) = PSPMEANU(1:KFIELD)
     ZSPU(KFIELD+1:2*KFIELD) = PSPMEANV(1:KFIELD)
     DO JA=1,NPRTRW
       IF (JA /= MYSETW) THEN
        ITAG=300000+KFIELD*NPROC+JA
CALL MPL_RECV(ZSPU(1:2*KFIELD),KSOURCE=NPRCIDS(JA),KTAG=ITAG,KOUNT=ILEN,&
&CDSTRING='EUVTVD:')
 IF (ILEN /= 2*KFIELD) CALL ABOR1('EUVTVD: RECV INVALID RECEIVE MESSAGE LENGTH')
       ENDIF
     ENDDO
   ELSE
     IF (KMLOC == 1) THEN
         IF (D%NPROCM(0) /= MYSETW) THEN
             ITAG=300000+KFIELD*NPROC+MYSETW
CALL MPL_SEND(ZSPU(1:2*KFIELD),KDEST=NPRCIDS(D%NPROCM(0)),KTAG=ITAG,&
&CDSTRING='EUVTVD:')
          PSPMEANU(1:KFIELD) = ZSPU(1:KFIELD)
          PSPMEANV(1:KFIELD) = ZSPU(KFIELD+1:2*KFIELD)
         ENDIF
     ENDIF
   ENDIF
ENDIF

IF (KM == 0) THEN
  DO J=1,KFIELD
    IR=2*J-1
    PU(1,IR)=PSPMEANU(J)
    PV(1,IR)=PSPMEANV(J)
  ENDDO
ENDIF

DO J=1,2*KFIELD
  DO JN=1,DALD%NCPL2M(KM),2
   IN=(JN-1)/2
   ZIN=REAL(IN,JPRB)*GALD%EYWN
   PU(JN+1,J) =  PU(JN+1,J) + ZIN * PVOR(JN  ,J)
   PU(JN  ,J) =  PU(JN  ,J) - ZIN * PVOR(JN+1,J)
   PV(JN+1,J) =  PV(JN+1,J) - ZIN * PDIV(JN  ,J)
   PV(JN  ,J) =  PV(JN  ,J) + ZIN * PDIV(JN+1,J)
  ENDDO
ENDDO

ZKM=REAL(KM,JPRB)*GALD%EXWN
DO J=1,KFIELD
  IR=2*J-1
  II=IR+1
  DO JN=1,R%NDGL
    PU(JN,II) = PU(JN,II) - ZKM * PDIV(JN,IR)
    PU(JN,IR) = PU(JN,IR) + ZKM * PDIV(JN,II)
    PV(JN,II) = PV(JN,II) - ZKM * PVOR(JN,IR)
    PV(JN,IR) = PV(JN,IR) + ZKM * PVOR(JN,II)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE EUVTVDAD
END MODULE EUVTVDAD_MOD
