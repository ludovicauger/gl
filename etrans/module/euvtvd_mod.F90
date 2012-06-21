MODULE EUVTVD_MOD
CONTAINS
SUBROUTINE EUVTVD(KM,KMLOC,KFIELD,PU,PV,PVOR,PDIV,PSPMEANU,PSPMEANV)

!**** *EUVTVD* - Compute vor/div from u and v in spectral space

!     Purpose.
!     --------
!        To compute vorticity and divergence from u and v in spectral
!       space. Input u and v from KM to NTMAX+1, output vorticity and
!       divergence from KM to NTMAX.

!**   Interface.
!     ----------
!        CALL EUVTVD(KM,KFIELD,PEPSNM,PU,PV,PVOR,PDIV)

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
REAL_B, INTENT(OUT)    :: PVOR(:,:),PDIV(:,:)
REAL_B, INTENT(INOUT)  :: PU  (:,:),PV  (:,:)
REAL_B, OPTIONAL, INTENT(OUT)    :: PSPMEANU(:),PSPMEANV(:)
!     LOCAL INTEGER SCALARS
INTEGER_M :: II, IN, IR, J, JN, ITMAX

!     LOCAL REAL SCALARS
REAL_B :: ZKM
REAL_B :: ZN(-1:R%NTMAX+3)
REAL_B :: ZSPU(2*KFIELD)
REAL_B :: ZIN
INTEGER_M :: JA,ITAG,ILEN



!     ------------------------------------------------------------------


!*       1.    COMPUTE U V FROM VORTICITY AND DIVERGENCE.
!              ------------------------------------------
ZKM=REAL(KM,JPRB)*GALD%EXWN
DO J=1,KFIELD
 IR=2*J-1
 II=IR+1
 DO JN=1,R%NDGL
   PDIV(JN,IR)=-ZKM*PU(JN,II)
   PDIV(JN,II)= ZKM*PU(JN,IR)
   PVOR(JN,IR)=-ZKM*PV(JN,II)
   PVOR(JN,II)= ZKM*PV(JN,IR)
 ENDDO
ENDDO
DO J=1,2*KFIELD
  DO JN=1,DALD%NCPL2M(KM),2
   IN=(JN-1)/2
   ZIN=REAL(IN,JPRB)*GALD%EYWN
   PVOR(JN,J  )=PVOR(JN  ,J)+ZIN*PU(JN+1,J)
   PVOR(JN+1,J)=PVOR(JN+1,J)-ZIN*PU(JN  ,J)
   PDIV(JN,J  )=PDIV(JN  ,J)-ZIN*PV(JN+1,J)
   PDIV(JN+1,J)=PDIV(JN+1,J)+ZIN*PV(JN  ,J)
  ENDDO
ENDDO
IF (KM == 0) THEN
  DO J=1,KFIELD
    IR=2*J-1
    PSPMEANU(J)=PU(1,IR)
    PSPMEANV(J)=PV(1,IR)
  ENDDO
ENDIF
IF (NPRTRW > 1 .AND. KFIELD > 0) THEN
   IF (KM == 0) THEN
     ZSPU(1:KFIELD)=PSPMEANU(1:KFIELD)
     ZSPU(KFIELD+1:2*KFIELD)=PSPMEANV(1:KFIELD)
     DO JA=1,NPRTRW
       IF (JA /= MYSETW) THEN
        ITAG=300000+KFIELD*NPROC+JA
        CALL MPL_SEND(ZSPU(1:2*KFIELD),KDEST=NPRCIDS(JA),KTAG=ITAG,CDSTRING='EUVTVD:')
       ENDIF
     ENDDO
   ELSE
     IF (KMLOC == 1) THEN
         IF (D%NPROCM(0) /= MYSETW) THEN
             ITAG=300000+KFIELD*NPROC+MYSETW
             CALL MPL_RECV(ZSPU(1:2*KFIELD),KSOURCE=NPRCIDS(D%NPROCM(0)),&
            & KTAG=ITAG,KOUNT=ILEN,CDSTRING='EUVTVD:')
             IF (ILEN /= 2*KFIELD) CALL ABOR1('EUVTVD: RECV INVALID RECEIVE MESSAGE LENGHT')
             PSPMEANU(1:KFIELD)=ZSPU(1:KFIELD)
             PSPMEANV(1:KFIELD)=ZSPU(KFIELD+1:2*KFIELD)
         ENDIF
     ENDIF
   ENDIF
ENDIF

END SUBROUTINE EUVTVD
END MODULE EUVTVD_MOD
