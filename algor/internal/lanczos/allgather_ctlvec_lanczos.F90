SUBROUTINE ALLGATHER_CTLVEC_LANCZOS(YD_CV, KSIZE, PCVG)

! -------------------------------------------------------------------------
! Interface routine for ALLGATHER_CTLVEC,
! used for the Lanczos algorithm routines.
! Replaces the former arp/utility/allgather_ctlvec_ifsaux.F90
! -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE CONTROL_VECTORS_BASE_MIX, ONLY : CONTROL_VECTOR
USE CONTROL_VECTORS_COMM_MOD, ONLY : ALLGATHER_CTLVEC

! -------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSIZE 
TYPE(CONTROL_VECTOR),INTENT(IN)  :: YD_CV 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCVG(KSIZE) 

! -------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -------------------------------------------------------------------------

#include "abor1.intfb.h"

! -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ALLGATHER_CTLVEC_LANCZOS',0,ZHOOK_HANDLE)
! -------------------------------------------------------------------------

IF (KSIZE<YD_CV%NSIZEG) CALL ABOR1('ALLGATHER_CTLVEC_LANCZOS: PCVG too small')

! ky: generates a "forbidden" dependency with the arp/ifs library
! because module control_vectors_comm_mod.F90 is still currently in arp/ifs.
! This module should be moved later in xrd/ifsaux.
CALL ALLGATHER_CTLVEC(YD_CV, PCVG)

! -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ALLGATHER_CTLVEC_LANCZOS',1,ZHOOK_HANDLE)
END SUBROUTINE ALLGATHER_CTLVEC_LANCZOS
