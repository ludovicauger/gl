SUBROUTINE WRITETMP (KFL,YDSP)

!     Purpose.
!     --------
!     Write temporary raw files for 3D (PSP3D) and 2D variables (PSP2D)
!     Each file is indexed by a given integer (kfl)
!
!     From the routine SUJBWAVGEN writen by Mike Fisher (ECMWF)
!
!     Author.
!     -------
!     Hubert Varella (MF) 23-04-2012
!
!-------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ALLOCATE_SPEC, DEALLOCATE_SPEC

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)   :: KFL
TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSP

CHARACTER (LEN = 16) ::  CLTMPFILE
TYPE(SPECTRAL_FIELD) :: YLSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "write_spec.intfb.h"

IF (LHOOK) CALL DR_HOOK('WRITETMP',0,ZHOOK_HANDLE)

CLTMPFILE = 'tmprawfile_DNNN_'
WRITE (CLTMPFILE(13:15),'(I3.3)') KFL

CALL ALLOCATE_SPEC(YLSP, YDSP)
YLSP=YDSP
CALL WRITE_SPEC(CLTMPFILE, YLSP, .TRUE., LDGRIB=.false.)
CALL DEALLOCATE_SPEC(YLSP)

IF (LHOOK) CALL DR_HOOK('WRITETMP',1,ZHOOK_HANDLE)
END SUBROUTINE WRITETMP
