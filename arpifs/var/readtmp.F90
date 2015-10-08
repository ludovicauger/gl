SUBROUTINE READTMP(YDMP,KFL,YDSP)

!     Purpose.
!     --------
!     Read temporary raw files for 3D (PSP3D) and 2D variables (PSP2D)
!     Each file is indexed by a given integer (KFL)
!
!     From the routine SUJBWAVGEN writen by Mike Fisher (ECMWF)
!
!     Author.
!     -------
!     Hubert Varella (MF) 23-04-2012
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!
!-------------------------------------------------------------

USE YOMMP    , ONLY : TMP
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD

IMPLICIT NONE

TYPE(TMP)  , INTENT(INOUT) :: YDMP
INTEGER(KIND=JPIM), INTENT(IN) :: KFL
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP

CHARACTER (LEN = 16) ::  CLTMPFILE
INTEGER(KIND=JPIM) :: ISTEP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "read_spec.intfb.h"

IF (LHOOK) CALL DR_HOOK('READTMP',0,ZHOOK_HANDLE)

CLTMPFILE = 'tmprawfile_DNNN_'
WRITE (CLTMPFILE(13:15),'(I3.3)') KFL

ISTEP=1
CALL READ_SPEC(YDMP,CLTMPFILE, YDSP, ISTEP, LDGRIB=.FALSE.)

IF (LHOOK) CALL DR_HOOK('READTMP',1,ZHOOK_HANDLE)
END SUBROUTINE READTMP
