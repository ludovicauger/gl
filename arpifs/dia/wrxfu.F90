SUBROUTINE WRXFU(KNUMER)

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMGEM   , ONLY : NGPTOT
USE WRXFU_MOD, ONLY : WRXFU_COUNT, WRXFU_SELECT

!**** * WRXFU  * - ROUTINE TO EXTRAXCT AND WRITE INSTANTANEOUS FLUXES

!     PURPOSE.
!     --------
!        WRITES YOMYFU ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRXFU*

!     EXPLICIT ARGUMENTS :
!     --------------------
!         KNUMER : logical unit number of the file

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMYFU

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!         FAIENC    (SEE MANIPULATION DE FICHIER ARPEGE)
!         EXTGPFT

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      O.CLARY
!      ORIGINAL : 06/92

!     MODIFICATIONS.
!     --------------
!      Modified : 01-11 by S. Ivatek-Sahdan - bf - problem in ALADIN extension
!                      zone, all fluxes from NGPTOT_CAP+1 to NGPTOT => 0
!      R. El Khatib : 02-01-17 ALADIN E-zone treatment moved to cnt4.
!      R. El Khatib : 02-21-20 Cleaning
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!    P. Marguinaud     14-Jan-2011 Use WRXFU_MOD
!        -----------------------------------------------------------

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN) :: KNUMER 

REAL (KIND=JPRB),    ALLOCATABLE :: ZREAL(:,:)
CHARACTER (LEN=8),   ALLOCATABLE :: CLPREF(:)
CHARACTER (LEN=16),  ALLOCATABLE :: CLSUFF(:)
INTEGER (KIND=JPIM), ALLOCATABLE :: ILEV(:)

INTEGER (KIND=JPIM) :: IFNUM, IFCUR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "wrgp2fa.intfb.h"

IF (LHOOK) CALL DR_HOOK('WRXFU',0,ZHOOK_HANDLE)

IFNUM = 0
CALL WRXFU_COUNT (IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (ZREAL (NGPTOT, IFNUM), CLPREF (IFNUM), CLSUFF (IFNUM), ILEV (IFNUM))

  IFCUR = 0
  CALL WRXFU_SELECT (ZREAL, CLPREF, CLSUFF, ILEV, IFCUR)

  CALL WRGP2FA (ZREAL, CLPREF, ILEV, CLSUFF, IFNUM, KNUMER)

  DEALLOCATE (ZREAL, CLPREF, CLSUFF, ILEV)

ENDIF

IF (LHOOK) CALL DR_HOOK('WRXFU',1,ZHOOK_HANDLE)
END SUBROUTINE WRXFU


