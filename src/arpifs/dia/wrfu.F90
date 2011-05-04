SUBROUTINE WRFU(KNUMER)

!**** * WRFU  * - ROUTINE TO EXTRACT AND WRITE CUMULATED FLUXES

!     PURPOSE.
!     --------
!        WRITES YOMGFU ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRFU*

!     EXPLICIT ARGUMENTS :
!     --------------------
!         KNUMER : logical unit number of the file

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGFU

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!         FAIENC    (SEE MANIPULATION DE FICHIER ARPEGE)
!         EXTGPFT
!         GRNORMA

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      PHILIPPE COURTIER
!      ORIGINAL : 91-05-23

!     MODIFICATIONS.
!     --------------
!      Modified : 01-11 by S. Ivatek-Sahdan - bf - problem in ALADIN extension
!                        zone, all fluxes from NGPTOT_CAP+1 to NGPTOT => 0
!      R. El Khatib : 02-01-17 ALADIN E-zone treatment moved to cnt4.
!      R. El Khatib : 02-21-20 Cleaning
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!    P. Marguinaud :   14-Jan-2011 Use WRFU_MOD
!        -----------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE WRFU_MOD  ,ONLY : WRFU_COUNT, WRFU_SELECT
USE YOMGEM    ,ONLY : NGPTOT
IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN) :: KNUMER 

REAL (KIND=JPRB),    ALLOCATABLE :: ZREAL(:,:)
CHARACTER (LEN=8),   ALLOCATABLE :: CLPREF(:)
CHARACTER (LEN=16),  ALLOCATABLE :: CLSUFF(:)
INTEGER (KIND=JPIM), ALLOCATABLE :: ILEV(:)
INTEGER (KIND=JPIM) :: IFNUM, IFCUR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "wrgp2fa.intfb.h"

!     ---------------------------------------------------------------

!*       1.  PREPARATIONS

IF (LHOOK) CALL DR_HOOK('WRFU',0,ZHOOK_HANDLE)

IFNUM = 0

CALL WRFU_COUNT (IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (ZREAL (NGPTOT, IFNUM), CLPREF (IFNUM), &
          & CLSUFF (IFNUM), ILEV (IFNUM))

  IFCUR = 0
  CALL WRFU_SELECT (ZREAL, CLPREF, CLSUFF, ILEV, IFCUR)

  CALL WRGP2FA (ZREAL, CLPREF, ILEV, CLSUFF, IFNUM, KNUMER)

  DEALLOCATE (ZREAL, CLPREF, CLSUFF, ILEV)

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRFU',1,ZHOOK_HANDLE)
END SUBROUTINE WRFU


