SUBROUTINE WRXFU(YDSURF,YDFACTX)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE YOMGEM, ONLY : YRGEM

USE IOXFU_MOD, ONLY : IOXFU_COUNT,    &
                    & IOXFU_SELECTF,  &
                    & IOXFU_SELECTD,  &
                    & NIOXFUACT_WRITE

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

USE YOMTAG, ONLY : MTAG_MFIO_WRXFU

USE FACTX_MOD, ONLY : FACTX

!**** * WRXFU  * - ROUTINE TO EXTRAXCT AND WRITE INSTANTANEOUS FLUXES

!     PURPOSE.
!     --------
!        WRITES YOMYXFU ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRXFU*

!     EXPLICIT ARGUMENTS :
!     --------------------
!         KNUMER : logical unit number of the file

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMYXFU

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
!      P. Marguinaud 14-Jan-2011 Use WRXFU_MOD
!      P. Marguinaud 11-Sep-2012 Use IOFLDDESC_MOD
!      P. Marguinaud 10-Oct-2013 Use FACTX
!        -----------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (FACTX), INTENT (INOUT) :: YDFACTX
#include "wrgp2fa.intfb.h"

REAL (KIND=JPRB), ALLOCATABLE :: ZREAL(:,:)
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:)
INTEGER (KIND=JPIM)           :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('WRXFU',0,ZHOOK_HANDLE)
ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)

IFNUM = 0
CALL IOXFU_COUNT (NIOXFUACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOXFU_SELECTD (NIOXFUACT_WRITE, YLFLDSC)
 
  ALLOCATE (ZREAL (NGPTOT, IFNUM))
  CALL IOXFU_SELECTF (NIOXFUACT_WRITE, ZREAL, YLFLDSC)
  CALL WRGP2FA(YDSURF,IFNUM, ZREAL, YLFLDSC, YDFACTX, KTAG=MTAG_MFIO_WRXFU)
  DEALLOCATE (ZREAL)

  DEALLOCATE (YLFLDSC)

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRXFU',1,ZHOOK_HANDLE)
END SUBROUTINE WRXFU


