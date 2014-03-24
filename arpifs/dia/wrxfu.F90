SUBROUTINE WRXFU(KNUMER)

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE YOMGEM, ONLY : YRGEM

USE IOXFU_MOD, ONLY : IOXFU_COUNT,    &
                    & IOXFU_SELECTF,  &
                    & IOXFU_SELECTD,  &
                    & NIOXFUACT_WRITE

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_MAP_PLAN

USE YOMIO_SERV, ONLY : IO_SERV_C001

USE YOMTAG, ONLY : MTAG_MFIO_WRXFU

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
!        -----------------------------------------------------------

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN) :: KNUMER 

#include "wrgp2fa.intfb.h"
#include "io_serv_map_send_part1.intfb.h"
#include "io_serv_map_send_part2.intfb.h"

REAL (KIND=JPRB), ALLOCATABLE :: ZREAL(:,:)
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:)
TYPE (IO_SERV_MAP_PLAN)       :: YLIOSMPP
INTEGER (KIND=JPIM)           :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('WRXFU',0,ZHOOK_HANDLE)

IFNUM = 0
CALL IOXFU_COUNT (NIOXFUACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOXFU_SELECTD (NIOXFUACT_WRITE, YLFLDSC)
 
  IF (IO_SERV_C001%LUSE_MAP) THEN
    CALL IO_SERV_MAP_SEND_PART1 (IO_SERV_C001, YLFLDSC, MTAG_MFIO_WRXFU, YLIOSMPP)
    CALL IOXFU_SELECTF (NIOXFUACT_WRITE, YLIOSMPP%YLBUFD, YLFLDSC)
    CALL IO_SERV_MAP_SEND_PART2 (IO_SERV_C001, YLIOSMPP)
  ELSE
    ALLOCATE (ZREAL (NGPTOT, IFNUM))
    CALL IOXFU_SELECTF (NIOXFUACT_WRITE, ZREAL, YLFLDSC)
    CALL WRGP2FA (IFNUM, ZREAL, YLFLDSC, KNUMER, KTAG=MTAG_MFIO_WRXFU)
    DEALLOCATE (ZREAL)
  ENDIF

  DEALLOCATE (YLFLDSC)

ENDIF

IF (LHOOK) CALL DR_HOOK('WRXFU',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE WRXFU


