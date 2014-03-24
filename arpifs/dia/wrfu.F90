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
!      P. Marguinaud: 14-Jan-2011 Use WRFU_MOD
!      P. Marguinaud: 11-Sep-2012 Use IOFLDDESC_MOD + MTAG_WRFU tag
!        -----------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE IOFU_MOD  ,ONLY : IOFU_COUNT,    &
                    & IOFU_SELECTD,  &
                    & IOFU_SELECTF,  &
                    & NIOFUACT_WRITE
USE YOMGEM    ,ONLY : YRGEM
USE YOMTAG    ,ONLY : MTAG_MFIO_WRFU

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_MAP_PLAN

USE YOMIO_SERV, ONLY : IO_SERV_C001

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
IF (LHOOK) CALL DR_HOOK('WRFU',0,ZHOOK_HANDLE)

IFNUM = 0
CALL IOFU_COUNT (NIOFUACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOFU_SELECTD (NIOFUACT_WRITE, YLFLDSC)
 
  IF (IO_SERV_C001%LUSE_MAP) THEN
    CALL IO_SERV_MAP_SEND_PART1 (IO_SERV_C001, YLFLDSC, MTAG_MFIO_WRFU, YLIOSMPP)
    CALL IOFU_SELECTF (NIOFUACT_WRITE, YLIOSMPP%YLBUFD, YLFLDSC)
    CALL IO_SERV_MAP_SEND_PART2 (IO_SERV_C001, YLIOSMPP)
  ELSE
    ALLOCATE (ZREAL (NGPTOT, IFNUM))
    CALL IOFU_SELECTF (NIOFUACT_WRITE, ZREAL, YLFLDSC)
    CALL WRGP2FA (IFNUM, ZREAL, YLFLDSC, KNUMER, KTAG=MTAG_MFIO_WRFU)
    DEALLOCATE (ZREAL)
  ENDIF

  DEALLOCATE (YLFLDSC)

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRFU',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE WRFU


