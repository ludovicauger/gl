SUBROUTINE WRGRIDA(KNUMER)

!     Purpose.
!     --------
!        Write out the model surface fields to ARPEGE file

!**   Interface.
!     ----------
!        *CALL* *WRGRIDA(KNUMER)

!        Explicit arguments : KNUMER : logical unit number of the file
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original 18-Mar-2010 (From WRMLPPA)
!            14-Jan-2011 Use IOGRIDA_MOD (P.Marguinaud)
!            11-Sep-2012 Use IOFLDDESC_MOD (P.Marguinaud)
!     -------------------------------------------------------------------------

USE PARKIND1   ,ONLY : JPIM     ,JPRB
USE YOMHOOK    ,ONLY : LHOOK,   DR_HOOK

USE IOGRIDA_MOD, ONLY : IOGRIDA_COUNT,     &
                      & IOGRIDA_SELECTD,   &
                      & IOGRIDA_SELECTF,   &
                      & NIOGRIDACT_WRITE
USE YOMGEM     , ONLY : YRGEM
USE YOMTAG     , ONLY : MTAG_MFIO_WRGRIDA

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

USE YOMIO_SERV, ONLY : IO_SERV_C001

USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_MAP_PLAN

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KNUMER

#include "wrgp2fa.intfb.h"
#include "io_serv_map_send_part1.intfb.h"
#include "io_serv_map_send_part2.intfb.h"

REAL (KIND=JPRB), ALLOCATABLE :: ZREAL (:,:)
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
TYPE (IO_SERV_MAP_PLAN)       :: YLIOSMPP
INTEGER (KIND=JPIM)           :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('WRGRIDA',0,ZHOOK_HANDLE)

IFNUM = 0
CALL IOGRIDA_COUNT (NIOGRIDACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOGRIDA_SELECTD (NIOGRIDACT_WRITE, YLFLDSC)
 
  IF (IO_SERV_C001%LUSE_MAP) THEN
    CALL IO_SERV_MAP_SEND_PART1 (IO_SERV_C001, YLFLDSC, MTAG_MFIO_WRGRIDA, YLIOSMPP)
    CALL IOGRIDA_SELECTF (NIOGRIDACT_WRITE, YLIOSMPP%YLBUFD, YLFLDSC)
    CALL IO_SERV_MAP_SEND_PART2 (IO_SERV_C001, YLIOSMPP)
  ELSE
    ALLOCATE (ZREAL (NGPTOT, IFNUM))
    CALL IOGRIDA_SELECTF (NIOGRIDACT_WRITE, ZREAL, YLFLDSC)
    CALL WRGP2FA (IFNUM, ZREAL, YLFLDSC, KNUMER, KTAG=MTAG_MFIO_WRGRIDA)
    DEALLOCATE (ZREAL)
  ENDIF

  DEALLOCATE (YLFLDSC)

ENDIF

IF (LHOOK) CALL DR_HOOK('WRGRIDA',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE WRGRIDA


