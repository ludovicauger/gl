SUBROUTINE WRGRIDUA(KNUMER)

!**** *WRGRIDUA*  - Write out grid-point fields (GFL) to FA file

!     Purpose.
!     --------
!        To write out grid-point fields (GFL) to FA file           

!**   Interface.
!     ----------
!        *CALL* *WRGRIDUA*

!        Explicit arguments :  
!        ------------------

!        KFILE : an indicator for which  file is to be read         

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Revised data flow in IFS/Arpege (By Mats Hamrud)
!        Arpege/Aladin files package (J. Clochard, R. El Khatib, D. Paradis)

!     Author.
!     -------
!        *Meteo-France*

!     Modifications.
!     --------------
!        Original : 01-03-21 S. Ivatek-Sahdan
!        02-09-30 P. Smolikova - interface to INI2SCAN2M for d4 in NH
!        R. El Khatib 03-08-06 gfl.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Marguinaud  14-Jan-2011 Use WRGRIDUA_MOD
!        P.Marguinaud  11-Sep-2012 Use IOFLDDESC_MOD
!------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE YOMGEM, ONLY : YRGEM
USE IOGRIDUA_MOD, ONLY : IOGRIDUA_COUNT,   &
                       & IOGRIDUA_SELECTF, &
                       & IOGRIDUA_SELECTD, &
                       & NIOGRIDUACT_WRITE

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_MAP_PLAN

USE YOMIO_SERV, ONLY : IO_SERV_C001

USE YOMTAG, ONLY : MTAG_MFIO_WRGRIDUA

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN) :: KNUMER 

#include "wrgp2fa.intfb.h"
#include "io_serv_map_send_part1.intfb.h"
#include "io_serv_map_send_part2.intfb.h"


REAL (KIND=JPRB), ALLOCATABLE :: ZREAL (:,:)   ! data fields to be written to file
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
TYPE (IO_SERV_MAP_PLAN)       :: YLIOSMPP
INTEGER (KIND=JPIM)           :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('WRGRIDUA',0,ZHOOK_HANDLE)

IFNUM = 0
CALL IOGRIDUA_COUNT (NIOGRIDUACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOGRIDUA_SELECTD (NIOGRIDUACT_WRITE, YLFLDSC)

  IF (IO_SERV_C001%LUSE_MAP) THEN
    CALL IO_SERV_MAP_SEND_PART1 (IO_SERV_C001, YLFLDSC, MTAG_MFIO_WRGRIDUA, YLIOSMPP)
    CALL IOGRIDUA_SELECTF (NIOGRIDUACT_WRITE, YLIOSMPP%YLBUFD, YLFLDSC)
    CALL IO_SERV_MAP_SEND_PART2 (IO_SERV_C001, YLIOSMPP)
  ELSE
    ALLOCATE (ZREAL (NGPTOT, IFNUM))
    CALL IOGRIDUA_SELECTF (NIOGRIDUACT_WRITE, ZREAL, YLFLDSC)
    CALL WRGP2FA (IFNUM, ZREAL, YLFLDSC, KNUMER, KTAG=MTAG_MFIO_WRGRIDUA)
    DEALLOCATE (ZREAL)
  ENDIF

  DEALLOCATE (YLFLDSC)

ENDIF

IF (LHOOK) CALL DR_HOOK('WRGRIDUA',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE WRGRIDUA
