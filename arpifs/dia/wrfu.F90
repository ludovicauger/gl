SUBROUTINE WRFU(YDGEOMETRY,YDSURF,YDFACTX)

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
!      P. Marguinaud: 10-Oct-2013 Use FACTX
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        -----------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE IOFU_MOD  ,ONLY : IOFU_COUNT,&
                    & IOFU_SELECTD,&
                    & IOFU_SELECTF,&
                    & NIOFUACT_WRITE
USE YOMTAG    ,ONLY : MTAG_MFIO_WRFU

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

USE FACTX_MOD, ONLY : FACTX

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (FACTX), INTENT (INOUT) :: YDFACTX
#include "wrgp2fa.intfb.h"

REAL (KIND=JPRB), ALLOCATABLE :: ZREAL(:,:)
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:)
INTEGER (KIND=JPIM)           :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('WRFU',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT)

IFNUM = 0
CALL IOFU_COUNT (NIOFUACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOFU_SELECTD(YDGEOMETRY,NIOFUACT_WRITE, YLFLDSC)
 
  ALLOCATE (ZREAL (NGPTOT, IFNUM))
  CALL IOFU_SELECTF(YDGEOMETRY,NIOFUACT_WRITE, ZREAL, YLFLDSC)
  CALL WRGP2FA(YDGEOMETRY,YDSURF,IFNUM, ZREAL, YLFLDSC, YDFACTX, KTAG=MTAG_MFIO_WRFU)

  DEALLOCATE (ZREAL)
  DEALLOCATE (YLFLDSC)

ENDIF

!     ----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRFU',1,ZHOOK_HANDLE)
END SUBROUTINE WRFU
