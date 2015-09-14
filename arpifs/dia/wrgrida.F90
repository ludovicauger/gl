SUBROUTINE WRGRIDA(YDGEOMETRY,YDSURF,YDFACTX)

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
!            10-Oct-2013 Use FACTX (P.Marguinaud)
!            O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!            O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1   ,ONLY : JPIM     ,JPRB
USE YOMHOOK    ,ONLY : LHOOK,   DR_HOOK

USE IOGRIDA_MOD, ONLY : IOGRIDA_COUNT,&
                      & IOGRIDA_SELECTD,&
                      & IOGRIDA_SELECTF,&
                      & NIOGRIDACT_WRITE
USE YOMTAG     , ONLY : MTAG_MFIO_WRGRIDA

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

USE FACTX_MOD, ONLY : FACTX

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (FACTX), INTENT (INOUT) :: YDFACTX
#include "wrgp2fa.intfb.h"

REAL (KIND=JPRB), ALLOCATABLE :: ZREAL (:,:)
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
INTEGER (KIND=JPIM)           :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('WRGRIDA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT)

IFNUM = 0
CALL IOGRIDA_COUNT(YDGEOMETRY,YDSURF,NIOGRIDACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOGRIDA_SELECTD(YDGEOMETRY,YDSURF,NIOGRIDACT_WRITE, YLFLDSC)
 
  ALLOCATE (ZREAL (NGPTOT, IFNUM))
  CALL IOGRIDA_SELECTF(YDGEOMETRY,YDSURF,NIOGRIDACT_WRITE, ZREAL, YLFLDSC)
  CALL WRGP2FA(YDGEOMETRY,YDSURF,IFNUM, ZREAL, YLFLDSC, YDFACTX, KTAG=MTAG_MFIO_WRGRIDA)
  DEALLOCATE (ZREAL)

  DEALLOCATE (YLFLDSC)

ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRGRIDA',1,ZHOOK_HANDLE)

END SUBROUTINE WRGRIDA
