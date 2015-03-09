SUBROUTINE WRGRIDA(YDFACTX)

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

USE FACTX_MOD, ONLY : FACTX

IMPLICIT NONE

TYPE (FACTX), INTENT (INOUT) :: YDFACTX

#include "wrgp2fa.intfb.h"

REAL (KIND=JPRB), ALLOCATABLE :: ZREAL (:,:)
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
INTEGER (KIND=JPIM)           :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('WRGRIDA',0,ZHOOK_HANDLE)
ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)

IFNUM = 0
CALL IOGRIDA_COUNT (NIOGRIDACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOGRIDA_SELECTD (NIOGRIDACT_WRITE, YLFLDSC)
 
  ALLOCATE (ZREAL (NGPTOT, IFNUM))
  CALL IOGRIDA_SELECTF (NIOGRIDACT_WRITE, ZREAL, YLFLDSC)
  CALL WRGP2FA (IFNUM, ZREAL, YLFLDSC, YDFACTX, KTAG=MTAG_MFIO_WRGRIDA)
  DEALLOCATE (ZREAL)

  DEALLOCATE (YLFLDSC)

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRGRIDA',1,ZHOOK_HANDLE)

END SUBROUTINE WRGRIDA
