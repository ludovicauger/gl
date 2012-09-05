SUBROUTINE SUVERT2

!**** *SUVERT2*  - Routine to initialize vertical coordinate
!                  Simplified version of SUVERT for 2D models and more generally
!                  for all configurations using NIOLEVG=NFLEVG=1.

!     Purpose.
!     --------
!           Initialize the hybrid-cordinate system of the model in 2D models.

!**   Interface.
!     ----------

!     *CALL* SUVERT2

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        see the modules used above.

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      K. Yessad (July 2012) after SUVERT

!     Modifications.
!     --------------
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NRLEVX   ,NIOLEVG
USE YOMGEM   , ONLY : YRVAB    ,YRVETA   
USE YOMVV1   , ONLY : DVALH    ,DVBH
USE IOSTREAM_MIX , ONLY : INI_IOSTREAM

!-------------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JLEV

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERT2',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (NIOLEVG /= 1 .OR. NFLEVG /= 1) THEN
  CALL ABOR1('SUVERT2 may be called only if NIOLEVG=1 and NFLEVG=1.')
ENDIF

! * fill DVALH and DVBH.
DVALH(0)=0.0_JPRB
DVALH(1)=0.0_JPRB
DVBH(0)=0.0_JPRB
DVBH(1)=1.0_JPRB

! * fill YRVETA.
YRVETA%VETAF(0)=0._JPRB
YRVETA%VETAF(1)=0.5_JPRB
YRVETA%VETAF(2)=1.0_JPRB
DO JLEV=0,1
  YRVETA%VETAH(JLEV)=YRVAB%VALH(JLEV)+YRVAB%VBH(JLEV)
ENDDO

! * fill YRVAB (attributes VC, VDELA, VDELB, VAF, VBF are not used in this case).
YRVAB%VAH(0)=0._JPRB
YRVAB%VAH(1)=0._JPRB
YRVAB%VALH(0)=0._JPRB
YRVAB%VALH(1)=0._JPRB
YRVAB%VBH(0)=0._JPRB
YRVAB%VBH(1)=1._JPRB

! * other quantities:
NRLEVX=1

! * additional actions:
CALL INI_IOSTREAM(PVAH=YRVAB%VAH(0:1),PVBH=YRVAB%VBH(0:1))

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERT2',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERT2
