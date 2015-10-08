SUBROUTINE SUOBSB(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     ------------------------------------------------------------------

!     Purpose.
!     --------
!       Split setup that do not belong to observation object from SUOBS.

!     Author.
!     -------
!      Y. Tremolet
!      Original : 2014-10-13

!     Modifications.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     --------------

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCMA   , ONLY : LECFIO
USE YOMLUN   , ONLY : NULOUT   
USE YOMVAR   , ONLY : LMPCGL
USE YOMVCGL  , ONLY : NVCGLPC
USE YOMCOSJO , ONLY : LOBSCOR, LOBSCORDIAG
USE YOMVRTL  , ONLY : LOBSTL 
USE GOM_MOD  , ONLY : GOM, GOM5
USE VARBC_CLASS,ONLY: CLASS_VARBC

USE YOMDB
IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "preppcm.intfb.h"
#include "setup_tovscv.intfb.h"
#include "sugoms.intfb.h"
#include "suobscor.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUOBSB',0,ZHOOK_HANDLE)

!*       2.6   Make the GOM arrays (model-to-observation space interpolation)
IF (LECFIO) THEN
  IF (.NOT.LOBSTL) THEN
    CALL SUGOMS(YDGEOMETRY,YDFIELDS%YRSURF,GOM,.FALSE.)    ! Direct (Traj) setup everything
  ELSE
    CALL SUGOMS(YDGEOMETRY,YDFIELDS%YRSURF,GOM5,.FALSE.)   ! TL (Min) setup everything
    CALL SUGOMS(YDGEOMETRY,YDFIELDS%YRSURF,GOM,.TRUE.)     ! TL (Min) setup partial
  ENDIF
ENDIF

!*       2.6.1 TOVS CONTROL VARIABLE

IF (LECFIO) CALL SETUP_TOVSCV

!     Preconditioner for minimization, etc.

NVCGLPC=0
IF (LMPCGL) THEN
  WRITE(NULOUT,*) '---- Set up Preconditioner Matrix ---'
  CALL PREPPCM(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,YDVARBC)
ENDIF

!*       2.8      Set-up for observation error correlation

IF (LOBSCOR .OR. LOBSCORDIAG) CALL SUOBSCOR(YDGEOMETRY,YDFIELDS,YDMTRAJ)

IF (LHOOK) CALL DR_HOOK('SUOBSB',1,ZHOOK_HANDLE)
END SUBROUTINE SUOBSB
