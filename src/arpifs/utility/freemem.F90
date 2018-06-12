SUBROUTINE FREEMEM

!**** *FREEMEM*   - Routine to free memory used by pointer allocations

!     Purpose.
!     --------
!           To deallocate arrays

!**   Interface.
!     ----------
!        *CALL* *FREEMEM*

!        Explicit arguments :
!        --------------------
!        None.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CPREP4.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      R. El Khatib *METEO-FRANCE*
!      Original : 95-09-28

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      R. El Khatib 30-Apr-2010 Deallocation of Surfex elementary surfaces
!      K. Yessad (Oct 2011): new sponge
!      R. El Khatib 02-Mar-2012 Support for mixed multi-spectral resolutions
!      M. Fisher   7-March-2012 Replace DEALGES by DEALLOCATE_JB_STRUCT
!      M. Fisher 15-Feb-2013 Only call DEALCTV if SUALCTV has been called
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM    ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMCT0    ,ONLY : LELAM, NCONF
USE YOMARPHY  ,ONLY : LMSE
USE YOMJG     ,ONLY : JB_STRUCT, DEALLOCATE_JB_STRUCT
USE SPNG_MOD  ,ONLY : DEALLO_SPNG
USE SPGEOM_MOD,ONLY : DEALLO_SPGEOM
USE YOMALPHA, ONLY  : LALPHA,DEALL_ALPFLD
USE YEMENSHYB, ONLY : DEALLOCATE_ENS

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JRESOL, IDEF_RESOL
LOGICAL, ALLOCATABLE :: LLETRANS(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trans_inq.h"
#include "trans_end.h"
#include "etrans_end.h"

#include "dealcan.intfb.h"
#include "dealcos.intfb.h"
#include "dealctv.intfb.h"
#include "dealddh.intfb.h"
#include "dealdyn_ddh.intfb.h"
#include "dealfpos.intfb.h"
#include "dealges.intfb.h"
#include "deallo.intfb.h"
#include "dealmod.intfb.h"
#include "dealsc2.intfb.h"
#include "dealscr.intfb.h"
#include "dealspa.intfb.h"
#include "dealtc.intfb.h"
#include "deello.intfb.h"
#include "dealsforc.intfb.h"

#include "deallmse.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FREEMEM',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    RELEASE ARRAYS ALLOCATED IN SUALLO
!              -----------------------------------

CALL DEALLO

!*       2.    RELEASE FULLPOS-RELATED ARRAYS 
!              -------------------------------

CALL DEALFPOS

!*       3.    RELEASE DDH-RELATED ARRAYS 
!              --------------------------

CALL DEALDYN_DDH
CALL DEALDDH

!*       4.    RELEASE COST FUNCTION RELATED ARRAYS 
!              ------------------------------------

CALL DEALCOS

!*       5.    RELEASE CONTROL VARIABLE RELATED ARRAYS
!              ---------------------------------------

IF (NCONF/100 /= 9 .AND. NCONF /= 1 .AND. NCONF /= 302 .AND. NCONF /= 201 .AND. NCONF /= 701 &
  & .AND.ASSOCIATED(JB_STRUCT)) THEN
  CALL DEALCTV
ENDIF

!...... Release ALPHA fields ......
  WRITE(NULOUT,*) 'FREEMEM:Release Alpha Fields', LALPHA

  IF (LALPHA) CALL DEALL_ALPFLD
  IF (LALPHA) WRITE(NULOUT,*) 'debug:FREEMEM:DEALL_ALPFLD:released'
!...... Release ALPHA fields ......
  WRITE(NULOUT,*) 'FREEMEM:Release HYBRID_ENS', LALPHA

  IF (LALPHA) CALL DEALLOCATE_ENS
  IF (LALPHA) WRITE(NULOUT,*) 'debug:FREEMEM:DEALLOCATE_ENS:released'
  

!*       7.    RELEASE CANARI RELATED ARRAYS 
!              -----------------------------

CALL DEALCAN

!*       8.    RELEASE SPECTRAL ARRAYS 
!              -----------------------

CALL DEALSPA

!*       9.    RELEASE GRIDPOINT BUFFERS ETC.
!              ------------------------------

CALL DEALSC2

!*       10.   RELEASE ARRAYS USED IN SCREENING OF OBSERVATIONS.
!              -------------------------------------------------

CALL DEALSCR(.TRUE.)

!*       11.   RELEASE ARRAYS USED IN MODEL INTEGRATION.
!              -----------------------------------------

CALL DEALMOD
CALL DEALLO_SPNG

!*       12.   RELEASE ARRAYS USED SLOW FOURIER TRANSFORMS OF 'TC' COEFFICIENTS.
!              -----------------------------------------------------------------

CALL DEALTC

!*       13.    RELEASE SPACE ALLOCATED FOR ALADIN
!               ----------------------------------

IF (LELAM) CALL DEELLO

!*       14.    RELEASE FIRST GUESS CONSTRAINT RELATED ARRAYS
!               ---------------------------------------------

IF (ASSOCIATED(JB_STRUCT)) THEN
  CALL DEALLOCATE_JB_STRUCT(JB_STRUCT)
  DEALLOCATE(JB_STRUCT)
ENDIF
JB_STRUCT => NULL()
CALL DEALGES

!*       15.    RELEASE SPACE ALLOCATED BY TRANSFORM PACKAGE
!               --------------------------------------------

CALL TRANS_INQ(KDEF_RESOL=IDEF_RESOL)
ALLOCATE(LLETRANS(IDEF_RESOL))
DO JRESOL=1,IDEF_RESOL
  CALL TRANS_INQ(KRESOL=JRESOL,LDLAM=LLETRANS(JRESOL))
ENDDO
IF (ANY(LLETRANS(:))) THEN 
  ! etrans_end will release anything that is needed in a global model resolution
  CALL ETRANS_END('FINAL')
ELSE
  CALL TRANS_END('FINAL')
ENDIF
DEALLOCATE(LLETRANS)

!*       16.    RELEASE SPACE ALLOCATED BY SURFEX
!               --------------------------------------------

IF (LMSE) CALL DEALLMSE

!*       17.    RELEASE SPACE ALLOCATED FOR SPECTRAL GEOMETRY
!               ---------------------------------------------

CALL DEALLO_SPGEOM

!*       18.    RELEASE SPACE ALLOCATED FOR LARGE SCALE FORCING
!               ---------------------------------------------

CALL DEALSFORC

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FREEMEM',1,ZHOOK_HANDLE)
END SUBROUTINE FREEMEM
