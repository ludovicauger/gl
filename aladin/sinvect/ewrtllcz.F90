SUBROUTINE EWRTLLCZ (KUNIT,YD_PCV)

!**** *EWRTLLCZ*

!     Purpose.
!     --------
!           Write a file in a mars format.

!**   Interface.
!     ----------
!        *CALL* *EWRTLLCZ*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!      Roberto Buizza :                   *ECMWF*
!      Original   : 92-10-15

!     Modifications.
!     --------------
!      C Fischer  : 03-04-07  Adapt to control_vector MP
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A.Bogatchev   08-Oct-2004 Cleaning
!      C Fischer & B. Bochenek 15-05-2013 - for CY40, at least temporarily
!                   dismiss the content of this routine (or maybe forever ?)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT

USE CONTROL_VECTORS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KUNIT 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PCV 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRTLLCZ',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     1. Control
!     ----------

WRITE(NULOUT,*) '( >> Sub EWRTLLCZ << )'

!     ------------------------------------------------------------------

WRITE(NULOUT,*) '( This routine is the LAM counterpart to WRTLLCZ )'
WRITE(NULOUT,*) '( It has been found to be badly out of phase since )'
WRITE(NULOUT,*) '( several cycles, therefore maybe not used anymore ? )'
WRITE(NULOUT,*) '( If still used, this routine would require recoding : )'
WRITE(NULOUT,*) '( at least: implement IOSTREAM in LAM compatible way )'
WRITE(NULOUT,*) '( and adapt former code for zeroing some spectral )'
WRITE(NULOUT,*) '( components before writing. )'
WRITE(NULOUT,*) '( In the meanwhile, we stop the program here, sorry for that. )'
WRITE(NULOUT,*) '( Exit )'
CALL ABOR1('EWRTLLCZ: Routine requires recoding')

!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRTLLCZ',1,ZHOOK_HANDLE)
END SUBROUTINE EWRTLLCZ
