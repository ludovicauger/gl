SUBROUTINE SPACONVERT(LDMODEL_TO_FILE)

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM    ,LNHDYN
USE YOMDYNA  , ONLY : LRWSDLR

!**** *SPACONVERT*  - Spectral array conversion

!     Purpose.
!     --------
!        To convert model spectral fields into the fields actually written on file, 
!        and vice-versa.
!        Arpege/Ifs : Vor/Div in model is Psi/Khi in file
!        Aladin     : Vor/Div + mean wind in model is geographical wind in file
!        Both       : NH variables are scaled.

!**   Interface.
!     ----------
!        *CALL* *SPACONVERT(LDMODEL_TO_FILE)

!        Explicit arguments :
!        --------------------
!           LDMODEL_TO_FILE : .TRUE. to convert from model to file

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------    

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original : 98-03-30
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!   R. El Khatib   08-Dec-2004 upgrade NH fields conversion
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!     ------------------------------------------------------------------

IMPLICIT NONE
LOGICAL,INTENT(IN)    :: LDMODEL_TO_FILE 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "espconvert.intfb.h"
#include "spconvert.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPACONVERT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LNHDYN) THEN
  IF (LRWSDLR.AND..NOT.LDMODEL_TO_FILE) CALL SPNH_CONV_PRHS(.FALSE.)
  CALL SPNH_CONV_NHVAR(LDMODEL_TO_FILE)
  IF (LRWSDLR.AND.LDMODEL_TO_FILE) CALL SPNH_CONV_PRHS(.TRUE.)
ENDIF

IF (LELAM) THEN
  CALL ESPCONVERT(LDMODEL_TO_FILE)
ELSE
  CALL SPCONVERT(LDMODEL_TO_FILE)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPACONVERT',1,ZHOOK_HANDLE)
END SUBROUTINE SPACONVERT
