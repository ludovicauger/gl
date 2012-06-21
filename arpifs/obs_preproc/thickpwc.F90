SUBROUTINE THICKPWC(KOBS,KVNO,KTLEN,PTOPP,PBOTP,PSPWC)

!**** SUBROUTINE THICKPWC - LAYER THICKNESS/PWCs

!        D. VASILJEVIC    ECMWF    17/10/1984
!        S. SAARINEN      ECMWF    23/06/1999 for ODB

!     PURPOSE
!     -------

!        RECALCULATE LAYER THICKNESSES OR PWCS

!**   INTERFACE
!     ---------

!     SUBROUTINE THICKPWC(KOBS ,
!                         KVNO,KTLEN,PTOPP,PBOTP,PSPWC)
!     WHERE: 
!            KOBS = CURRENT POSITION OF OBS
!            KVNO   = VARIABLE NUMBER
!            KTLEN  = LEN. OF PREDEFINED LAYER TABLES
!            PTOPP  = TOP PRESSURES TABLE
!            PBOTP  = BOTTOM PRESSURES TABLE
!            PSPWC  = SATURATION PWC OF BACKGROUND

!        THICKPWC IS CALLED BY SUBROUTINE: SATEM (Screening)

!     METHOD
!     ------

!        SINCE SATEM REPORTS DO NOT NECESSARILY REPORT THE THICKNESS
!    AND PWC LAYERS WE WANT TO USE, IT IS DESIRED EITHER TO BREAK THEM
!    UP OR TO SUM THEM UP IN ORDER TO CREATE THE LAYERS WE WANT.
!        FLAG AS REJECTED THOSE LAYERS THAT WON'T BE USED BY 3D-VAR

!     EXTERNALS
!     ---------

!        THINUP   - BREAK UP THICK SATEM LAYERS
!        SUMUP    - SUM UP THIN SATEM LAYERS
!        REFTIM   - REFERENCE TIME. In minutes.
!        CHDEVE2  - SET AN EVENT TO EVENT WORD 2
!        PEREREV  - PERSISTENCE ERROR EVALUATION (COH Lib)
!        FINOEREV - FINAL OBSERVATION ERROR (COH Lib)

!**  MODIFICATIONS
!    -------------
!        Erik Andersson  951205 - Porting this code from COH to IFS
!        Erik Andersson  960222 - PWC Obs error and DZ Persistence Error
!        Heikki Jarvinen 960303 - Setting the events properly
!        Erik Andersson  961022 - Manage SATEM usage through blacklist
!        Erik Andersson  970108 - Prepare for RTOVS

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KTLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVNO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOPP(KTLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBOTP(KTLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPWC(KTLEN) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE
#include "abor1.intfb.h"

!*
!-----------------------------------------------------------------------

!        1.       REDO SATEM THICKNESSES
!                 ----------------------

!*          1.1   BREAK UP REPORTED LAYERS AS THINLY AS POSSIBLE

IF (LHOOK) CALL DR_HOOK('THICKPWC',0,ZHOOK_HANDLE)
call abor1('THICKPWC should not be called')

IF (LHOOK) CALL DR_HOOK('THICKPWC',1,ZHOOK_HANDLE)
END SUBROUTINE THICKPWC
