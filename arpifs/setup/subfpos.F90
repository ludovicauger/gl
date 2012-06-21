SUBROUTINE SUBFPOS

!**** *SUBFPOS*  - INITIALIZE FULL-POS (2nd part)

!     PURPOSE.
!     --------
!        INITIALIZE MODULE YOMFPG WHICH DESCRIBES THE OUTPUT GEOMETRY
!        INITIALIZE MODULE YOMFPF WHICH DESCRIBES THE SPECTRAL FILTER TO
!            BE APPLIED
!        INITIALIZE MODULE YOMFPOP WHICH CONTAINS POST-PROCESSING
!            FILE-HANDLING PARAMETERS
!        INITIALIZE MODULES YOMSC2/YOMFPSC2 WHICH CONTAIN THE CONTROL ARRAYS
!            FOR HORIZONTAL POST-PROCESSING ROWS
!        INITIALIZE MODULES YOMRFPDS, YOMWFPDS, PTRFPB2 WHICH CONTAIN
!            RESPECTIVELY THE DESCRIPTORS OF BUFFERS/WORKFILE OF 
!            - CLIMATOLOGY & GEOMETRY
!            - WEIGHTS AND INDEXES
!            - AUXILARY FIELDS FOR HORIZONTAL POST-PROCESSING
!        INITIALIZE MODULE YOMFPIOS WHICH CONTAINS THE PARAMETERS FOR
!            IO SCHEME ON POST-PROCESSING BUFFERS

!**   INTERFACE.
!     ----------
!       *CALL* *SUBFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        R. El Khatib 98-10-08 Reorganisation SUFPSC2/SUFPSC2B/SUFPIOS/SUFPTR2
!                              move suafpos into subfpos
!        R. El Khatib  : 99-04-22 NFPVT0 moved inside from SU0YOMB
!        R. El Khatib  : 99-08-06 SUFPG moved from SU0YOMB ; initialization 
!                        of fullpos-related variables of YOMSC2 in SUFPWIDE
!        R. El Khatib  : 00-07-31 Remove SUAFPDS
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     R. El Khatib     20-May-2005 NFPWIDE moved to YOMFPDS
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LFPOS
USE YOMDYN   , ONLY : NDLNPR
USE YOMFPC   , ONLY : LFPNHPD  ,LFPNHVD  ,LFPNHVW
USE YOMMP    , ONLY : NAFPB1
USE YOMWFPDS , ONLY : NFPWIDE
USE YOMRFPDS , ONLY : NRFPOS
USE YOMFPDIM , ONLY : NFPAUXB

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "sualfpos.intfb.h"
#include "sufpf.intfb.h"
#include "sufpg.intfb.h"
#include "sufpios.intfb.h"
#include "sufpoph.intfb.h"
#include "sufpsc2.intfb.h"
#include "sufptr2.intfb.h"
#include "sufpwide.intfb.h"
#include "surfpds.intfb.h"
#include "suwfpds.intfb.h"
#include "surfpbuf.intfb.h"
#include "suwfpbuf.intfb.h"
#include "fpiniphy.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUBFPOS',0,ZHOOK_HANDLE)
IF (LFPOS) THEN

!*       1. CONTROL REQUEST VS SETUP OF THE PHYSICS IN THE MODEL
!           ----------------------------------------------------

  CALL FPINIPHY

!*       2. MISCELLANEOUS ALLOCATIONS
!           -------------------------

  CALL SUALFPOS

!*       3. INITIALIZE MODULE YOMFPG
!           ------------------------

  CALL SUFPG

!*       4. INITIALIZE MODULE YOMWFDS
!           -------------------------

  CALL SUWFPDS

!*       5. INITIALIZE MODULE YOMSC2
!           ------------------------

  CALL SUFPWIDE

!*       6. INITIALIZE MODULE YOMFPF
!           ------------------------

  CALL SUFPF

!*       7. INITIALIZE MODULE YOMFPOP
!           -------------------------

  CALL SUFPOPH

!*       8. INITIALIZE MODULE YOMFPSC2
!           --------------------------

  CALL SUFPSC2

!*       9. INITIALIZE MODULES YOMRFPDS, YOMWFDS, YOMFPTR2
!           ----------------------------------------------

  CALL SURFPDS
  CALL SUFPTR2

!*      10. INITIALIZE MODULE YOMFPIOS & BUFFER CONTROL ARRAYS
!           --------------------------------------------------

  CALL SUFPIOS

  IF (NRFPOS > 0) CALL SURFPBUF

  CALL SUWFPBUF

! Temporary : 
  IF ((LFPNHPD.OR.LFPNHVD.OR.LFPNHVW).AND.(NDLNPR /= 1)) THEN
    CALL ABOR1('POST-PROCESSING OF NH FIELDS NEEDS NDLNPR=1 !')
  ENDIF

ELSE

  NFPWIDE=0
  NAFPB1=0
  NFPAUXB=0

ENDIF

IF (LHOOK) CALL DR_HOOK('SUBFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SUBFPOS
