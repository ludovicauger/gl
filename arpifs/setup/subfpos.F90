SUBROUTINE SUBFPOS


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LFPOS
USE PTRFPB2  , ONLY : NFPVT0
USE YOMDYN   , ONLY : NDLNPR
USE YOMFPC   , ONLY : LFPNHPD  ,LFPNHVD  ,LFPNHVW
USE YOMMP    , ONLY : NAFPB1
USE YOMSC2   , ONLY : NFPB1    ,NFPWIDE
USE YOMFPDIM , ONLY : NFPAUXB
USE YOMDIM   , ONLY : NFLEVG   ,LGPQ    ,LGPO3    ,LGPL    ,LGPI     ,LGPA

#ifdef DOC

!**** *SUBFPOS*  - INITIALIZE FULL-POS (2nd part)

!     PURPOSE.
!     --------
!        INITIALIZE MODULE YOMFPG WHICH DESCRIBES THE OUTPUT GEOMETRY
!        INITIALIZE MODULE YOMFPF WHICH DESCRIBES THE SPECTRAL FILTER TO
!            BE APPLIED
!        INITIALIZE MODULE YOMFPOP WHICH CONTAINS POST-PROCESSING
!            FILE-HANDLING PARAMETERS
!        INITIALIZE MODULES YOMSC2/YOMFPSC2/YOMFPSC2B WHICH CONTAIN THE CONTROL ARRAYS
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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


IF (LFPOS) THEN

!*       1. MISCELLANEOUS ALLOCATIONS
!           -------------------------

  CALL SUALFPOS

!*       1. INITIALIZE MODULE YOMFPG
!           ------------------------

  CALL SUFPG

!*       1. INITIALIZE MODULE YOMSC2
!           ------------------------

  CALL SUFPWIDE

!*       2. INITIALIZE MODULE YOMFPF
!           ------------------------

  CALL SUFPF

!*       3. INITIALIZE MODULE YOMFPOP
!           -------------------------

  CALL SUFPOPH

!*       4. INITIALIZE MODULE YOMFPSC2
!           --------------------------

  CALL SUFPSC2

!*       5. INITIALIZE MODULES YOMRFPDS, YOMWFDS, YOMFPTR2
!           ----------------------------------------------

  CALL SURFPDS
  CALL SUWFPDS
  CALL SUFPTR2

!*       6. INITIALIZE MODULE YOMFPIOS & BUFFER CONTROL ARRAYS
!           --------------------------------------------------

  CALL SUFPIOS

!     Temporarily : 
  IF ((LFPNHPD.OR.LFPNHVD.OR.LFPNHVW).AND.(NDLNPR /= 1)) THEN
    CALL ABOR1('POST-PROCESSING OF NH FIELDS NEEDS NDLNPR=1 !!')
  ENDIF

ELSE

  NFPWIDE=0
  NFPB1=0
  NAFPB1=0
  NFPVT0 = 0

! ****   TEMPORARY FIX FOR ECPOS *****
  NFPAUXB=0
  IF(LGPQ) NFPAUXB=NFPAUXB+NFLEVG
  IF(LGPO3)NFPAUXB=NFPAUXB+NFLEVG
  IF(LGPL) NFPAUXB=NFPAUXB+NFLEVG
  IF(LGPI) NFPAUXB=NFPAUXB+NFLEVG
  IF(LGPA) NFPAUXB=NFPAUXB+NFLEVG
  WRITE(UNIT=NULOUT,FMT='('' SUBFPOS : NFPAUXB = '',I4)') NFPAUXB

ENDIF

RETURN
END SUBROUTINE SUBFPOS
