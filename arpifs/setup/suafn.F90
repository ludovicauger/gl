SUBROUTINE SUAFN(YDDIMV)

!**** *SUAFN*  - INITIALIZE ARPEGE FIELD DESCRIPTORS

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMAFN.

!**   INTERFACE.
!     ----------
!       *CALL* *SUAFN*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        See documentation about FULL-POS. 

!     EXTERNALS.
!     ----------
!        Calls SUAFN1 and SUAFN2.
!        Is called by SU0YOMA.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 17-Aug-2016 No printouts if no Fullpos
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NFPOS
USE YOMLUN   , ONLY : NULNAM
USE YOMAFN

IMPLICIT NONE
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "namafn.nam.h"

#include "posnam.intfb.h"
#include "suafn1.intfb.h"
#include "suafn2.intfb.h"
#include "suafn3.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUAFN',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           -------------------

CALL SUAFN1(YDDIMV)

!*       2. READ NAMELIST
!           -------------

CALL POSNAM(NULNAM,'NAMAFN')
READ(NULNAM,NAMAFN)

!*       3. SET EQUIVALENCES
!           ----------------

CALL SUAFN2

!*       4. PRINT OUT FINAL VALUES
!           ----------------------

IF (NFPOS /= 0) CALL SUAFN3

IF (LHOOK) CALL DR_HOOK('SUAFN',1,ZHOOK_HANDLE)
END SUBROUTINE SUAFN
