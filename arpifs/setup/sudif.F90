SUBROUTINE SUDIF

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY :    NULNAM
USE YOMDIF   , ONLY : JPMAXFI  ,CFIELD   ,CXREF    ,NNIVO    ,NRETGP
USE YOMCT0B  , ONLY : LECMWF

!**** *SUDIF*   - Routine to initialize fields names

!     Purpose.
!     --------
!           Initialize common yomdif
!**   Interface.
!     ----------
!        *CALL* *SUDIF

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMDIF
!        COMMON YOMLUN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original     : 92-11-13
!        R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        R. EL Khatib : 93-01-12 logical LEQUAL
!        E. BAZILE    : 94-03-22 Condensation Fluxes
!        E. BAZILE    : 94-02-11 Surface Fluxes
!        R. EL Khatib : 93-08-18 partial cloudiness and pbl temerature extrema
!        R. EL Khatib : 94-06-06 Cleaning
!        EB and DG    : 94-10-07 (instantaneous surface fluxes)
!        E. BAZILE    : 99-02-12 (Flux de gel).
!        J.M. Piriou  : 99-04-19 Moon radiation.
!        R. El Khatib : 00-03 by Indexes of convection & Top of PBL calculation
!        R. El Khatib : 00-03 by remove fluxes aspects
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"

#include "namdif.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

!        1.1 Set implicit default values

IF (LHOOK) CALL DR_HOOK('SUDIF',0,ZHOOK_HANDLE)
DO JJ=1,JPMAXFI
  CFIELD(JJ)='                '
  CXREF (JJ) = 'S'
  NNIVO (JJ)=-1
ENDDO
NRETGP=1

!        1.2 Modify default values according to LECMWF

IF (LECMWF) THEN
ELSE
ENDIF

!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

CALL POSNAM(NULNAM,'NAMDIF')
READ(NULNAM,NAMDIF)

IF (LHOOK) CALL DR_HOOK('SUDIF',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIF
