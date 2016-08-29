SUBROUTINE SURIP0(KULOUT)

!**** *SURIP0* - Routine to initialize the module YOMRIP0

!     Purpose.
!     --------
!        Initialize and print the module YOMRIP0

!**   Interface.
!     ----------
!        *CALL* *SURIP0(...)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit of the output

!        Implicit arguments :
!        --------------------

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 2011-Mar A.Alias LASTRF added to prevent drift in insolation
!      Y. Bouteloup (Feb 2011) : Add RCODECF  ,RSIDECF  ,RCOVSRF  ,RSIVSRF
!      K. Yessad (July 2014) : Move model-independent variables from YOMRIP/SURIP.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMARG   , ONLY : NSUPERSEDE,NUDATE   ,NUSSSS
USE YOMLUN   , ONLY : NULNAM
USE YOMRIP0  , ONLY : NINDAT   ,NSSSSS   ,RTIMST   ,LASTRF

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "posnam.intfb.h"

#include "namrip0.nam.h"
#include "fcttim.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SURIP0',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

NINDAT=19880826
NSSSSS=43200
LASTRF=.FALSE.

!     ------------------------------------------------------------------

!*       2.    READ NAMELIST.
!              --------------

IF (NSUPERSEDE==0) THEN

  !*     2.1   READ NAMELIST.

  CALL POSNAM(NULNAM,'NAMRIP0')
  READ(NULNAM,NAMRIP0)

ELSE

  !*     2.2   OVERWRITE NAMELIST WITH VALUES COMPUTED IN SUARG

  NINDAT=NUDATE
  NSSSSS=NUSSSS

ENDIF

!     ------------------------------------------------------------------

!*       3     CHECKINGS AND ADDITIONAL SETUP
!              ------------------------------

!* RTIMST IS INITIALIZED IN SUCST
RTIMST=0._JPRB

!      ----------------------------------------------------------------

!*       4.    PRINT NAMELIST VARIABLES.
!              -------------------------

WRITE(UNIT=KULOUT,FMT='('' Printings for module YOMRIP0 '')')
WRITE(UNIT=KULOUT,FMT='('' NINDAT='',I10,'' NSSSSS='',I6)')NINDAT,NSSSSS

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURIP0',1,ZHOOK_HANDLE)
END SUBROUTINE SURIP0
