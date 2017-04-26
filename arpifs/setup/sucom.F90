SUBROUTINE SUCOM (KULOUT)

!**** *SUCOM* * - ROUTINE TO INITIALIZE VARIABLES FOR THE COM COUPLING

!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMCOM

!**   INTERFACE.
!     ----------
!        *CALL* *SUCOM(KULOUT)*

!     EXPLICIT ARGUMENTS :  KULOUT
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMCOM

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        Jean-Philippe Piedelievre CNRM/GMGEC/EAC

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-02-24
!        Modified : 02-01-11 P. Marquet - Modifications for Climat-V4
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad (Jan 2010): remove useless variables.
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCOM, ONLY : YRCOM
USE YOMLUN, ONLY : NULNAM

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), POINTER :: NVCOM
LOGICAL, POINTER :: LOMLDTH

#include "namcom.nam.h"
#include "posnam.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUCOM',0,ZHOOK_HANDLE)

! Associate pointers for variables in namelist
NVCOM   => YRCOM%NVCOM
LOMLDTH => YRCOM%LOMLDTH

!-----------------------------------------------------------------------

!*     1.   SET DEFAULT VALUES.
!           ------------------

LOMLDTH=.FALSE.
NVCOM=2

!*     2.   MODIFIES DEFAULT VALUES.
!           ------------------------

CALL POSNAM(NULNAM,'NAMCOM')
READ       (NULNAM, NAMCOM)

!*     3.   PRINTS FINAL VALUES.
!           ------------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMCOM '')')
WRITE(UNIT=KULOUT,FMT='('' NVCOM  = '',I5,5X)') NVCOM

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUCOM',1,ZHOOK_HANDLE)
END SUBROUTINE SUCOM
