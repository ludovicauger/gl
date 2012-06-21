SUBROUTINE SUCAPE(KULOUT)
!
!**** *SUCAPE  * - ROUTINE TO INITIALIZE THE VARIABLES FOR CAPE 
!                  AND CIN COMPUTATION
!
!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMCAPE
!
!**   INTERFACE.
!     ----------
!        *CALL* *SUCAPE(KULOUT)*
!
!         EXPLICIT ARGUMENTS :  KULOUT
!         --------------------
!
!         IMPLICIT ARGUMENTS :
!         --------------------
!            COMMON  YOMCAPE
!            COMMON  YOMPHY
!            COMMON  YOMLUN
!
!     METHOD.
!     -------
!
!     EXTERNALS.
!     ----------
!
!     REFERENCE.
!     ----------
!
!     AUTHOR.
!     -------
!        N.Pristov 03/2001
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 03/2001
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCAPE  , ONLY :  NCAPEITER   ,NETAPES  ,GCAPERET   ,GCAPEPSD
USE YOMPHY   , ONLY :  NBITER 
USE YOMLUN   , ONLY :  NULNAM

  IMPLICIT NONE
!
!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT
!
#include "namcape.h"
!
!      ----------------------------------------------------------------
!*       1.    SET DEFAULT VALUES.
!              -------------------
NCAPEITER=NBITER
NETAPES=2
GCAPERET=0._JPRB
GCAPEPSD=30000._JPRB
!
!      ----------------------------------------------------------------
!*       2.    MODIFIES DEFAULT VALUES. READ NAMELIST.
!              ------------------------

CALL POSNAM(NULNAM,'NAMCAPE')
READ(NULNAM,NAMCAPE)

IF (NCAPEITER <= 0 ) CALL ABOR1('SUCAPE:  INVALID VALUE FOR NCAPEITER')
IF (NETAPES <= 0 ) CALL ABOR1('SUCAPE:  INVALID VALUE FOR NETAPES')
IF ((GCAPERET < _ZERO_ ) .OR. (GCAPERET > _ONE_ ))  &
 &  CALL ABOR1('SUCAPE:  INVALID VALUE FOR GCAPERET')
IF (GCAPEPSD <= _ZERO_ ) CALL ABOR1('SUCAPE:  INVALID VALUE FOR GCAPEPSD')


!      -----------------------------------------------------------
!*       3.    PRINT FINAL VALUES.
!              -------------------

WRITE(KULOUT,'('' NCAPEITER = '',I2,'' NETAPES = '',I2,'' GCAPERET = '',&
 &E13.6,'' GCAPEPSD = '',E13.6)') NCAPEITER, NETAPES, GCAPERET, GCAPEPSD
 
RETURN
END SUBROUTINE SUCAPE
