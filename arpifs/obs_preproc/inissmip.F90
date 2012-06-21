SUBROUTINE INISSMIP

!**** SUBROUTINE INISSMIP - INITIALISE SSMI PROCESSING

!        D. VASILJEVIC    ECMWF   06/09/1994

!**   PURPOSE
!     -------

!        SSMI PROCESSING INITIALISATION

!**   INTERFACE
!     ---------

!        CALL INISSMIP

!        INISSNIP IS CALLED BY SUOBS

!**   METHOD
!     ------

!        NECESSARY SSMI PARAMETERS/ARRAYS ARE DEFINED.

!**   EXTERNALS
!     ---------

!        SSMIMAS - CREATE THINNING MASK FOR SSM/I
!        ENDRUN  - ABORT

!**   MODIFICTIONS
!     ------------

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE PARSSMI
USE YOMSSMI
USE YOMLUN   , ONLY : NULOUT   ,NULNAM

IMPLICIT NONE

#include "namssmi.h"

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!*
!        1.       GET NAMELIST PARAMETERS
!                 -----------------------

LSSMITHI = .FALSE.

NMXSMLI  = JPMXSMLI
NMXSMEL  = JPMXSMEL

NSSMISKI = 4

WRITE(NULOUT,'('' READ NAMSSMI'')')
CALL FLUSH(NULOUT)
CALL POSNAM(NULNAM,'NAMSSMI')
READ(NULNAM,NAMSSMI)
!*
!-----------------------------------------------------------------------

!        2.       CROSS-CHECK VALUES
!                 ------------------

IF(NMXSMLI > JPMXSMLI)      THEN
  WRITE(NULOUT,'(''0ERROR IN INISSMIP'')')
  WRITE(NULOUT,'('' EXPECTED NMXSMLI: '',I10)') JPMXSMLI
  WRITE(NULOUT,'('' FOUND NMXSMLI   : '',I10)') NMXSMLI
  CALL ABOR1('SUBROUTINE INISSMIP')
ENDIF
IF(NMXSMEL > JPMXSMEL)      THEN
  WRITE(NULOUT,'(''0ERROR IN INISSMIP'')')
  WRITE(NULOUT,'('' EXPECTED NMXSMEL: '',I10)') JPMXSMEL
  WRITE(NULOUT,'('' FOUND NMXSMEL   : '',I10)') NMXSMEL
  CALL ABOR1('SUBROUTINE INISSMIP')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.       INITIALISE ARRAYS
!                 -----------------

IERR = 0
CALL SSMIMAS(NSSMISKI,NMXSMLI ,LSSMILMA,&
             &NMXSMEL ,LSSMIEMA,&
             &IERR                       )
IF(IERR /= 0)        THEN
  WRITE(NULOUT,'(''0ERROR IN INISSMIP'')')
  WRITE(NULOUT,'('' IERR ='',I10)') IERR
  CALL ABOR1('SUBROUTINE INISSMIP')
ENDIF
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

RETURN
END SUBROUTINE INISSMIP
