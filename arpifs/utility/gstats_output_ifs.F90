SUBROUTINE GSTATS_OUTPUT_IFS


!**** *GSTATS_OUTPUT_IFS* - print timing statistics

!     PURPOSE.
!     --------
!       To print out timings gathered by GSTATS


!**   INTERFACE.
!     ----------
!       *CALL* *GSTATS_OUTPUT_IFS*

!        EXPLICIT ARGUMENTS     None
!        --------------------


!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------


!     EXTERNALS.   
!     ----------   

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Mats Hamrud ECMWF

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-11-15
!        D.Salmond: 99-09-21 : Timer for SLCOMM2
!     ------------------------------------------------------------------
#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC    ,NCONF   ,NSTOP
USE YOMDYN   , ONLY : TSTEP

IMPLICIT NONE

REAL_B :: ZAVEAVE(0:100),ZMEAN,ZFDPD
INTEGER_M :: JP,IB

!     ------------------------------------------------------------------

CALL GSTATS_PRINT(NULOUT,ZAVEAVE,100)

ZMEAN = ZAVEAVE(1)/(1000._JPRB*NPROC)
IF( NCONF == 1 .AND. ZMEAN > _ZERO_ )THEN
  ZFDPD=FLOAT(NSTOP)*TSTEP/ZMEAN
  WRITE(NULOUT,'(A,F10.1)')'FORECAST DAYS PER DAY ',ZFDPD
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE GSTATS_OUTPUT_IFS
