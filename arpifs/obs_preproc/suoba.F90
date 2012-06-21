SUBROUTINE SUOBA

!**** SUBROUTINE SUOBA - READ OBS. (CMA) ARRAY FILE(S) AND CREATE OBS.
!                        CMA ARRAY

!          D. VASILJEVIC     ECMWF          24/1/1990

!*    METHOD
!     ------
!        THE OBS. (CMA) ARRAY FILE IS READ AND GLOBAL OBS. (CMA) ARRAY
!     IS CREATED.

!*    EXTERNALS
!     ---------
!        SUOBA IS CALLED BY SUBROUTINE SUOBS

!**   EXTERNALS
!     ---------
!        READOBA  - READ AND PROCESS OBS. (CMA) ARRAY RECORDS
!        WRITEOBA - WRITE-OUT CMA

!**   MODIFICATIONS
!     -------------
!        D. VASILJEVIC 23/05/91 : INTRODUCTION OF PROPER TIME SLOTS
!        H. JARVINEN   95/09/20 : NEW CMA- FILE FORMAT
!        M. HAMRUD     95/09/20 : NEW CMA- FILE FORMAT
!        Patrick Moll  96/08/28 - new cleaning of obs
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP   ,LSCREEN  ,LCANARI
USE YOMECTAB , ONLY : NTSLPT
USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
USE YOMCUN   , ONLY : CMAFILES ,NCMA_IO
USE YOMSCC   , ONLY : LSRERUN
USE YOMCMA   , ONLY : LECFIO


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IADDRC, IADDRP


!     ------------------------------------------------------------------
!        1.       CREATE OBS. (CMA) ARRAY
!                 -----------------------

WRITE(NULOUT,'('' *** OBSERVATION SET-UP'')')
WRITE(NULOUT,'(''     ------------------'')')

!*          1.1   READ OBS. (CMA) ARRAY FILE

IF(NCMA_IO == 1) THEN
  IADDRC=1
  WRITE(NULOUT,'('' ** READ INPUT OBS. (CMA) '')')
  WRITE(NULOUT,'(''    FILE NAME    : '',A)')  CMAFILES(1)
  IF(.NOT.LMESSP) THEN
    NTSLPT(1) = 0
  ENDIF
  CALL READOBA(NCMAFL(1),CMAFILES(1),IADDRC)
ENDIF

!*          1.3   RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RE-RUN

IF(LSCREEN .AND. LSRERUN) THEN
  CALL REINI
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SUOBA
