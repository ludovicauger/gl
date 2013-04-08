PROGRAM SAT_RETR_TOOLS
! Purpose :
! -------
!   *SAT_RETR_TOOLS* : Driver to various programs related to satellite
!   retrievals

! Interface :
! ---------
!  Usage : $(SAT_RETR_TOOLS) 'name' [arg-1] [arg-1] ... [arg-N]
!          where arg-x are the arguments of the program 'name'
!          When invoked without argument, it returns the
!          usage and the available programs.

! Method :
! ------

! Author :
! ------
!   31-Jul-2012 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IARGUMENTS=0 ! Number of arguments in command line
INTEGER(KIND=JPIM) :: IARGC
CHARACTER(LEN=16)  :: CLNAME=' '  ! argument program name
CHARACTER(LEN=256) :: CLMAIN=' '  ! this program name

#include "atlas_ascii2bin.intfb.h"

IARGUMENTS = IARGC()

IF (IARGUMENTS == 0) THEN

  CALL GETARG(0,CLMAIN)
  CALL USAGE

ELSE

  CALL GETARG(1,CLNAME)

  SELECT CASE (TRIM(CLNAME))
    CASE ('--help','HELP')
      CALL USAGE
    CASE ('atlas2bin','ATLAS2BIN')
      CALL ATLAS_ASCII2BIN
    CASE DEFAULT
      PRINT *, 'Unknown program '//TRIM(CLNAME)
      CALL USAGE
  END SELECT

ENDIF

STOP

CONTAINS

SUBROUTINE USAGE
PRINT *, 'Usage: '//TRIM(CLMAIN)//' name [arg-1] [arg-1] ... [arg-N]'
PRINT *, 'where <name> is the name of a tool'
PRINT *, 'and [arg-1] [arg-1] ... [arg-N] are the arguments of <name>'
PRINT *, ' '
PRINT *, 'Existing programs today :'
PRINT *, '  atlas2bin       Convert ASCII emissivity atlas into binary format'
PRINT *, ' '
PRINT *, '  --help to print this help again'

END SUBROUTINE USAGE

END PROGRAM SAT_RETR_TOOLS
