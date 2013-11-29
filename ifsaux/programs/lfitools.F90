PROGRAM LFITOOLS

! PURPOSE.
! --------
!  Driver to various programs using FA or LFI software

! INTERFACE.
! ----------
!  Usage : $(LFITOOLS) 'name' [arg-1] [arg-1] ... [arg-N]
!          where arg-x are the arguments of the program 'name'
!          When invoked without argument, it returns the
!          usage and the available programs.
! METHOD.
! -------
!  I don't know yet 

! AUTHOR.
! -------
!  RYAD EL KHATIB *METEO-FRANCE*
!  ORIGINAL : 29-Mar-2012

!  MODIFICATIONS.
!  P.Marguinaud : 11-09-2012 : More programs
!  ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IARGUMENTS=0 ! Number of arguments in command line
INTEGER(KIND=JPIM) :: IARGC
CHARACTER(LEN=16)  :: CLNAME=' '  ! argument program name
CHARACTER(LEN=256) :: CLMAIN=' '  ! this program name


IARGUMENTS = IARGC()

IF (IARGUMENTS == 0) THEN

  CALL GETARG(0,CLMAIN)
  CALL USAGE

ELSE

  CALL GETARG(1,CLNAME)

  SELECT CASE (TRIM(CLNAME))
    CASE ('--help','HELP')
      CALL USAGE
    CASE ('faidx', 'FAIDX')
      CALL FAIDX
    CASE ('testfa','TESTFA')
      CALL TESTFA
    CASE ('tstlfi','TSTLFI','test','TEST')
      CALL TSTLFI
    CASE ('faempty','FAEMPTY')
      CALL FAEMPTY
    CASE ('facat','FACAT')
      CALL FACAT
    CASE ('datefa','DATEFA')
      CALL DATEFA
    CASE ('lficat','cat','LFICAT','CAT')
      CALL LFICAT
    CASE ('lfisplit','split','LFISPLIT','SPLIT')
      CALL LFISPLIT
    CASE ('lfidiff','LFIDIFF','diff','DIFF')
      CALL LFIDIFF
    CASE ('lfilist','LFILIST','list','LIST')
      CALL LFILIST
    CASE ('lfixxxx','LFIXXXX')
      CALL LFIXXXX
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
PRINT *, '  faidx           Create an index for FA files'
PRINT *, '  testfa          Interactive tool to test FA software'
PRINT *, '  tstlfi          Interactive tool to test LFI software'
PRINT *, '  faempty         Create empty FA file'
PRINT *, '  facat           Concatenate several FA files'
PRINT *, '  datefa          Display the date of a FA file' 
PRINT *, '  lficat          Display the catalog of a LFI file'
PRINT *, '  lfisplit        Split a LFI file into several ones'
PRINT *, '  lfilist         List all fields in a LFI file'
PRINT *, '  lfidiff         Make the difference between two LFI files'
PRINT *, '  lfixxxx         Display the values af a record'
PRINT *, ' '
PRINT *, '  --help to print this help again'

END SUBROUTINE USAGE

END PROGRAM LFITOOLS
