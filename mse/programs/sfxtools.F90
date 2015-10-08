PROGRAM SFXTOOLS(YDGEOMETRY)

!**** *SFXTOOLS*  - SURFEX conversion tools and other utilities

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 11-09-2012
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IARGUMENTS=0 ! Number of arguments in command line
INTEGER(KIND=JPIM) :: IARGC
CHARACTER(LEN=16)  :: CLNAME=' '  ! argument program name
CHARACTER(LEN=256) :: CLMAIN=' '  ! this program name

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('SFXTOOLS',0,ZHOOK_HANDLE)

IARGUMENTS = IARGC()

IF (IARGUMENTS == 0) THEN

  CALL GETARG(0,CLMAIN)
  CALL USAGE

ELSE

  CALL GETARG(1,CLNAME)

  SELECT CASE (TRIM(CLNAME))
    CASE ('--help','HELP')
      CALL USAGE
    CASE ('sfxfilter','SFXFILTER')
      CALL SFXFILTER(YDGEOMETRY)
    CASE ('sfxfa2lfi','SFXFA2LFI')
      CALL SFXFA2LFI(YDGEOMETRY)
    CASE ('sfxlfi2fa','SFXLFI2FA')
      CALL SFXLFI2FA(YDGEOMETRY)
    CASE ('sfxconv','SFXCONV')
      CALL SFXCONV(YDGEOMETRY)
    CASE ('sfxlist','SFXLIST')
      CALL SFXLIST(YDGEOMETRY)
    CASE DEFAULT
      PRINT *, 'Unknown program '//TRIM(CLNAME)
      CALL USAGE
  END SELECT

ENDIF

STOP

IF (LHOOK) CALL DR_HOOK ('SFXTOOLS',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE USAGE
PRINT *, 'Usage: '//TRIM(CLMAIN)//' name [arg-1] [arg-1] ... [arg-N]'
PRINT *, 'where <name> is the name of a tool'
PRINT *, 'and [arg-1] [arg-1] ... [arg-N] are the arguments of <name>'
PRINT *, ' '
PRINT *, 'Existing programs today :'
PRINT *, '  sfxfilter       Change the content of a SURFEX FA file'
PRINT *, '  sfxfa2lfi       Convert a SURFEX file from FA to LFI'
PRINT *, '  sfxlfi2fa       Convert a SURFEX file from LFI to FA'
PRINT *, '  sfxconv         Convert a SURFEX file from LFI to FA; SURFEX reads and writes data'
PRINT *, ' '
PRINT *, '  --help to print this help again'

END SUBROUTINE USAGE

END PROGRAM SFXTOOLS
