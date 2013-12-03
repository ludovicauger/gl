SUBROUTINE ATLAS_ASCII2BIN
! Purpose :
! -------
!   *ATLAS_ASCII2BIN* : Convert an ASCII emissivity atlas file into a 
!                         binary one

! Interface :
! ---------
!
!   This subroutine should only be called from sat_retr_tools
!
!   Usage : $(SAT_RETR_TOOLS) atlas2bin atlas_name
!             'atlas_name' is the name of the atlas file without its extension.

! Input :
! -----
!   The program expects to find a file atlas_name.DAT as an ascii input file

! Output :
! ------
!   The program will produce an atlas_name.BIN file

! Externals :
! ---------
!   ATLAS_READ, ATLAS_WRITE

! Author :
! ------
!   31-Jul-2012 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

!INTF_OFF
USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMEMIS  , ONLY : ATLAS_GRIDDEF

! ----------------------------------------------------------------------------

!INTF_ON
IMPLICIT NONE
!INTF_END

INTEGER(KIND=JPIM),PARAMETER  :: LEN_NAME = 64
INTEGER(KIND=JPIM),PARAMETER  :: INUNIT   = 10
INTEGER(KIND=JPIM),PARAMETER  :: OUTUNIT  = 10

INTEGER(KIND=JPIM)            :: IARGC
INTEGER(KIND=JPIM)            :: IARGUMENTS
CHARACTER(LEN=LEN_NAME)       :: CLMAIN = ''
CHARACTER(LEN=LEN_NAME)       :: CLTOOL = ''
CHARACTER(LEN=LEN_NAME)       :: CLATLAS = ''

TYPE(ATLAS_GRIDDEF)           :: GRID_ATLAS

! ----------------------------------------------------------------------------

#include "atlas_read.intfb.h"
#include "atlas_write.intfb.h"
#include "atlas_print_info.intfb.h"

! ----------------------------------------------------------------------------

IARGUMENTS = IARGC()

IF (IARGUMENTS /= 2) THEN

  CALL GETARG(0,CLMAIN)
  CALL GETARG(1,CLTOOL)
  PRINT *, 'Usage: '//TRIM(CLMAIN)//' '//TRIM(CLTOOL)//' atlas_name'

ELSE

  CALL GETARG(2,CLATLAS)

  CALL ATLAS_READ(INUNIT,CLATLAS,0_jpim,GRID_ATLAS,.TRUE.)

  CALL ATLAS_PRINT_INFO(CLATLAS,0_jpim,GRID_ATLAS)

  CALL ATLAS_WRITE(OUTUNIT,CLATLAS,0_jpim,GRID_ATLAS)

ENDIF

! ----------------------------------------------------------------------------

END SUBROUTINE ATLAS_ASCII2BIN
