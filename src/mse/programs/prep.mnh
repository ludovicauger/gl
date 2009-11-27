!     ######spl
PROGRAM PREP
!------------------------
!!
!!    PURPOSE
!!    -------
!!   This program prepares the initial file for offline run
!!
!!    METHOD
!!    ------
!!   
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    P. LeMoigne                  Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     22/04/04
!!
!----------------------------------------------------------------------------
!
USE MODE_POS_SURF
!
USE MODD_IO_SURF_ASC
USE MODD_SURF_PAR
!
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
!------------------------------------------------------------------------------
!
IMPLICIT NONE
!
!*    0.     Declaration of local variables
!            ------------------------------
!
INTEGER            :: ILUOUT
INTEGER            :: ILUNAM
INTEGER            :: IYEAR, IMONTH, IDAY
REAL               :: ZTIME
LOGICAL            :: GFOUND

REAL, DIMENSION(0) :: ZZS
CHARACTER(LEN=28)  :: CPREPFILE ='PREP.txt'                      ! name of the output file
CHARACTER(LEN=28)  :: YNAMELIST ='OPTIONS.nam                 '  ! name of the entire namelist
CHARACTER(LEN=28)  :: YATMFILE  ='                            '  ! name of the Atmospheric file
CHARACTER(LEN=6)   :: YATMFILETYPE ='      '                     ! type of the Atmospheric file
!
NAMELIST/NAM_PREPFILE/CPREPFILE
!------------------------------------------------------------------------------
!
!
!*    1.      Set default names and parallelized I/O
!             --------------------------------------
!
CALL GOTO_SURFEX(1)
!     1.1     initializations
!             ---------------
!
CFILEIN  = 'SURFOUT.txt'     ! output of PGD program
IYEAR    = NUNDEF
IMONTH   = NUNDEF
IDAY     = NUNDEF
ZTIME    = XUNDEF
!
!     1.2     output listing
!             --------------
CALL GET_LUOUT('ASCII ',ILUOUT)
OPEN (UNIT=ILUOUT,FILE='OUTPUT.txt',FORM='FORMATTED',ACTION='WRITE')
!
!     1.3     output file name read in namelist
!             ---------------------------------
CALL OPEN_NAMELIST('ASCII ','SURF  ',ILUNAM,YNAMELIST)
!
CALL POSNAM(ILUNAM,'NAM_PREPFILE',GFOUND)
IF (GFOUND) READ (UNIT=ILUNAM,NML=NAM_PREPFILE)
!
CFILEOUT = CPREPFILE
!
CALL CLOSE_NAMELIST('ASCII ',ILUNAM)
!
!*    2.      Preparation of surface physiographic fields
!             -------------------------------------------
!
CALL INIT_PGD_SURF_ATM('ASCII ','PRE',YATMFILE,YATMFILETYPE, &
                       IYEAR, IMONTH, IDAY, ZTIME            )
!
CALL PREP_SURF_ATM('ASCII ',YATMFILE,YATMFILETYPE)
!
CALL WRITE_SURF_ATM_n('ASCII ','ALL')
CALL WRITE_DIAG_SURF_ATM_n('ASCII ','ALL')
!
!
!*    3.     Close parallelized I/O
!            ----------------------
!
WRITE(ILUOUT,*) ' '
WRITE(ILUOUT,*) '    -----------------------'
WRITE(ILUOUT,*) '    | PREP ENDS CORRECTLY |'
WRITE(ILUOUT,*) '    -----------------------'
!
CLOSE(ILUOUT)
!
!-------------------------------------------------------------------------------
!
END PROGRAM PREP
