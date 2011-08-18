!------------------------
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
!!    B. Decharme      2008 : FA type and TRIP prep coupling
!!    P.Marguinaud     2010 : More parameters to goto_surfex
!!    A.Alias          2011 : LNOCOMPRESS added
!!
!----------------------------------------------------------------------------
!
USE MODE_POS_SURF
!
USE MODD_IO_SURF_ASC
USE MODD_IO_SURF_FA
USE MODD_IO_SURF_LFI
USE MODD_SURF_PAR
!
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_READ_ALL_NAMELISTS
!
USE MODI_GET_LONLAT_n
USE MODI_FLAG_UPDATE
!
USE MODN_IO_OFFLINE
!------------------------------------------------------------------------------
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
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
CHARACTER(LEN=28)  :: YATMFILE  ='                            '  ! name of the Atmospheric file
CHARACTER(LEN=6)   :: YATMFILETYPE ='      '                     ! type of the Atmospheric file
CHARACTER(LEN=28)  :: YLUOUT    ='LISTING_PREP                '  ! name of listing
!
INTEGER :: IRET, INB
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!------------------------------------------------------------------------------
!
!
!*    1.      Set default names and parallelized I/O
!             --------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP',0,ZHOOK_HANDLE)
CALL ALLOC_SURFEX(1)
!
CALL GOTO_SURFEX(1,.TRUE.)
CALL GOTO_TRIP(1,.TRUE.)
!
!     1.1     initializations
!             ---------------
!
CFILEIN     = ADJUSTL(ADJUSTR(CPGDFILE)//'.txt')      ! output of PGD program
CFILEIN_TXT = CFILEIN
CFILEIN_FA  = ADJUSTL(ADJUSTR(CPGDFILE)//'.fa')
CFILEIN_LFI = CPGDFILE
IYEAR    = NUNDEF
IMONTH   = NUNDEF
IDAY     = NUNDEF
ZTIME    = XUNDEF
!
!     1.2     output listing
!             --------------
CLUOUT_LFI =  ADJUSTL(ADJUSTR(YLUOUT)//'.txt')
CALL GET_LUOUT('ASCII ',ILUOUT)
OPEN (UNIT=ILUOUT,FILE=ADJUSTL(ADJUSTR(YLUOUT)//'.txt'),FORM='FORMATTED',ACTION='WRITE')
!
!     1.3     output file name read in namelist
!             ---------------------------------
CALL OPEN_NAMELIST('ASCII ',ILUNAM,CNAMELIST)
!
CALL POSNAM(ILUNAM,'NAM_IO_OFFLINE',GFOUND)
IF (GFOUND) READ (UNIT=ILUNAM,NML=NAM_IO_OFFLINE)
!
CFILEOUT    = ADJUSTL(ADJUSTR(CPREPFILE)//'.txt')
CFILEOUT_TXT= CFILEOUT
CFILEOUT_FA = ADJUSTL(ADJUSTR(CPREPFILE)//'.fa')
CFILEOUT_LFI= CPREPFILE
!
CALL CLOSE_NAMELIST('ASCII ',ILUNAM)
!
CALL READ_ALL_NAMELISTS(CSURF_FILETYPE,'PRE')
!

!*    2.      Preparation of surface physiographic fields
!             -------------------------------------------
!
CALL IO_BUFF_CLEAN_n
CALL INIT_PGD_SURF_ATM(CSURF_FILETYPE,'PRE',YATMFILE,YATMFILETYPE, &
                        IYEAR, IMONTH, IDAY, ZTIME            ) 
!
CALL IO_BUFF_CLEAN_n
CALL PREP_SURF_ATM(CSURF_FILETYPE,YATMFILE,YATMFILETYPE)
!
CALL PREP_SURF_TRIP(CSURF_FILETYPE)
!
CALL FLAG_UPDATE(.FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.)
!
IF (LWRITE_COORD) CALL GET_LONLAT_n(CSURF_FILETYPE)
!
!* opens the file
IF (CSURF_FILETYPE=='FA    ') THEN
  LNOCOMPRESS=.TRUE.
  OPEN(UNIT=NUNIT_TXT,FILE=CFILEOUT_TXT,FORM='FORMATTED')
  CALL FAITOU(IRET,NUNIT_FA,.TRUE.,CFILEOUT_FA,'UNKNOWN',.TRUE.,.FALSE.,IVERBFA,0,INB,CDNOMC)
END IF
!
!* writes into the file
CALL IO_BUFF_CLEAN_n
CALL WRITE_SURF_ATM_n(CSURF_FILETYPE,'ALL')
CALL WRITE_DIAG_SURF_ATM_n(CSURF_FILETYPE,'ALL')
!
!* closes the file
IF (CSURF_FILETYPE=='FA    ') THEN
  CLOSE(NUNIT_TXT)
  CALL FAIRME(IRET,NUNIT_FA,'UNKNOWN')
END IF
!
!* add informations in the file
IF (CSURF_FILETYPE=='LFI   ' .AND. LMNH_COMPATIBLE) CALL WRITE_HEADER_MNH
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
WRITE(*,*) ' '
WRITE(*,*) '    -----------------------'
WRITE(*,*) '    | PREP ENDS CORRECTLY |'
WRITE(*,*) '    -----------------------'
!
CLOSE(ILUOUT)
!
CALL DEALLOC_SURFEX
IF (LHOOK) CALL DR_HOOK('PREP',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END PROGRAM PREP
