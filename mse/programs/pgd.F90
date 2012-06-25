!     ###########
      PROGRAM PGD
!     ###########
!!
!!    PURPOSE
!!    -------
!!   This program prepares the physiographic data fields.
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
!!    F. Mereyde                  Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     21/07/95
!!    Modification 26/07/95       Treatment of orography and subgrid-scale
!!                                orography roughness length (V. Masson)
!!    Modification 22/05/96       Variable CSTORAGE_TYPE (V. Masson)
!!    Modification 25/05/96       Modification of splines, correction on z0rel
!!                                and set limits for some surface varaibles
!!    Modification 12/06/96       Treatment of a rare case for ZPGDZ0EFF (Masson)
!!    Modification 22/11/96       removes the filtering. It will have to be 
!!                                performed in ADVANCED_PREP_PGD (Masson)
!!    Modification 15/03/99       **** MAJOR MODIFICATION **** (Masson)
!!                                PGD fields are now defined from the cover
!!                                type fractions in the grid meshes
!!                                User can still include its own data, and
!!                                even additional (dummy) fields
!!    Modificatio 06/00           patch approach, for vegetation related variable (Solmon/Masson)
!                                  averaging is performed on subclass(=patch) of nature
!!                08/03/01        add chemical emission treatment (D.Gazen)
!!    Modification 15/10/01       allow namelists in different orders (I.Mallet)
!!    Modification 10/08/10       More parameters to goto_surfex
!!    Modification 10/05/11       LNOCOMPRESS added
!!
!!
!!                   ################################
!!    13/10/03       EXTERNALIZED VERSION (V. Masson)
!!                   ################################
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_IO_SURF_ASC
USE MODD_IO_SURF_FA
USE MODD_IO_SURF_LFI
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_OPEN_FILE
USE MODI_READ_ALL_NAMELISTS
!      
USE MODI_GET_LONLAT_n
USE MODI_FLAG_UPDATE
!      
USE MODE_POS_SURF
!
USE MODN_IO_OFFLINE
USE MODN_WRITE_SURF_ATM
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER            :: ILUOUT
INTEGER            :: ILUNAM
LOGICAL            :: GFOUND
!
CHARACTER(LEN=28)  :: YLUOUT    ='LISTING_PGD'   ! name of the listing
!
INTEGER            :: IRET      
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PGD',0,ZHOOK_HANDLE)
CALL ALLOC_SURFEX(1)
CALL GOTO_SURFEX(1,.TRUE.)
!
!*    1.      Set default names and parallelized I/O
!             --------------------------------------
!
CALL GET_LUOUT('ASCII ',ILUOUT)
CLUOUT_LFI =  ADJUSTL(ADJUSTR(YLUOUT)//'.txt')
OPEN(UNIT=ILUOUT,FILE=ADJUSTL(ADJUSTR(YLUOUT)//'.txt'),FORM='FORMATTED',ACTION='WRITE')
!
!     1.3     output file name read in namelist
!             ---------------------------------
CALL OPEN_NAMELIST(CSURF_FILETYPE,ILUNAM,CNAMELIST)
CALL POSNAM(ILUNAM,'NAM_IO_OFFLINE',GFOUND)
IF (GFOUND) READ (UNIT=ILUNAM,NML=NAM_IO_OFFLINE)
CALL POSNAM(ILUNAM,'NAM_WRITE_SURF_ATM',GFOUND)
IF (GFOUND) READ (UNIT=ILUNAM,NML=NAM_WRITE_SURF_ATM)
CALL CLOSE_NAMELIST(CSURF_FILETYPE,ILUNAM)

CALL READ_ALL_NAMELISTS(CSURF_FILETYPE,'PGD')

!
CFILEOUT     = ADJUSTL(ADJUSTR(CPGDFILE)//'.txt')      ! output of PGD program
CFILEOUT_TXT = CFILEOUT
CFILEOUT_FA  = ADJUSTL(ADJUSTR(CPGDFILE)//'.fa')
CFILEOUT_LFI = CPGDFILE
!
!*    2.      Preparation of surface physiographic fields
!             -------------------------------------------
!
CALL PGD_SURF_ATM(CSURF_FILETYPE,'                            ','      ',.FALSE.,.FALSE.)
!
IF (LWRITE_COORD) CALL GET_LONLAT_n(CSURF_FILETYPE)
!
!*    3.      writing of surface physiographic fields
!             ---------------------------------------
!
!* building of the header for the opening of the file in case of Arpege file
IF (CSURF_FILETYPE=='FA    ') THEN
  LNOCOMPRESS=.TRUE.
  CALL WRITE_HEADER_FA(CSURF_FILETYPE,'PGD') 
END IF
!
!* writing of the fields
CALL IO_BUFF_CLEAN_n
CALL FLAG_UPDATE(.FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.)
CALL WRITE_SURF_ATM_n(CSURF_FILETYPE,'PGD')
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
!*    3.     Close parallelized I/O
!            ----------------------
!
WRITE(ILUOUT,*) ' '
WRITE(ILUOUT,*) '    ----------------------'
WRITE(ILUOUT,*) '    | PGD ENDS CORRECTLY |'
WRITE(ILUOUT,*) '    ----------------------'
!
WRITE(*,*) ' '
WRITE(*,*) '    ----------------------'
WRITE(*,*) '    | PGD ENDS CORRECTLY |'
WRITE(*,*) '    ----------------------'
      !
CLOSE(ILUOUT)
CALL DEALLOC_SURFEX
IF (LHOOK) CALL DR_HOOK('PGD',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END PROGRAM PGD
