!     ######spl
      PROGRAM PGD_AROME
!     ###########
!!
!!    PURPOSE
!!    -------
!!   This program prepares the physiographic data fields for Arome.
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
!!
!!                                ################################
!!    MODIFICATION 13/10/03       EXTERNALIZED VERSION (V. Masson)
!!                                ################################
!!                                ################################
!!    MODIFICATION 20/05/07       make it work for Arome I/O (S. Malardel)
!!                                ################################
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_IO_SURF_ARO,  ONLY : COUT, NLUOUT, &
                              CFILE, COUTFILE, &
                              CMODE, NKPROMA,                  &
                              NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ, &
                              NMASDEV, NEXTI, NEXTJ, NGPTOT, NGPTOTMX, MYPROC, &
                              NPROC, NGPTOTLS, NPRCIDS, NTAG, NOFFSET, &
                              NINDX1, NINDX2, NGPTOT_CAP, LCOUNTR, LREAD,&
                              NCOUNTR_TOT, NCOUNTR, NBLOCK,&
                              LCOUNTW, LWRITE, XGPGW, NCOUNTW_TOT, &
                              NCOUNT_TAG, NCOUNTW

USE MODE_POS_SURF
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_FMWRIT
!
IMPLICIT NONE
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER            :: NLUNAM
INTEGER            :: IRESP,ININAR
INTEGER            :: IGRID,ILENCH,ILEN 
INTEGER            :: NIMAX, NJMAX

REAL :: XLATCEN,XLONCEN,XDX,XDY
CHARACTER(LEN=28) :: CPGDFILE 

CHARACTER (LEN=16) :: YRECFM  ! Name of the desired field in LFIFM file
CHARACTER(LEN=100) :: YCOMMENT    
CHARACTER(LEN=28), SAVE :: CNAM="                            " 

LOGICAL :: GFOUND

NAMELIST/NAM_PGDFILE/CPGDFILE
NAMELIST/NAM_CONF_PROJ_GRID/NIMAX,NJMAX,XLATCEN,XLONCEN,XDX,XDY
!------------------------------------------------------------------------------
!
!
CALL GOTO_SURFEX(1)
! 
!
!*    1.      Open log file
!             --------------------------------------
!
COUT='OUTPUT_LISTING'
CALL FMATTR(COUT,COUT,NLUOUT,IRESP)
OPEN(UNIT=NLUOUT,FILE=COUT,FORM='FORMATTED',ACTION='WRITE')
!
!*    2.      Initialize AROME I/O (for 1 proc, 1 bloc configuration ONLY)
!             --------------------------------------
!

! 2.1 Read PGD file name and dimensions NIX NJX in namelist
!
CMODE='PGD   '

! READ the NAM_PGD to get the horizontal dimension (needed for I/O set up)
CALL OPEN_NAMELIST('AROME ','       ',NLUNAM)
!
CALL POSNAM(NLUNAM,'NAM_PGDFILE',GFOUND,NLUOUT)
IF (GFOUND) READ(UNIT=NLUNAM,NML=NAM_PGDFILE )
CALL POSNAM(NLUNAM,'NAM_CONF_PROJ_GRID',GFOUND,NLUOUT)
IF (GFOUND) READ(UNIT=NLUNAM,NML=NAM_CONF_PROJ_GRID)
!
CALL CLOSE_NAMELIST('AROME ',NLUNAM)
!
!
WRITE (NLUOUT,*) 'CPGDFILE=',CPGDFILE
WRITE (NLUOUT,*) 'NIMAX=',NIMAX
WRITE (NLUOUT,*) 'NJMAX=',NJMAX


! 2.2 Initialise MODD_IO_SURF_ARO

NI=NIMAX
NJ=NJMAX
NIU=NIMAX+2
NJU=NJMAX+2
NIB=2
NJB=2
NIE=NIMAX+1
NJE=NJMAX+1


NEXTI=0
NEXTJ=0

MYPROC=1
NPROC=1
allocate(NGPTOTLS(NPROC))
NGPTOTLS(1)=NIMAX*NJMAX
NGPTOT = NGPTOTLS(MYPROC)
NKPROMA = NGPTOT
NGPTOT_CAP=NGPTOT
NGPTOTMX = MAXVAL(NGPTOTLS)
NOFFSET=0

!NTAG ?
!NPRCIDS?
!
!*      3.  Open PGD file (lfi format)
!
COUTFILE =CPGDFILE
CALL FMOPEN(COUTFILE,'NEW',COUT,0,1,5,ININAR,IRESP)
                                                                                
YRECFM='STORAGE_TYPE'
YCOMMENT=' '
IGRID=0
ILENCH=LEN(YCOMMENT)
CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,'PG',IGRID,ILENCH,YCOMMENT,IRESP)
                                                                                
YRECFM='MASDEV'
YCOMMENT=' '
IGRID=0
ILENCH=LEN(YCOMMENT)
CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,47,IGRID,ILENCH,YCOMMENT,IRESP)
!

!
!*    4.      Preparation of surface physiographic fields
!             -------------------------------------------
!
CALL PGD_SURF_ATM('AROME ','                            ','      ',.FALSE.,.FALSE.)
!
!
!*    5.      writting of surface physiographic fields
!             ----------------------------------------
!
CMODE='PRE   '
!
NINDX1=1
NINDX2=NGPTOT
!
LREAD=.TRUE.
LCOUNTR=.TRUE.
NCOUNTR_TOT=0
NCOUNTR=0
!
LWRITE=.FALSE.
LCOUNTW=.TRUE.
NCOUNTW_TOT=0
NCOUNT_TAG=0
NCOUNTW=0
!
CALL WRITE_SURF_ATM_n('AROME ','PGD')
!!!!
!!!!
ALLOCATE(XGPGW(NGPTOT,NCOUNTW_TOT))
LWRITE=.TRUE.
LCOUNTW=.FALSE.
CALL WRITE_SURF_ATM_n('AROME ','PGD')
!
CALL CLOSE_PREP_SURFEX_ARO
DEALLOCATE(XGPGW)

!
!
!*    6.     Close I/O
!            ----------------------
!
WRITE(NLUOUT,*) ' '
WRITE(NLUOUT,*) '    ----------------------'
WRITE(NLUOUT,*) '    | PGD ENDS CORRECTLY |'
WRITE(NLUOUT,*) '    ----------------------'
!
CLOSE(NLUOUT)
!
!-------------------------------------------------------------------------------
!
END PROGRAM PGD_AROME
