!     ######spl
      PROGRAM PREPSURF_AROME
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
!!    MODIFICATION 01/10/14       Support for a 2-part PREP (P.Marguinaud)
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

USE MODD_IO_SURF_ARO,  ONLY : COUT, NLUOUT, &
                              CFILE, COUTFILE, &
                              CMODE, NKPROMA,                  &
                              NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ, &
                              NMASDEV, NEXTI, NEXTJ, NGPTOT, NGPTOTMX, MYPROC, &
                              NPROC, NGPTOTLS, NPRCIDS, NTAG, NOFFSET, &
                              NINDX1, NINDX2, NGPTOT_CAP, LREAD,&
                              NBLOCK,&
                              LCOUNTW, LWRITE, XGPGW, NCOUNTW_TOT, &
                              NCOUNT_TAG, NCOUNTW
!
USE MODD_SURF_PAR, ONLY : NUNDEF, XUNDEF
!

USE MODI_FMREAD
USE MODI_FMWRIT
USE MODD_PREP_CTL, ONLY : PREP_CTL

!
IMPLICIT NONE
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER            :: ILUOUT,IRESP,ININAR
INTEGER            :: IGRID,ILENCH,ILEN 
INTEGER            :: NIMAX, NJMAX
CHARACTER (LEN=16) :: YRECFM  ! Name of the desired field in LFIFM file
CHARACTER(LEN=100) :: YCOMMENT    
CHARACTER(LEN=28)  :: YATMFILE        ! name of the Atmospheric file
CHARACTER(LEN=6)   :: YATMFILETYPE    ! type of the Atmospheric file
!
INTEGER            :: IYEAR, IMONTH, IDAY
REAL(KIND=JPRB)    :: ZTIME
TYPE (PREP_CTL)    :: YLCTL
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
!------------------------------------------------------------------------------
! 
!
!*    1.      Open log file
!             --------------------------------------
!
COUT='OUTPUT_LISTING'
CALL FMATTR(COUT,COUT,NLUOUT,IRESP)
OPEN(UNIT=NLUOUT,FILE=COUT,FORM='FORMATTED',ACTION='WRITE')
!
!
!    Ouverture fichier PGD
!

CFILE='AROME_PGD                   '
!
CALL FMOPEN(CFILE,'OLD',COUT,0,2,1,ININAR,IRESP)
!
!
!
!    Lecture dimensions dans fichier PGD
!
YRECFM='IMAX'
CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NIMAX,IGRID,ILENCH,YCOMMENT,IRESP)
YRECFM='JMAX'
CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NJMAX,IGRID,ILENCH,YCOMMENT,IRESP)
WRITE (NLUOUT,*) 'NIMAX=',NIMAX
WRITE (NLUOUT,*) 'NJMAX=',NJMAX
print*,'NIMAX=',NIMAX
print*,'NJMAX=',NJMAX

!
CALL GOTO_SURFEX(1)

print*,'SORTIE GOTO_SURFEX'

!
!*    1.      Initialize AROME I/O (for 1 proc, 1 bloc configuration ONLY)
!             --------------------------------------
!
CMODE='PRE   '
NMASDEV=47

! READ the NAM_PGD to get the horizontal dimension (needed for I/O set up)
!NIMAX=1
!NJMAX=4
!
!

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

print*,'NGPTOT=',NGPTOT
print*,'NGPTOTLS=',NGPTOTLS

!NTAG ?
!NPRCIDS?
!
!    Open PREPSURF file (lfi format)
!
COUTFILE ='AROME_PREPSURF'

CALL FMOPEN(COUTFILE,'NEW',COUT,0,1,5,ININAR,IRESP)

YRECFM='STORAGE_TYPE'
YCOMMENT=' '
IGRID=0
ILENCH=LEN(YCOMMENT)
CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,'SU',IGRID,ILENCH,YCOMMENT,IRESP)
print*,YRECFM
                                                                                
YRECFM='MASDEV'
YCOMMENT=' '
IGRID=0
ILENCH=LEN(YCOMMENT)
CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,47,IGRID,ILENCH,YCOMMENT,IRESP)
print*,YRECFM

                                                                                
YRECFM='GRID_TYPE'
YCOMMENT=' '
IGRID=0
ILENCH=LEN(YCOMMENT)
CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,'CARTESIAN',IGRID,ILENCH,YCOMMENT,IRESP)
print*,YRECFM
!
!*    2.      Preparation of surface physiographic fields
!             -------------------------------------------
!
YATMFILE='                            '
!YATMFILETYPE='BUFFER'
YATMFILETYPE='      '
!
IYEAR  = NUNDEF
IMONTH = NUNDEF
IDAY   = NUNDEF
ZTIME  = XUNDEF
!
NBLOCK=1
!

!
!
!*    3.      writting of surface physiographic fields
!             ----------------------------------------
!
CMODE='PRE   '
!
NINDX1=1
NINDX2=NGPTOT
!
LREAD=.TRUE.
!LCOUNTR=.TRUE.
!NCOUNTR_TOT=0
!NCOUNTR=0
!
print*,'INIT_PGD_SURF_ATM'
CALL INIT_PGD_SURF_ATM('AROME ','PRE',YATMFILE,YATMFILETYPE, &
                       IYEAR, IMONTH, &
                       IDAY, ZTIME          )
print*,'apres PGD'

CALL PREP_SURF_ATM('AROME ',YATMFILE,YATMFILETYPE,YLCTL)
print*,YATMFILE,YATMFILETYPE, IYEAR, IMONTH, IDAY, ZTIME

print*,'apres PREPSURF'

LWRITE=.FALSE.
LCOUNTW=.TRUE.
NCOUNTW_TOT=0
NCOUNT_TAG=0
NCOUNTW=0
!
CALL WRITE_SURF_ATM_n('AROME ','ALL')

!!!!
!!!!
ALLOCATE(XGPGW(NGPTOT,NCOUNTW_TOT))
LWRITE=.TRUE.
LCOUNTW=.FALSE.
CALL WRITE_SURF_ATM_n('AROME ','ALL')
!
CALL CLOSE_PREP_SURFEX_ARO
DEALLOCATE(XGPGW)

!
!
!*    3.     Close I/O
!            ----------------------
!
WRITE(NLUOUT,*) ' '
WRITE(NLUOUT,*) '    ----------------------'
WRITE(NLUOUT,*) '    | PREPSURF ENDS CORRECTLY |'
WRITE(NLUOUT,*) '    ----------------------'
!
CLOSE(NLUOUT)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREPSURF_AROME',1,ZHOOK_HANDLE)
END PROGRAM PREPSURF_AROME
