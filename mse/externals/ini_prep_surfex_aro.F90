!     #######################################################
      SUBROUTINE INI_PREP_SURFEX_ARO (PLAT0, PLON0, PRPK, PLAT1, PLON1, KNX,&
&  KNY, PDELX, PDELY, PRLOCEN, PRMUCEN, PRSTRET, LDFMREAD, LDFMWRIT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *INI_PREP_SURFEX_ARO* - routine to initialize things
!!       for the preparation of externalised surface used in AROME
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005
!!      Y. Seity    08/2006 Corrections for NEC prepsurfex (pbs LEN/=6)
!!      Y. Seity    03/2007 Tests for geometry coherence
!!      A. Alias    06/2007 New geometry added :GAUSS (LGAUSS,NGPTOTG)
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO,  ONLY : COUT, NLUOUT,                                    &
                            & CFILE, CFILE_SAVE, COUTFILE,                     &
                            & CMODE, NKPROMA,                                  &
                            & LGAUSS, NGPTOTG,                                 &
                            & NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,            &
                            & NMASDEV, NEXTI, NEXTJ, NGPTOT, NGPTOTMX, MYPROC, &
                            & NPROC, NGPTOTLS, NPRCIDS, NTAG, NOFFSET,         &
                            & NINDX1, NINDX2, NGPTOT_CAP, LREAD,               &
                            & NBLOCK, LWRITE, LCOUNTW,                         &
                            & NCOUNTW_TOT, NCOUNTW, NCOUNT_TAG,                &
                            & LFMREAD, LFMWRIT, YSURFEX_CACHE_OUT,             &
                            & SURFEX_FIELD_BUF_ADD, YSURFEX_CACHE_IN,          &
                            & SURFEX_FIELD_BUF_GET
!
USE MODD_SURF_PAR, ONLY : NUNDEF, XUNDEF
!
USE MODE_POS_SURF
!
USE MODI_FMREAD
USE MODI_FMWRIT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_READ_ALL_NAMELISTS
USE MODI_READ_BUFFER
USE MODI_ABOR1_SFX
USE MODI_ALLOC_SURFEX
USE MODI_GOTO_SURFEX
USE MODI_INIT_PGD_SURF_ATM
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
REAL, INTENT(IN) :: PLAT0
REAL, INTENT(IN) :: PLON0
REAL, INTENT(IN) :: PRPK
REAL, INTENT(IN) :: PLAT1
REAL, INTENT(IN) :: PLON1
INTEGER, INTENT(IN) :: KNX
INTEGER, INTENT(IN) :: KNY
REAL, INTENT(IN) :: PDELX
REAL, INTENT(IN) :: PDELY
REAL, INTENT(IN) ::  PRLOCEN, PRMUCEN, PRSTRET
LOGICAL, INTENT (IN) :: LDFMREAD
LOGICAL, INTENT (IN) :: LDFMWRIT
!
!*       0.2   Declarations of local variables
!              -------------------------------
CHARACTER(LEN=28)  :: YATMFILE        ! name of the Atmospheric file
CHARACTER(LEN=6)   :: YATMFILETYPE    ! type of the Atmospheric file
INTEGER            :: JI              ! loop index
!
INTEGER            :: IRESP          ! IRESP  : return-code if a problem appears
INTEGER            :: ININAR         ! File management variables
INTEGER            :: IGRID,ILENCH,ILEN                !             "
CHARACTER(LEN=100) :: YCOMMENT                    !             "
CHARACTER (LEN=16) :: YRECFM  ! Name of the desired field in LFIFM file
CHARACTER (LEN=40) :: HFIELD

INTEGER            :: NIMAX,NJMAX, INAM
LOGICAL            :: GFOUND         ! Return code when searching namelist
!
INTEGER            :: IRET          ! error return-code
INTEGER            :: IDLUXG        ! lon dimension in buffer
INTEGER            :: IDGUXG        ! lat dimension in buffer
!
INTEGER            :: IYEAR, IMONTH, IDAY
REAL               :: ZTIME, ZLON0, ZLAT0, ZRPK, ZDELX, ZDELY, ZEPS, ZDIF
REAL, DIMENSION(:), ALLOCATABLE :: ZX, ZY
!
CHARACTER(LEN=28) :: HPGDFILE     ! name of the physiographic data file
CHARACTER(LEN=28) :: CINIFILE ! re-declaration of this model variable for namelist
CHARACTER(LEN=6)  :: YNOM 

CHARACTER(LEN=6)   :: CLHOST='AROME '    ! Host model
!
!*       0.3   Declaration of namelists
!              ------------------------
!
NAMELIST/NAM_FILE_NAMES/ HPGDFILE,CINIFILE
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_ARO',0,ZHOOK_HANDLE)

LFMREAD = LDFMREAD
LFMWRIT = LDFMWRIT

CMODE='PRE   '
!
! ** IO initialisation
!
!    Ouverture fichier listing
!
COUT='OUTPUT_LISTING'
CALL FMATTR(COUT,COUT,NLUOUT,IRESP)
OPEN(UNIT=NLUOUT,FILE=COUT,FORM='FORMATTED')
!
CALL ALLOC_SURFEX(1) ! obviously no nproma slicing yet :-( REK
!
!    Ouverture fichier namelist
!
CALL OPEN_NAMELIST(CLHOST,INAM)
!
CALL POSNAM(INAM,'NAM_FILE_NAMES',GFOUND,NLUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_FILE_NAMES) 
!
CALL CLOSE_NAMELIST(CLHOST,INAM)

CALL READ_ALL_NAMELISTS(CLHOST,'PRE',.TRUE.)
!
!    Ouverture fichier PGD
!
CFILE=HPGDFILE
CFILE_SAVE=CFILE

!
IF (LFMREAD) THEN
  CALL FMOPEN(CFILE,'OLD',COUT,0,2,1,ININAR,IRESP)
ENDIF
!
!    Lecture dimensions dans fichier PGD mais pas pour ARPEGE
!
IF (LFMREAD) THEN
  YRECFM='GRID_TYPE'
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,HFIELD,IGRID,ILENCH,YCOMMENT,IRESP)
ELSE
  YRECFM='GRID_TYPE'
  CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, HFIELD, YRECFM)
ENDIF

IF(HFIELD=='GAUSS') THEN
  LGAUSS=.TRUE.
ELSE
  LGAUSS=.FALSE.
ENDIF
IF(LGAUSS) THEN
  IF (LFMREAD) THEN
    YRECFM='LAPO'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZLAT0,IGRID,ILENCH,YCOMMENT,IRESP)
    YRECFM='LOPO'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZLON0,IGRID,ILENCH,YCOMMENT,IRESP)
    YRECFM='CODIL'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZRPK,IGRID,ILENCH,YCOMMENT,IRESP)
  ELSE
    YRECFM='LAPO'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, ZLAT0, YRECFM)
    YRECFM='LOPO'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, ZLON0, YRECFM)
    YRECFM='CODIL'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, ZRPK, YRECFM)
  ENDIF
ELSE
  IF (LFMREAD) THEN
    YRECFM='IMAX'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NIMAX,IGRID,ILENCH,YCOMMENT,IRESP)
    YRECFM='JMAX'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NJMAX,IGRID,ILENCH,YCOMMENT,IRESP)
    YRECFM='LAT0'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZLAT0,IGRID,ILENCH,YCOMMENT,IRESP)
    YRECFM='LON0'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZLON0,IGRID,ILENCH,YCOMMENT,IRESP)
    YRECFM='RPK'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZRPK,IGRID,ILENCH,YCOMMENT,IRESP)
  ELSE
    YRECFM='IMAX'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, NIMAX, YRECFM)
    YRECFM='JMAX'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, NJMAX, YRECFM)
    YRECFM='LAT0'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, ZLAT0, YRECFM)
    YRECFM='LON0'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, ZLON0, YRECFM)
    YRECFM='RPK'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, ZRPK, YRECFM)
  ENDIF

  IF (LFMREAD) THEN
    ALLOCATE(ZX(NIMAX+2))
    ILEN=SIZE(ZX) 
    YRECFM='XHAT'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZX,IGRID,ILENCH,YCOMMENT,IRESP)
    ALLOCATE(ZY(NJMAX+2))
    ILEN=SIZE(ZY) 
    YRECFM='YHAT'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZY,IGRID,ILENCH,YCOMMENT,IRESP)
  ENDIF

  WRITE (NLUOUT,*) 'NIMAX=',NIMAX
  WRITE (NLUOUT,*) 'NJMAX=',NJMAX
  NI=NIMAX
  NJ=NJMAX
  NIU=NIMAX+2
  NJU=NJMAX+2
  NIB=2
  NJB=2
  NIE=NIMAX+1
  NJE=NJMAX+1
ENDIF
!
!Lecture des informations se rapportant a la parallelisation
!
CALL READ_BUFFER('MYPROC',MYPROC,IRET)
WRITE (NLUOUT,*) 'MYPROC=',MYPROC
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> MYPROC is missing in buffer - abort'
  CALL ABOR1_SFX(' -> MYPROC is missing in buffer - abort')  
ENDIF
CALL READ_BUFFER('NPROC ',NPROC,IRET)
WRITE (NLUOUT,*) 'NPROC=',NPROC
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> NPROC is missing in buffer - abort'
  CALL ABOR1_SFX(' -> NPROC is missing in buffer - abort')  
ENDIF

ALLOCATE(NGPTOTLS(NPROC))
YNOM='NGPTOT'
CALL READ_BUFFER(YNOM,NGPTOTLS,IRET)
WRITE (NLUOUT,*) 'NGPTOTLS=',NGPTOTLS
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> NGPTOTLS is missing in buffer - abort'
  CALL ABOR1_SFX( ' -> NGPTOTLS is missing in buffer - abort')
ENDIF
NGPTOT = NGPTOTLS(MYPROC)
!!!!ATTENTION KPROMA pas ok dans le cas prep
NKPROMA = NGPTOT
NINDX1=1
NINDX2=NGPTOT
NGPTOT_CAP=NGPTOT
LREAD=.TRUE.
NGPTOTMX = MAXVAL(NGPTOTLS)
NOFFSET=0
DO JI=1, MYPROC-1
  NOFFSET=NOFFSET+NGPTOTLS(JI)
ENDDO
WRITE (NLUOUT,*) 'NOFFSET=',NOFFSET
!
CALL READ_BUFFER('NTAG  ',NTAG,IRET)
WRITE (NLUOUT,*) 'NTAG=',NTAG
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> NTAG is missing in buffer - abort'
  CALL ABOR1_SFX(' -> NTAG is missing in buffer - abort')
ENDIF

ALLOCATE(NPRCIDS(NPROC))
YNOM='NPRCID'
CALL READ_BUFFER(YNOM,NPRCIDS,IRET)
WRITE (NLUOUT,*) 'NPRCIDS=',NPRCIDS
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> NPRCIDS is missing in buffer - abort'
  CALL ABOR1_SFX(' -> NPRCIDS is missing in buffer - abort')
ENDIF
!
!    Lecture dimensions globales de l'atmosphere
!
CALL READ_BUFFER('NDLUXG',IDLUXG,IRET)
WRITE (NLUOUT,*) 'NDLUXG=', IDLUXG
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> NDLUXGL is missing in buffer - abort'
  CALL ABOR1_SFX(' -> NDLUXG is missing in buffer - abort')
ENDIF
CALL READ_BUFFER('NDGUXG',IDGUXG,IRET)
WRITE (NLUOUT,*) 'NDGUXG=', IDGUXG
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> NDGUXGL is missing in buffer - abort'
  CALL ABOR1_SFX(' -> NDGUXGL is missing in buffer - abort')
ENDIF
!
CALL READ_BUFFER('NEXTI ',NEXTI,IRET)
WRITE (NLUOUT,*) 'NEXTI=',NEXTI
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> NEXTI is missing in buffer - abort'
  CALL ABOR1_SFX(' -> NEXTI is missing in buffer - abort')
ENDIF
CALL READ_BUFFER('NEXTJ ',NEXTJ,IRET)
WRITE (NLUOUT,*) 'NEXTJ=',NEXTJ
IF (IRET /= 0) THEN
  WRITE (NLUOUT,'(A)') ' -> NEXTJ is missing in buffer - abort'
  CALL ABOR1_SFX(' -> NEXTJ is missing in buffer - abort')
ENDIF
IF (LGAUSS) THEN
  CALL READ_BUFFER('NGPGLO',NGPTOTG,IRET)
  WRITE (NLUOUT,*) 'NGPTOTG=',NGPTOTG
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> NGPTOTG is missing in buffer - abort'
    CALL ABOR1_SFX(' -> NGPTOTG is missing in buffer - abort')
  ENDIF
ENDIF
!
!Vérification de la compatibilté des dimensions sauf pour ARPEGE
!
IF(.NOT.LGAUSS) THEN
  IF (NIMAX /= IDLUXG) THEN
    WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique zonal dimensions are different - abort'
    CALL ABOR1_SFX('-> Surface and atmospherique zonal dimensions are different - abort')
  ENDIF
  IF (NJMAX /= IDGUXG) THEN
    WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique meridian dimensions are different - abort'
    CALL ABOR1_SFX('-> Surface and atmospherique merid. dimensions are different - abort')
  ENDIF
ENDIF
!
!    Lecture version Meso-NH origine fichier PGD
!
CALL FMREAD(CFILE,'MASDEV',COUT,ILEN,NMASDEV,IGRID,ILENCH,YCOMMENT,IRESP)
!
!    Ouverture fichier FM-sortie
!
COUTFILE =CINIFILE

IF (MYPROC==1) THEN

  IF (LFMWRIT) THEN
    CALL FMOPEN(COUTFILE,'NEW',COUT,0,1,5,ININAR,IRESP)
  ENDIF
                                                                                
  YRECFM='STORAGE_TYPE'
  YCOMMENT=' '
  IGRID=0
  ILENCH=LEN(YCOMMENT)

  IF (LFMWRIT) THEN
    CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,'SU',IGRID,ILENCH,YCOMMENT,IRESP)
  ELSE
    CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT, 'SU', YRECFM)
  ENDIF
                                                                                
  YRECFM='MASDEV'
  YCOMMENT=' '
  IGRID=0
  ILENCH=LEN(YCOMMENT)

  IF (LFMWRIT) THEN
    CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,46,IGRID,ILENCH,YCOMMENT,IRESP)
  ELSE
    CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT, 46, YRECFM)
  ENDIF

  IF(LGAUSS) THEN

    YRECFM='NGPGLO'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)

    IF (LFMWRIT) THEN
      CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,NGPTOTG,IGRID,ILENCH,YCOMMENT,IRESP)
    ELSE
      CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT, NGPTOTG, YRECFM)
    ENDIF

  ENDIF
!
ENDIF
!
! Model number initialisation (or later NPROMA bloc number)
!
CALL GOTO_SURFEX(1,.TRUE.)
!
! Externalized surface initialisation (mode PRE pour AROME)
!
IYEAR  = NUNDEF
IMONTH = NUNDEF
IDAY   = NUNDEF
ZTIME  = XUNDEF
!
YATMFILE='                            '
YATMFILETYPE='BUFFER'
!
LREAD=.TRUE.
!
LWRITE=.FALSE.
LCOUNTW=.TRUE.
NCOUNTW_TOT=0
NCOUNT_TAG=0
NCOUNTW=0
!
NBLOCK=1
CALL GOTO_SURFEX(NBLOCK,.TRUE.)
!
CALL INIT_PGD_SURF_ATM(CLHOST,'PRE',YATMFILE,YATMFILETYPE, &
                       IYEAR, IMONTH, &
                       IDAY, ZTIME          )

IF (LFMREAD) THEN
!Verification de la compatibilte des LATITUDES et grilles
!
  ZEPS=1.E-12
  IF(LGAUSS) THEN
    WRITE (NLUOUT,*)'RLOCEN=',PRLOCEN,'ZLON0=',ZLON0
    WRITE (NLUOUT,*)'RMUCEN=',PRMUCEN,'ZLAT0=',ZLAT0
    WRITE (NLUOUT,*)'RSTRET=',PRSTRET,'CODIL=',ZRPK
    ZDIF= ABS(PRLOCEN-ZLON0)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique LOPO are different - abort'
      CALL ABOR1_SFX(' -> Surface and atmospherique LOPO are different - abort')
    ENDIF
    ZDIF= ABS(PRSTRET-ZRPK)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique RSTRET are different - abort'
      CALL ABOR1_SFX(' -> Surface and atmospherique RSTRET are different - abort')
    ENDIF
  ELSE
    ZDIF=ABS( PLAT0 - ZLAT0)
    IF (ZDIF > ZEPS ) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique LAT0 are different - abort'
      CALL ABOR1_SFX(' -> Surface and atmospherique LAT0 are different - abort')
    ENDIF
  
    ZDIF= ABS(PLON0-ZLON0)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique LON0 are different - abort'
      CALL ABOR1_SFX(' -> Surface and atmospherique LON0 are different - abort')
    ENDIF
  
    ZDELX=ZX(2)-ZX(1)
    ZDIF=ABS(PDELX-ZDELX)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique PDELX are different - abort'
      CALL ABOR1_SFX(' -> Surface and atmospherique PDELX are different - abort')
    ENDIF
  
    ZDELY=ZY(2)-ZY(1)
    ZDIF=ABS(PDELY-ZDELY)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique PDELY are different - abort'
      CALL ABOR1_SFX(' -> Surface and atmospherique PDELY are different - abort')
    ENDIF
  ENDIF
ENDIF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE INI_PREP_SURFEX_ARO
