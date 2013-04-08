!     #######################################################
      SUBROUTINE INI_PREP_SURFEX_AROA (LDFMREAD, LDFMWRIT, CDHOST)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *INI_PREP_SURFEX_AROA* - routine to initialize things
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
!!      P. Marguinaud 09/2012 Created from ini_prep_surfex_aro.F90
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO,  ONLY : COUT, NLUOUT, CFILE, CFILE_SAVE, CFILEPGD, & 
                            & CMODE, NKPROMA, LGAUSS, NGPTOTG,           &
                            & NEXTI, NEXTJ, NGPTOT, NGPTOTMX, MYPROC,    &
                            & NPROC, NGPTOTLS, NPRCIDS, NTAG, NOFFSET,   &
                            & NINDX1, NINDX2, NGPTOT_CAP, LREAD,         &
                            & LFMREAD, LFMWRIT, NDLUXG, NDGUXG,          &
                            & HPGDFILE, CINIFILE
!
USE MODE_POS_SURF
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_READ_ALL_NAMELISTS
USE MODI_READ_BUFFER
USE MODI_ALLOC_SURFEX
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
LOGICAL,           INTENT (IN)           :: LDFMREAD
LOGICAL,           INTENT (IN)           :: LDFMWRIT
CHARACTER (LEN=*), INTENT (IN), OPTIONAL :: CDHOST
!
!*       0.2   Declarations of local variables
!              -------------------------------
INTEGER            :: JI              ! loop index
!
INTEGER            :: IRESP          ! IRESP  : return-code if a problem appears

INTEGER            :: INAM
LOGICAL            :: GFOUND         ! Return code when searching namelist
!
INTEGER            :: IRET          ! error return-code
!
CHARACTER(LEN=6)   :: CLHOST='AROME '    ! Host model
CHARACTER(LEN=6)   :: YNOM 
!
!*       0.3   Declaration of namelists
!              ------------------------
!
NAMELIST/NAM_FILE_NAMES/ HPGDFILE,CINIFILE
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_AROA',0,ZHOOK_HANDLE)

CLHOST = 'AROME'
IF (PRESENT (CDHOST)) CLHOST = CDHOST

! A

LFMREAD = LDFMREAD
LFMWRIT = LDFMWRIT

IF (CLHOST == 'AROME') THEN

!
!Lecture des informations se rapportant a la parallelisation
!
  CALL READ_BUFFER('MYPROC',MYPROC,IRET)
  WRITE (NLUOUT,*) 'MYPROC=',MYPROC
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> MYPROC is missing in buffer - abort'
    CALL ABOR1(' -> MYPROC is missing in buffer - abort')  
  ENDIF
  CALL READ_BUFFER('NPROC ',NPROC,IRET)
  WRITE (NLUOUT,*) 'NPROC=',NPROC
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> NPROC is missing in buffer - abort'
    CALL ABOR1(' -> NPROC is missing in buffer - abort')  
  ENDIF
  
  ALLOCATE(NGPTOTLS(NPROC))
  YNOM='NGPTOT'
  CALL READ_BUFFER(YNOM,NGPTOTLS,IRET)
  WRITE (NLUOUT,*) 'NGPTOTLS=',NGPTOTLS
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> NGPTOTLS is missing in buffer - abort'
    CALL ABOR1( ' -> NGPTOTLS is missing in buffer - abort')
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
    CALL ABOR1(' -> NTAG is missing in buffer - abort')
  ENDIF
  
  ALLOCATE(NPRCIDS(NPROC))
  YNOM='NPRCID'
  CALL READ_BUFFER(YNOM,NPRCIDS,IRET)
  WRITE (NLUOUT,*) 'NPRCIDS=',NPRCIDS
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> NPRCIDS is missing in buffer - abort'
    CALL ABOR1(' -> NPRCIDS is missing in buffer - abort')
  ENDIF
!
!    Lecture dimensions globales de l'atmosphere
!
  CALL READ_BUFFER('NDLUXG',NDLUXG,IRET)
  WRITE (NLUOUT,*) 'NDLUXG=', NDLUXG
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> NDLUXGL is missing in buffer - abort'
    CALL ABOR1(' -> NDLUXG is missing in buffer - abort')
  ENDIF
  CALL READ_BUFFER('NDGUXG',NDGUXG,IRET)
  WRITE (NLUOUT,*) 'NDGUXG=', NDGUXG
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> NDGUXGL is missing in buffer - abort'
    CALL ABOR1(' -> NDGUXGL is missing in buffer - abort')
  ENDIF
  !
  CALL READ_BUFFER('NEXTI ',NEXTI,IRET)
  WRITE (NLUOUT,*) 'NEXTI=',NEXTI
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> NEXTI is missing in buffer - abort'
    CALL ABOR1(' -> NEXTI is missing in buffer - abort')
  ENDIF
  CALL READ_BUFFER('NEXTJ ',NEXTJ,IRET)
  WRITE (NLUOUT,*) 'NEXTJ=',NEXTJ
  IF (IRET /= 0) THEN
    WRITE (NLUOUT,'(A)') ' -> NEXTJ is missing in buffer - abort'
    CALL ABOR1(' -> NEXTJ is missing in buffer - abort')
  ENDIF
  IF (LGAUSS) THEN
    CALL READ_BUFFER('NGPGLO',NGPTOTG,IRET)
    WRITE (NLUOUT,*) 'NGPTOTG=',NGPTOTG
    IF (IRET /= 0) THEN
      WRITE (NLUOUT,'(A)') ' -> NGPTOTG is missing in buffer - abort'
      CALL ABOR1(' -> NGPTOTG is missing in buffer - abort')
    ENDIF
  ENDIF

ENDIF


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
CFILEPGD=HPGDFILE

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_AROA',1,ZHOOK_HANDLE)
END SUBROUTINE INI_PREP_SURFEX_AROA
