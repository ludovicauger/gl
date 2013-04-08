!     #######################################################
      SUBROUTINE INI_PREP_SURFEX_AROC (CDHOST)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *INI_PREP_SURFEX_AROC* - routine to initialize things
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
USE MODD_IO_SURF_ARO,  ONLY : COUT, COUTFILE, LGAUSS, NGPTOTG,          &
                            & MYPROC, LREAD, NBLOCK, LWRITE, LCOUNTW,   &
                            & NCOUNTW_TOT, NCOUNTW, NCOUNT_TAG,         &
                            & LFMWRIT, YSURFEX_CACHE_OUT, NMASDEV,      &
                            & SURFEX_FIELD_BUF_ADD, HPGDFILE, CINIFILE
!
USE MODD_SURF_PAR, ONLY : NUNDEF, XUNDEF
!
USE MODE_POS_SURF
!
USE MODI_FMWRIT
USE MODI_INIT_PGD_SURF_ATM
!
IMPLICIT NONE

CHARACTER (LEN=*), INTENT (IN), OPTIONAL :: CDHOST

!
!*       0.1   Declarations of arguments
!              -------------------------
!
!*       0.2   Declarations of local variables
!              -------------------------------
CHARACTER(LEN=28)  :: YATMFILE        ! name of the Atmospheric file
CHARACTER(LEN=6)   :: YATMFILETYPE    ! type of the Atmospheric file
!
INTEGER            :: IRESP          ! IRESP  : return-code if a problem appears
INTEGER            :: ININAR         ! File management variables
INTEGER            :: IGRID,ILENCH,ILEN                !             "
CHARACTER(LEN=100) :: YCOMMENT                    !             "
CHARACTER (LEN=16) :: YRECFM  ! Name of the desired field in LFIFM file

INTEGER            :: IYEAR, IMONTH, IDAY
REAL               :: ZTIME
!
CHARACTER(LEN=6)   :: CLHOST
!
!*       0.3   Declaration of namelists
!              ------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_AROC',0,ZHOOK_HANDLE)

CLHOST = 'AROME'
IF (PRESENT (CDHOST)) CLHOST = CDHOST

!
! Model number initialisation (or later NPROMA bloc number)
!
CALL GOTO_SURFEX (1, .TRUE.)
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
    CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,NMASDEV,IGRID,ILENCH,YCOMMENT,IRESP)
  ELSE
    CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT, NMASDEV, YRECFM)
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
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_AROC',1,ZHOOK_HANDLE)
END SUBROUTINE INI_PREP_SURFEX_AROC
