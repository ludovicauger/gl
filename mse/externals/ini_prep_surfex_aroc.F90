SUBROUTINE INI_PREP_SURFEX_AROC (CDFILETYPE)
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
!!      S.Malardel   *Meteo France*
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
USE MODD_IO_SURF_ARO,  ONLY : NBLOCK, MYPROC, NGPTOTG, &
                            & YSURFEX_CACHE_OUT,       &
                            & SURFEX_FIELD_BUF_ADD
!
USE MODD_SURF_PAR, ONLY : NUNDEF, XUNDEF
!
USE MODE_POS_SURF
!
USE MODI_FMWRIT
USE MODI_INIT_PGD_SURF_ATM
USE MODD_SURFEX_ARO, ONLY : YSURFEX_ARO_CUR, YSURFEX_ARO_ALL
USE MODE_MODELN_SURFEX_HANDLER, ONLY : ICURRENT_MODEL
!
IMPLICIT NONE

CHARACTER (LEN=*), INTENT (IN) :: CDFILETYPE

CHARACTER(LEN=28)  :: YATMFILE        ! name of the Atmospheric file
CHARACTER(LEN=6)   :: YATMFILETYPE    ! type of the Atmospheric file
!
INTEGER            :: IRESP          ! IRESP  : return-code if a problem appears
INTEGER            :: ININAR         ! File management variables
INTEGER            :: IGRID,ILENCH,ILEN                !             "
CHARACTER(LEN=100) :: YCOMMENT                    !             "
CHARACTER (LEN=16) :: YRECFM  ! Name of the desired field in LFIFM file

INTEGER            :: IYEAR, IMONTH, IDAY
INTEGER, PARAMETER :: IMASDEV = 0
REAL               :: ZTIME

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_AROC',0,ZHOOK_HANDLE)


IYEAR  = NUNDEF
IMONTH = NUNDEF
IDAY   = NUNDEF
ZTIME  = XUNDEF

YATMFILE='                            '
YATMFILETYPE=CDFILETYPE


NBLOCK=1
ICURRENT_MODEL=1
YSURFEX_ARO_CUR => YSURFEX_ARO_ALL (NBLOCK)

CALL INIT_PGD_SURF_ATM(YSURFEX_ARO_CUR, 'AROME ','PRE',YATMFILE,YATMFILETYPE, &
                       IYEAR, IMONTH, IDAY, ZTIME)

IF (MYPROC==1) THEN

  YRECFM='STORAGE_TYPE'
  YCOMMENT=' '
  IGRID=0
  ILENCH=LEN(YCOMMENT)

  CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT, 'SU', YRECFM)

  YRECFM='MASDEV'
  YCOMMENT=' '
  IGRID=0
  ILENCH=LEN(YCOMMENT)

  CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT, IMASDEV, YRECFM)

ENDIF

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_AROC',1,ZHOOK_HANDLE)

END SUBROUTINE INI_PREP_SURFEX_AROC

