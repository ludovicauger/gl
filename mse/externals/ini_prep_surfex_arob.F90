!     #######################################################
SUBROUTINE INI_PREP_SURFEX_AROB (PLAT0, PLON0, PRPK, PLAT1, PLON1, &
                               & PDELX, PDELY, PRLOCEN, PRMUCEN, PRSTRET, &
                               & LDCHIEN, CDHOST)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *INI_PREP_SURFEX_AROB* - routine to initialize things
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
USE MODD_SURF_PAR,     ONLY :  XUNDEF
USE MODD_IO_SURF_ARO,  ONLY : COUT, NLUOUT, CFILE, LGAUSS,           &
                            & NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,  &
                            & NMASDEV, LFMREAD, YSURFEX_CACHE_IN,    &
                            & SURFEX_FIELD_BUF_GET, NDLUXG, NDGUXG,  &
                            & SURFEX_FIELD_X
!
USE MODI_FMREAD
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
REAL,              INTENT (IN), OPTIONAL :: PLAT0
REAL,              INTENT (IN), OPTIONAL :: PLON0
REAL,              INTENT (IN), OPTIONAL :: PRPK
REAL,              INTENT (IN), OPTIONAL :: PLAT1
REAL,              INTENT (IN), OPTIONAL :: PLON1
REAL,              INTENT (IN), OPTIONAL :: PDELX
REAL,              INTENT (IN), OPTIONAL :: PDELY
REAL,              INTENT (IN), OPTIONAL :: PRLOCEN, PRMUCEN, PRSTRET
LOGICAL,           INTENT (IN), OPTIONAL :: LDCHIEN
CHARACTER (LEN=*), INTENT (IN), OPTIONAL :: CDHOST
!
!*       0.2   Declarations of local variables
!              -------------------------------
INTEGER            :: IRESP          ! IRESP  : return-code if a problem appears
INTEGER            :: ININAR         ! File management variables
INTEGER            :: IGRID,ILENCH,ILEN
CHARACTER(LEN=100) :: YCOMMENT
CHARACTER (LEN=16) :: YRECFM  ! Name of the desired field in LFIFM file
CHARACTER (LEN=40) :: HFIELD

INTEGER            :: NIMAX,NJMAX
!
!
REAL, PARAMETER    :: ZEPS = 1.E-12
REAL               :: ZLON0, ZLAT0, ZRPK, ZDELX, ZDELY, ZDIF
REAL               :: ZLOCEN, ZCONV
REAL, DIMENSION(:), ALLOCATABLE :: ZX, ZY
TYPE (SURFEX_FIELD_X), POINTER :: YLSX
LOGICAL            :: LLCHIEN
CHARACTER(LEN=6)   :: CLHOST
!
!
!*       0.3   Declaration of namelists
!              ------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_AROB',0,ZHOOK_HANDLE)

CLHOST = 'AROME'
IF (PRESENT (CDHOST)) CLHOST = CDHOST

LLCHIEN = .TRUE.
IF (PRESENT (LDCHIEN)) LLCHIEN = LDCHIEN

! B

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

LGAUSS = HFIELD == 'GAUSS'

IF (LGAUSS) THEN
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
  ZDELX=XUNDEF
  ZDELY=XUNDEF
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
    ZDELX=ZX(2)-ZX(1)
    DEALLOCATE(ZX)
    ALLOCATE(ZY(NJMAX+2))
    ILEN=SIZE(ZY)
    YRECFM='YHAT'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZY,IGRID,ILENCH,YCOMMENT,IRESP)
    ZDELY=ZY(2)-ZY(1)
    DEALLOCATE(ZY)
  ELSE
    YRECFM='DX'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, YLSX, YRECFM)
    ZDELX=YLSX%P(1)
    YRECFM='DY'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, YLSX, YRECFM)
    ZDELY=YLSX%P(1)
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
!    Lecture version Meso-NH origine fichier PGD
!
IF (LFMREAD) THEN
  CALL FMREAD(CFILE,'MASDEV',COUT,ILEN,NMASDEV,IGRID,ILENCH,YCOMMENT,IRESP)
!ELSE
!  CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, NMASDEV, 'MASDEV')
ENDIF

IF (LLCHIEN) THEN

! Verification de la compatibilite des dimensions sauf pour ARPEGE

  IF(.NOT.LGAUSS) THEN
    IF (NIMAX /= NDLUXG) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique zonal dimensions are different - abort'
      CALL ABOR1('-> Surface and atmospherique zonal dimensions are different - abort')
    ENDIF
    IF (NJMAX /= NDGUXG) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique meridian dimensions are different - abort'
      CALL ABOR1('-> Surface and atmospherique merid. dimensions are different - abort')
    ENDIF
  ENDIF

! Verification de la compatibilite des LATITUDES et grilles

  IF(LGAUSS) THEN
    ZCONV=90.0_JPRB/ASIN(1.0_JPRB)
    ZLOCEN=PRLOCEN*ZCONV
    WRITE (NLUOUT,*)'RLOCEN=',PRLOCEN,'ZLON0=',ZLON0
    WRITE (NLUOUT,*)'RMUCEN=',PRMUCEN,'ZLAT0=',ZLAT0
    WRITE (NLUOUT,*)'RSTRET=',PRSTRET,'CODIL=',ZRPK
    ZDIF=ABS(ZLOCEN-ZLON0)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique LOPO are different - abort'
      CALL ABOR1(' -> Surface and atmospherique LOPO are different - abort')
    ENDIF
    ZDIF=ABS(PRSTRET-ZRPK)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique RSTRET are different - abort'
      CALL ABOR1(' -> Surface and atmospherique RSTRET are different - abort')
    ENDIF
  ELSE
    ZDIF=ABS( PLAT0 - ZLAT0)
    IF (ZDIF > ZEPS ) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique LAT0 are different - abort'
      CALL ABOR1(' -> Surface and atmospherique LAT0 are different - abort')
    ENDIF

    ZDIF=ABS(PLON0-ZLON0)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique LON0 are different - abort'
      CALL ABOR1(' -> Surface and atmospherique LON0 are different - abort')
    ENDIF

    ZDIF=ABS(PDELX-ZDELX)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique PDELX are different - abort'
      CALL ABOR1(' -> Surface and atmospherique PDELX are different - abort')
    ENDIF

    ZDIF=ABS(PDELY-ZDELY)
    IF (ZDIF > ZEPS) THEN
      WRITE (NLUOUT,'(A)') ' -> Surface and atmospherique PDELY are different - abort'
      CALL ABOR1(' -> Surface and atmospherique PDELY are different - abort')
    ENDIF
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_AROB',1,ZHOOK_HANDLE)
END SUBROUTINE INI_PREP_SURFEX_AROB
