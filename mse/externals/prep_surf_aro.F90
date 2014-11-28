!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/NEW_FOR_SURFEX_AROME/prep_surf_aro.f90,v $ $Revision: 1.1 $ $Date: 2005/03/31 13:57:48 $
!-----------------------------------------------------------------
!
!     #######################################################
      SUBROUTINE PREP_SURF_ARO (YDCTL, LDPGDFWR, LDHISFWR, CDHOST, LDDOPREP, CDTYPE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *PREP_SURF_ARO* - calls surface field preparation (AROME world)
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     S. Malardel 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005
!!      P.Marguinaud 08/2010 More arguments to goto_surfex
!!      P.Marguinaud 09/2012 More arguments 
!!      P.Marguinaud 10/2014 Control argument for PREP/Fullpos
!------------------------------------------------------------------
!
USE MODD_SURF_PAR, ONLY : XUNDEF
USE MODD_IO_SURF_ARO, ONLY : LCOUNTW, LWRITE, XGPGW, NGPTOT, NCOUNTW_TOT, &
                           & NCOUNT_TAG, NCOUNTW, NGPTOTLS,               &
                           & LREAD, NBLOCK, YSURFEX_CACHE_OUT, LFMWRIT,   &
                           & SURFEX_FIELD_BUF_PREALLOC,CFILEPGD,CFILETYPE,&
                           & SURFEX_FIELD_BUF_SET_RECORD

USE MODI_GOTO_SURFEX
USE MODI_PREP_SURF_ATM
USE MODI_WRITE_SURF_ATM_n
USE MODI_WRITE_PGD_SURF_ATM_n
USE MODD_PREP_CTL
!
!
IMPLICIT NONE

TYPE (PREP_CTL),   INTENT (INOUT)        :: YDCTL
LOGICAL,           INTENT (IN)           :: LDPGDFWR
LOGICAL,           INTENT (IN)           :: LDHISFWR
CHARACTER (LEN=*), INTENT (IN), OPTIONAL :: CDHOST
LOGICAL,           INTENT (IN), OPTIONAL :: LDDOPREP
CHARACTER (LEN=*), INTENT (IN), OPTIONAL :: CDTYPE

!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
CHARACTER(LEN=28)     :: CLATMFILE        ! name of the Atmospheric file
CHARACTER(LEN=6)      :: CLATMFILETYPE    ! type of the Atmospheric file
CHARACTER(LEN=28)     :: CLPGDFILE        ! name of the PGD file
CHARACTER(LEN=6)      :: CLPGDFILETYPE    ! type of the PGD file
CHARACTER(LEN=6)      :: CLHOST
LOGICAL               :: LLDOPREP
!
#include "close_prep_surfex_aro.h"
!------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_SURF_ARO',0,ZHOOK_HANDLE)

CLHOST = 'AROME'
IF (PRESENT (CDHOST)) CLHOST = CDHOST

LLDOPREP = .TRUE.
IF (PRESENT (LDDOPREP)) LLDOPREP = LDDOPREP

CLATMFILE='AROME                       '
IF (PRESENT (CDTYPE)) THEN
  CLATMFILETYPE = CDTYPE
ELSE
  CLATMFILETYPE = 'BUFFER'
ENDIF

CLPGDFILE=CFILEPGD
IF (PRESENT (CDTYPE)) THEN
  CLPGDFILETYPE = CDTYPE
ELSE
  CLPGDFILETYPE = CFILETYPE
ENDIF


!
IF (.NOT. LFMWRIT) &
& CALL SURFEX_FIELD_BUF_SET_RECORD (YSURFEX_CACHE_OUT, .FALSE.)

NBLOCK=1
CALL GOTO_SURFEX(NBLOCK,.TRUE.)
!

IF (LLDOPREP) THEN
  CALL PREP_SURF_ATM (HPROGRAM=CLHOST, &
                    & HATMFILE=CLATMFILE, HATMFILETYPE=CLATMFILETYPE, &
                    & HPGDFILE=CLPGDFILE, HPGDFILETYPE=CLPGDFILETYPE, &
                    & YDCTL=YDCTL)
ENDIF

IF (LDHISFWR .OR. LDPGDFWR) THEN
!
  LREAD=.TRUE.
!
  LWRITE=.FALSE.
  LCOUNTW=.TRUE.
  NCOUNTW_TOT=0
  NCOUNT_TAG=0
  NCOUNTW=0
!
  IF (LDHISFWR) &
    CALL WRITE_SURF_ATM_n(CLHOST,'PRE',.FALSE.)
  IF (LDPGDFWR) &
    CALL WRITE_PGD_SURF_ATM_n(CLHOST)
  
  IF (LFMWRIT) THEN
    ALLOCATE(XGPGW(NGPTOT,NCOUNTW_TOT))
    XGPGW = XUNDEF
  ELSE
    CALL SURFEX_FIELD_BUF_PREALLOC (YSURFEX_CACHE_OUT)
    CALL SURFEX_FIELD_BUF_SET_RECORD (YSURFEX_CACHE_OUT, .TRUE.)
  ENDIF
  
  LWRITE=.TRUE.
  LCOUNTW=.FALSE.
  IF (LDHISFWR) &
    CALL WRITE_SURF_ATM_n(CLHOST,'PRE',.FALSE.)
  IF (LDPGDFWR) &
    CALL WRITE_PGD_SURF_ATM_n(CLHOST)
!
  IF (LFMWRIT) DEALLOCATE(XGPGW)
ENDIF

CALL CLOSE_PREP_SURFEX_ARO
!
!----------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_SURF_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_SURF_ARO
