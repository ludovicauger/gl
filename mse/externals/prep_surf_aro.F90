!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/NEW_FOR_SURFEX_AROME/prep_surf_aro.f90,v $ $Revision: 1.1 $ $Date: 2005/03/31 13:57:48 $
!-----------------------------------------------------------------
!
!     #######################################################
      SUBROUTINE PREP_SURF_ARO (LDPGDFWR, LDHISFWR)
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
!
!
IMPLICIT NONE
LOGICAL, INTENT (IN) :: LDPGDFWR
LOGICAL, INTENT (IN) :: LDHISFWR
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
CHARACTER(LEN=28)     :: YATMFILE        ! name of the Atmospheric file
CHARACTER(LEN=6)      :: YATMFILETYPE    ! type of the Atmospheric file
!
#include "close_prep_surfex_aro.h"
!------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_SURF_ARO',0,ZHOOK_HANDLE)
YATMFILE='                            '
YATMFILETYPE='BUFFER'
!
IF (.NOT. LFMWRIT) &
& CALL SURFEX_FIELD_BUF_SET_RECORD (YSURFEX_CACHE_OUT, .FALSE.)

NBLOCK=1
CALL GOTO_SURFEX(NBLOCK,.TRUE.)
!
CALL PREP_SURF_ATM('AROME ',YATMFILE,YATMFILETYPE,CFILEPGD,CFILETYPE)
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
  CALL WRITE_SURF_ATM_n('AROME ','PRE',.FALSE.)
IF (LDPGDFWR) & 
  CALL WRITE_PGD_SURF_ATM_n('AROME ')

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
  CALL WRITE_SURF_ATM_n('AROME ','PRE',.FALSE.)
IF (LDPGDFWR) & 
  CALL WRITE_PGD_SURF_ATM_n('AROME ')
!
CALL CLOSE_PREP_SURFEX_ARO
IF (LFMWRIT) DEALLOCATE(XGPGW)
!
!----------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_SURF_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_SURF_ARO
