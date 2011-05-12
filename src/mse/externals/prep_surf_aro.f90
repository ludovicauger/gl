!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/NEW_FOR_SURFEX_AROME/prep_surf_aro.f90,v $ $Revision: 1.1 $ $Date: 2005/03/31 13:57:48 $
!-----------------------------------------------------------------
!
!     #######################################################
      SUBROUTINE PREP_SURF_ARO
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
!------------------------------------------------------------------
!
USE MODD_IO_SURF_ARO, ONLY : LCOUNTW, LWRITE, XGPGW, NGPTOT, NCOUNTW_TOT, &
                             NCOUNT_TAG, NCOUNTW, NGPTOTLS,               &
                             LREAD, LCOUNTR, NCOUNTR_TOT, NCOUNTR, NBLOCK
!
!
IMPLICIT NONE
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
!------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_SURF_ARO',0,ZHOOK_HANDLE)
YATMFILE='                            '
YATMFILETYPE='BUFFER'
!
NBLOCK=1
CALL GOTO_SURFEX(NBLOCK)
!
CALL PREP_SURF_ATM('AROME ',YATMFILE,YATMFILETYPE)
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
CALL WRITE_SURF_ATM_n('AROME ','ALL')
ALLOCATE(XGPGW(NGPTOT,NCOUNTW_TOT))
LWRITE=.TRUE.
LCOUNTW=.FALSE.
CALL WRITE_SURF_ATM_n('AROME ','ALL')
!
CALL CLOSE_PREP_SURFEX_ARO
DEALLOCATE(XGPGW)
!
!----------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_SURF_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_SURF_ARO
