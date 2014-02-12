!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/close_buffer_surfex.f90,v $ $Revision: 1.1 $ $Date: 2005/04/01 11:03:45 $
!-----------------------------------------------------------------
      SUBROUTINE CLOSE_BUFFER_SURFEX
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *CLOSE_BUFFER_SURFEX* - DEALLOCATE BUFFER if ALLOCATED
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
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODD_BUFX0,   ONLY :  XBUFX0, CX0NAME
USE MODD_BUFX1,   ONLY :  XBUFX1, CX1NAME
USE MODD_BUFN0,   ONLY :  NBUFN0, CN0NAME
USE MODD_BUFC0,   ONLY :  CBUFC0, CC0NAME
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CLOSE_BUFFER_SURFEX',0,ZHOOK_HANDLE)
IF (ALLOCATED(XBUFX0)) THEN
!
DEALLOCATE(XBUFX0)
DEALLOCATE(CX0NAME)
!
ENDIF
!
!
IF (ALLOCATED(XBUFX1)) THEN
!
DEALLOCATE(XBUFX1)
DEALLOCATE(CX1NAME)
!
ENDIF
!
!
IF (ALLOCATED(NBUFN0)) THEN
!
DEALLOCATE(NBUFN0)
DEALLOCATE(CN0NAME)
!
ENDIF
!
!
IF (ALLOCATED(CBUFC0)) THEN
!
DEALLOCATE(CBUFC0)
DEALLOCATE(CC0NAME)
!
ENDIF
!
!
IF (LHOOK) CALL DR_HOOK('CLOSE_BUFFER_SURFEX',1,ZHOOK_HANDLE)
END SUBROUTINE CLOSE_BUFFER_SURFEX
