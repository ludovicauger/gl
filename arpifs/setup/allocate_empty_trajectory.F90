SUBROUTINE ALLOCATE_EMPTY_TRAJECTORY(YDDIM)

!    Purpose:
!    --------
!     ??????

!    Author:
!    -------
!     ??????

!    Modifications:
!    --------------
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! ----------------------------------------------------------------------------

USE YOMDIM  , ONLY : TDIM
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK

USE YOMRIP,   ONLY : YRRIP
USE YOMTRAJ,  ONLY : TRAJEC, MSTEPTRAJW, MSTEPTRAJR

! ----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM) :: JT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ALLOCATE_EMPTY_TRAJECTORY',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, &
 & NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP)
! ----------------------------------------------------------------------------

! Allocate trajectory timers and initialize them
IF (.NOT. ALLOCATED(MSTEPTRAJW)) THEN
  ALLOCATE(MSTEPTRAJW(NSTART:NSTOP))
  MSTEPTRAJW(:)=-99
ENDIF
IF (.NOT. ALLOCATED(MSTEPTRAJR)) THEN
  ALLOCATE(MSTEPTRAJR(NSTART:NSTOP))
  MSTEPTRAJR(:)=-99
ENDIF

! Allocate trajectory
! -------------------
  ALLOCATE (TRAJEC(0:NSTOP))

  ! Allocation only done for zero time-step
  ALLOCATE(TRAJEC(0)%CST(NGPBLKS))
  ALLOCATE(TRAJEC(0)%SLAG(NGPBLKS))
  ALLOCATE(TRAJEC(0)%PHYS(NGPBLKS))

  ! Now make the other time levels pointing to the 0 one.
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JT)
  DO JT=1,NSTOP
    TRAJEC(JT)%CST  => TRAJEC(0)%CST(:)
    TRAJEC(JT)%SLAG => TRAJEC(0)%SLAG(:)
    TRAJEC(JT)%PHYS => TRAJEC(0)%PHYS(:)
  ENDDO
!$OMP END PARALLEL DO

! ----------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ALLOCATE_EMPTY_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE ALLOCATE_EMPTY_TRAJECTORY
