MODULE YOMWFPB

! Indexes and weights for horizontal interpolations:

! --- DM distribution for departure geometry.

! MLAT  : index of the nearest northern latitude
! MLON  : index of the pt. 7 (prev. nearest north-western longitude = 1)
! MLOS  : index of the pt. 9 (prev. nearest south-western longitude = 3)
! MLONN : index of the pt. 13 (prev. nearest northern longitude from MLON = 5)
! MLOSS : index of the pt. 15 (prev. nearest southern longitude from MLOS = 11)
! MLATA : index of the point 1
! MLONA : index of points of a column of Fullpos halo

!       Numbering of neighbouring points on the input grid :

!                     13       5       6

!          MLAT ->     7       1       2       8
!                                  x
!                      9       3       4      10

!                     15      11      12

! MWIC_DEP : indicator for isolated lake or island created
!         =0 : at least ine surrounding point of the same nature
!         =1 : isolated lake point
!         =2 : isolated island point

! WSTD04 : weights for bilinear interpolations, without mask
! WLAN04 : weights for bilinear interpolations, with land-sea mask
! WSEA04 : weights for bilinear interpolations, with sea mask

! WSTD12 : weights for quadratic interpolations, without mask
! WLAN12 : weights for quadratic interpolations, with land-sea mask
! WSEA12 : weights for quadratic interpolations, with sea mask

! WSTDML : additional weights for multi-linear interpolations, without mask
! WLANML : additional weights for multi-linear interpolations, with land-sea mask
! WSEAML : additional weights for multi-linear interpolations, with sea mask

! WSFXPS : Weights for PREP fields
! SFXMSK : Masks (target grid) for PREP fields

! --- DM distribution for arrival geometry.
! MWIC   : indicator for isolated lake or island created
!         =0 : at least ine surrounding point of the same nature
!         =1 : isolated lake point
!         =2 : isolated island point
!
! Modifications
! -------------
!     M. Fisher   7-March-2012 Use DEALLOCATE_IF_ASSOCIATED
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE


TYPE TMWFPB
  INTEGER(KIND=JPIM), POINTER :: MLAT(:)    => NULL()
  INTEGER(KIND=JPIM), POINTER :: MLON(:)    => NULL()
  INTEGER(KIND=JPIM), POINTER :: MLOS(:)    => NULL()
  INTEGER(KIND=JPIM), POINTER :: MLONN(:)   => NULL()
  INTEGER(KIND=JPIM), POINTER :: MLOSS(:)   => NULL()
  INTEGER(KIND=JPIM), POINTER :: MLATA(:)   => NULL()
  INTEGER(KIND=JPIM), POINTER :: MLONA(:,:) => NULL()
END TYPE TMWFPB
 
TYPE(TMWFPB) :: YRMWFPB

INTEGER(KIND=JPIM), ALLOCATABLE :: MWIC_DEP(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MWIC(:)

REAL(KIND=JPRB), ALLOCATABLE :: WSTD04(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: WSTD12(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: WSTDML(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: WLAN04(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: WLAN12(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: WLANML(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: WSEA04(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: WSEA12(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: WSEAML(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: WSFXPS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SFXMSK(:,:,:)
! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------


SUBROUTINE DEALLO_TMWFPB(YDMWFPB)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TMWFPB), INTENT(INOUT) :: YDMWFPB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('YOMWFPB:DEALLO_TMWFPB',0,ZHOOK_HANDLE)
CALL DEALLOCATE_IF_ASSOCIATED(YDMWFPB%MLAT )
CALL DEALLOCATE_IF_ASSOCIATED(YDMWFPB%MLON )
CALL DEALLOCATE_IF_ASSOCIATED(YDMWFPB%MLOS )
CALL DEALLOCATE_IF_ASSOCIATED(YDMWFPB%MLONN)
CALL DEALLOCATE_IF_ASSOCIATED(YDMWFPB%MLOSS)
CALL DEALLOCATE_IF_ASSOCIATED(YDMWFPB%MLATA)
CALL DEALLOCATE_IF_ASSOCIATED(YDMWFPB%MLONN)
IF (LHOOK) CALL DR_HOOK('YOMWFPB:DEALLO_TMWFPB',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TMWFPB

!------------------------------------------------------------------------------

END MODULE YOMWFPB
