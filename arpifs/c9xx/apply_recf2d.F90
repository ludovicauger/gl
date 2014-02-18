SUBROUTINE APPLY_RECF2D(PALPHA,PFIELD,KNORDER)
!
!    *APPLY_RECF2D*
!
!     PURPOSE.
!     --------
!     APPLY ONE PASS OF HOMOGENEOUS 2D RECURSIVE FILTER
!
!     METHOD.
!     -------
!     from Purser, Wu, Parrish and Roberts MWR 2002 Part I
!      and Michel and Auligné MWR 2010
!
!     EXTERNALS.
!     ----------
!     APPLY_RECF1D
!
!     AUTHORS.
!     --------
!     Y. MICHEL - 2009 (WRF), 2012 (ARPEGE/IFS)
!
!     MODIFICATIONS.
!     --------------
!
!-------------------------------------------------------------------------------

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  IMPLICIT NONE

  REAL(KIND=JPRB),     INTENT(IN)    :: PALPHA(:)       ! PALPHA COEFFICIENTS FOR RF.
  REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELD(:,:)     ! ARRAY TO BE FILTERED.
  INTEGER(KIND=JPIM) , INTENT(IN)    :: KNORDER         ! ORDER OF THE RECURSIVE FILTER

  INTEGER(KIND=JPIM) :: JI, JJ
  INTEGER(KIND=JPIM) :: JIGRID, JJGRID
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "apply_recf1d.intfb.h"

  IF (LHOOK) CALL DR_HOOK('APPLY_RECF2D',0,ZHOOK_HANDLE)

  !-------------------------------------------------------------------------
  ! [1.0] Initialize
  !-------------------------------------------------------------------------
  JIGRID=SIZE(PFIELD,1)
  JJGRID=SIZE(PFIELD,2)
  !-------------------------------------------------------------------------
  ! [2.0] Apply recursive filter in 2 directions
  !-------------------------------------------------------------------------
  DO JI=1,JIGRID
     CALL APPLY_RECF1D(PALPHA,PFIELD(JI,:),JJGRID,KNORDER)
  ENDDO
  DO JJ=1,JJGRID
     CALL APPLY_RECF1D(PALPHA,PFIELD(:,JJ),JIGRID,KNORDER)
  ENDDO
 
  IF (LHOOK) CALL DR_HOOK('APPLY_RECF2D',1,ZHOOK_HANDLE)

END SUBROUTINE APPLY_RECF2D

