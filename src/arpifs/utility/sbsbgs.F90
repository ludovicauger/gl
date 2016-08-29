SUBROUTINE SBSBGS(YDGEOMETRY,YDGMV,YDGMV5,YDGFL,YD_BG,YD_JB_STRUCT)

!**** *SBSBGS* - Routine to SUBTRACT FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SBSBGS*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!        SP7A3
!        SP7A2
!        SP7A1

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      W. HECKLEY  *ECMWF*
!      Original : 91-02-20

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!-----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE MTRAJ_MOD, ONLY : MTRAJ
USE YOMGMV   , ONLY : TGMV
USE YOMGFL   , ONLY : TGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMCT0   , ONLY : LELAM
USE YOMVAR   , ONLY : LTOVSCV, LTSCV, NUPTRA
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVBG
USE YOMANCS  , ONLY : RMDI
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMDIMF  , ONLY : YRDIMF
USE YOMTS    , ONLY : TSCVX, TSCVBG
IMPLICIT NONE

TYPE(GEOMETRY),       INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) ,          INTENT(INOUT) :: YDGMV
TYPE(TGMV),           INTENT(INOUT) :: YDGMV5
TYPE(TGFL),           INTENT(INOUT) :: YDGFL
TYPE(FIELDS),         INTENT(IN)    :: YD_BG
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: JFIELD, IPTJB, IPT, IBL, ICEND, JKGLO, IOFF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*    1.    SUBTRACT THE BACKGROUND FROM THE SPA*JB ARRAYS
!           ----------------------------------------------

IF (LHOOK) CALL DR_HOOK('SBSBGS',0,ZHOOK_HANDLE)

DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IPT   = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT

  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    IF(YDGEOMETRY%YRMP%NPSP>0) THEN
      YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,IPTJB) =&
                  & YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,IPTJB) - YD_BG%YRSPEC%SP2D(:,IPT)
    ENDIF
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN
    YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,IPTJB) =&
                  & YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,IPTJB) - YD_BG%YRSPEC%SP3D(:,:,IPT)
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
    IOFF=2+YRDIMF%NFTHER
    YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,IPTJB) =&
                  & YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,IPTJB) - YD_BG%YRSPEC%SP3D(:,:,IPT+IOFF)
  ELSE
    CALL ABOR1 ('CANNOT HANDLE GRIDPOINT BG FIELDS')
  ENDIF
ENDDO

!     1-D FIELDS
IF (LELAM) THEN
  YD_JB_STRUCT%JB_DATA%SPJB%SP1D(:,:) =&
               & YD_JB_STRUCT%JB_DATA%SPJB%SP1D(:,:) - YD_BG%YRSPEC%SP1D(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF (LTOVSCV) THEN
  WHERE(TOVSCVBG(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)-TOVSCVBG(:,:)
ENDIF

!     TS CONTROL VARIABLE
IF(LTSCV) THEN
  WHERE(TSCVBG(:) /= RMDI) TSCVX(:)=TSCVX(:)-TSCVBG(:)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SBSBGS',1,ZHOOK_HANDLE)
END SUBROUTINE SBSBGS
