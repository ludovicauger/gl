SUBROUTINE STORE_TRAJ_PHYS_LAYER( KDIM, &
  & PUT9,PVT9,PTT9,PGFL,PAUX,PSPT9,PGMVT1,PGFLT1,PGMVT1S,&
  & PRAD, PSURF)

!**** *STORE_TRAJ_PHYS_LAYER* - Layer routine calling phys trajectory storage

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! P[x]T9   : Prognostic GMV variables for current timestep
! PSPT9    : Prognostic GMVS variables for current timestep
! PAUX     : D.V. for additional variables like vertical velocity
! PGFL     : Prognostic GFL variables for current timestep
! PGMVT1   : Tendency for GMV variables
! PGFLT1   : Tendecy for GFL variables
! PGMVST1  : Tendency for GMVS variables
! PRAD     : D. V. for radiative quantities
! PSURF    : D.V. for surface quantities


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-02-07  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, AUX_TYPE, &
  &   AUX_RAD_TYPE, SURF_AND_MORE_TYPE
USE SURFACE_FIELDS_MIX , ONLY : YSP_SB, YSP_SG, YSP_RR, YSD_VN, YSD_VD
USE YOM_YGFL , ONLY : YGFL, YQ
USE YOMGMV   , ONLY : YT1
USE YOMCT3   , ONLY : NSTEP
USE TRAJECTORY_MOD, ONLY : STORE_TRAJ_PHYS

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)     , INTENT (IN)   :: KDIM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9(KDIM%KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)
TYPE (AUX_TYPE)   ,INTENT(IN)    :: PAUX
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVT1(KDIM%KLON,KDIM%KLEV,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1(KDIM%KLON,KDIM%KLEV,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVT1S(KDIM%KLON,YT1%NDIMS) 
TYPE (AUX_RAD_TYPE)       , INTENT (IN)   :: PRAD
TYPE (SURF_AND_MORE_TYPE) , INTENT (IN)   :: PSURF

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STORE_TRAJ_PHYS_LAYER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL STORE_TRAJ_PHYS

! Note that strictly speaking this call is illegal in fortran standards
! by passing couple of arrays multiple times. 

CALL STORE_TRAJ_PHYS(PTT9,PGFL(1,1,YQ%MP9_PH),PGFL,PUT9, &
   & PVT9,PAUX%PVERVEL,PSPT9,PGMVT1S(1,YT1%MSP), &
   & PGMVT1(1,1,YT1%MT ),PGFLT1(1,1,YQ%MP1),PGFLT1,PGMVT1(1,1,YT1%MU ),PGMVT1(1,1,YT1%MV),&
   & PRAD%PEMTD,PRAD%PTRSW,PSURF%PSP_SB(:,:,YSP_SB%YQ%MP9 ),PSURF%PSP_SB(:,:,YSP_SB%YT%MP9), &
   & PSURF%PSP_SG(:,YSP_SG%YF%MP9 )  ,PSURF%PSP_RR(:,YSP_RR%YW%MP9  ),&
   & PSURF%PSP_RR(:,YSP_RR%YT%MP9 )  ,PSURF%PSP_SB(:,:,YSP_SB%YTL%MP9), &
   & PSURF%PSD_VN(:,YSD_VN%YTOP%MP)  ,PSURF%PSD_VN(:,YSD_VN%YBAS%MP),&
   & PSURF%PSD_VN(:,YSD_VN%YACPR%MP) ,PSURF%PSD_VN(:,YSD_VN%YACCPR%MP) ,PSURF%PSD_VD(:,YSD_VD%YZ0F%MP), &
   & PSURF%PSD_VD(:,YSD_VD%YLZ0H%MP) , &
   & PSURF%PUSTRTI,PSURF%PVSTRTI,PSURF%PAHFSTI,&
   & PSURF%PEVAPTI,PSURF%PTSKTI, &
   & NSTEP, KDIM%KBL,KDIM%KIDIA,KDIM%KFDIA)  


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('STORE_TRAJ_PHYS_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE STORE_TRAJ_PHYS_LAYER
