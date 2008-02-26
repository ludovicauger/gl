SUBROUTINE SUSEKF

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE YOMDIM    ,ONLY : NPROMA, NFLEVG, NGPBLKS
USE YOMCT0    ,ONLY : NSTART, NSTOP

USE YOMSEKF   ,ONLY : N_SEKF_CV, N_SEKF_PT, NSLAY, FKF_TENT_1,&
 & FKF_TENT_2, FKF_TENT_3, FKF_TENT_4, FKF_TENT, FKF_TENQ, FKF_TENU,&
 & FKF_TENV, FKF_SURF_SO, FKF_SURF_TH, FKF_SURF_CR, FKF_SURF_LR,&
 & VOL_SM_FG, T2M_FG, TD2M_FG, NOBS_SEKF_T, NOBS_SEKF_H,&
 & VSM_PERT_INC, LUSEKF_REF, LUSE_SLP_T,&
 & LUSE_SLP_H, NOBS_SEKF_T_MAX, NOBS_SEKF_H_MAX, &
 & NOBSTIME_ANAL, NOBS_TSTEP, &
 & NREF_BLOCK, NREF_GP

#ifdef DOC

!**** *SUSEKF*  - Routine to setup SEKF

!     Purpose.
!     --------
!           Setup the discriptors for initializing the SEKF 

!**   Interface.
!     ----------
!        *CALL* *SUSEKF*

!        Explicit arguments : None
!        --------------------

!        Implicit arguments : Common YOMSEKF
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Matthias Drusch  *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-00-05
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
!*       1.    SET DEFAULTS.
!              ------------

IF (LHOOK) CALL DR_HOOK('SUSEKF',0,ZHOOK_HANDLE)

N_SEKF_CV = 3
N_SEKF_PT = 0
NSLAY = 3

ALLOCATE(FKF_TENT_1(NPROMA,NFLEVG,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_TENT_2(NPROMA,NFLEVG,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_TENT_3(NPROMA,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_TENT_4(NPROMA,NGPBLKS,NSTART:NSTOP))

ALLOCATE(FKF_TENT(NPROMA,NFLEVG,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_TENQ(NPROMA,NFLEVG,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_TENU(NPROMA,NFLEVG,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_TENV(NPROMA,NFLEVG,NGPBLKS,NSTART:NSTOP))

ALLOCATE(FKF_SURF_SO(NPROMA,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_SURF_TH(NPROMA,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_SURF_CR(NPROMA,NGPBLKS,NSTART:NSTOP))
ALLOCATE(FKF_SURF_LR(NPROMA,NGPBLKS,NSTART:NSTOP))

ALLOCATE(VOL_SM_FG(NPROMA,NSLAY,NGPBLKS,NSTART:NSTOP,N_SEKF_CV+1))
ALLOCATE(T2M_FG(NPROMA,NGPBLKS,NSTART:NSTOP,N_SEKF_CV+1))
ALLOCATE(TD2M_FG(NPROMA,NGPBLKS,NSTART:NSTOP,N_SEKF_CV+1))

ALLOCATE(NOBS_SEKF_T(NPROMA,NGPBLKS))
ALLOCATE(NOBS_SEKF_H(NPROMA,NGPBLKS))

ALLOCATE(VSM_PERT_INC(3))

LUSEKF_REF = .TRUE.
LUSE_SLP_T = .TRUE.
LUSE_SLP_H = .TRUE.

!     ------------------------------------------------------------------
!*       2.    READ NAMELIST.
!              -------------

VSM_PERT_INC(1) = 0.00001
VSM_PERT_INC(2) = 0.00001
VSM_PERT_INC(3) = 0.00001

NOBS_SEKF_T_MAX = 2
NOBS_SEKF_H_MAX = 2

ALLOCATE(NOBSTIME_ANAL(NOBS_SEKF_T_MAX))
ALLOCATE(NOBS_TSTEP(NOBS_SEKF_T_MAX))

! Let us assume, 2m temperature and relative humidity analyses are
! always available at the same time ... the times will come from
! the corresponding namelist.

NOBSTIME_ANAL(1) = 1800
NOBSTIME_ANAL(2) = 0000
!NOBSTIME_ANAL(1) = 1230
!NOBSTIME_ANAL(2) = 1300

NOBS_TSTEP(1) = 0
NOBS_TSTEP(2) = 0

NREF_BLOCK = 5
NREF_GP = 17

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSEKF',1,ZHOOK_HANDLE)
END SUBROUTINE SUSEKF
