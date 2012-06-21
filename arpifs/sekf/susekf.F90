SUBROUTINE SUSEKF

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE YOMDIM    ,ONLY : NPROMA, NFLEVG, NGPBLKS
USE YOMCT0    ,ONLY : NSTART, NSTOP
USE YOMGEM    ,ONLY : NGPTOT
USE YOMLUN    ,ONLY : NULNAM, NULOUT

USE YOMSEKF   ,ONLY : N_SEKF_CV, N_SEKF_PT, NSLAY, FKF_TENT_1, &
 & FKF_TENT_2, FKF_TENT_3, FKF_TENT_4, FKF_TENT, FKF_TENQ, FKF_TENU, &
 & FKF_TENV, FKF_SURF_SO, FKF_SURF_TH, FKF_SURF_CR, FKF_SURF_LR, &
 & VOL_SM_FG, T2M_FG, TD2M_FG, &
 & VSM_PERT_INC, VSM_PERT_RES, LUSEKF_REF, LUSE_T2M, &
 & LUSE_RH2M, LUSE_ASCAT, NOBS_SCREEN, NOBS_SEKF_MAX, &
 & NSCREENTIME, NOBS_TSTEP, NANATIME, NANA_TSTEP, &
 & NSCREENDATE, NANADATE, &
 & VSM_ANAL_INC, SEKF_INC, SEKF_F, VSM_INC_L1, VSM_INC_L2, VSM_INC_L3, &
 & NREF_BLOCK, NREF_GP, SEKF_Q, &
 & SEKF_DEBUG_3D, SEKF_DEBUG, &
 & SEKF_A, SEKF_B, SEKF_G, SEKF_J, NANAL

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
!        Original : 2007-07-05
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
#include "suanct.intfb.h"

#include "namsekf.h"

!     ------------------------------------------------------------------
!*       1.    SET DEFAULTS.
!              ------------

!*        set-up analysis constants

IF (LHOOK) CALL DR_HOOK('SUSEKF',0,ZHOOK_HANDLE)

CALL SUANCT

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

ALLOCATE(VSM_PERT_RES(2))

ALLOCATE(VSM_INC_L1(NPROMA,NGPBLKS))
ALLOCATE(VSM_INC_L2(NPROMA,NGPBLKS))
ALLOCATE(VSM_INC_L3(NPROMA,NGPBLKS))
ALLOCATE(SEKF_Q(NGPTOT,1,1))
ALLOCATE(SEKF_DEBUG_3D(NGPTOT,18,1))
ALLOCATE(SEKF_DEBUG(18))

!     ------------------------------------------------------------------
!*       2.    READ NAMELIST.
!              -------------

CALL POSNAM(NULNAM,'NAMSEKF')
READ(NULNAM,NAMSEKF)

WRITE(NULOUT,*) '-------------------------------'
WRITE(NULOUT,*) 'SUSEKF: Namelist read:'
WRITE(NULOUT,*) '-------------------------------'
WRITE(NULOUT,*) '                               '
WRITE(NULOUT,*) 'SUSEKF: Logical Switches'
WRITE(NULOUT,*) 'LUSE_T2M:', LUSE_T2M
WRITE(NULOUT,*) 'LUSE_RH2M:', LUSE_RH2M
WRITE(NULOUT,*) 'LUSE_ASCAT:', LUSE_ASCAT
WRITE(NULOUT,*) '                               '
WRITE(NULOUT,*) 'SUSEKF: Variables'
WRITE(NULOUT,*) 'N_SEKF_CV:', N_SEKF_CV
WRITE(NULOUT,*) 'NSLAY:', NSLAY
WRITE(NULOUT,*) 'NOBS_SCREEN:', NOBS_SCREEN
WRITE(NULOUT,*) 'NANAL:', NANAL
WRITE(NULOUT,*) 'NSCREENTIME:', NSCREENTIME
WRITE(NULOUT,*) 'NANATIME:', NANATIME
WRITE(NULOUT,*) 'NSCREENDATE:', NSCREENDATE
WRITE(NULOUT,*) 'NANADATE:', NANADATE
WRITE(NULOUT,*) '                               '
WRITE(NULOUT,*) 'VSM_PERT_INC:', VSM_PERT_INC

VSM_PERT_RES(1) = 1.0
VSM_PERT_RES(2) = 10.0
N_SEKF_PT = 0

WRITE(NULOUT,*) '-------------------------------'
WRITE(NULOUT,*) 'SUSEKF: Hardcoded'
WRITE(NULOUT,*) '-------------------------------'
WRITE(NULOUT,*) '                               '
WRITE(NULOUT,*) 'SUSEKF: H-Checks'
WRITE(NULOUT,*) 'VSM_PERT_RES(1) / Temperature:', VSM_PERT_RES(1)
WRITE(NULOUT,*) 'VSM_PERT_RES(2) / Relative Hum.:', VSM_PERT_RES(2)
WRITE(NULOUT,*) 'SUSEKF: Initialized values'
WRITE(NULOUT,*) 'N_SEKF_PT:', N_SEKF_PT

!     ------------------------------------------------------------------
!*       3.    Consistency checks for SEKF set up
!              -----------------------------------
IF (N_SEKF_CV==0) THEN
  LUSEKF_REF=.FALSE.
  WRITE(NULOUT,*) '---------------------------------------------'
  WRITE(NULOUT,*) 'N_SEKF_CV equals 0, no analysis will be performed:'
  WRITE(NULOUT,*) 'LUSEKF_REF set to false ... analysis returns 0 increments'
  WRITE(NULOUT,*) '---------------------------------------------'
ENDIF
IF (NSLAY > N_SEKF_CV) THEN
  NSLAY = N_SEKF_CV
  WRITE(NULOUT,*) '---------------------------------------------'
  WRITE(NULOUT,*) 'NSLAY larger than N_SEKF_CV:'
  WRITE(NULOUT,*) 'NSLAY set equal N_SEKF_CV'
  WRITE(NULOUT,*) '---------------------------------------------'
ENDIF

!     ------------------------------------------------------------------
!*       4.    Consistency checks for observations
!              -----------------------------------

IF (LUSE_T2M.EQV..TRUE. .AND. LUSE_RH2M.EQV..TRUE.) THEN
  NOBS_SEKF_MAX = NOBS_SCREEN * 2
ELSEIF ((LUSE_T2M.EQV..TRUE. .AND. LUSE_RH2M.EQV..FALSE.) .OR. &
       & (LUSE_T2M.EQV..FALSE. .AND. LUSE_RH2M.EQV..TRUE.)) THEN
  NOBS_SEKF_MAX = NOBS_SCREEN
ELSEIF (LUSE_T2M.EQV..FALSE. .AND. LUSE_RH2M.EQV..FALSE.) THEN
  NOBS_SEKF_MAX = 0
ENDIF

IF (LUSE_ASCAT) THEN
  NOBS_SEKF_MAX = NOBS_SEKF_MAX + 15
ENDIF

WRITE(NULOUT,*) 'SUSEKF: Dimensions'
WRITE(NULOUT,*) 'NOBS_SEKF_MAX:', NOBS_SEKF_MAX

IF (NOBS_SEKF_MAX==0) THEN

  LUSEKF_REF=.FALSE.
  WRITE(NULOUT,*) '---------------------------------------------'
  WRITE(NULOUT,*) 'SUSEKF: Number of observations for SEKF is 0!'
  WRITE(NULOUT,*) 'LUSEKF_REF set to false ... analysis returns 0 increments'
  WRITE(NULOUT,*) '---------------------------------------------'

ELSEIF (NOBS_SEKF_MAX>0) THEN

  ALLOCATE(NOBS_TSTEP(NOBS_SCREEN))
  ALLOCATE(NANA_TSTEP(NANAL))

  ALLOCATE(SEKF_A(NGPTOT,N_SEKF_CV*N_SEKF_CV,1))
  ALLOCATE(SEKF_B(NGPTOT,N_SEKF_CV*N_SEKF_CV,1))
  ALLOCATE(SEKF_G(NGPTOT,N_SEKF_CV*NOBS_SEKF_MAX,1))
  ALLOCATE(SEKF_J(NGPTOT,NOBS_SEKF_MAX*N_SEKF_CV,1))
  ALLOCATE(SEKF_F(NGPTOT,NSLAY*NANAL,1))

  NREF_BLOCK = 45
  NREF_GP = 16

ENDIF

ALLOCATE(VOL_SM_FG(NPROMA,NSLAY,NGPBLKS,NSTART:NSTOP,N_SEKF_CV+1))
ALLOCATE(VSM_ANAL_INC(NSLAY))
ALLOCATE(SEKF_INC(NGPTOT,NSLAY,1))

ALLOCATE(T2M_FG(NPROMA,NGPBLKS,NSTART:NSTOP,N_SEKF_CV+1))
ALLOCATE(TD2M_FG(NPROMA,NGPBLKS,NSTART:NSTOP,N_SEKF_CV+1))

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSEKF',1,ZHOOK_HANDLE)
END SUBROUTINE SUSEKF
