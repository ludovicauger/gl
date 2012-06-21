SUBROUTINE SM_EKF_MAIN(KL,KBLOCK,KSEKFCV,KSTART,KSTOP)

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMSEKF   ,ONLY : NOBS_SEKF_T, NOBS_SEKF_H, T2M_OBS, TD2M_OBS,&
 & VOL_SM_FG, VSM_FG_OBS_T, VSM_FG_OBS_H, T2M_FG_OBS_T,&
 & TD2M_FG_OBS_H, LUSE_SLP_T, LUSE_SLP_H, &
 & NREF_BLOCK, NREF_GP

#ifdef DOC

!**** *SM_EKF_MAIN*  - controls simplified extended KF analysis for soil moisture
! 

!     Input parameters.
!     -----------------

!     KL     :   Grid point index within NPROMA chunk
!     KBLOCK :   NPROMA chunk index
!     KSEKFCV:   Number of control variables
!     KSTART :   First model step
!     KSTOP  :   Last model step

!     Purpose.
!     --------
!     (1) Controls simplified extended KF analysis for soil moisture

!**   Interface.
!     ----------
!        *CALL* *SM_EKF_MAIN(...)

!        Explicit arguments :	   None
!        --------------------

!        Implicit arguments :      None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Drusch  *ECMWF*

!     Modifications.
!     --------------
!
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  ::  KBLOCK, KL, KSEKFCV, KSTART, KSTOP

INTEGER(KIND=JPIM)  ::  INUMOT         ! Number of 2m temperature observations
INTEGER(KIND=JPIM)  ::  INUMOH         ! Number of 2m relative humidity obs.

INTEGER(KIND=JPIM)  ::  IOBS           ! Total number of observations

REAL(KIND=JPRB)     ::  ZHOOK_HANDLE

INTEGER(KIND=JPIM), ALLOCATABLE  ::  IFLAG(:)   ! flagging for H operator calculation
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOBST(:)      ! 2 m temperature observations
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOBSH(:)      ! 2 m relative humidity observations
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOBS(:)       ! observation vector 
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMODT(:)      ! 2 m temperature first guess
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMODH(:)      ! 2 m relative humidity first guess
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMOD(:)       ! model first guess vector
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMBGT(:,:)  ! soil moisture first guess at T obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMBGH(:,:)  ! soil moisture first guess at rH obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPARBCVN(:,:) ! soil moisture first guess at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPERT(:,:)    ! temperature from perturbed runs at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPERH(:,:)    ! dewpoint temperature from perturbed runs at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMOD_G(:,:)   ! screen level param. from perturbed runs at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVARB(:)      ! soil moisture at the first time step
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVARB_END(:)  ! soil moisture at the last time step
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVARG(:)      ! perturbed soil moisture at the first time step
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVARG_END(:,:)! perturbed soil moisture at the last time step
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMGGT(:,:)  ! perturbed soil moisture at T obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMGGH(:,:)  ! perturbed soil moisture at H obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPARGCVN(:,:) ! perturbed soil moisture at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOCGR(:,:)    ! one-side finite difference for H approx.
REAL(KIND=JPRB), ALLOCATABLE  ::  ZBERR(:)      ! soil moisture model error Q
REAL(KIND=JPRB), ALLOCATABLE  ::  ZCANER(:,:)   ! Analysis error A
REAL(KIND=JPRB), ALLOCATABLE  ::  ZBACK(:,:)    ! Background error B
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOERR(:)      ! observation error
REAL(KIND=JPRB), ALLOCATABLE  ::  ZINC(:)       ! analysis increments

INTEGER(KIND=JPIM) ::  JJ, IK, IN, J1, J2
REAL(KIND=JPRB)    ::  ZMIN, ZGRAD, ZGRAD1

#include "sekf_magn_rh.intfb.h"
#include "sekf_backgerr.intfb.h"
#include "sekf_gain.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SM_EKF_MAIN',0,ZHOOK_HANDLE)

!*    1.0 Fill 'observation' vector
!*    -------------

INUMOT = NOBS_SEKF_T(KL,KBLOCK)
INUMOH = NOBS_SEKF_H(KL,KBLOCK)

IOBS = INUMOT + INUMOH

ALLOCATE(ZOBST(INUMOT))
ALLOCATE(ZOBSH(INUMOH))
ALLOCATE(ZOBS(IOBS))
ALLOCATE(IFLAG(IOBS))

ZOBST(:) = T2M_OBS(KL,KBLOCK,:)
ZOBSH(:) = TD2M_OBS(KL,KBLOCK,:)

! convert 'observed' dewpoint temperatures to relative humidity
! preliminary stuff for the EKF test ...

DO J1 = 1, INUMOH
 CALL SEKF_MAGN_RH(ZOBSH(J1),ZOBST(J1))
ENDDO

IK = 0
IF (LUSE_SLP_T .AND. INUMOT>0) THEN
 DO J1 = 1, INUMOT
   IK = IK + 1
   ZOBS(IK) = ZOBST(J1)
   IFLAG(IK) = 1
 ENDDO
ENDIF

IF (LUSE_SLP_H .AND. INUMOH>0) THEN
 DO J1 = 1, INUMOH
   IK = IK + 1
   ZOBS(IK) = ZOBSH(J1)
   IFLAG(IK) = 2
 ENDDO
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'SM_EKF_MAIN:'
  WRITE(NULOUT,*) 'Number of observations:', IOBS
  WRITE(NULOUT,'(6(1x,f12.7))') (ZOBS(JJ),JJ=1,IOBS)
ENDIF

!*    2.0 Fill model first guess vector
!*    ---------------------------------

ALLOCATE(ZMODT(INUMOT))
ALLOCATE(ZMODH(INUMOH))
ALLOCATE(ZMOD(IOBS))

ZMODT(:) = T2M_FG_OBS_T(KL,KBLOCK,:,1)
ZMODH(:) = TD2M_FG_OBS_H(KL,KBLOCK,:,1)

! convert first guess dewpoint temperatures to relative humidity
! preliminary stuff for the EKF test ...

DO J1 = 1, INUMOH
 CALL SEKF_MAGN_RH(ZMODH(J1),ZMODT(J1))
ENDDO

IK = 0
IF (LUSE_SLP_T .AND. INUMOT>0) THEN
 DO J1 = 1, INUMOT
   IK = IK + 1
   ZMOD(IK) = ZMODT(J1)
 ENDDO
ENDIF

IF (LUSE_SLP_H .AND. INUMOH>0) THEN
 DO J1 = 1, INUMOH
   IK = IK + 1
   ZMOD(IK) = ZMODH(J1)
 ENDDO
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'First guess values of screen level parameters ...'
  WRITE(NULOUT,'(6(1x,f12.7))') (ZMOD(JJ),JJ=1,IOBS)
ENDIF

!*    3.0 Process first guess soil moisture at observation times
!*    ----------------------------------------------------------

ALLOCATE(ZPARBCVN(IOBS,KSEKFCV))
ALLOCATE(ZVSMBGT(INUMOT,KSEKFCV))
ALLOCATE(ZVSMBGH(INUMOH,KSEKFCV))

IF (LUSE_SLP_T .AND. INUMOT>0) THEN
  DO J1 = 1, INUMOT
    DO J2 = 1, KSEKFCV
      ZVSMBGT(J1,J2) = VSM_FG_OBS_T(KL,J2,KBLOCK,J1,1)
    ENDDO
  ENDDO
ENDIF

IF (LUSE_SLP_H .AND. INUMOH>0) THEN
  DO J1 = 1, INUMOH
    DO J2 = 1, KSEKFCV
      ZVSMBGH(J1,J2) = VSM_FG_OBS_H(KL,J2,KBLOCK,J1,1)
    ENDDO
  ENDDO
ENDIF

IK = 0
IF (LUSE_SLP_T .AND. INUMOT>0) THEN
 DO J1 = 1, INUMOT
   IK = IK + 1
   ZPARBCVN(IK,:) = ZVSMBGT(J1,:)
 ENDDO
ENDIF

IF (LUSE_SLP_H .AND. INUMOH>0) THEN
 DO J1 = 1, INUMOH
   IK = IK + 1
   ZPARBCVN(IK,:) = ZVSMBGH(J1,:)
 ENDDO
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Soil moisture first guess at observation time.'
  WRITE(NULOUT,*) 'Dimension: IOBS * KVAR'
  DO J1 = 1, IOBS
   WRITE(NULOUT,'(3(1x,f12.7))') (ZPARBCVN(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
ENDIF

!*    4.0 Process model output (screen level param.) from the perturbed runs at obs. time 
!*    -----------------------------------------------------------------------------------

ALLOCATE(ZMOD_G(IOBS,KSEKFCV))
ALLOCATE(ZPERT(INUMOT,KSEKFCV))
ALLOCATE(ZPERH(INUMOH,KSEKFCV))

IF (LUSE_SLP_T .AND. INUMOT>0) THEN
  DO J1 = 1, INUMOT
    DO J2 = 1, KSEKFCV
      ZPERT(J1,J2) = T2M_FG_OBS_T(KL,KBLOCK,J1,J2+1)
    ENDDO
  ENDDO
ENDIF

IF (LUSE_SLP_H .AND. INUMOH>0) THEN
  DO J1 = 1, INUMOH
    DO J2 = 1, KSEKFCV
      ZPERH(J1,J2) = TD2M_FG_OBS_H(KL,KBLOCK,J1,J2+1)
      CALL SEKF_MAGN_RH(ZPERH(J1,J2),ZPERT(J1,J2))
    ENDDO
  ENDDO
ENDIF

IK = 0
IF (LUSE_SLP_T .AND. INUMOT>0) THEN
 DO J1 = 1, INUMOT
   IK = IK + 1
   ZMOD_G(IK,:) = ZPERT(J1,:)
 ENDDO
ENDIF

IF (LUSE_SLP_H .AND. INUMOH>0) THEN
 DO J1 = 1, INUMOH
   IK = IK + 1
   ZMOD_G(IK,:) = ZPERH(J1,:)
 ENDDO
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Perturbed screen level parameters at obs. time ...'
  WRITE(NULOUT,*) 'Dimension: IOBS * KVAR'
  DO J1 = 1, IOBS
   WRITE(NULOUT,'(3(1x,f12.7))') (ZMOD_G(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
ENDIF

!*    5.0 Store soil moisture first guess at first and last time steps
!*    -----------------------------------------------------------------------------------

ALLOCATE(ZVARB(KSEKFCV))
ALLOCATE(ZVARB_END(KSEKFCV))

DO J1 = 1, KSEKFCV
  ZVARB(J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTART,1)
  ZVARB_END(J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTOP-1,1)
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'SM at first time step (KVAR)'
  WRITE(NULOUT,*) (ZVARB(JJ),JJ=1,KSEKFCV)
  WRITE(NULOUT,*) 'SM at last time step (KVAR)'
  WRITE(NULOUT,*) (ZVARB_END(JJ),JJ=1,KSEKFCV)
ENDIF

!*    6.0 Store perturbed soil moisture at first and last time steps
!*    -----------------------------------------------------------------------------------

ALLOCATE(ZVARG(KSEKFCV))
ALLOCATE(ZVARG_END(KSEKFCV,KSEKFCV))

DO J1 = 1, KSEKFCV
  ZVARG(J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTART,J1+1)
ENDDO

DO J2 = 1, KSEKFCV
  DO J1 = 1, KSEKFCV
    ZVARG_END(J2,J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTOP-1,J2+1)
!    ZVARG_END(J2,J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTOP-1,J1+1)
  ENDDO
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Perturbed SM at first time step:'
  WRITE(NULOUT,*) 'Dimension KVAR'
  WRITE(NULOUT,*) (ZVARG(JJ),JJ=1,KSEKFCV)
  WRITE(NULOUT,*) 'Perturbed SM at last time step:', KSTOP
  WRITE(NULOUT,*) 'Dimension KVAR*KVAR'
  DO J1 = 1, KSEKFCV
    WRITE(NULOUT,*) (ZVARG_END(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
ENDIF

!*    7.0 Process perturbed soil moisture at observation times
!*    ----------------------------------------------------------

ALLOCATE(ZPARGCVN(IOBS,KSEKFCV))
ALLOCATE(ZVSMGGT(INUMOT,KSEKFCV))
ALLOCATE(ZVSMGGH(INUMOH,KSEKFCV))

IF (LUSE_SLP_T .AND. INUMOT>0) THEN
  DO J1 = 1, INUMOT
    DO J2 = 1, KSEKFCV
      ZVSMGGT(J1,J2) = VSM_FG_OBS_T(KL,J2,KBLOCK,J1,J2+1)
    ENDDO
  ENDDO
ENDIF

IF (LUSE_SLP_H .AND. INUMOH>0) THEN
  DO J1 = 1, INUMOT
    DO J2 = 1, KSEKFCV
      ZVSMGGH(J1,J2) = VSM_FG_OBS_H(KL,J2,KBLOCK,J1,J2+1)
    ENDDO
  ENDDO
ENDIF

IK = 0
IF (LUSE_SLP_T .AND. INUMOT>0) THEN
  DO J1 = 1, KSEKFCV
    IK = 0
    DO J2 = 1, INUMOT
      IK = IK + 1
      ZPARGCVN(J2,J1) = ZVSMGGT(J2,J1)
    ENDDO
  ENDDO
ENDIF

IF (LUSE_SLP_H .AND. INUMOH>0) THEN
  DO J1 = 1, KSEKFCV
    IN = IK
    DO J2 = 1, INUMOT
      IN = IN + 1
      ZPARGCVN(IN,J1) = ZVSMGGT(J2,J1)
    ENDDO
  ENDDO
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Perturbed soil moisture first guess at observation time.'
  WRITE(NULOUT,*) 'Dimension: IOBS * KVAR'
  DO J1 = 1, IOBS
    WRITE(NULOUT,'(3(1x,f12.7))') (ZPARGCVN(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
ENDIF

!*    8.0 Compute one side finite difference (H approximation)
!*    ----------------------------------------------------------

ALLOCATE(ZOCGR(IOBS,KSEKFCV))

ZMIN = 0.0
ZGRAD = 0.0
ZGRAD1 = 0.0

DO J1 = 1, IOBS
  DO J2 = 1, KSEKFCV
    IF (IFLAG(J1)==1) THEN
      ZGRAD1 = ZPARGCVN(J1,J2)-ZPARBCVN(J1,J2)
      IF (ZGRAD1==0.0) THEN
        WRITE(NULOUT,*) 'Temperature gradient in H computation is zero!'
        ZGRAD = 0.0
      ELSE
        ZGRAD = (ZMOD_G(J1,J2)-ZMOD(J1))/ZGRAD1
      ENDIF
      ZOCGR(J1,J2) = ZGRAD
    ENDIF
    IF (IFLAG(J1)==2) THEN
      ZGRAD1 = ZPARGCVN(J1,J2)-ZPARBCVN(J1,J2)
      IF (ZGRAD1==0.0) THEN
        WRITE(NULOUT,*) 'Humidity gradient in H computation is zero!'
        ZGRAD = 0.0
      ELSE
        ZGRAD = (ZMOD_G(J1,J2)-ZMOD(J1))/ZGRAD1
      ENDIF
      ZOCGR(J1,J2) = ZGRAD
    ENDIF
  ENDDO
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'One-side finite differences ... H'
  WRITE(NULOUT,*) 'Dimension: IOBS * KVAR'
  DO J1 = 1, IOBS
    WRITE(NULOUT,'(3(1x,f15.8))') (ZOCGR(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
ENDIF

!*    9.0 Compute the linerized state transition matrix M and
!*        propagate background error B from t=0 to t=end
!*    -------------------------------------------------------

ALLOCATE(ZBERR(KSEKFCV))
ALLOCATE(ZCANER(KSEKFCV,KSEKFCV))
ALLOCATE(ZBACK(KSEKFCV,KSEKFCV))

! Initializing model error and analysis error
! Changes needed for operational application !
! preset model error Q

ZBERR(1) = 0.005
ZBERR(2) = 0.005
ZBERR(3) = 0.005

! preset analysis error from the previous analysis
DO J1 = 1, KSEKFCV
  DO J2 = 1, KSEKFCV
    ZCANER(J1,J2) = 0.01
  ENDDO
ENDDO

CALL SEKF_BACKGERR(KL,KBLOCK,KSEKFCV,ZVARB,ZVARG,ZVARB_END,ZVARG_END,ZBERR,ZCANER)

ZBACK(:,:) = ZCANER(:,:)

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Background error at the end of the assimilation window:'
  WRITE(NULOUT,*) 'Dimension: KVAR * KVAR'
  DO J1 = 1, KSEKFCV
    WRITE(NULOUT,*) (ZBACK(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
ENDIF

!*   10.0 Set the observation error and compute Kalman Gain K
!*        and soil moisture increments
!*    -------------------------------------------------------

ALLOCATE(ZOERR(IOBS))
ALLOCATE(ZINC(KSEKFCV))

DO J1 = 1, IOBS
  IF (J1<=INUMOT) ZOERR(J1) = 4._JPRB
  IF (J1>INUMOT .AND. J1<=INUMOT+INUMOH) ZOERR(J1) = 100._JPRB
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Observation errors:'
  WRITE(NULOUT,'(6(1x,f12.7))') (ZOERR(JJ),JJ=1,IOBS)
ENDIF

CALL SEKF_GAIN(KL,KBLOCK,IOBS,KSEKFCV,ZOERR,ZBACK,ZOBS,ZMOD,ZOCGR,ZINC,ZCANER)

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Soil moisture increments:'
  WRITE(NULOUT,*) (ZINC(JJ),JJ=1,KSEKFCV)
ENDIF

!*    11.0 Deallocate SEKF arrays used locally
!*    -------------

DEALLOCATE(ZOBST)
DEALLOCATE(ZOBSH)
DEALLOCATE(ZOBS)
DEALLOCATE(ZMODT)
DEALLOCATE(ZMODH)
DEALLOCATE(ZMOD)
DEALLOCATE(ZPARBCVN)
DEALLOCATE(ZVSMBGT)
DEALLOCATE(ZVSMBGH)
DEALLOCATE(ZVARB)
DEALLOCATE(ZVARB_END)
DEALLOCATE(ZVARG)
DEALLOCATE(ZVARG_END)
DEALLOCATE(ZPARGCVN)
DEALLOCATE(ZVSMGGT)
DEALLOCATE(ZVSMGGH)
DEALLOCATE(ZOCGR)
DEALLOCATE(IFLAG)
DEALLOCATE(ZBERR)
DEALLOCATE(ZCANER)
DEALLOCATE(ZBACK)
DEALLOCATE(ZOERR)
DEALLOCATE(ZINC)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SM_EKF_MAIN',1,ZHOOK_HANDLE)

END SUBROUTINE SM_EKF_MAIN
