SUBROUTINE SM_EKF_MAIN(KL,KBLOCK,KSEKFCV,KSTART,KSTOP,&
                    &  KSEKFQ,ZINC,ZDEBUG, &
                    &  ZKGAIN,ZBACK,ZCANER,ZOCGR,ZMOD_ANA)

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMSEKF   ,ONLY : NOBS_SCREEN, NANAL, NANATIME, &
 & NOBS_SEKF_MAX, T2M_OBS, TD2M_OBS, VOL_SM_FG, &
 & T2M_FG, TD2M_FG, &
 & LUSE_T2M, LUSE_RH2M, LUSE_ASCAT,&
 & NREF_BLOCK, NREF_GP, &
 & YLASCATOBS, NOBS_ASCAT, NOBS_ASCAT_TOT, NOBS_TSTEP, NANA_TSTEP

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

!     Output parameters.
!     ------------------

!     KSEKFQ   : Quality flag for the analysis
!     ZDEBUG   : Output fields for debugging
!     ZINC     : Soil moisture analysis increment
!     ZKGAIN   : Kalman Gain
!     ZOCGR    : one-side finite difference for H approx.
!     ZCANER   : Analysis error A
!     ZBACK    : Background error B
!     ZMOD_ANA : Analysed soil moisture at NANATIME

!     Purpose.
!     --------
!     (1) Controls simplified extended KF analysis for soil moisture

!**   Interface.
!     ----------
!        *CALL* *SM_EKF_MAIN(...)

!        Explicit arguments :      None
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

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  ::  KBLOCK, KL, KSEKFCV, KSTART, KSTOP
INTEGER(KIND=JPIM),INTENT(OUT) ::  KSEKFQ
REAL(KIND=JPRB),INTENT(OUT)    ::  ZINC(KSEKFCV)
REAL(KIND=JPRB),INTENT(OUT)    ::  ZDEBUG(18)
REAL(KIND=JPRB),INTENT(OUT)    ::  ZKGAIN(KSEKFCV,NOBS_SEKF_MAX)
REAL(KIND=JPRB),INTENT(OUT)    ::  ZOCGR(NOBS_SEKF_MAX,KSEKFCV)
REAL(KIND=JPRB),INTENT(OUT)    ::  ZCANER(KSEKFCV,KSEKFCV)
REAL(KIND=JPRB),INTENT(OUT)    ::  ZBACK(KSEKFCV,KSEKFCV)
REAL(KIND=JPRB),INTENT(OUT)    ::  ZMOD_ANA(NANAL,KSEKFCV)

INTEGER(KIND=JPIM)  ::  INUMOT         ! Number of 2m temperature observations
INTEGER(KIND=JPIM)  ::  INUMOH         ! Number of 2m relative humidity obs.
INTEGER(KIND=JPIM)  ::  INUM_ASCAT     ! Number of ASCAT observations

INTEGER(KIND=JPIM)  ::  IOBS           ! Total number of observations

REAL(KIND=JPRB)     ::  ZHOOK_HANDLE

INTEGER(KIND=JPIM), ALLOCATABLE  ::  IFLAG(:)   ! flagging for H operator calculation
INTEGER(KIND=JPIM), ALLOCATABLE  ::  IOBSA_TSTEP(:)! ASCAT observation times

REAL(KIND=JPRB), ALLOCATABLE  ::  ZOBST(:)      ! 2 m temperature observations
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOBSH(:)      ! 2 m relative humidity observations
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOBSA(:)      ! ASCAT observations
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOBS(:)       ! observation vector 
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMODT(:)      ! 2 m temperature first guess
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMODH(:)      ! 2 m relative humidity first guess
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMODA(:)      ! ASCAT soil moisture first guess
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMOD(:)       ! model first guess vector
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMBGT(:,:)  ! soil moisture first guess at T obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMBGH(:,:)  ! soil moisture first guess at rH obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMBGA(:,:)  ! soil moisture first guess at ASCAT obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPARBCVN(:,:) ! soil moisture first guess at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPERT(:,:)    ! temperature from perturbed runs at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPERH(:,:)    ! relative humidity from perturbed runs at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPERA(:,:)    ! soil moisture layer 1 from perturbed runs at ASCAT obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZMOD_G(:,:)   ! screen level param. from perturbed runs at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVARB(:)      ! soil moisture at the first time step
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVARB_END(:)  ! soil moisture at the last time step
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVARG(:)      ! perturbed soil moisture at the first time step
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVARG_END(:,:)! perturbed soil moisture at the last time step
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMGGT(:,:)  ! perturbed soil moisture at T obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMGGH(:,:)  ! perturbed soil moisture at H obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZVSMGGA(:,:)  ! perturbed soil moisture at H obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZPARGCVN(:,:) ! perturbed soil moisture at obs. time
REAL(KIND=JPRB), ALLOCATABLE  ::  ZBERR(:)      ! soil moisture model error Q
REAL(KIND=JPRB), ALLOCATABLE  ::  ZOERR(:)      ! observation error

INTEGER(KIND=JPIM) ::  JJ, IK, IN, J1, J2, INFO, ICHECK_J, JCOUNT
INTEGER(KIND=JPIM) ::  JOBSTIM, I_TSTEP
REAL(KIND=JPRB)    ::  ZMIN, ZGRAD, ZGRAD1, ZCHECK_J, ZFGDEP, ZEPS
REAL(KIND=JPRB)    ::  ZMOD_BGA(NANAL,KSEKFCV)

#include "sekf_magn_rh.intfb.h"
!#include "sekf_backgerr.intfb.h"
#include "sekf_gain.intfb.h"
#include "sekf_costf.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SM_EKF_MAIN',0,ZHOOK_HANDLE)

!*    0.0 Initialize quality flag
!*    ---------------------------

KSEKFQ = 0
ZINC(:) = 0._JPRB
ZDEBUG(:) = 0._JPRB

INUMOT = 0
INUMOH = 0
INUM_ASCAT = 0

ZEPS=100._JPRB*tiny(1._JPRB)

!*    1.0 Observation vector Y
!*    -----------------------------

!*    1.1 Screen observations
!*    -----------------------

IF (LUSE_T2M) THEN
  INUMOT = NOBS_SCREEN
  ALLOCATE(ZOBST(INUMOT))
  ZOBST(:) = 0._JPRB
  ZOBST(:) = T2M_OBS(KL,KBLOCK,:)
  IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
    WRITE(NULOUT,*) 'DEBUG1: T2M_OBS(KL,KBLOCK,:)', ZOBST(:)
  ENDIF
ENDIF

IF (LUSE_RH2M) THEN
  INUMOH = NOBS_SCREEN
  ALLOCATE(ZOBSH(INUMOH))
  ZOBSH(:) = 0._JPRB
  ZOBSH(:) = TD2M_OBS(KL,KBLOCK,:)
  IF (.NOT.LUSE_T2M) THEN
    ALLOCATE(ZOBST(INUMOH))
    ZOBST(:) = 0._JPRB
    ZOBST(:) = T2M_OBS(KL,KBLOCK,:)
  ENDIF
  DO J1 = 1, INUMOH
 CALL SEKF_MAGN_RH(ZOBSH(J1),ZOBST(J1))
  ENDDO
ENDIF

IF (LUSE_ASCAT) THEN
  INUM_ASCAT = NOBS_ASCAT(KL,KBLOCK)
  IF (INUM_ASCAT>=0) THEN
    ALLOCATE(ZOBSA(INUM_ASCAT))
    ALLOCATE(IOBSA_TSTEP(INUM_ASCAT))
    ZOBSA(:) = 0._JPRB
    JCOUNT = 0
    DO J1 = 1, NOBS_ASCAT_TOT
      IF ((YLASCATOBS(J1)%IPROMA==KL) .AND. (YLASCATOBS(J1)%IGPBLCK==KBLOCK)) THEN
        JCOUNT = JCOUNT + 1
        ZOBSA(JCOUNT) = YLASCATOBS(J1)%ZOBS
        IOBSA_TSTEP(JCOUNT) = YLASCATOBS(J1)%ISTEP
      ENDIF
    ENDDO
  ENDIF
  IF (INUM_ASCAT/=JCOUNT) THEN
    WRITE(NULOUT,*) 'ERROR: JCOUNT not equal INUM_ASCAT'
  ENDIF
ENDIF

IOBS = INUMOT + INUMOH + INUM_ASCAT

!*    1.1 Combine observations
!*    -----------------------

ALLOCATE(ZOBS(IOBS))
ALLOCATE(IFLAG(IOBS))

ZOBS(:) = 0._JPRB
IFLAG(:) = 0

IK = 0
IF (LUSE_T2M .AND. INUMOT>0) THEN
 DO J1 = 1, INUMOT
   IK = IK + 1
   ZOBS(IK) = ZOBST(J1)
   IFLAG(IK) = 1
 ENDDO
ENDIF

IF (LUSE_RH2M .AND. INUMOH>0) THEN
 DO J1 = 1, INUMOH
   IK = IK + 1
   ZOBS(IK) = ZOBSH(J1)
   IFLAG(IK) = 2
 ENDDO
ENDIF

IF (LUSE_ASCAT .AND. INUM_ASCAT>0) THEN
 DO J1 = 1, INUM_ASCAT
   IK = IK + 1
   ZOBS(IK) = ZOBSA(J1)
   IFLAG(IK) = 3
 ENDDO
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'SM_EKF_MAIN:'
  WRITE(NULOUT,*) 'Number of observations:', IOBS
  DO J1 = 1, IOBS
    WRITE(NULOUT,'(1x,f12.7)') ZOBS(J1)
  ENDDO
ENDIF

IF (IOBS == 0) THEN
  KSEKFQ = 1
  ZINC(:) = 0._JPRB
  GOTO 666
ENDIF

IF (INUMOH==2 .AND. INUMOT==2) THEN
  DO JJ = 1, INUMOH + INUMOT
    ZDEBUG(JJ) = ZOBS(JJ)
  ENDDO
ENDIF

!*    2.0 Model first guess vector Xb
!*    ---------------------------------

ALLOCATE(ZMOD(IOBS))
ZMOD(:) = 0._JPRB

IK = 0
IF (LUSE_T2M .AND. INUMOT>0) THEN
  ALLOCATE(ZMODT(INUMOT))
  ZMODT(:) = 0._JPRB
  DO JOBSTIM = 1, NOBS_SCREEN
    I_TSTEP = NOBS_TSTEP(JOBSTIM)
    ZMODT(JOBSTIM) = T2M_FG(KL,KBLOCK,I_TSTEP,1)
    IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
      WRITE(NULOUT,*) 'DEBUG2: T2M_FG(KL,KBLOCK,I_TSTEP,1)', ZMODT(JOBSTIM)
    ENDIF
!   ZMODT(:) = T2M_FG_OBS_S(KL,KBLOCK,:,1)
  ENDDO
  DO J1 = 1, INUMOT
    IK = IK + 1
    ZMOD(IK) = ZMODT(J1)
  ENDDO
ENDIF

IF (LUSE_RH2M .AND. INUMOH>0) THEN
  ALLOCATE(ZMODH(INUMOH))
  ZMODH(:) = 0._JPRB
  DO JOBSTIM = 1, NOBS_SCREEN
    I_TSTEP = NOBS_TSTEP(JOBSTIM)
    ZMODH(JOBSTIM) = TD2M_FG(KL,KBLOCK,I_TSTEP,1)
!   ZMODH(:) = TD2M_FG_OBS_S(KL,KBLOCK,:,1)
  ENDDO
  IF (.NOT.LUSE_T2M) THEN
    ALLOCATE(ZMODT(INUMOT))
    ZMODT(:) = 0._JPRB
    DO JOBSTIM = 1, NOBS_SCREEN
      I_TSTEP = NOBS_TSTEP(JOBSTIM)
      ZMODT(:) = T2M_FG(KL,KBLOCK,I_TSTEP,1)
    ENDDO
!    ZMODT(:) = T2M_FG_OBS_S(KL,KBLOCK,:,1)
  ENDIF
  DO J1 = 1, INUMOH
    CALL SEKF_MAGN_RH(ZMODH(J1),ZMODT(J1))
    IK = IK + 1
    ZMOD(IK) = ZMODH(J1)
  ENDDO
ENDIF

IF (LUSE_ASCAT .AND. INUM_ASCAT>=0) THEN
  ALLOCATE(ZMODA(INUM_ASCAT))
  ZMODA(:) = 0._JPRB
  DO J1 = 1, INUM_ASCAT
    ZMODA(J1) = VOL_SM_FG(KL,1,KBLOCK,IOBSA_TSTEP(J1),1)
  ENDDO
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'SM_EKF_MAIN:'
  WRITE(NULOUT,*) 'model first guess:', IOBS
  DO J1 = 1, IOBS
    WRITE(NULOUT,'(x,f12.7)') ZMOD(J1)
  ENDDO
ENDIF

IF (INUMOH==2 .AND. INUMOT==2) THEN
  DO JJ = 1, INUMOH + INUMOT
    ZDEBUG(JJ+INUMOH+INUMOT) = ZMOD(JJ)
  ENDDO
ENDIF

!*    2.1 Quality check on first guess departures
!*    ----------------------------------------------------------

IK = 0
IF (LUSE_T2M .AND. INUMOT>0) THEN
 DO J1 = 1, INUMOT
   IK = IK + 1
    ZFGDEP = ABS(ZMOD(IK) - ZOBS(IK))
    IF(ZFGDEP > 5.) THEN
      KSEKFQ = 2
      ZINC(:) = 0._JPRB
      GOTO 666
    ENDIF
 ENDDO
ENDIF

IF (LUSE_RH2M .AND. INUMOH>0) THEN
 DO J1 = 1, INUMOH
   IK = IK + 1
    ZFGDEP = ABS(ZMOD(IK) - ZOBS(IK))
    IF(ZFGDEP > 20.) THEN
      KSEKFQ = 3
      ZINC(:) = 0._JPRB
      GOTO 666
    ENDIF
 ENDDO
ENDIF

IF (LUSE_ASCAT .AND. INUM_ASCAT>0) THEN
  DO J1 = 1, INUM_ASCAT
    IK = IK + 1
    ZFGDEP = ABS(ZMOD(IK) - ZOBS(IK))
    IF(ZFGDEP > 0.05) THEN
      KSEKFQ = 4
      ZINC(:) = 0._JPRB
      GOTO 666
    ENDIF
  ENDDO
ENDIF

!*    3.0 Process first guess soil moisture at observation times
!*    ----------------------------------------------------------

ALLOCATE(ZPARBCVN(IOBS,KSEKFCV))
ZPARBCVN(:,:) = 0._JPRB

IF (LUSE_T2M .AND. INUMOT>0) THEN
  ALLOCATE(ZVSMBGT(INUMOT,KSEKFCV))
  ZVSMBGT(:,:) = 0._JPRB
  DO J1 = 1, NOBS_SCREEN
    I_TSTEP = NOBS_TSTEP(J1)
    ZDEBUG(12+J1) = VOL_SM_FG(KL,1,KBLOCK,I_TSTEP,2)
!  DO J1 = 1, INUMOT
    DO J2 = 1, KSEKFCV
      ZVSMBGT(J1,J2) = VOL_SM_FG(KL,J2,KBLOCK,I_TSTEP,1)
!     ZVSMBGT(J1,J2) = VSM_FG_OBS_S(KL,J2,KBLOCK,J1,1)
    ENDDO
  ENDDO
ENDIF

ZDEBUG(11) = ZVSMBGT(1,1)
ZDEBUG(12) = ZVSMBGT(2,1)

IF (LUSE_RH2M .AND. INUMOH>0) THEN
  ALLOCATE(ZVSMBGH(INUMOH,KSEKFCV))
  ZVSMBGH(:,:) = 0._JPRB
  DO J1 = 1, NOBS_SCREEN
    I_TSTEP = NOBS_TSTEP(J1)
!  DO J1 = 1, INUMOH
    DO J2 = 1, KSEKFCV
      ZVSMBGH(J1,J2) = VOL_SM_FG(KL,J2,KBLOCK,I_TSTEP,1)
!     ZVSMBGH(J1,J2) = VSM_FG_OBS_S(KL,J2,KBLOCK,J1,1)
    ENDDO
  ENDDO
ENDIF

IF (LUSE_ASCAT .AND. INUM_ASCAT>0) THEN
  ALLOCATE(ZVSMBGA(INUM_ASCAT,KSEKFCV))
  ZVSMBGA(:,:) = 0._JPRB
  DO J1 = 1, INUM_ASCAT
    DO J2 = 1, KSEKFCV
      ZVSMBGA(J1,J2) = VOL_SM_FG(KL,J2,KBLOCK,IOBSA_TSTEP(J1),1)
    ENDDO
  ENDDO
ENDIF

IK = 0
IF (LUSE_T2M .AND. INUMOT>0) THEN
 DO J1 = 1, INUMOT
   IK = IK + 1
   ZPARBCVN(IK,:) = ZVSMBGT(J1,:)
 ENDDO
ENDIF

IF (LUSE_RH2M .AND. INUMOH>0) THEN
 DO J1 = 1, INUMOH
   IK = IK + 1
   ZPARBCVN(IK,:) = ZVSMBGH(J1,:)
 ENDDO
ENDIF

IF (LUSE_ASCAT .AND. INUM_ASCAT>0) THEN
 DO J1 = 1, INUM_ASCAT
   IK = IK + 1
   ZPARBCVN(IK,:) = ZVSMBGA(J1,:)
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
ZMOD_G(:,:) = 0._JPRB

IF (LUSE_T2M .AND. INUMOT>0) THEN
  ALLOCATE(ZPERT(INUMOT,KSEKFCV))
  ZPERT(:,:) = 0._JPRB
  DO J1 = 1, NOBS_SCREEN
    I_TSTEP = NOBS_TSTEP(J1)
!  DO J1 = 1, INUMOT
    DO J2 = 1, KSEKFCV
       ZPERT(J1,J2) = T2M_FG(KL,KBLOCK,I_TSTEP,J2+1)
!      ZPERT(J1,J2) = T2M_FG_OBS_S(KL,KBLOCK,J1,J2+1)
    ENDDO
  ENDDO
ENDIF

ZDEBUG(15) = ZPERT(1,1)
ZDEBUG(16) = ZPERT(2,1)

IF (LUSE_RH2M .AND. INUMOH>0) THEN
  ALLOCATE(ZPERH(INUMOH,KSEKFCV))
  ZPERH(:,:) = 0._JPRB
  IF (.NOT. LUSE_T2M) THEN
    ALLOCATE(ZPERT(INUMOT,KSEKFCV))
    ZPERT(:,:) = 0._JPRB
    DO J1 = 1, NOBS_SCREEN
      I_TSTEP = NOBS_TSTEP(J1)
    DO J2 = 1, KSEKFCV
        ZPERT(J1,J2) = T2M_FG(KL,KBLOCK,I_TSTEP,J2+1)
      ENDDO
    ENDDO
  ENDIF
  DO J1 = 1, NOBS_SCREEN
    I_TSTEP = NOBS_TSTEP(J1)
!  DO J1 = 1, INUMOH
    DO J2 = 1, KSEKFCV
      ZPERH(J1,J2) = TD2M_FG(KL,KBLOCK,I_TSTEP,J2+1)
!      ZPERH(J1,J2) = TD2M_FG_OBS_S(KL,KBLOCK,J1,J2+1)
      CALL SEKF_MAGN_RH(ZPERH(J1,J2),ZPERT(J1,J2))
    ENDDO
  ENDDO
ENDIF

ZDEBUG(17) = ZPERH(1,1)
ZDEBUG(18) = ZPERH(2,1)

IF (LUSE_ASCAT .AND. INUM_ASCAT>0) THEN
  ALLOCATE(ZPERA(INUM_ASCAT,KSEKFCV))
  ZPERA(:,:) = 0._JPRB
  DO J1 = 1, INUM_ASCAT
    DO J2 = 1, KSEKFCV
      ZPERA(J1,J2) = VOL_SM_FG(KL,1,KBLOCK,IOBSA_TSTEP(J1),J2+1)
    ENDDO
  ENDDO
ENDIF

IK = 0
IF (LUSE_T2M .AND. INUMOT>0) THEN
 DO J1 = 1, INUMOT
   IK = IK + 1
   ZMOD_G(IK,:) = ZPERT(J1,:)
 ENDDO
ENDIF

IF (LUSE_RH2M .AND. INUMOH>0) THEN
 DO J1 = 1, INUMOH
   IK = IK + 1
   ZMOD_G(IK,:) = ZPERH(J1,:)
 ENDDO
ENDIF

IF (LUSE_ASCAT .AND. INUM_ASCAT>0) THEN
 DO J1 = 1, INUM_ASCAT
   IK = IK + 1
   ZMOD_G(IK,:) = ZPERA(J1,:)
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

ZVARB(:) = 0._JPRB
ZVARB_END(:) = 0._JPRB

DO J1 = 1, KSEKFCV
  ZVARB(J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTART,1)
  ZVARB_END(J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTOP-1,1)
ENDDO

ZDEBUG(9) = ZVARB(1)
ZDEBUG(10)= ZVARB_END(1)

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

ZVARG(:) = 0._JPRB
ZVARG_END(:,:) = 0._JPRB

DO J1 = 1, KSEKFCV
  ZVARG(J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTART,J1+1)
ENDDO

DO J2 = 1, KSEKFCV
  DO J1 = 1, KSEKFCV
    ZVARG_END(J2,J1) = VOL_SM_FG(KL,J1,KBLOCK,KSTOP-1,J2+1)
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
ZPARGCVN(:,:) = 0._JPRB

IF (LUSE_T2M .AND. INUMOT>0) THEN
  ALLOCATE(ZVSMGGT(INUMOT,KSEKFCV))
  ZVSMGGT(:,:) = 0._JPRB
  DO J1 = 1, NOBS_SCREEN
    I_TSTEP = NOBS_TSTEP(J1)
!  DO J1 = 1, INUMOT
    DO J2 = 1, KSEKFCV
      ZVSMGGT(J1,J2) = VOL_SM_FG(KL,J2,KBLOCK,I_TSTEP,J2+1)
!      ZVSMGGT(J1,J2) = VSM_FG_OBS_S(KL,J2,KBLOCK,J1,J2+1)
    ENDDO
  ENDDO
ENDIF

IF (LUSE_RH2M .AND. INUMOH>0) THEN
  ALLOCATE(ZVSMGGH(INUMOH,KSEKFCV))
  ZVSMGGH(:,:) = 0._JPRB
  DO J1 = 1, NOBS_SCREEN
    I_TSTEP = NOBS_TSTEP(J1)
!  DO J1 = 1, INUMOH
    DO J2 = 1, KSEKFCV
      ZVSMGGH(J1,J2) = VOL_SM_FG(KL,J2,KBLOCK,I_TSTEP,J2+1)
!      ZVSMGGH(J1,J2) = VSM_FG_OBS_S(KL,J2,KBLOCK,J1,J2+1)
    ENDDO
  ENDDO
ENDIF

IF (LUSE_ASCAT .AND. INUM_ASCAT>0) THEN
  ALLOCATE(ZVSMGGA(INUM_ASCAT,KSEKFCV))
  ZVSMGGA(:,:) = 0._JPRB
  DO J1 = 1, INUM_ASCAT
    DO J2 = 1, KSEKFCV
      ZVSMGGA(J1,J2) = VOL_SM_FG(KL,J2,KBLOCK,IOBSA_TSTEP(J1),J2+1)
    ENDDO
  ENDDO
ENDIF

IK = 0
IF (LUSE_T2M .AND. INUMOT>0) THEN
  DO J1 = 1, INUMOT
      IK = IK + 1
    ZPARGCVN(IK,:) = ZVSMGGT(J1,:)
    ENDDO
ENDIF

IF (LUSE_RH2M .AND. INUMOH>0) THEN
  DO J1 = 1, INUMOH
    IK = IK + 1
    ZPARGCVN(IK,:) = ZVSMGGH(J1,:)
  ENDDO
ENDIF

IF (LUSE_ASCAT .AND. INUM_ASCAT>0) THEN
  DO J1 = 1, INUM_ASCAT
    IK = IK + 1
    ZPARGCVN(IK,:) = ZVSMGGA(J1,:)
  ENDDO
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Perturbed soil moisture first guess at observation time.'
  WRITE(NULOUT,*) 'Dimension: IOBS * KVAR'
  DO J1 = 1, IOBS
    WRITE(NULOUT,'(3(1x,f12.7))') (ZPARGCVN(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
CALL FLUSH(NULOUT)

ENDIF

!*    8.0 Compute one side finite difference (H approximation)
!*    ----------------------------------------------------------

ZOCGR(:,:) = 0._JPRB
ZMIN = 0._JPRB
ZGRAD = 0._JPRB
ZGRAD1 = 0._JPRB

DO J1 = 1, IOBS
  DO J2 = 1, KSEKFCV
    IF (IFLAG(J1)==1) THEN
      ZGRAD1 = ZPARGCVN(J1,J2)-ZPARBCVN(J1,J2)
      IF (ABS(ZGRAD1) < ZEPS) THEN
        WRITE(NULOUT,*) 'Temperature gradient in H computation is zero!'
        ZGRAD = 0.0_JPRB
      ELSE
        ZGRAD = (ZMOD_G(J1,J2)-ZMOD(J1))/ZGRAD1
      ENDIF
      ZOCGR(J1,J2) = ZGRAD
    ENDIF
    IF (IFLAG(J1)==2) THEN
      ZGRAD1 = ZPARGCVN(J1,J2)-ZPARBCVN(J1,J2)
      IF (ABS(ZGRAD1) < ZEPS) THEN
        WRITE(NULOUT,*) 'Humidity gradient in H computation is zero!'
        ZGRAD = 0.0_JPRB
      ELSE
        ZGRAD = (ZMOD_G(J1,J2)-ZMOD(J1))/ZGRAD1
      ENDIF
      ZOCGR(J1,J2) = ZGRAD
    ENDIF
    IF (IFLAG(J1)==3) THEN
      ZGRAD1 = ZPARGCVN(J1,J2)-ZPARBCVN(J1,J2)
      IF (ABS(ZGRAD1) < ZEPS) THEN
        WRITE(NULOUT,*) 'Soil moisture gradient in H computation is zero!'
        ZGRAD = 0.0_JPRB
      ELSE
        ZGRAD = (ZMOD_G(J1,J2)-ZMOD(J1))/ZGRAD1
      ENDIF
      ZOCGR(J1,J2) = ZGRAD
    ENDIF
  ENDDO
ENDDO

!*    8.1 Check the Jacobians ....
!*    ----------------------------------------------------------

ICHECK_J = 0

DO J1 = 1, IOBS
  DO J2 = 1, KSEKFCV
    IF (IFLAG(J1)==1) THEN
      ZCHECK_J = 1000.
      IF (ABS(ZOCGR(J1,J2)) > ZCHECK_J) THEN
        KSEKFQ = 5
        ZINC(:) = 0._JPRB
        IF (ZOCGR(J1,J2) > 0.) ZOCGR(J1,J2) = 10000._JPRB
        IF (ZOCGR(J1,J2) < 0.) ZOCGR(J1,J2) = -10000._JPRB
        ICHECK_J = 1
      ENDIF
    ENDIF
    IF (IFLAG(J1)==2) THEN
      ZCHECK_J = 1000.
      IF (ABS(ZOCGR(J1,J2)) > ZCHECK_J) THEN
        KSEKFQ = 6
        ZINC(:) = 0._JPRB
        IF (ZOCGR(J1,J2) > 0.) ZOCGR(J1,J2) = 10000._JPRB
        IF (ZOCGR(J1,J2) < 0.) ZOCGR(J1,J2) = -10000._JPRB
        ICHECK_J = 1
      ENDIF
    ENDIF
    IF (IFLAG(J1)==3) THEN
      ZCHECK_J = 1.
      IF (ABS(ZOCGR(J1,J2)) > ZCHECK_J) THEN
        KSEKFQ = 7
        ZINC(:) = 0._JPRB
        IF (ZOCGR(J1,J2) > 0.) ZOCGR(J1,J2) = 10000._JPRB
        IF (ZOCGR(J1,J2) < 0.) ZOCGR(J1,J2) = -10000._JPRB
        ICHECK_J = 1
      ENDIF
    ENDIF
  ENDDO
ENDDO

IF (ICHECK_J==1) GOTO 666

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

ZBERR(:) = 0._JPRB
ZCANER(:,:) = 0._JPRB
ZBACK(:,:) = 0._JPRB

! Initializing model error and analysis error
! Changes needed for operational application !
! preset model error Q

ZBERR(1) = 0.05
ZBERR(2) = 0.05
ZBERR(3) = 0.05

! define background error at t = 0 on the diagonal

!DO J1 = 1, KSEKFCV
!  ZBACK(J1,J1) = 0.05
!ENDDO

! define the entire matrix ...

DO J1 = 1, KSEKFCV
  DO J2 = 1, KSEKFCV
    IF (J1 == J2) ZBACK(J1,J2) = 0.005
    IF (J1 /= J2) ZBACK(J1,J2) = 0.0025
  ENDDO
ENDDO

! define the analysis error
DO J1 = 1, KSEKFCV
  DO J2 = 1, KSEKFCV
    ZCANER(J1,J1) = 0.05
  ENDDO
ENDDO

!------
! Do not propagate errors (test during the debugging)
!CALL SEKF_BACKGERR(KL,KBLOCK,KSEKFCV,ZVARB,ZVARG,ZVARB_END,ZVARG_END,ZBERR,ZCANER)

!ZBACK(:,:) = ZCANER(:,:)
!-----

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

IF (LUSE_T2M) ZOERR(1:INUMOT) = 4._JPRB
IF (LUSE_RH2M) ZOERR(1+INUMOT:INUMOT+INUMOH) = 100._JPRB
IF (LUSE_ASCAT) ZOERR(1+INUMOT+INUMOH:IOBS) = 0.05_JPRB

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Observation errors:'
  WRITE(NULOUT,'(6(1x,f12.7))') (ZOERR(JJ),JJ=1,IOBS)
ENDIF

CALL SEKF_GAIN(KL,KBLOCK,IOBS,KSEKFCV,ZOERR,ZBACK,ZOBS,ZMOD,ZOCGR,ZINC,ZCANER,ZKGAIN,INFO)

IF (INFO == 1) THEN
  KSEKFQ = 8
  GOTO 666
ELSEIF (INFO == 2) THEN
  KSEKFQ = 9
  GOTO 666
ELSEIF (INFO == 3) THEN
  KSEKFQ = 10
  GOTO 666
ENDIF

DO J1 = 1, KSEKFCV
  IF (ABS(ZINC(J1)) > 0.1) THEN
    ZINC(:) = 0._JPRB
    KSEKFQ = 11
    GOTO 666
  ENDIF
ENDDO


!*    11.0 Quality check on cost function
!*    -----------------------------------------
! KS: This step fails if 666 jump is active (ZOERR can contain awkward values)

CALL SEKF_COSTF(KL,KBLOCK,IOBS,KSEKFCV,ZOERR,ZOBS,ZMOD)

666 CONTINUE

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Soil moisture increments:'
  WRITE(NULOUT,*) (ZINC(JJ),JJ=1,KSEKFCV)
  WRITE(NULOUT,*) 'KSEKFQ is:', KSEKFQ
ENDIF

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  WRITE(NULOUT,*) 'Background error at the end of SEKF:'
  WRITE(NULOUT,*) 'Dimension: KVAR * KVAR'
  DO J1 = 1, KSEKFCV
    WRITE(NULOUT,*) (ZBACK(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
ENDIF

!*    12.0 Compute soil moisture at analyses times
!*    --------------------------------------------

ZMOD_ANA(:,:) = 0._JPRB
ZMOD_BGA(:,:) = 0._JPRB

!DO J1 = 1, NANAL
DO J1 = 1, NANAL
 I_TSTEP = NANA_TSTEP(J1)
 DO J2 = 1, KSEKFCV
    ZMOD_BGA(J1,J2) = VOL_SM_FG(KL,J2,KBLOCK,I_TSTEP,1)
!    ZMOD_BGA(J1,J2) = VSM_FG_OBS_S(KL,J2,KBLOCK,J1,1)
  ENDDO
ENDDO

! add the increment (cheapest solution)

DO J1 = 1, NANAL
  DO J2 = 1, KSEKFCV
    ZMOD_ANA(J1,J2) = ZMOD_BGA(J1,J2) + ZINC(J2)
  ENDDO
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN   ! write to log file
  DO J1 = 1, NANAL
    WRITE(NULOUT,*) 'Analysed soil moisture at analysis time', NANATIME(J1), ':'
    WRITE(NULOUT,*) (ZMOD_ANA(J1,JJ),JJ=1,KSEKFCV)
  ENDDO
ENDIF


!*    13.0 Deallocate SEKF arrays used locally
!*    ----------------------------------------

IF(ALLOCATED(ZOBST)) DEALLOCATE(ZOBST)
IF(ALLOCATED(ZOBSH)) DEALLOCATE(ZOBSH)
IF(ALLOCATED(ZOBSA)) DEALLOCATE(ZOBSA)
IF(ALLOCATED(ZOBSA)) DEALLOCATE(IOBSA_TSTEP)
IF(ALLOCATED(ZOBS)) DEALLOCATE(ZOBS)
IF(ALLOCATED(ZMODT)) DEALLOCATE(ZMODT)
IF(ALLOCATED(ZMODH)) DEALLOCATE(ZMODH)
IF(ALLOCATED(ZMODA)) DEALLOCATE(ZMODA)
IF(ALLOCATED(ZMOD)) DEALLOCATE(ZMOD)
IF(ALLOCATED(ZPARBCVN)) DEALLOCATE(ZPARBCVN)
IF(ALLOCATED(ZVSMBGT)) DEALLOCATE(ZVSMBGT)
IF(ALLOCATED(ZVSMBGH)) DEALLOCATE(ZVSMBGH)
IF(ALLOCATED(ZVSMBGA)) DEALLOCATE(ZVSMBGA)
IF(ALLOCATED(ZPERT)) DEALLOCATE(ZPERT)
IF(ALLOCATED(ZPERH)) DEALLOCATE(ZPERH)
IF(ALLOCATED(ZPERA)) DEALLOCATE(ZPERA)
IF(ALLOCATED(ZMOD_G)) DEALLOCATE(ZMOD_G)
IF(ALLOCATED(ZVARB)) DEALLOCATE(ZVARB)
IF(ALLOCATED(ZVARB_END)) DEALLOCATE(ZVARB_END)
IF(ALLOCATED(ZVARG)) DEALLOCATE(ZVARG)
IF(ALLOCATED(ZVARG_END)) DEALLOCATE(ZVARG_END)
IF(ALLOCATED(ZPARGCVN)) DEALLOCATE(ZPARGCVN)
IF(ALLOCATED(ZVSMGGT)) DEALLOCATE(ZVSMGGT)
IF(ALLOCATED(ZVSMGGH)) DEALLOCATE(ZVSMGGH)
IF(ALLOCATED(ZVSMGGA)) DEALLOCATE(ZVSMGGA)
IF(ALLOCATED(IFLAG)) DEALLOCATE(IFLAG)
IF(ALLOCATED(ZBERR)) DEALLOCATE(ZBERR)
IF(ALLOCATED(ZOERR)) DEALLOCATE(ZOERR)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SM_EKF_MAIN',1,ZHOOK_HANDLE)

END SUBROUTINE SM_EKF_MAIN
