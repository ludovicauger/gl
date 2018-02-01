MODULE VARBC_EVAL
!-----------------------------------------------------------------------
!   VARBC_EVAL - Module for variational bias correction

!   Purpose. 
!   --------
!   Bias evaluation, including TL and AD

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   D. Dee    2008/10/01 : Original
!   D. Li     29-Jan-2009: Add switch of mode-based VarBC 
!   G. Mozdzynski  03-Jun-2009 VarBC reproducibility rework
!   T. Wilhelmsson 03-Mar-2010 More VarBC reproducibility rework
!   A. Geer        19-Jul-2010 Allow bias computation outside of TASKOB/HOP 
!   A. Geer        28-Jul-2015 Pre-OOPS: encapsulate VarBC object, use GOM_PLUS,
!                               and standardise predictor computation
!   N. Bormann      1-Aug-2016 CVarBC
!------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMANCS , ONLY : RMDI, NMDI
USE YOMVAR  , ONLY : LREPRO4DVAR
USE OML_MOD , ONLY : OML_MY_THREAD
USE ORDER_INDEPENDENT_SUMMATION_MOD, ONLY : ORDER_INDEP_GLOBAL_SUM2
USE MPL_MODULE, ONLY: MPL_ALLREDUCE
USE YOMDB

USE VARBc_TABLE, ONLY : TYPE_VARBC
USE VARBC_SETUP, ONLY : JP_NHSTBINS !!, IMASKRS
USE VARBC_PRED, ONLY : JPMXNPARAM           
!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC EVAL_BIAS, HIST_STATS, EVAL_BIASAD, &
  & EVAL_SUM_INITIALISE, EVAL_SUM_COMPLETE

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VARBC_EVAL'

#include "abor1.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE EVAL_BIAS (YDVARBC, KXVARBC, KMXCOUNT, KCOUNT, KDLEN,  &
    &  KPRED, KBODYPRED, KBODYPREDSTART, PPRED, PBODYPRED, LDTL, PBIAS, PNDBIAS, &
    &  PCLD)  
!-----------------------------------------------------------------------
!   EVAL_BIAS - Evaluate bias

!   Purpose. 
!   --------
!   Compute bias based on a linear predictor model.

!   Input arguments: 
!      kxvarbc  = VarBC group index
!      kmxcount = maximum number of data per obs
!      kcount   = actual number of data for each obs
!      kdlen    = first dimension: maximum number of obs
!      kpred    = max predictor index
!      ppred    = bias predictors

!   Output arguments:
!      pbias    = bias estimates
!      pndbias  = difference between bias correction and pre-scribed value, normalised by assigned error

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!        T.Auligne:  09-12-05 Included scan bias correction
!        D.Dee    : 2008/03/01 Moved to this module
!        N.Bormann   15-12-08 : Constrained VarBC
!-----------------------------------------------------------------------

! Arguments

TYPE(TYPE_VARBC), INTENT(IN) :: YDVARBC(:)
INTEGER(KIND=JPIM),INTENT(IN)  :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KPRED 
INTEGER(KIND=JPIM),INTENT(IN)  :: KBODYPRED 
INTEGER(KIND=JPIM),INTENT(IN)  :: KBODYPREDSTART
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRED(0:KPRED,KDLEN) 
REAL(KIND=JPRB),INTENT(IN), POINTER :: PBODYPRED(:,:,:) ! Expecting (KBODYPRED,KDLEN,KMXCOUNT) 
LOGICAL, INTENT(IN) :: LDTL
REAL(KIND=JPRB)   ,INTENT(OUT) :: PBIAS(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL :: PNDBIAS(KDLEN,KMXCOUNT)
!                 (NOTE if TL-call: actual values, not just TL!)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL  :: PCLD(KDLEN,KMXCOUNT)
REAL(KIND=JPRB)  :: ZPRED(0:KPRED,KDLEN) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP, IB, IPARAM
REAL(KIND=JPRB)    :: ZBIAS5

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:EVAL_BIAS',0,ZHOOK_HANDLE)

PBIAS(1:KDLEN,1:KMXCOUNT) = 0.0_JPRB

ZPRED=PPRED
WHERE (ZPRED(:,:)==RMDI) ZPRED = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO IBD = 1, KMXCOUNT  
  DO IPF = 1, KDLEN
    IF (IBD>KCOUNT(IPF)) CYCLE
    IX = KXVARBC(IPF,IBD)            
    IF (IX==0.OR.IX==NMDI) CYCLE

    IF(LDTL .AND. PRESENT(PCLD))THEN
      IF ((YDVARBC(IX)%LLMASKCLD) .AND. & 
          & (PCLD(IPF,IBD) > 0 )) CYCLE 
    ENDIF

    IF(LDTL .AND. YDVARBC(IX)%LLMASKRS)  THEN
      CALL ABOR1('VARBC for OOPS: radiosonde mask not yet supported')
      !IF ((YDVARBC(IX)%LLMASKRS) .AND. & 
      !     & (IMASKRS(MOD(NINT(PLON(IPF)),360)+1,NINT(90.0-PLAT(IPF))+1) == 0)) &
      !     &                             CYCLE  !! Not near radiosondes
    ENDIF

    ! Bias prediction
    !----------------
    IF (ANY(YDVARBC(IX)%APARAMS==RMDI)) THEN
      PBIAS(IPF,IBD) = RMDI
    ELSE  
      DO IP = 1, YDVARBC(IX)%NPARAM
        !CP: llconst not always allocated IF (LDTL .AND. YDVARBC(IX)%LLCONST(IP)) CYCLE
        IF (LDTL) THEN
          IF (YDVARBC(IX)%LLCONST(IP)) CYCLE
        ENDIF

        IPARAM = YDVARBC(IX)%NPREDCS(IP)
        IF(IPARAM < KBODYPREDSTART .OR. IPARAM >= KBODYPREDSTART+KBODYPRED) THEN
          ! Normal obs-varying predictors
          PBIAS(IPF,IBD) = PBIAS(IPF,IBD) + YDVARBC(IX)%APARAMS(IP) * ZPRED(IPARAM,IPF)
        ELSE
          ! Body-varying predictors
          ! This will intentionally SIGSEGV if PBODYPRED is not available 
          PBIAS(IPF,IBD) = PBIAS(IPF,IBD) + &
            & YDVARBC(IX)%APARAMS(IP) * PBODYPRED(IPARAM-KBODYPREDSTART+1,IPF,IBD)
        ENDIF

      ENDDO
      ! Calculate the square root of the contribution to the CVARBC cost 
      ! function (to be picked up later in HJO)
      IF(PRESENT(PNDBIAS))THEN
        IF(YDVARBC(IX)%LCVARBC)THEN
          IF(LDTL)THEN
            ! Calculate normalised difference between bias and prescribed values 
            ! (for the contribution to the CVarBC cost function).
            ! In contrast to what is done usually, this calculates the actual 
            ! normalised difference in the bias to the prescribed values, and 
            ! not just the increment. This is because the necessary parameters 
            ! are not easily available later.

            ! Re-calculate bias for direct calculations - somewhat nasty
            ZBIAS5 = 0.0_JPRB
            DO IP = 1, YDVARBC(IX)%NPARAM
              IPARAM = YDVARBC(IX)%NPREDCS(IP)
              IF(IPARAM < KBODYPREDSTART .OR. IPARAM >= KBODYPREDSTART+KBODYPRED) THEN
                ! Normal obs-varying predictors
                ZBIAS5 = ZBIAS5 &
                  & + YDVARBC(IX)%APARAM5(IP) * ZPRED(IPARAM,IPF)
              ELSE
                ! Body-varying predictors
                ! This will intentionally SIGSEGV if PBODYPRED is not available 
                ZBIAS5 = ZBIAS5 + &
                  & YDVARBC(IX)%APARAM5(IP) * PBODYPRED(IPARAM-KBODYPREDSTART+1,IPF,IBD)
              ENDIF
            ENDDO
            PNDBIAS(IPF,IBD) = YDVARBC(IX)%ALPHA_CON &
             &  *(ZBIAS5 - YDVARBC(IX)%BIASCOR_CON + PBIAS(IPF,IBD))/YDVARBC(IX)%BIASERR_CON

          ELSE
            ! Calculate the square root of the contribution to the CVARBC cost 
            ! function (to be picked up later in HJO)
            PNDBIAS(IPF,IBD) = YDVARBC(IX)%ALPHA_CON*(PBIAS(IPF,IBD) - YDVARBC(IX)%BIASCOR_CON)/YDVARBC(IX)%BIASERR_CON
          ENDIF
        ELSE
          PNDBIAS(IPF,IBD) = 0.0_JPRB
        ENDIF
      ENDIF  

    ENDIF  

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:EVAL_BIAS',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_BIAS
!-----------------------------------------------------------------------------

SUBROUTINE HIST_STATS (YDVARBC, KHSTFGDEP_COMP, KXVARBC, KMXCOUNT, KCOUNT, KDLEN, POMF)  
!-----------------------------------------------------------------------
!   HIST_STATS 

!   Purpose. 
!   --------
!   Store histogram of uncorrected departures.

!   Input arguments: 
!      kxvarbc  = VarBC group index
!      kmxcount = maximum number of data per obs
!      kcount   = actual number of data for each obs
!      kdlen    = first dimension: maximum number of obs
!      pomf     = uncorrected observation minus first-guess

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   A.Geer    : 2008/03/01 Split from eval_bias
!-----------------------------------------------------------------------

! Arguments
TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM),INTENT(INOUT), ALLOCATABLE :: KHSTFGDEP_COMP(:,:,:)
INTEGER(KIND=JPIM),INTENT(IN)  :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: POMF(KDLEN,KMXCOUNT) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP, IB
INTEGER(KIND=JPIM) :: ITID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:HIST_STATS',0,ZHOOK_HANDLE)

IF(ALLOCATED(KHSTFGDEP_COMP)) THEN ! AJGDB usually only being done in screening traj
  ITID = OML_MY_THREAD()
  DO IBD = 1, KMXCOUNT  
    DO IPF = 1, KDLEN
      IF (IBD>KCOUNT(IPF)) CYCLE
      IX = KXVARBC(IPF,IBD)            
      IF (IX==0.OR.IX==NMDI) CYCLE

      ! Accumulate statistics for histogram (to be finalized in varbc_setup)
      ! --------------------------------------------------------------------
      IF (POMF(IPF,IBD)/=RMDI) THEN
        IF ( ABS(YDVARBC(IX)%DFGDEP) < 0.0000000001_JPRB ) THEN
          IB=0
        ELSE 
          IB = NINT( JP_NHSTBINS * ( 0.5 + POMF(IPF,IBD) / YDVARBC(IX)%DFGDEP ) )
        ENDIF
        IF ((IB>0).AND.(IB<=JP_NHSTBINS)) KHSTFGDEP_COMP(IX,IB,ITID) = &
                                    & KHSTFGDEP_COMP(IX,IB,ITID) + 1
      ENDIF  
    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:HIST_STATS',1,ZHOOK_HANDLE)

END SUBROUTINE HIST_STATS
!-----------------------------------------------------------------------------

SUBROUTINE EVAL_BIASAD (YDVARBC, &
                      & KSET, KXVARBC, KMXCOUNT, KCOUNT, KDLEN, &
                      & KPRED, KBODYPRED, KBODYPREDSTART, PPRED, PBODYPRED, PBIAS, PNDBIAS, &
                      & PCLD)  
!-----------------------------------------------------------------------
!   EVAL_BIAS - Evaluate bias

!   Purpose. 
!   --------
!   Compute bias based on a linear predictor model.

!   Input arguments:
!      kset     = obs set number 
!      kxvarbc  = VarBC group index
!      kmxcount = maximum number of data per obs
!      kcount   = actual number of data for each obs
!      kdlen    = first dimension: maximum number of obs
!      kpred    = max predictor index
!      ppred    = bias predictors
!      plat     = latitude in degrees
!      plon     = longitude in degrees
!      pbias    = bias estimates
!      pndbias  = normalised difference between bias correction and prescribed bias (for constrained VarBC)
!      pcld     = contam_cld_flag

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!        P.Burton    04/09/09 : Fix reproducibility of sat. bias correction
!        T.Auligne:  01-04-04 : Added masking option
!        T.Auligne:  09-12-05 : Included scan bias correction
!        T.Auligne   09-12-05 : Added Radiosonde mask option
!        T.Auligne   09-12-14 : Second metric for bias parameters update
!        D.Dee    : 2008/03/01 Moved to this module
!        N.Bormann   15-12-08 : Constrained VarBC
!-----------------------------------------------------------------------

! Arguments
TYPE(TYPE_VARBC),  INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPRED 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRED(0:KPRED,KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBODYPRED 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBODYPREDSTART
!REAL(KIND=JPRB)   ,INTENT(IN)  :: PLAT(KDLEN)
!REAL(KIND=JPRB)   ,INTENT(IN)  :: PLON(KDLEN)
REAL(KIND=JPRB),   INTENT(IN), POINTER   :: PBODYPRED(:,:,:) ! Expecting (KBODYPRED,KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)   ,INTENT(IN)            :: PBIAS(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL  :: PNDBIAS(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL  :: PCLD(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)  :: ZPRED(0:KPRED,KDLEN) 

REAL(KIND=JPRB)  :: ZCGRAD(JPMXNPARAM)
INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP, IPARAM
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:EVAL_BIASAD',0,ZHOOK_HANDLE)

ZPRED=PPRED
WHERE (ZPRED(:,:)==RMDI) ZPRED = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO IBD = 1, KMXCOUNT  
  DO IPF = 1, KDLEN
    IF (IBD>KCOUNT(IPF)) CYCLE
    IX = KXVARBC(IPF,IBD)            
    IF (IX==0.OR.IX==NMDI) CYCLE

    IF(PRESENT(PCLD))THEN 
      IF ((YDVARBC(IX)%LLMASKCLD) .AND. & 
         & (PCLD(IPF,IBD) > 0)) CYCLE
    ENDIF
    !IF ((YDVARBC(IX)%LLMASKRS) .AND. & 
    !     & (IMASKRS(MOD(NINT(PLON(IPF)),360)+1,NINT(90.0-PLAT(IPF))+1) == 0)) &
    !     &                             CYCLE  !! Not near radiosondes

    ASSOCIATE(YD=>YDVARBC(IX))

    ! Bias evaluation
    !----------------
    ZCGRAD = 0.0_JPRB
    IF (.NOT. LREPRO4DVAR) THEN
      DO IP = 1, YD%NPARAM
        IF (.NOT. YD%LLCONST(IP)) THEN

          IPARAM = YD%NPREDCS(IP)
          IF(IPARAM < KBODYPREDSTART .OR. IPARAM >= KBODYPREDSTART+KBODYPRED) THEN
            ! Normal obs-varying predictors
            YD%APARAMS_COMP(KSET,IP) = YD%APARAMS_COMP(KSET,IP) + PBIAS(IPF,IBD)*ZPRED(IPARAM,IPF)
          ELSE
            ! Body-varying predictors
            YD%APARAMS_COMP(KSET,IP) = YD%APARAMS_COMP(KSET,IP) + &
              & PBIAS(IPF,IBD)*PBODYPRED(IPARAM-KBODYPREDSTART+1,IPF,IBD)
          ENDIF
          IF(YDVARBC(IX)%LCVARBC .AND. PRESENT(PNDBIAS))THEN
          ! Calculate gradient contribution and add to APARAMS_COMP. This will ultimately
          ! end up in the routine FJVARBC as gradient contribution.
            IF(IPARAM < KBODYPREDSTART .OR. IPARAM >= KBODYPREDSTART+KBODYPRED) THEN
              ZCGRAD(IP) = ZCGRAD(IP) &
                & + YDVARBC(IX)%ALPHA_CON * ZPRED(IPARAM,IPF) &
                &   * PNDBIAS(IPF,IBD)/YDVARBC(IX)%BIASERR_CON
            ELSE
              ZCGRAD(IP) = ZCGRAD(IP) &
                & + YDVARBC(IX)%ALPHA_CON * PBODYPRED(IPARAM-KBODYPREDSTART+1,IPF,IBD) &
                &   * PNDBIAS(IPF,IBD)/YDVARBC(IX)%BIASERR_CON
            ENDIF
            YD%APARAMS_COMP(KSET,IP) = YD%APARAMS_COMP(KSET,IP) + ZCGRAD(IP)
          ENDIF
        ENDIF
      ENDDO
    ELSE
!$OMP CRITICAL
      DO IP = 1, YD%NPARAM
        IF (.NOT. YD%LLCONST(IP)) THEN
          YD%NPARAMS_COMP(IP) = YD%NPARAMS_COMP(IP) + 1
          IPARAM = YD%NPREDCS(IP)
          IF(IPARAM < KBODYPREDSTART .OR. IPARAM >= KBODYPREDSTART+KBODYPRED) THEN
            YD%APARAMS_COMP(YD%NPARAMS_COMP(IP),IP) = PBIAS(IPF,IBD)*ZPRED(IPARAM,IPF)
          ELSE
            YD%APARAMS_COMP(YD%NPARAMS_COMP(IP),IP) = &
              & PBIAS(IPF,IBD)*PBODYPRED(IPARAM-KBODYPREDSTART+1,IPF,IBD)
          ENDIF
          IF(YDVARBC(IX)%LCVARBC .AND. PRESENT(PNDBIAS))THEN
          ! Calculate gradient contribution and add to APARAMS_COMP. This will ultimately
          ! end up in the routine FJVARBC as gradient contribution.
            IF(IPARAM < KBODYPREDSTART .OR. IPARAM >= KBODYPREDSTART+KBODYPRED) THEN
              ZCGRAD(IP) = ZCGRAD(IP) &
                & + YDVARBC(IX)%ALPHA_CON * ZPRED(IPARAM,IPF) &
                &   * PNDBIAS(IPF,IBD)/YDVARBC(IX)%BIASERR_CON
            ELSE
              ZCGRAD(IP) = ZCGRAD(IP) &
                & + YDVARBC(IX)%ALPHA_CON * PBODYPRED(IPARAM-KBODYPREDSTART+1,IPF,IBD) &
                &   * PNDBIAS(IPF,IBD)/YDVARBC(IX)%BIASERR_CON
            ENDIF
            YD%APARAMS_COMP(YD%NPARAMS_COMP(IP),IP) = YD%APARAMS_COMP(YD%NPARAMS_COMP(IP),IP) + ZCGRAD(IP)
          ENDIF
        ENDIF
      ENDDO
!$OMP END CRITICAL
    ENDIF
    END ASSOCIATE
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:EVAL_BIASAD',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_BIASAD
!-----------------------------------------------------------------------------

SUBROUTINE EVAL_SUM_INITIALISE (YDVARBC, KOBGROUP, KNSET)  
!-----------------------------------------------------------------------
!   SUM_INITIALISE

!   Purpose. 
!   --------
 
!   Allocate space to the component parts of the bias adjoint
!   which will be summed in a reproducible manner later

!   Input arguments:
!      knset    = number of obs sets 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!        A.Geer   : 2010/07/21 Moved to this module from taskob/taskobad
!-----------------------------------------------------------------------

! Arguments
TYPE(TYPE_VARBC),  INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBGROUP
INTEGER(KIND=JPIM),INTENT(IN)    :: KNSET 

INTEGER(KIND=JPIM) :: JG, INPARAM, INCOMP
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:EVAL_SUM_INITIALISE',0,ZHOOK_HANDLE)

IF (.NOT.LREPRO4DVAR) THEN
  IF (KNSET > 0) THEN
    DO JG=1,KOBGROUP
      INPARAM = YDVARBC(JG)%NPARAM
      ALLOCATE(YDVARBC(JG)%APARAMS_COMP(KNSET,INPARAM))
      YDVARBC(JG)%APARAMS_COMP(:,:)=0.0_JPRB
    ENDDO
  ENDIF
ELSE
  DO JG=1,KOBGROUP 
    INPARAM  = YDVARBC(JG)%NPARAM
    INCOMP = YDVARBC(JG)%NCOMP
    ALLOCATE(YDVARBC(JG)%APARAMS_COMP(INCOMP,INPARAM))
    ALLOCATE(YDVARBC(JG)%NPARAMS_COMP(INPARAM))
    YDVARBC(JG)%NPARAMS_COMP(:)=0
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:EVAL_SUM_INITIALISE',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_SUM_INITIALISE


!-----------------------------------------------------------------------------

SUBROUTINE EVAL_SUM_COMPLETE (YDVARBC, KOBGROUP, KOBPARAM, KNSET)
!-----------------------------------------------------------------------
!   SUM_COMPLETE

!   Purpose. 
!   --------
 
!   Reproducibly sum the adjoint VarBC components. May be called multiple
!   times, each following a call to sum_initialise.
 

!   Input arguments:
!      knset    = number of obs sets 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!        A.Geer   : 2010/07/21 Moved here from taskob/taskobad/cvarbcad/cvarbcinad
!-----------------------------------------------------------------------

! Arguments
TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM),INTENT(IN)  :: KOBGROUP
INTEGER(KIND=JPIM),INTENT(IN)  :: KOBPARAM
INTEGER(KIND=JPIM),INTENT(IN)  :: KNSET 

INTEGER(KIND=JPIM) :: JBGRP, JSET
INTEGER(KIND=JPIM) :: INP, IBEG, IEND, INPARAMS(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZP(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZPARAMS(:)

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:EVAL_SUM_COMPLETE',0,ZHOOK_HANDLE)

IF (.NOT.LREPRO4DVAR) THEN
 
  ALLOCATE(ZPARAMS(KOBPARAM))
 
  ! Sum the components of the bias parameters locally
  IBEG = 1
  DO JBGRP = 1, KOBGROUP
    IEND = IBEG + YDVARBC(JBGRP)%NPARAM - 1
    IF (YDVARBC(JBGRP)%NPARAM > 0) THEN
      ZPARAMS(IBEG:IEND) = 0.0_JPRB
      DO JSET=1,KNSET
        ZPARAMS(IBEG:IEND) = ZPARAMS(IBEG:IEND) &
                        &  + YDVARBC(JBGRP)%APARAMS_COMP(JSET,1:YDVARBC(JBGRP)%NPARAM)
      ENDDO
      IF (KNSET > 0) DEALLOCATE(YDVARBC(JBGRP)%APARAMS_COMP)
    ENDIF
    IBEG = IEND + 1
  ENDDO

  ! Sum across processors
  CALL GSTATS(517,0)
  CALL MPL_ALLREDUCE(ZPARAMS, 'sum', LDREPROD=.TRUE.,CDSTRING='VARBC_EVAL:EVAL_SUM_COMPLETE')
  CALL GSTATS(517,1)
  IBEG = 1
  DO JBGRP = 1, KOBGROUP
    IEND = IBEG + YDVARBC(JBGRP)%NPARAM - 1
    YDVARBC(JBGRP)%APARAMS = YDVARBC(JBGRP)%APARAMS + ZPARAMS(IBEG:IEND)
    IBEG = IEND + 1
  ENDDO

  DEALLOCATE(ZPARAMS)

ELSE

  DO JBGRP = 1, KOBGROUP
    INP = YDVARBC(JBGRP)%NPARAM
    CALL GSTATS(517,0)
    INPARAMS(1:INP) = YDVARBC(JBGRP)%NPARAMS_COMP(1:INP)
    CALL ORDER_INDEP_GLOBAL_SUM2(YDVARBC(JBGRP)%APARAMS_COMP(:,:),ZP,INP,1,INPARAMS)
    YDVARBC(JBGRP)%APARAMS(1:INP) = YDVARBC(JBGRP)%APARAMS(1:INP) + ZP(1:INP) 
    CALL GSTATS(517,1)
    DEALLOCATE(YDVARBC(JBGRP)%APARAMS_COMP)
    DEALLOCATE(YDVARBC(JBGRP)%NPARAMS_COMP) 
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_EVAL:EVAL_SUM_COMPLETE',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_SUM_COMPLETE

!-----------------------------------------------------------------------------

END MODULE VARBC_EVAL
