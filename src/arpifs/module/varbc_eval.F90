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
!------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMANCS , ONLY : RMDI, NMDI
USE YOMDIMO , ONLY : NOBTOT
USE YOMLUN  , ONLY : NULERR !, nulout
USE YOMVAR  , ONLY : LREPRO4DVAR
USE OML_MOD , ONLY : OML_MY_THREAD
USE ORDER_INDEPENDENT_SUMMATION_MOD, ONLY : ORDER_INDEP_GLOBAL_SUM2
USE MPL_MODULE, ONLY: MPL_ALLREDUCE
USE YOMDB

USE VARBc_TABLE, ONLY : TYPE_VARBC
USE VARBC_SETUP, ONLY : NHSTBINS, IMASKRS
USe VARBC_PRED, ONLY : JPMXNPARAM           
!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC EVAL_BIAS, HIST_STATS, EVAL_BIASAD, &
  & EVAL_SUM_INITIALISE, EVAL_SUM_COMPLETE

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_eval'

! Arrays for parallel summation
! -----------------------------
INTEGER(KIND=JPIM) :: JPMXPARAMS_COMP = 10000

#include "abor1.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE EVAL_BIAS (YDVARBC, KXVARBC, KMXCOUNT, KCOUNT, KDLEN,  &
    &  KPRED, KBODYPRED, KBODYPREDSTART, PPRED, PBODYPRED, LDTL, PBIAS,&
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

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!        T.Auligne:  09-12-05 Included scan bias correction
!        D.Dee    : 2008/03/01 Moved to this module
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
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL  :: PCLD(KDLEN,KMXCOUNT)
REAL(KIND=JPRB)  :: ZPRED(0:KPRED,KDLEN) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP, IB, IPARAM
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (eval_bias)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_bias',0,ZHOOK_HANDLE)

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
    ENDIF  

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_bias',1,ZHOOK_HANDLE)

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
INTEGER(KIND=JPIM),INTENT(INOUT), POINTER :: KHSTFGDEP_COMP(:,:,:)
INTEGER(KIND=JPIM),INTENT(IN)  :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: POMF(KDLEN,KMXCOUNT) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP, IB
INTEGER(KIND=JPIM) :: ITID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (hist_stats)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:hist_stats',0,ZHOOK_HANDLE)

IF(ASSOCIATED(KHSTFGDEP_COMP)) THEN ! AJGDB usually only being done in screening traj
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
          IB = NINT( NHSTBINS * ( 0.5 + POMF(IPF,IBD) / YDVARBC(IX)%DFGDEP ) )
        ENDIF
        IF ((IB>0).AND.(IB<=NHSTBINS)) KHSTFGDEP_COMP(IX,IB,ITID) = &
                                    & KHSTFGDEP_COMP(IX,IB,ITID) + 1
      ENDIF  
    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_eval:hist_stats',1,ZHOOK_HANDLE)

END SUBROUTINE HIST_STATS
!-----------------------------------------------------------------------------

SUBROUTINE EVAL_BIASAD (YDVARBC, APARAMS_COMP, NPARAMS_COMP, KMXPARAMS_COMP, &
                      & KSET, KXVARBC, KMXCOUNT, KCOUNT, KDLEN, &
                      & KPRED, KBODYPRED, KBODYPREDSTART, PPRED, PBODYPRED, PBIAS,&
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
!-----------------------------------------------------------------------

! Arguments
TYPE(TYPE_VARBC), INTENT(IN) :: YDVARBC(:)
REAL(KIND=JPRB),    INTENT(INOUT) :: APARAMS_COMP(:,:,:) ! aparams partial sum 
INTEGER(KIND=JPIM), INTENT(INOUT) :: NPARAMS_COMP(:,:)   ! aparams number of terms
INTEGER(KIND=JPIM),INTENT(IN)  :: KMXPARAMS_COMP
INTEGER(KIND=JPIM),INTENT(IN)  :: KSET 
INTEGER(KIND=JPIM),INTENT(IN)  :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KPRED 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRED(0:KPRED,KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KBODYPRED 
INTEGER(KIND=JPIM),INTENT(IN)  :: KBODYPREDSTART
!REAL(KIND=JPRB)   ,INTENT(IN)  :: PLAT(KDLEN)
!REAL(KIND=JPRB)   ,INTENT(IN)  :: PLON(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN) :: PBIAS(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL  :: PCLD(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)  :: ZPRED(0:KPRED,KDLEN) 
REAL(KIND=JPRB),INTENT(IN), POINTER :: PBODYPRED(:,:,:) ! Expecting (KBODYPRED,KDLEN,KMXCOUNT) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP, IPARAM
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (eval_biasad)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_biasad',0,ZHOOK_HANDLE)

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

    ! Bias evaluation
    !----------------
    IF (.NOT. LREPRO4DVAR) THEN
      DO IP = 1, YDVARBC(IX)%NPARAM
        IF (.NOT. YDVARBC(IX)%LLCONST(IP)) THEN

          IPARAM = YDVARBC(IX)%NPREDCS(IP)
          IF(IPARAM < KBODYPREDSTART .OR. IPARAM >= KBODYPREDSTART+KBODYPRED) THEN
            ! Normal obs-varying predictors
            APARAMS_COMP(KSET,IP,IX) = APARAMS_COMP(KSET,IP,IX) + PBIAS(IPF,IBD)*ZPRED(IPARAM,IPF)
          ELSE
            ! Body-varying predictors
            APARAMS_COMP(KSET,IP,IX) = APARAMS_COMP(KSET,IP,IX) + PBIAS(IPF,IBD)*PBODYPRED(IPARAM-KBODYPREDSTART+1,IPF,IBD)
          ENDIF

        ENDIF
      ENDDO
    ELSE
!$OMP CRITICAL
      DO IP = 1, YDVARBC(IX)%NPARAM
        IF (.NOT. YDVARBC(IX)%LLCONST(IP)) THEN
          NPARAMS_COMP(IP,IX) = NPARAMS_COMP(IP,IX) + 1
          IPARAM = YDVARBC(IX)%NPREDCS(IP)
          IF (NPARAMS_COMP(IP,IX) > KMXPARAMS_COMP) THEN
            WRITE(NULERR,*) MYNAME//': group ', IX, ' parameter: ', IP, &
           &  'mxparams_comp', KMXPARAMS_COMP
            CALL ABOR1(MYNAME//': NPARAMS_COMP > KMXPARAMS_COMP')
          ENDIF
          IF(IPARAM < KBODYPREDSTART .OR. IPARAM >= KBODYPREDSTART+KBODYPRED) THEN
            APARAMS_COMP(NPARAMS_COMP(IP,IX),IP,IX) = PBIAS(IPF,IBD)*ZPRED(IPARAM,IPF)
          ELSE
            APARAMS_COMP(NPARAMS_COMP(IP,IX),IP,IX) = PBIAS(IPF,IBD)*PBODYPRED(IPARAM-KBODYPREDSTART+1,IPF,IBD)
          ENDIF
        ENDIF
      ENDDO
!$OMP END CRITICAL
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_biasad',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_BIASAD
!-----------------------------------------------------------------------------

SUBROUTINE EVAL_SUM_INITIALISE (KOBGROUP, APARAMS_COMP, NPARAMS_COMP, KMXPARAMS_COMP, KNSET)  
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
INTEGER(KIND=JPIM),INTENT(IN)  :: KOBGROUP
INTEGER(KIND=JPIM),INTENT(IN)  :: KNSET 
REAL(KIND=JPRB),    POINTER, INTENT(OUT) :: APARAMS_COMP(:,:,:) ! aparams partial sum 
INTEGER(KIND=JPIM), POINTER, INTENT(OUT) :: NPARAMS_COMP(:,:)   ! aparams number of terms
INTEGER(KIND=JPIM),INTENT(OUT)  :: KMXPARAMS_COMP

INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (sum_initialise)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:sum_initialise',0,ZHOOK_HANDLE)

IF (.NOT.LREPRO4DVAR) THEN
  IF (KNSET > 0) THEN
    ALLOCATE(APARAMS_COMP(KNSET,JPMXNPARAM,KOBGROUP))
    CALL GSTATS(1067,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
    DO J=1,KOBGROUP
      APARAMS_COMP(:,:,J)=0.0_JPRB
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1067,1)
  ENDIF
ELSE
  ! Assumes no more than 25% of a task's observations to the same group,
  ! but allows at least JPMXPARAMS_COMP observations
  KMXPARAMS_COMP = MIN(NOBTOT,MAX(NOBTOT/4,JPMXPARAMS_COMP))
  ALLOCATE(APARAMS_COMP(KMXPARAMS_COMP,JPMXNPARAM,KOBGROUP))
  ALLOCATE(NPARAMS_COMP(JPMXNPARAM,KOBGROUP))

  NPARAMS_COMP(:,:)=0
ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_eval:sum_initialise',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_SUM_INITIALISE


!-----------------------------------------------------------------------------

SUBROUTINE EVAL_SUM_COMPLETE (YDVARBC, KOBGROUP, KOBPARAM, APARAMS_COMP, NPARAMS_COMP, KNSET)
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
REAL(KIND=JPRB),    POINTER, INTENT(INOUT) :: APARAMS_COMP(:,:,:) ! aparams partial sum 
INTEGER(KIND=JPIM), POINTER, INTENT(INOUT) :: NPARAMS_COMP(:,:)   ! aparams number of terms

INTEGER(KIND=JPIM) :: JBGRP, JSET
INTEGER(KIND=JPIM) :: INP, IBEG, IEND, INPARAMS(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZP(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZPARAMS(:)
CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (sum_complete)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:sum_complete',0,ZHOOK_HANDLE)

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
                        &  + APARAMS_COMP(JSET,1:YDVARBC(JBGRP)%NPARAM,JBGRP)
      ENDDO
    ENDIF
    IBEG = IEND + 1
  ENDDO

  ! Sum across processors
  CALL GSTATS(517,0)
  CALL MPL_ALLREDUCE(ZPARAMS, 'sum', LDREPROD=.TRUE.,CDSTRING='VARBC_EVAL:SUM_COMPLETE')
  CALL GSTATS(517,1)
  IBEG = 1
  DO JBGRP = 1, KOBGROUP
    IEND = IBEG + YDVARBC(JBGRP)%NPARAM - 1
    YDVARBC(JBGRP)%APARAMS = YDVARBC(JBGRP)%APARAMS + ZPARAMS(IBEG:IEND)
    IBEG = IEND + 1
  ENDDO

  DEALLOCATE(ZPARAMS)
  IF (KNSET > 0) DEALLOCATE(APARAMS_COMP)

ELSE

  DO JBGRP = 1, KOBGROUP
    INP = YDVARBC(JBGRP)%NPARAM
    CALL GSTATS(517,0)
    INPARAMS(1:INP) = NPARAMS_COMP(1:INP,JBGRP)
    CALL ORDER_INDEP_GLOBAL_SUM2(APARAMS_COMP(:,:,JBGRP),ZP,INP,1,INPARAMS)
    YDVARBC(JBGRP)%APARAMS(1:INP) = YDVARBC(JBGRP)%APARAMS(1:INP) + ZP(1:INP) 
    CALL GSTATS(517,1)
  ENDDO

  DEALLOCATE(APARAMS_COMP,NPARAMS_COMP) 

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_eval:sum_complete',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_SUM_COMPLETE

!-----------------------------------------------------------------------------

END MODULE VARBC_EVAL
