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
!------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMANCS , ONLY : RMDI
USE YOMDIMO , ONLY : NOBTOT
USE YOMLUN  , ONLY : NULERR !, nulout
USE YOMVAR  , ONLY : LREPRO4DVAR
USE OML_MOD , ONLY : OML_MY_THREAD
USE ORDER_INDEPENDENT_SUMMATION_MOD, ONLY : ORDER_INDEP_GLOBAL_SUM2
USE MPL_MODULE, ONLY: MPL_ALLREDUCE
USE YOMDB

USE VARBC_SETUP, ONLY : YVARBC, NHSTBINS, NHSTFGDEP_COMP, &
                      & IMASKRS, NOBGROUP, JPMXNPARAM, NOBPARAM
USE VARBC_RAD  , ONLY : NCLD_AIRS                   
!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC VARBC_BIAS, VARBC_HIST, VARBC_BIASTL, VARBC_BIASAD, &
  & VARBC_SUM_INITIALISE, VARBC_SUM_COMPLETE

INTERFACE VARBC_BIAS
  MODULE PROCEDURE EVAL_BIAS
END INTERFACE VARBC_BIAS

INTERFACE VARBC_HIST
  MODULE PROCEDURE HIST_STATS
END INTERFACE VARBC_HIST

INTERFACE VARBC_BIASTL
  MODULE PROCEDURE EVAL_BIASTL
END INTERFACE VARBC_BIASTL

INTERFACE VARBC_BIASAD
  MODULE PROCEDURE EVAL_BIASAD
END INTERFACE VARBC_BIASAD

INTERFACE VARBC_SUM_INITIALISE
  MODULE PROCEDURE SUM_INITIALISE
END INTERFACE VARBC_SUM_INITIALISE

INTERFACE VARBC_SUM_COMPLETE
  MODULE PROCEDURE SUM_COMPLETE
END INTERFACE VARBC_SUM_COMPLETE

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_eval'

! Arrays for parallel summation
! -----------------------------
INTEGER(KIND=JPIM) :: JPMXPARAMS_COMP = 10000
INTEGER(KIND=JPIM) :: MXPARAMS_COMP
REAL(KIND=JPRB),    ALLOCATABLE :: APARAMS_COMP(:,:,:) ! aparams partial sum 
INTEGER(KIND=JPIM), ALLOCATABLE :: NPARAMS_COMP(:,:)   ! aparams number of terms

#include "abor1.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE EVAL_BIAS (KXVARBC, KMXCOUNT, KCOUNT, KDLEN, KLEN, &
                            &  KPRED, PPRED, PBIAS)  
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
!      klen     = actual number of obs (profiles)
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

INTEGER(KIND=JPIM),INTENT(IN)  :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KPRED 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRED(0:KPRED,KLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PBIAS(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)  :: ZPRED(0:KPRED,KLEN) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP, IB
INTEGER(KIND=JPIM) :: ITID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (eval_bias)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_bias',0,ZHOOK_HANDLE)

ITID = OML_MY_THREAD()
PBIAS(1:KDLEN,1:KMXCOUNT) = 0.0_JPRB

ZPRED=PPRED
WHERE (ZPRED(:,:)==RMDI) ZPRED = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO IBD = 1, KMXCOUNT  
  DO IPF = 1, KLEN
!   write(nulout,'('' ibd, ipf= '',3(i10,x))') ibd, ipf, kcount(ipf)
!   call flush(nulout)
    IF (IBD>KCOUNT(IPF)) CYCLE
    IX = KXVARBC(IPF,IBD)            
    IF (IX==0) CYCLE

    ! Bias prediction
    !----------------
!   write(nulout,'('' ix= '',i10)') ix
!   call flush(nulout)
    IF (ANY(YVARBC(IX)%APARAMS==RMDI)) THEN
!     write(nulout,'('' pbias set to RMDI'')')
!     call flush(nulout)
      PBIAS(IPF,IBD) = RMDI
    ELSE  
!     write(nulout,'('' pbias not set to RMDI'',i10)') YVARBC(ix)%NPARAM
!     call flush(nulout)
      DO IP = 1, YVARBC(IX)%NPARAM
!       write(nulout,'('' ip= '',i10,x,f15.4,x,i10,x,f15.4)') ip,YVARBC(ix)%APARAMS(ip),&
!                                     & YVARBC(ix)%NPREDCS(ip),ppred(YVARBC(ix)%NPREDCS(ip),ipf) 
!       call flush(nulout)
        PBIAS(IPF,IBD) = PBIAS(IPF,IBD) &
                     & + YVARBC(IX)%APARAMS(IP) * ZPRED(YVARBC(IX)%NPREDCS(IP),IPF)
      ENDDO
    ENDIF  

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_bias',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_BIAS
!-----------------------------------------------------------------------------

SUBROUTINE HIST_STATS (KXVARBC, KMXCOUNT, KCOUNT, KDLEN, KLEN, POMF)  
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
!      klen     = actual number of obs (profiles)
!      pomf     = uncorrected observation minus first-guess

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   A.Geer    : 2008/03/01 Split from eval_bias
!-----------------------------------------------------------------------

! Arguments

INTEGER(KIND=JPIM),INTENT(IN)  :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
REAL(KIND=JPRB)   ,INTENT(IN)  :: POMF(KDLEN,KMXCOUNT) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP, IB
INTEGER(KIND=JPIM) :: ITID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (hist_stats)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:hist_stats',0,ZHOOK_HANDLE)

ITID = OML_MY_THREAD()
DO IBD = 1, KMXCOUNT  
  DO IPF = 1, KLEN
    IF (IBD>KCOUNT(IPF)) CYCLE
    IX = KXVARBC(IPF,IBD)            
    IF (IX==0) CYCLE

    ! Accumulate statistics for histogram (to be finalized in varbc_setup)
    ! --------------------------------------------------------------------
    IF (POMF(IPF,IBD)/=RMDI .AND. .NOT. YVARBC(IX)%LLMODE) THEN
      IF ( ABS(YVARBC(IX)%DFGDEP) < 0.0000000001_JPRB ) THEN
         IB=0
      ELSE 
         IB = NINT( NHSTBINS * ( 0.5 + POMF(IPF,IBD) / YVARBC(IX)%DFGDEP ) )
      ENDIF
      IF ((IB>0).AND.(IB<=NHSTBINS)) NHSTFGDEP_COMP(IX,IB,ITID) = &
                                   & NHSTFGDEP_COMP(IX,IB,ITID) + 1
    ENDIF  
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_eval:hist_stats',1,ZHOOK_HANDLE)

END SUBROUTINE HIST_STATS
!-----------------------------------------------------------------------------

SUBROUTINE EVAL_BIASTL (KXVARBC, KMXCOUNT, KCOUNT, KDLEN, KLEN, &
                      & KPRED, PPRED, PLAT, PLON, PBIAS, PCLD, KVISNIR)  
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
!      klen     = actual number of obs (profiles)
!      kpred    = max predictor index
!      ppred    = bias predictors
!      plat     = latitude in degrees
!      plon     = longitude in degrees
!      pcld     = cloudy flag (contam_cld_flag)
!      kvisnir  = AIRS Visible NearInfraRed cloud percentage

!   Output arguments:
!      pbias    = bias estimates

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        T.Auligne :  01-04-04 Created TL from RADTRB
!        T.Auligne :  01-04-04 Added masking option
!        T.Auligne :  09-12-05 Included scan bias correction
!        T.Auligne :  09-12-05 Added Radiosonde mask option
!        T.Auligne :  09-12-14 Second metric for bias parameters update
!        D.Dee    : 2008/03/01 Moved to this module
!-----------------------------------------------------------------------

! Arguments

INTEGER(KIND=JPIM),INTENT(IN)  :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KPRED 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRED(0:KPRED,KLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PLAT(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PLON(KDLEN)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PBIAS(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)   ,INTENT(IN),OPTIONAL  :: PCLD(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN),OPTIONAL  :: KVISNIR(KDLEN)
REAL(KIND=JPRB)  :: ZPRED(0:KPRED,KLEN) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (eval_biastl)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_biastl',0,ZHOOK_HANDLE)
PBIAS(1:KDLEN,1:KMXCOUNT) = 0.0_JPRB

ZPRED=PPRED
WHERE (ZPRED(:,:)==RMDI) ZPRED = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO IBD = 1, KMXCOUNT  
  DO IPF = 1, KLEN
    IF (IBD>KCOUNT(IPF)) CYCLE
    IX = KXVARBC(IPF,IBD)            
    IF (IX==0) CYCLE

    ! Masking
    ! -------
    IF(PRESENT(PCLD))THEN
      IF ((YVARBC(IX)%LLMASKCLD) .AND. & 
!    !     & (kvisnir(ipf) > NCLD_AIRS)) CYCLE  !! AIRS VISNIR cloud cover
          & (pcld(ipf,ibd) > 0 )) CYCLE 
    ENDIF

    IF ((YVARBC(IX)%LLMASKRS) .AND. & 
         & (IMASKRS(MOD(NINT(PLON(IPF)),360)+1,NINT(90.0-PLAT(IPF))+1) == 0)) &
         &                             CYCLE  !! Not near radiosondes

    ! Bias evaluation
    !----------------
    DO IP = 1, YVARBC(IX)%NPARAM
      IF (.NOT. YVARBC(IX)%LLCONST(IP)) &
                          & PBIAS(IPF,IBD) = PBIAS(IPF,IBD) &
                          & + YVARBC(IX)%APARAMS(IP) * ZPRED(YVARBC(IX)%NPREDCS(IP),IPF)
    ENDDO

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_biastl',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_BIASTL
!-----------------------------------------------------------------------------

SUBROUTINE EVAL_BIASAD (KSET, KXVARBC, KMXCOUNT, KCOUNT, KDLEN, KLEN, &
                      & KPRED, PPRED, PLAT, PLON, PBIAS, PCLD, KVISNIR)  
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
!      klen     = actual number of obs (profiles)
!      kpred    = max predictor index
!      ppred    = bias predictors
!      plat     = latitude in degrees
!      plon     = longitude in degrees
!      pbias    = bias estimates
!      pcld     = contam_cld_flag
!      kvisnir  = AIRS Visible NearInfraRed cloud percentage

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

INTEGER(KIND=JPIM),INTENT(IN)  :: KSET 
INTEGER(KIND=JPIM),INTENT(IN)  :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KXVARBC(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KPRED 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRED(0:KPRED,KLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PLAT(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PLON(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN) :: PBIAS(KDLEN,KMXCOUNT) 
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL  :: PCLD(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL  :: KVISNIR(KDLEN)
REAL(KIND=JPRB)  :: ZPRED(0:KPRED,KLEN) 

INTEGER(KIND=JPIM) :: IPF, IBD, IX, IP
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (eval_biasad)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_biasad',0,ZHOOK_HANDLE)

ZPRED=PPRED
WHERE (ZPRED(:,:)==RMDI) ZPRED = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO IBD = 1, KMXCOUNT  
  DO IPF = 1, KLEN
    IF (IBD>KCOUNT(IPF)) CYCLE
    IX = KXVARBC(IPF,IBD)            
    IF (IX==0) CYCLE

    IF(PRESENT(PCLD))THEN 
      IF ((YVARBC(IX)%LLMASKCLD) .AND. & 
!         & (kvisnir(ipf) > NCLD_AIRS)) CYCLE  !! AIRS VISNIR cloud cover
         & (pcld(ipf,ibd) > 0)) CYCLE
    ENDIF
    IF ((YVARBC(IX)%LLMASKRS) .AND. & 
         & (IMASKRS(MOD(NINT(PLON(IPF)),360)+1,NINT(90.0-PLAT(IPF))+1) == 0)) &
         &                             CYCLE  !! Not near radiosondes

    ! Bias evaluation
    !----------------
    IF (.NOT. LREPRO4DVAR) THEN
      DO IP = 1, YVARBC(IX)%NPARAM
        IF (.NOT. YVARBC(IX)%LLCONST(IP)) THEN
          APARAMS_COMP(KSET,IP,IX) = APARAMS_COMP(KSET,IP,IX)   &
            & + PBIAS(IPF,IBD)*ZPRED(YVARBC(IX)%NPREDCS(IP),IPF)
        ENDIF
      ENDDO
    ELSE
!$OMP CRITICAL
      DO IP = 1, YVARBC(IX)%NPARAM
        IF (.NOT. YVARBC(IX)%LLCONST(IP)) THEN
          NPARAMS_COMP(IP,IX) = NPARAMS_COMP(IP,IX) + 1
          IF (NPARAMS_COMP(IP,IX) > MXPARAMS_COMP) THEN
            WRITE(NULERR,*) MYNAME//': group ', IX, ' parameter: ', IP, &
           &  'mxparams_comp', MXPARAMS_COMP
            CALL ABOR1(MYNAME//': NPARAMS_COMP > MXPARAMS_COMP')
          ENDIF
          APARAMS_COMP(NPARAMS_COMP(IP,IX),IP,IX) = &
            & PBIAS(IPF,IBD)*ZPRED(YVARBC(IX)%NPREDCS(IP),IPF)
        ENDIF
      ENDDO
!$OMP END CRITICAL
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_eval:eval_biasad',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_BIASAD
!-----------------------------------------------------------------------------

SUBROUTINE SUM_INITIALISE (KNSET)  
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

INTEGER(KIND=JPIM),INTENT(IN)  :: KNSET 

INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (sum_initialise)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:sum_initialise',0,ZHOOK_HANDLE)

IF (.NOT.LREPRO4DVAR) THEN
  IF (KNSET > 0) THEN
    ALLOCATE(APARAMS_COMP(KNSET,JPMXNPARAM,NOBGROUP))
    CALL GSTATS(1067,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
    DO J=1,NOBGROUP
      APARAMS_COMP(:,:,J)=0.0_JPRB
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1067,1)
  ENDIF
ELSE
  ! Assumes no more than 25% of a task's observations to the same group,
  ! but allows at least JPMXPARAMS_COMP observations
  MXPARAMS_COMP = MIN(NOBTOT,MAX(NOBTOT/4,JPMXPARAMS_COMP))
  ALLOCATE(APARAMS_COMP(MXPARAMS_COMP,JPMXNPARAM,NOBGROUP))
  ALLOCATE(NPARAMS_COMP(JPMXNPARAM,NOBGROUP))

  NPARAMS_COMP(:,:)=0
ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_eval:sum_initialise',1,ZHOOK_HANDLE)

END SUBROUTINE SUM_INITIALISE


!-----------------------------------------------------------------------------

SUBROUTINE SUM_COMPLETE (KNSET)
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

INTEGER(KIND=JPIM),INTENT(IN)  :: KNSET 

INTEGER(KIND=JPIM) :: JBGRP, JSET
INTEGER(KIND=JPIM) :: INP, IBEG, IEND, INPARAMS(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZP(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZPARAMS(:)
CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (sum_complete)'

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VarBC_eval:sum_complete',0,ZHOOK_HANDLE)

IF (.NOT.LREPRO4DVAR) THEN
 
  ALLOCATE(ZPARAMS(NOBPARAM))
 
  ! Sum the components of the bias parameters locally
  IBEG = 1
  DO JBGRP = 1, NOBGROUP
    IEND = IBEG + YVARBC(JBGRP)%NPARAM - 1
    IF (YVARBC(JBGRP)%NPARAM > 0) THEN
      ZPARAMS(IBEG:IEND) = 0.0_JPRB
      DO JSET=1,KNSET
        ZPARAMS(IBEG:IEND) = ZPARAMS(IBEG:IEND) &
                        &  + APARAMS_COMP(JSET,1:YVARBC(JBGRP)%NPARAM,JBGRP)
      ENDDO
    ENDIF
    IBEG = IEND + 1
  ENDDO

  ! Sum across processors
  CALL GSTATS(517,0)
  CALL MPL_ALLREDUCE(ZPARAMS, 'sum', LDREPROD=.TRUE.,CDSTRING='VARBC_EVAL:SUM_COMPLETE')
  CALL GSTATS(517,1)
  IBEG = 1
  DO JBGRP = 1, NOBGROUP
    IEND = IBEG + YVARBC(JBGRP)%NPARAM - 1
    YVARBC(JBGRP)%APARAMS = YVARBC(JBGRP)%APARAMS + ZPARAMS(IBEG:IEND)
    IBEG = IEND + 1
  ENDDO

  DEALLOCATE(ZPARAMS)
  IF (KNSET > 0) DEALLOCATE(APARAMS_COMP)

ELSE

  DO JBGRP = 1, NOBGROUP
    INP = YVARBC(JBGRP)%NPARAM
    CALL GSTATS(517,0)
    INPARAMS(1:INP) = NPARAMS_COMP(1:INP,JBGRP)
    CALL ORDER_INDEP_GLOBAL_SUM2(APARAMS_COMP(:,:,JBGRP),ZP,INP,1,INPARAMS)
    YVARBC(JBGRP)%APARAMS(1:INP) = YVARBC(JBGRP)%APARAMS(1:INP) + ZP(1:INP) 
    CALL GSTATS(517,1)
  ENDDO

  DEALLOCATE(APARAMS_COMP,NPARAMS_COMP) 

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_eval:sum_complete',1,ZHOOK_HANDLE)

END SUBROUTINE SUM_COMPLETE

!-----------------------------------------------------------------------------

END MODULE VARBC_EVAL
