MODULE VARBC_eval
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

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : LHOOK, DR_HOOK
USE yomancs , ONLY : RMDI
USE yomdimo , ONLY : NOBTOT
USE yomlun  , ONLY : NULERR !, nulout
USE yomvar  , ONLY : LREPRO4DVAR
USE oml_mod , ONLY : OML_MY_THREAD
USE ORDER_INDEPENDENT_SUMMATION_MOD, ONLY : ORDER_INDEP_GLOBAL_SUM2
USE mpl_module, ONLY: mpl_allreduce
USE yomdb

USE varbc_setup, ONLY : YVARBC, NHSTBINS, NHSTFGDEP_COMP, &
                      & IMASKRS, NOBGROUP, JPMXNPARAM, NOBPARAM
USE varbc_rad  , ONLY : NCLD_AIRS                   
!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC varbc_bias, varbc_hist, varbc_biastl, varbc_biasad, &
  & varbc_sum_initialise, varbc_sum_complete

INTERFACE varbc_bias
  MODULE PROCEDURE eval_bias
END INTERFACE varbc_bias

INTERFACE varbc_hist
  MODULE PROCEDURE hist_stats
END INTERFACE varbc_hist

INTERFACE varbc_biastl
  MODULE PROCEDURE eval_biastl
END INTERFACE varbc_biastl

INTERFACE varbc_biasad
  MODULE PROCEDURE eval_biasad
END INTERFACE varbc_biasad

INTERFACE varbc_sum_initialise
  MODULE PROCEDURE sum_initialise
END INTERFACE varbc_sum_initialise

INTERFACE varbc_sum_complete
  MODULE PROCEDURE sum_complete
END INTERFACE varbc_sum_complete

CHARACTER(LEN=*), PARAMETER :: modname = 'VarBC_eval'

! Arrays for parallel summation
! -----------------------------
INTEGER(KIND=JPIM) :: jpmxparams_comp = 10000
INTEGER(KIND=JPIM) :: mxparams_comp
REAL(KIND=JPRB),    ALLOCATABLE :: aparams_comp(:,:,:) ! aparams partial sum 
INTEGER(KIND=JPIM), ALLOCATABLE :: nparams_comp(:,:)   ! aparams number of terms

#include "abor1.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE eval_bias (kxvarbc, kmxcount, kcount, kdlen, klen, &
                            &  kpred, ppred, pbias)  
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

INTEGER(KIND=JPIM),INTENT(IN)  :: kmxcount 
INTEGER(KIND=JPIM),INTENT(IN)  :: kdlen 
INTEGER(KIND=JPIM),INTENT(IN)  :: kxvarbc(kdlen,kmxcount) 
INTEGER(KIND=JPIM),INTENT(IN)  :: kcount(kdlen) 
INTEGER(KIND=JPIM),INTENT(IN)  :: klen 
INTEGER(KIND=JPIM),INTENT(IN)  :: kpred 
REAL(KIND=JPRB)   ,INTENT(IN)  :: ppred(0:kpred,klen) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: pbias(kdlen,kmxcount) 
REAL(KIND=JPRB)  :: zpred(0:kpred,klen) 

INTEGER(KIND=JPIM) :: ipf, ibd, ix, ip, ib
INTEGER(KIND=JPIM) :: itid
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (eval_bias)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('VarBC_eval:eval_bias',0,zhook_handle)

itid = OML_MY_THREAD()
pbias(1:kdlen,1:kmxcount) = 0.0_JPRB

zpred=ppred
WHERE (zpred(:,:)==RMDI) zpred = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO ibd = 1, kmxcount  
  DO ipf = 1, klen
!   write(nulout,'('' ibd, ipf= '',3(i10,x))') ibd, ipf, kcount(ipf)
!   call flush(nulout)
    IF (ibd>kcount(ipf)) CYCLE
    ix = kxvarbc(ipf,ibd)            
    IF (ix==0) CYCLE

    ! Bias prediction
    !----------------
!   write(nulout,'('' ix= '',i10)') ix
!   call flush(nulout)
    IF (ANY(YVARBC(ix)%APARAMS==RMDI)) THEN
!     write(nulout,'('' pbias set to RMDI'')')
!     call flush(nulout)
      pbias(ipf,ibd) = RMDI
    ELSE  
!     write(nulout,'('' pbias not set to RMDI'',i10)') YVARBC(ix)%NPARAM
!     call flush(nulout)
      DO ip = 1, YVARBC(ix)%NPARAM
!       write(nulout,'('' ip= '',i10,x,f15.4,x,i10,x,f15.4)') ip,YVARBC(ix)%APARAMS(ip),&
!                                     & YVARBC(ix)%NPREDCS(ip),ppred(YVARBC(ix)%NPREDCS(ip),ipf) 
!       call flush(nulout)
        pbias(ipf,ibd) = pbias(ipf,ibd) &
                     & + YVARBC(ix)%APARAMS(ip) * zpred(YVARBC(ix)%NPREDCS(ip),ipf)
      ENDDO
    ENDIF  

  ENDDO
ENDDO

IF (lhook) CALL dr_hook('VarBC_eval:eval_bias',1,zhook_handle)

END SUBROUTINE eval_bias
!-----------------------------------------------------------------------------

SUBROUTINE hist_stats (kxvarbc, kmxcount, kcount, kdlen, klen, pomf)  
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

INTEGER(KIND=JPIM),INTENT(IN)  :: kmxcount 
INTEGER(KIND=JPIM),INTENT(IN)  :: kdlen 
INTEGER(KIND=JPIM),INTENT(IN)  :: kxvarbc(kdlen,kmxcount) 
INTEGER(KIND=JPIM),INTENT(IN)  :: kcount(kdlen) 
INTEGER(KIND=JPIM),INTENT(IN)  :: klen 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pomf(kdlen,kmxcount) 

INTEGER(KIND=JPIM) :: ipf, ibd, ix, ip, ib
INTEGER(KIND=JPIM) :: itid
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (hist_stats)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('VarBC_eval:hist_stats',0,zhook_handle)

itid = OML_MY_THREAD()
DO ibd = 1, kmxcount  
  DO ipf = 1, klen
    IF (ibd>kcount(ipf)) CYCLE
    ix = kxvarbc(ipf,ibd)            
    IF (ix==0) CYCLE

    ! Accumulate statistics for histogram (to be finalized in varbc_setup)
    ! --------------------------------------------------------------------
    IF (pomf(ipf,ibd)/=RMDI .and. .not. YVARBC(ix)%llmode) THEN
      if ( abs(YVARBC(ix)%DFGDEP) < 0.0000000001_JPRB ) then
         ib=0
      else 
         ib = NINT( NHSTBINS * ( 0.5 + pomf(ipf,ibd) / YVARBC(ix)%DFGDEP ) )
      endif
      IF ((ib>0).AND.(ib<=NHSTBINS)) NHSTFGDEP_COMP(ix,ib,itid) = &
                                   & NHSTFGDEP_COMP(ix,ib,itid) + 1
    ENDIF  
  ENDDO
ENDDO

IF (lhook) CALL dr_hook('VarBC_eval:hist_stats',1,zhook_handle)

END SUBROUTINE hist_stats
!-----------------------------------------------------------------------------

SUBROUTINE eval_biastl (kxvarbc, kmxcount, kcount, kdlen, klen, &
                      & kpred, ppred, plat, plon, pbias, pcld, kvisnir)  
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

INTEGER(KIND=JPIM),INTENT(IN)  :: kmxcount 
INTEGER(KIND=JPIM),INTENT(IN)  :: kdlen 
INTEGER(KIND=JPIM),INTENT(IN)  :: kxvarbc(kdlen,kmxcount) 
INTEGER(KIND=JPIM),INTENT(IN)  :: kcount(kdlen) 
INTEGER(KIND=JPIM),INTENT(IN)  :: klen 
INTEGER(KIND=JPIM),INTENT(IN)  :: kpred 
REAL(KIND=JPRB)   ,INTENT(IN)  :: ppred(0:kpred,klen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: plat(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: plon(kdlen)
REAL(KIND=JPRB)   ,INTENT(OUT) :: pbias(kdlen,kmxcount) 
REAL(KIND=JPRB)   ,INTENT(IN),OPTIONAL  :: pcld(kdlen,kmxcount) 
INTEGER(KIND=JPIM),INTENT(IN),OPTIONAL  :: kvisnir(kdlen)
REAL(KIND=JPRB)  :: zpred(0:kpred,klen) 

INTEGER(KIND=JPIM) :: ipf, ibd, ix, ip
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (eval_biastl)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('VarBC_eval:eval_biastl',0,zhook_handle)
pbias(1:kdlen,1:kmxcount) = 0.0_JPRB

zpred=ppred
WHERE (zpred(:,:)==RMDI) zpred = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO ibd = 1, kmxcount  
  DO ipf = 1, klen
    IF (ibd>kcount(ipf)) CYCLE
    ix = kxvarbc(ipf,ibd)            
    IF (ix==0) CYCLE

    ! Masking
    ! -------
    IF(PRESENT(pcld))THEN
      IF ((YVARBC(ix)%LLMASKCLD) .AND. & 
!    !     & (kvisnir(ipf) > NCLD_AIRS)) CYCLE  !! AIRS VISNIR cloud cover
          & (pcld(ipf,ibd) > 0 )) CYCLE 
    ENDIF

    IF ((YVARBC(ix)%LLMASKRS) .AND. & 
         & (IMASKRS(MOD(NINT(plon(ipf)),360)+1,NINT(90.0-plat(ipf))+1) == 0)) &
         &                             CYCLE  !! Not near radiosondes

    ! Bias evaluation
    !----------------
    DO ip = 1, YVARBC(ix)%NPARAM
      IF (.NOT. YVARBC(ix)%LLCONST(ip)) &
                          & pbias(ipf,ibd) = pbias(ipf,ibd) &
                          & + YVARBC(ix)%APARAMS(ip) * zpred(YVARBC(ix)%NPREDCS(ip),ipf)
    ENDDO

  ENDDO
ENDDO

IF (lhook) CALL dr_hook('VarBC_eval:eval_biastl',1,zhook_handle)

END SUBROUTINE eval_biastl
!-----------------------------------------------------------------------------

SUBROUTINE eval_biasad (kset, kxvarbc, kmxcount, kcount, kdlen, klen, &
                      & kpred, ppred, plat, plon, pbias, pcld, kvisnir)  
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

INTEGER(KIND=JPIM),INTENT(IN)  :: kset 
INTEGER(KIND=JPIM),INTENT(IN)  :: kmxcount 
INTEGER(KIND=JPIM),INTENT(IN)  :: kdlen 
INTEGER(KIND=JPIM),INTENT(IN)  :: kxvarbc(kdlen,kmxcount) 
INTEGER(KIND=JPIM),INTENT(IN)  :: kcount(kdlen) 
INTEGER(KIND=JPIM),INTENT(IN)  :: klen 
INTEGER(KIND=JPIM),INTENT(IN)  :: kpred 
REAL(KIND=JPRB)   ,INTENT(IN)  :: ppred(0:kpred,klen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: plat(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: plon(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN) :: pbias(kdlen,kmxcount) 
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL  :: pcld(kdlen,kmxcount) 
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL  :: kvisnir(kdlen)
REAL(KIND=JPRB)  :: zpred(0:kpred,klen) 

INTEGER(KIND=JPIM) :: ipf, ibd, ix, ip
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (eval_biasad)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('VarBC_eval:eval_biasad',0,zhook_handle)

zpred=ppred
WHERE (zpred(:,:)==RMDI) zpred = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO ibd = 1, kmxcount  
  DO ipf = 1, klen
    IF (ibd>kcount(ipf)) CYCLE
    ix = kxvarbc(ipf,ibd)            
    IF (ix==0) CYCLE

    IF(PRESENT(PCLD))THEN 
      IF ((YVARBC(ix)%LLMASKCLD) .AND. & 
!         & (kvisnir(ipf) > NCLD_AIRS)) CYCLE  !! AIRS VISNIR cloud cover
         & (pcld(ipf,ibd) > 0)) CYCLE
    ENDIF
    IF ((YVARBC(ix)%LLMASKRS) .AND. & 
         & (IMASKRS(MOD(NINT(plon(ipf)),360)+1,NINT(90.0-plat(ipf))+1) == 0)) &
         &                             CYCLE  !! Not near radiosondes

    ! Bias evaluation
    !----------------
    IF (.NOT. LREPRO4DVAR) THEN
      DO ip = 1, YVARBC(ix)%NPARAM
        IF (.NOT. YVARBC(ix)%LLCONST(ip)) THEN
          APARAMS_COMP(kset,ip,ix) = APARAMS_COMP(kset,ip,ix)   &
            & + pbias(ipf,ibd)*zpred(YVARBC(ix)%NPREDCS(ip),ipf)
        ENDIF
      ENDDO
    ELSE
!$OMP CRITICAL
      DO ip = 1, YVARBC(ix)%NPARAM
        IF (.NOT. YVARBC(ix)%LLCONST(ip)) THEN
          NPARAMS_COMP(ip,ix) = NPARAMS_COMP(ip,ix) + 1
          IF (NPARAMS_COMP(ip,ix) > MXPARAMS_COMP) THEN
            WRITE(nulerr,*) myname//': group ', ix, ' parameter: ', ip, &
           &  'mxparams_comp', mxparams_comp
            CALL ABOR1(myname//': NPARAMS_COMP > MXPARAMS_COMP')
          ENDIF
          APARAMS_COMP(NPARAMS_COMP(ip,ix),ip,ix) = &
            & pbias(ipf,ibd)*zpred(YVARBC(ix)%NPREDCS(ip),ipf)
        ENDIF
      ENDDO
!$OMP END CRITICAL
    ENDIF
  ENDDO
ENDDO

IF (lhook) CALL dr_hook('VarBC_eval:eval_biasad',1,zhook_handle)

END SUBROUTINE eval_biasad
!-----------------------------------------------------------------------------

SUBROUTINE sum_initialise (knset)  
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

INTEGER(KIND=JPIM),INTENT(IN)  :: knset 

INTEGER(KIND=JPIM) :: j
REAL(KIND=JPRB)    :: zhook_handle
CHARACTER(LEN=*), PARAMETER :: myname = modname//' (sum_initialise)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('VarBC_eval:sum_initialise',0,zhook_handle)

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

IF (lhook) CALL dr_hook('VarBC_eval:sum_initialise',1,zhook_handle)

END SUBROUTINE sum_initialise


!-----------------------------------------------------------------------------

SUBROUTINE sum_complete (knset)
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

INTEGER(KIND=JPIM),INTENT(IN)  :: knset 

INTEGER(KIND=JPIM) :: JBGRP, JSET
INTEGER(KIND=JPIM) :: INP, IBEG, IEND, INPARAMS(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZP(JPMXNPARAM)
REAL(KIND=JPRB)    :: zhook_handle
REAL(KIND=JPRB), ALLOCATABLE :: zparams(:)
CHARACTER(LEN=*), PARAMETER :: myname = modname//' (sum_complete)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook('VarBC_eval:sum_complete',0,zhook_handle)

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
  CALL MPL_ALLREDUCE(zparams, 'sum', ldreprod=.TRUE.,CDSTRING='VARBC_EVAL:SUM_COMPLETE')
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

IF (lhook) CALL dr_hook('VarBC_eval:sum_complete',1,zhook_handle)

END SUBROUTINE sum_complete

!-----------------------------------------------------------------------------

END MODULE VARBC_eval
