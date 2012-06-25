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
!------------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB, JPIB
USE yomhook , ONLY : LHOOK, DR_HOOK
USE yomancs , ONLY : RMDI 
USE yomvar  , ONLY : LREPRO4DVAR
USE oml_mod , ONLY : OML_MY_THREAD
USE yomdb

USE varbc_setup, ONLY : YVARBC, NHSTBINS, NHSTFGDEP_COMP, &
                      & APARAMS_COMP, IPARAMS_COMP, IMASKRS 
USE varbc_pred , ONLY : JPMXNPRED
USE varbc_rad  , ONLY : NCLD_AIRS                   

!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC varbc_bias, varbc_biastl, varbc_biasad

INTERFACE varbc_bias
  MODULE PROCEDURE eval_bias
END INTERFACE varbc_bias

INTERFACE varbc_biastl
  MODULE PROCEDURE eval_biastl
END INTERFACE varbc_biastl

INTERFACE varbc_biasad
  MODULE PROCEDURE eval_biasad
END INTERFACE varbc_biasad


INTEGER(KIND=JPIM), PARAMETER :: jpmxnp = JPMXNPRED+1

CHARACTER(LEN=*), PARAMETER :: modname = 'VarBC_eval'

! ========
CONTAINS
! ========

SUBROUTINE eval_bias (kxvarbc, kmxcount, kcount, kdlen, klen, &
                            &  kpred, ppred, pomf, pbias)  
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
!      pomf     = uncorrected observation minus first-guess
!              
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
REAL(KIND=JPRB)   ,INTENT(IN)  :: pomf(kdlen,kmxcount) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: pbias(kdlen,kmxcount) 

INTEGER(KIND=JPIM) :: ipf, ibd, ix, ip, ib
INTEGER(KIND=JPIM) :: itid
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (eval_bias)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook(myname,0,zhook_handle)

itid = OML_MY_THREAD()
pbias(1:kdlen,1:kmxcount) = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO ibd = 1, kmxcount  
  DO ipf = 1, klen
    IF (ibd>kcount(ipf)) CYCLE
    ix = kxvarbc(ipf,ibd)            
    IF (ix==0) CYCLE

    ! Bias prediction
    !----------------
    IF (ANY(YVARBC(ix)%APARAMS==RMDI)) THEN
      pbias(ipf,ibd) = RMDI
    ELSE  
      DO ip = 1, YVARBC(ix)%NPARAM
        pbias(ipf,ibd) = pbias(ipf,ibd) &
                     & + YVARBC(ix)%APARAMS(ip) * ppred(YVARBC(ix)%NPREDCS(ip),ipf)
      ENDDO
    ENDIF  

    ! Accumulate statistics for histogram (to be finalized in varbc_setup)
    ! --------------------------------------------------------------------
    IF (pomf(ipf,ibd)/=RMDI) THEN

      ib = NINT( NHSTBINS * ( 0.5 + pomf(ipf,ibd) / YVARBC(ix)%DFGDEP ) )
      IF ((ib>0).AND.(ib<=NHSTBINS)) NHSTFGDEP_COMP(ix,ib,itid) = &
                                   & NHSTFGDEP_COMP(ix,ib,itid) + 1
    ENDIF  
  ENDDO
ENDDO

IF (lhook) CALL dr_hook(myname,1,zhook_handle)

END SUBROUTINE eval_bias
!-----------------------------------------------------------------------------

SUBROUTINE eval_biastl (kxvarbc, kmxcount, kcount, kdlen, klen, &
                      & kpred, ppred, kvisnir, plat, plon, pomf, pbias)  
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
!      kvisnir  = AIRS Visible NearInfraRed cloud percentage
!      plat     = latitude in degrees
!      plon     = longitude in degrees
!      pomf     = uncorrected observation minus first-guess
!              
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
INTEGER(KIND=JPIM),INTENT(IN)  :: kvisnir(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: plat(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: plon(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: pomf(kdlen,kmxcount) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: pbias(kdlen,kmxcount) 

INTEGER(KIND=JPIM) :: ipf, ibd, ix, ip, ib
REAL(KIND=JPRB)    :: zalpha, znorm, zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (eval_biastl)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook(myname,0,zhook_handle)
pbias(1:kdlen,1:kmxcount) = 0.0_JPRB

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO ibd = 1, kmxcount  
  DO ipf = 1, klen
    IF (ibd>kcount(ipf)) CYCLE
    ix = kxvarbc(ipf,ibd)            
    IF (ix==0) CYCLE

    ! Masking
    ! -------
    IF ((YVARBC(ix)%LLMASKCLD) .AND. & 
         & (kvisnir(ipf) > NCLD_AIRS)) CYCLE  !! AIRS VISNIR cloud cover

    IF ((YVARBC(ix)%LLMASKRS) .AND. & 
         & (IMASKRS(MOD(NINT(plon(ipf)),360)+1,NINT(90.0-plat(ipf))+1) == 0)) &
         &                             CYCLE  !! Not near radiosondes

    ! Bias evaluation
    !----------------
    DO ip = 1, YVARBC(ix)%NPARAM
      IF (.NOT. YVARBC(ix)%LLCONST(ip)) &
                          & pbias(ipf,ibd) = pbias(ipf,ibd) &
                          & + YVARBC(ix)%APARAMS(ip) * ppred(YVARBC(ix)%NPREDCS(ip),ipf)
    ENDDO

  ENDDO
ENDDO

IF (lhook) CALL dr_hook(myname,1,zhook_handle)

END SUBROUTINE eval_biastl
!-----------------------------------------------------------------------------

SUBROUTINE eval_biasad (kset, kxvarbc, kmxcount, kcount, kdlen, klen, &
                      & kpred, ppred, kvisnir, plat, plon, pomf, pbias)  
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
!      kvisnir  = AIRS Visible NearInfraRed cloud percentage
!      plat     = latitude in degrees
!      plon     = longitude in degrees
!      pomf     = uncorrected observation minus first-guess
!      pbias    = bias estimates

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
INTEGER(KIND=JPIM),INTENT(IN)  :: kvisnir(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: plat(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: plon(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)  :: pomf(kdlen,kmxcount) 
REAL(KIND=JPRB)   ,INTENT(IN) :: pbias(kdlen,kmxcount) 

INTEGER(KIND=JPIM) :: ipf, ibd, ix, ib, ip
REAL(KIND=JPRB)    :: zalpha, znorm, zhook_handle, ZMAX

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (eval_biasad)'

!------------------------------------------------------------------------

IF (lhook) CALL dr_hook(myname,0,zhook_handle)

! Bias correction according to VarBC group index (varbc_ix@body) 
! --------------------------------------------------------------
DO ibd = 1, kmxcount  
  DO ipf = 1, klen
    IF (ibd>kcount(ipf)) CYCLE
    ix = kxvarbc(ipf,ibd)            
    IF (ix==0) CYCLE

    IF ((YVARBC(ix)%LLMASKCLD) .AND. & 
         & (kvisnir(ipf) > NCLD_AIRS)) CYCLE  !! AIRS VISNIR cloud cover

    IF ((YVARBC(ix)%LLMASKRS) .AND. & 
         & (IMASKRS(MOD(NINT(plon(ipf)),360)+1,NINT(90.0-plat(ipf))+1) == 0)) &
         &                             CYCLE  !! Not near radiosondes

    ! Bias evaluation
    !----------------
    IF (.NOT. LREPRO4DVAR) THEN
      DO ip = 1, YVARBC(ix)%NPARAM
        IF (.NOT. YVARBC(ix)%LLCONST(ip)) &
                 & APARAMS_COMP(ix,ip,kset) = APARAMS_COMP(ix,ip,kset)   &
                 &            + pbias(ipf,ibd)*ppred(YVARBC(ix)%NPREDCS(ip),ipf)
      ENDDO
    ELSE

! For bit reproducible sum we do sum's in 64-bit integers - to guard
! against integer overflow we check in reals first. The reals have
! been scaled by 10**6 before summing.

      ZMAX = 2*(1024_JPIB**6-1)
      DO ip = 1, YVARBC(ix)%NPARAM
        IF (.NOT. YVARBC(ix)%LLCONST(ip)) THEN
          IF (IPARAMS_COMP(ix,ip,kset) &
            & + 1000000.0_JPRB*pbias(ipf,ibd) * ppred(YVARBC(ix)%NPREDCS(ip),ipf)  &
                                & >  ZMAX .OR. &
            & IPARAMS_COMP(ix,ip,kset) &
            & + 1000000.0_JPRB*pbias(ipf,ibd) * ppred(YVARBC(ix)%NPREDCS(ip),ipf)  &
                                & < -ZMAX) THEN
             CALL ABOR1(myname//': sum may exceed 64bit integer limit')
          ENDIF
          IPARAMS_COMP(ix,ip,kset) = IPARAMS_COMP(ix,ip,kset)   &
            & + INT(1000000.0_JPRB*pbias(ipf,ibd) * ppred(YVARBC(ix)%NPREDCS(ip),ipf),JPIB)
        ENDIF
      ENDDO
    ENDIF

  ENDDO
ENDDO

IF (lhook) CALL dr_hook(myname,1,zhook_handle)

END SUBROUTINE eval_biasad
!-----------------------------------------------------------------------------

END MODULE VARBC_eval
