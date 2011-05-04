!     ------------------------------------------------------------------
!*    NAMELIST NAMJG - First guess constraint (Jb) CONTROL PARAMETERS

!     W. HECKLEY   ECMWF   91-02-20

!        The up-to-date comments of the variables can be found in the
!        source of common YOMJG and YOMWAVELET

NAMELIST/NAMJG/&
             &NGEOBAL, NGEOCOR, NJBVERB, &
             &N_BGMEMBERS, N_BGDATES, NSMIN_WAVELET, &
             &NPSMAX, N_SPJB_VARS, &
             &CINBGSTATES, &
             &REDNMC, RAMENER, RSCENER, RJB_CSLEN, SKYLINE_TOL, &
             &LREDNMCQ, REDNMC_Q, LSBQ_STRATOLOW, &
             &LFACHRO, &
             &LRDQERR, L3DBGERR,&
             &LCFCE,   LJBTEST, L_JBVCOORD, LJB_UNIVARIATE, &
             &LJB_OMEGA_BALANCE, LJB_NONLINEAR_BALANCE, &
             &LJB_OMEGA_BALANCE_RELAX, LJB_NONLINEAR_BALANCE_RELAX, &
             &LJB_NONLINEAR_CVHUM, LJB_NONLINEAR_CVO3, &
             &LJB_SUPSAT, LJBBALBETA, ELC, &
             &LJBENER, LCORCOSU, LCORCOSU_VCOR, LSPFCE,&
             &LCLMSFCE,LJBWAVELET, LJBWSTATS, &
             &LJBZERO,LJTZERO,LJPZERO,LJLZERO, &
             &LFLTBGVARENS, LFLTBGCALC, LOBJTRUNC,&
             &NSMAXT, NFLEVTR, LINFLATCALC, LENSMEAN_CALC, &
             &LSBLATLONG, LBALSTRATO, NLEVBAL0, NLEVBAL1, LJB_TLBALSTAT, &
             &NLEV_REDINC, LCTLFG

!     ------------------------------------------------------------------

