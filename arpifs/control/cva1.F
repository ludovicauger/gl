      SUBROUTINE CVA1


      USE YOMDIM   , ONLY : NDGL     ,NFLEV    ,NFLEVG
      USE YOMDIMO  , ONLY : NOBFNUM
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPW      ,SPS      ,SPSPD    ,SPSVD    ,SPSV     ,
     &            SPSP     ,SPOR
      USE YOMVAR   , ONLY : CFNSIGF  ,NITER    ,NSIMU    ,NINFRA   ,
     &            NMIMP    ,NSIM4D   ,NDIAG    ,NSIM4DL  ,NUPTRA   ,
     &            NBGVECS  ,RDX      ,RXMIN    ,RCVGE    ,LTEST    ,
     &            LTRREF   ,LWRIFI   ,LAVCGL   ,LMOSCARQ ,LWRISIGA ,
     &            LWRISIGF
      USE YOMVFP   , ONLY : LARCHFP
      USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG
      USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LGUESS   ,LOBS     ,
     &            LOBSREF  ,LOBSIO   ,LSIMOB   ,LELAM    ,LSLAG
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI    ,LRFILAF
      USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
      USE YOMCUN   , ONLY : CMAFILES
      USE YOMECTAB , ONLY : NTSLPT   ,NTSLOTNO
      USE YOMIOMI  , ONLY : NMUPD    ,NMTRA    ,LINMEM   ,LWARM
      USE YOEPHY   , ONLY : LEPHYS   ,LEAERO   ,LECOND   ,LECUMF   ,
     &            LEDCLD   ,LEEVAP   ,LEGWDG   ,LEOZOC   ,LEQNGT   ,
     &            LERADC   ,LERADI   ,LERADS   ,LESATU   ,LESICE   ,
     &            LESURF   ,LEVDIF   ,LEDYNT   ,LEZERO   ,LAGPHY
      USE YOPHLC   , ONLY : LSPHLC   ,LVDFLC   ,LSDRLC   ,LZMCON   ,
     &            LKEXP
      USE YOPHNC   , ONLY : LETRAJP
      USE YOMVRTL  , ONLY : L131TL
      USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LCVRA    ,LGWD     ,
     &            LHMTO    ,LNEBCO   ,LNEBT    ,LRAY     ,LSFHYD   ,
     &            LSTRA    ,LTHERMO  ,LVDIF    ,LNEBN    ,LCVPP
      USE YOMPHY0  , ONLY : USURIC
      USE YOMPHY2  , ONLY : XMULAF
      USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LIOTRPS  
      USE YOMLCZ   , ONLY : LJACDAV
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMDYN   , ONLY : LFREIN

#ifdef DOC

!**** *CVA1*  - Controls variational assimilation job at level 1.

!     Purpose.
!     --------
!           Controls variational assimilation job at level 1.

!**   Interface.
!     ----------
!        *CALL* *CVA1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.   SU1YOM - initialize level 1 commons
!     ----------   LFIOUV - Open indexed files
!                  SUALLT - allocate additional memory for trajectory
!                  COSTRA - compute cost-function (diagnostic)
!                  EVCOST - compute cost-function (diagnostic)
!                  SUUNLT - release memory for trajectory
!                  SUSPEC - initialize initial conditions
!                  CNT2   - control integration of model at level 2
!                  CAIN   - canonical injection
!                  CHAVARIN- change variable
!                  SUOBS  - Initialize obs. processing
!                  HORCST - Horizontal interpolation of constant fields
!                  SIM4D  - simulator (for X computes J and grad(J) )
!                  SCAAS  - scalar product computation
!                  GRTEST - test of gradient
!                  CTONB  - change of base (for M1QN3 only)
!                  CTCAB  - change of base inverse (for M1QN3 only)
!                  M1GCx  - minimization algorithm (X = 2 or 3)
!                  M1QNX  - minimization algorithm (X = 2 or 3)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        MODIFIED BY D. VASILJEVIC : 90-11-13
!        MODIFIED BY F. RABIER AND J.N THEPAUT : 91-01-15 (diagnostics)
!        MODIFIED BY D. VASILJEVIC : 90-11-13
!        MODIFIED BY W. HECKLEY    : 91-02-20
!        MODIFIED BY D. VASILJEVIC : 91-02-18
!        MODIFIED BY D. VASILJEVIC : 91-05-23
!        MODIFIED BY J.N THEPAUT : 91-09-16 (minimisation algorithms)
!        Bill Heckley and Ross Hoffman: 92-03-06  (RXMIN defined in SUVAR)
!        P.Courtier preconditioning (for cy9).
!        P.Courtier LSIMOB cleaning (for cy10).
!        J.N Thepaut : 94-07-12 - intro of TL incremental.
!        Mike Fisher : 95-01-20 - options to minimize using CONGRAD and
!                                 to generate random background vectors
!        L. Isaksen  : 95-06-06 - Reordering of spectral arrays
!        M. Hamrud   : 95-10-01 - Interface block for SUSPEC
!        M. Fisher   : 95-09-20 - Determine convergence using RCVGE
!        F. Bouttier : 96-01-11 - New GRTEST, cleaning, rm VATRA, call SUHESS
!        P.Courtier  : 96-03-05 - Cleaning lsimob=.t.
!        F.Rabier    : 96-10-15 - Move 'read ITBMIN' from getmini to suhess
!        F.Veerse    : 97-06-04 - Call to GETMINI for cold start at DMN
!        M.Janiskova : 97-06-12 - Set-up simplified phys.param.of Meteo-France
!        J.Barkmeijer: 96-12-12 - option to compute SV's using 3D-Var Hessian
!        F.Veerse    : 97-11-13 - LFREIN=.T. for DMN eulerian reference traj.
!        M.Janiskova : 97-11-14 - changed set-up of MF low res. physics
!        L.Dragulanescu:97-11-04- 3DVAR ALADIN
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      INTEGER ITBLEN  (NDGL+1)
      INTEGER ITBMIN  (5)
      REAL ZVATRA(NMTRA)

      EXTERNAL SIM4D,SCAAS,CTONB,CTCAB

      INTERFACE
#include "suspec.h"
      END INTERFACE

      REAL :: ZSPUB(1:NFLEV), ZSPVB(1:NFLEV)

!     ------------------------------------------------------------------

!*       1.   Estimate variances of background error
!             --------------------------------------

      IF (LAVCGL .OR. NBGVECS.GT.0) CALL BGVECS

!*       1.1   Initialize level 1 commons.
!              ---------------------------

      IREP=0
      CALL SU1YOM
      IF (((NCONF.EQ.131.OR.NCONF.EQ.101.OR.NCONF.EQ.151)
     &     .AND.LWARM .AND..NOT.LAVCGL)
     &    .OR.(NCONF.EQ.131.AND..NOT.LECMWF.AND..NOT.LAVCGL
     &    .AND.NUPTRA.GT.0)) THEN

        CALL GETMINI
      ENDIF

!     ------------------------------------------------------------------

!*       2.    SIMULATED OBSERVATIONS.
!              -----------------------

      IF(LSIMOB)THEN
        CALL SUALLT7
        LLINOR=.FALSE.
        IF(LELAM)THEN
          LLFIRST=.TRUE.
          LLSPOR=.FALSE.
        ENDIF 
        CALL SUSPEC(LLFIRST,2,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,SPSV,SPSP,
     &   SPOR,SPSPD,SPSVD,ZSPUB,ZSPVB,LLINOR,LLSPOR)
        LTRREF=.TRUE.
        IF(LELAM)THEN
          DO JLEV=1,NFLEVG
            SPUB(JLEV)=ZSPUB(JLEV)
            SPVB(JLEV)=ZSPVB(JLEV)
          ENDDO
        ENDIF
        CALL CNT2
        LTRREF=.FALSE.
      ENDIF

!*
!     ------------------------------------------------------------------

!        3.       REAL OBSERVATIONS
!                 -----------------

      IF(.NOT.LSIMOB)THEN

!*          3.1   DEFINE TIME SLOT

        IF(NCONF.EQ.151.OR.(NCONF.EQ.131.AND.NSTOP.EQ.0))    THEN
          NTSLOTNO=1
        ENDIF

!*          3.2   INITIALISE THE PROCESSING FOR THE OBSERVATION
!                 CONSTRAINT

        IF(LOBS)    THEN
          CALL SUOBS
        ENDIF
      ENDIF

!*     3.3     Initialize reference trajectory and compare with obs.

      IF(NCONF.EQ.131.AND..NOT.LSIMOB) THEN
        IF(NUPTRA.EQ.0) THEN
          IF(LGUESS) THEN
            CALL SP7TO3
          ELSE
            CALL UPSPEC
          ENDIF
        ELSE
          IF (LELAM) THEN
            CALL ECAIN(NVADIM,VAZX)
          ELSE
            CALL CAIN(NVADIM,VAZX)
          ENDIF
          CALL CHAVARIN
        ENDIF
        IF (LOBS) THEN
          LOBSREF=.TRUE.
        ELSE
          LOBSREF=.FALSE.
        ENDIF
        CALL SUCOS
        LRFILAF=.FALSE.
        N1POS=0
        IF (.NOT.LECMWF.AND..NOT.LSLAG) THEN
         LLFREIN=LFREIN
         LFREIN=.TRUE.
        ENDIF
        CALL CNT2
        IF (.NOT.LECMWF.AND..NOT.LSLAG) LFREIN=LLFREIN
        N1POS=1
        LOBSREF=.FALSE.

        IF(L131TL.AND..NOT.LJACDAV) THEN
          IF (LECMWF) THEN
            LEPHYS=.FALSE.
            LEVDIF=.FALSE.
            LESURF=.FALSE.
            LECOND=.FALSE.
            LECUMF=.FALSE.
            LEEVAP=.FALSE.
            LEGWDG=.FALSE.
            LEOZOC=.FALSE.
            LEQNGT=.FALSE.
            LERADC=.FALSE.
            LERADI=.FALSE.
            LERADS=.FALSE.
            LESICE=.FALSE.
            LEAERO=.FALSE.
            LEDCLD=.FALSE.
            LEDYNT=.FALSE.
            LEZERO=.FALSE.
            LESATU=.FALSE.
            LAGPHY=.FALSE.

            IF (LETRAJP.AND.LSPHLC) THEN
              WRITE(NULOUT,*)
     &         ' LINEAR PHYSICS ACTIVATED ',
     &         ' ==> SIMPLIFIED VERTICAL DIFFUSION SET TO FALSE '
            ENDIF

            IF (LETRAJP) THEN
              LEPHYS=.TRUE.
              LAGPHY=.TRUE.
              LSPHLC=.FALSE.
            ENDIF   

          ELSE
            LMPHYS=.FALSE.
            LCVPP=.FALSE.
            LTHERMO=.FALSE.
            LVDIF=.FALSE.
            LRAY=.FALSE.
            LGWD=.FALSE.
            LCVRA=.FALSE.
            LSTRA=.FALSE.
            LSFHYD=.FALSE.
            LNEBT=.FALSE.
            LNEBCO=.FALSE.
            LNEBN=.FALSE.
            LNEIGE=.FALSE.
            LHMTO=.FALSE.
            LFREIN=LLFREIN

            IF (LTRAJPS.OR.LIOTRPS) THEN
              LSIMPH=.TRUE.
              LNEIGE=.TRUE.
              LSPHLC=.FALSE.
              USURIC=0.
              XMULAF=0.
            ELSE             
              LSPHLC=.TRUE.
              LVDFLC=.TRUE.
              LSDRLC=.TRUE.
              LZMCON=.TRUE.
              LKEXP =.TRUE.
            ENDIF
          ENDIF

        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       4.    Preconditioning. (useful only when LSIMOB=.T.)
!              ---------------

      IF(LMOSCARQ) CALL MOSCA(20)

!     ------------------------------------------------------------------

!*       5.    Test of the quality of the gradient.
!              ------------------------------------

!*    5.1 Initializations.

      ZF=0.
      NSIM4D=0
      N1POS=1
      N1SDI=1
      N1GDI=1
      CALL SIM4D(4,NVADIM,VAZX,ZF,VAZG,NSIM4D)    
      ZVAZGNO=0.
      ZFI=ZF
      CALL SCAAS(NVADIM,VAZG,VAZG,ZVAZGNO)
      ZGI=ZVAZGNO
      WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED : ''
     &    ,E14.7,'' COST FUNCTION : '',E14.7)')
     &     ZGI,ZFI

!*       5.2   CHECK GRADIENT.

      IF(LTEST) THEN
        NDIAG=0
        N1POS=0
        N1SDI=0
        N1GDI=0
        NSIM4D=0
        CALL GRTEST(SIM4D,SCAAS,NVADIM,VAZX,ZF,VAZG,RDX,28)
        NSIM4D=1
        NDIAG=1
      ENDIF

!     ------------------------------------------------------------------

!* Compute singular vectors using 3D-Var Hessian

      IF(LJACDAV) CALL CUN3
!     ------------------------------------------------------------------


!*       6.    Minimization.
!              -------------

!*       6.1   INITIALIZE.

      ZDX = RXMIN
      ZDF1=ZF/NINFRA
      ZEPS=RCVGE
      IMP=NMIMP
      IO=NULOUT
      ITER=NITER
      ISIM=NSIMU
      INFO=0
      N1POS=0
      N1SDI=0
      N1GDI=0
      IF (NCONF.EQ.131.OR.NCONF.EQ.101.OR.NCONF.EQ.151) THEN
        IF (LWARM) THEN
          INFO=2
        ELSE
          INFO=0
        ENDIF
      ENDIF

!*       6.2   MINIMIZE.

      IF (LAVCGL) THEN
        CALL CONGRAD (NVADIM,VAZX,VAZG,ZEPS,ITER)
      ELSE
        CALL SUHESS(NMUPD,NVADIM,NMTRA,ZVATRA,ITBMIN,LINMEM,LWARM)
        CALL M1QN3(SIM4D,SCAAS,CTONB,CTCAB,NVADIM,VAZX,ZF,VAZG,ZDX
     &   ,ZDF1,ZEPS,IMP,IO,INFO
     &   ,ITER,ISIM,ITBMIN,ZVATRA,NMTRA)
        WRITE(UNIT=NULOUT,FMT='('' OUTPUT MODE OF M1QN3 '',I6)') INFO
      ENDIF

!     ------------------------------------------------------------------

!*       7.    Test of the quality of the gradient.
!              ------------------------------------

!*       7.1   INITIALIZE.

      LWRIFI=.FALSE.
      N1SDI=1
      N1GDI=1
      N1POS=1
      INDIC=4
      ZF=0.
      NSIM4D=NSIM4DL
      CALL SIM4D(INDIC,NVADIM,VAZX,ZF,VAZG,NSIM4D)
      ZVAZGNO=0.
      CALL SCAAS(NVADIM,VAZG,VAZG,ZVAZGNO)
      ZFE=ZF
      ZGE=ZVAZGNO
      WRITE(UNIT=NULOUT,FMT='(''   FINAL GRADIENT NORM SQUARED : ''
     &    ,E14.7,'' COST FUNCTION : '',E14.7)')
     &     ZGE,ZFE
      IF(ZFI.LE.0.) ZFI=1.
      IF(ZGI.LE.0.) ZGI=1.
      WRITE(UNIT=NULOUT,FMT='('' RATIO FINAL/INITIAL  GRADIENT : ''
     &    ,E14.7,'' COST FUNCTION : '',E14.7)')
     &     ZGE/ZGI,ZFE/ZFI
      N1SDI=0
      N1GDI=0

!*       7.2   CHECK GRADIENT.

      IF(LTEST .AND. NITER.GT.0) THEN
        NDIAG=0
        N1POS=0
        CALL GRTEST(SIM4D,SCAAS,NVADIM,VAZX,ZF,VAZG,RDX,28)
        NDIAG=1
      ENDIF

!*       7.3   SAVE MINIMISATION RESULTS
!              SAVMINFP performs internal FullPos - Not Yet!
!              Instead, use normal MX-files, produced by STEPO elsewhere.
!              SAVMINI not needed for 3d-var, if LARCHFP.

      IF(NCONF.EQ.131.OR.NCONF.EQ.101.OR.NCONF.EQ.151) THEN
        IF( .NOT.LAVCGL) THEN
          IF(LARCHFP) THEN
!EA         CALL SAVMINFP(ITBMIN,ZVATRA,VAZX,NMTRA,NVADIM)
            IF(NCONF.EQ.131 .AND. NSTOP.GT.0) THEN
              CALL SAVMINI(ITBMIN,ZVATRA,VAZX,NMTRA,NVADIM)
            ELSE
              WRITE(NULOUT,*) 
     &        ' LARCHFP=T, CALL TO SAVMINI SUPPRESSED IN 3D-VAR!'
            ENDIF
          ELSE
            CALL SAVMINI(ITBMIN,ZVATRA,VAZX,NMTRA,NVADIM)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*     8.  Save of obs. (cma) file(s)
!          --------------------------

      IF(.NOT.LSIMOB)    THEN
        IF(LOBS)           THEN
          IF(.NOT.LOBSIO)    THEN
            DO JCMNUM=1,NOBFNUM
              WRITE(NULOUT,'('' ** WRITE-OUT OBS. (CMA) '')')
              WRITE(NULOUT,'(''    FILE UNIT NO.: '',I4)')
     &         NCMAFL  (JCMNUM)
              WRITE(NULOUT,'(''    FILE NAME    : '',A)')
     &         CMAFILES(JCMNUM)
              IADDRC=NTSLPT(JCMNUM)+1
              CALL WRITEOBA(NCMAFL(JCMNUM),CMAFILES(JCMNUM),
     &         JCMNUM,IADDRC)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
!       Diagnose SATEM usage
      IF(.NOT.LECMWF) CALL VERISAT

!--- ESTIMATE AND WRITE OUT ANALYSIS AND FORECAST ERRORS

      IF (NBGVECS.EQ.0 .AND. (LWRISIGA .OR. LWRISIGF)) CALL ESTSIGA

      IF (LWRISIGA) CALL WRITESD (CFNSIGF,'ea')

      IF (LWRISIGF) THEN
        CALL ESTSIG
        CALL WRITESD (CFNSIGF,'ef')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CVA1
