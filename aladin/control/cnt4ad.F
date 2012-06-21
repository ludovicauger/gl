      SUBROUTINE CNT4AD


      USE YOMDIMO  , ONLY : NACTIM   ,NOBFNUM
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,NFRPOS   ,NFRISP   ,
     &            NFRHIS   ,NFRGDI   ,NFRSDI   ,NFRDHFG  ,NFRDHFZ  ,
     &            NFRDHFD  ,NFRDHP   ,NOPGMR   ,NFRMASSCON,LTWOTL   ,
     &            LFPOS    ,LOBS     ,LOBSIO   ,LSIMOB   ,LSIDG    ,
     &            LMESSP   ,LSITRIC  ,NPRINTLEV,LELAM    ,LNHDYN
      USE YOMCT1   , ONLY : LTRAJGP
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMCOS   , ONLY : NGMCOS   ,NGSJOPNT
      USE YOMDYN   , ONLY : TSTEP    ,TDT      ,RKROMA   ,NSITER
      USE YOMCVA   , ONLY : NVADIM
      USE YOMRIP   , ONLY : RSTATI
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NFRREF   ,NFRANA   ,
     &            NFRCAN   ,NFRGRA   ,NSIM4DL  ,LTRREF   ,LANDIA   ,
     &            LFODIA   ,LMADIA   ,LTWGRA   ,LGRASCAL
      USE YOMCFU   , ONLY : NFRCFU
      USE YOMXFU   , ONLY : NFRXFU
      USE YOMSENS  , ONLY : NPSCAL   ,NGNMI    ,NJROPT
      USE YOMVRTL  , ONLY : L801TL   ,LOBSTL
      USE YOMRES   , ONLY : NFRRES
      USE YOMSKF   , ONLY : LTWSKFZ
      USE YOMPPC   , ONLY : LOPPCNT
      USE YEMECAIN , ONLY : ECAIN, ECAININ, ECAINAD
      USE YOMMP    , ONLY : NOUTTYPE
      USE YOMIO    , ONLY : LPPTSF
      USE YOMCAIN  , ONLY : CAIN, CAININ, CAINAD
      USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
      USE YEMCT0   , ONLY : LE0COTA
#ifdef DOC

!**** *CNT4AD*  - Controls adjoint model at level 4

!     Purpose.
!     --------
!     Controls adjoint integration.

!**   Interface.
!     ----------
!        *CALL* *CNT4AD

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CNT3.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified by D. Vasiljevic and J. Pailleux: 90-11-23
!        Modified by F. Rabier and J.N Thepaut: 91-01-15
!        P. Courtier: 91-08-07 (transforms calls)
!        J.N Thepaut: 91-08-22 (4D with real data events managment
!                               +   comparison model - op.analysis)
!        W Heckley  : 91-10-02 3-D (comparison model - obs)
!        D. Vasiljevic: 92-05-08 IO and OBS. IO schemes
!        L. Labbe: 93-04-15 Gradient for sensitivity job 8xx
!        08/03/1993 Additional horizontal diffusion on not stretched sphere
!                   (K. YESSAD).
!        F. Rabier  : 93-12-10 Write gradient according to post-processing set-u
!                     + possibility of writing it with respect to SCALP inner-pr
!        K. YESSAD (MARCH 1994): Modifications in the semi-implicit scheme
!                     (add of call to SUHEG, call SUHEL useless).
!        K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!        M.Hamrud: 95-10-30 (New form of CLCONF)
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        F. Rabier  : 96-09-25 Proper call to stepo(V00..0) in nconf 801
!        M.Hamrud   : Optim, cleaning
!        M. Fisher  : 97-01-31 Write gradient at intermediate time
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        T. Bergot    97-08   : write gradient / IHISTS 
!                               + read RFfile only if NJROPT=1
!        G. Hello   : 97-08-05 Write gradient with implicit inner product
!        Modified : 97-11-06 P. Le Moigne - Phasing with CY19 of Arpege/Ifs
!        F. Rabier  : 98-01-06 call PPFLUSH in nconf 801
!        Modified : 98-06-15 C. Soci- introduction of YOMCAIN/YEMECAIN  
!        M. Charron: November 98 (nonhydrostatic dynamics, incomplet)
!        C. Temperton 98-11-05: adjoint of two-time-level scheme
!        C. Fischer: 98-11-20 - Nullify boundaries for aladin/AD if asked
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      CHARACTER*9 CLCONF
      CHARACTER*9 CLCON9
!   1 : configuration of WRTRA      write the trajectory
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of GPC        grid point computations
!   5 : configuration of POS        post processing
!   6 : configuration of OBS        comparison to observations
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations


!     ZVANA : working array containing the model state.
!     ZVAGR : working array containing the gradient.
!     LLSLOT: logical switched on if a slot is available.
!     LLDONE: logical switch for done stepo/stepoad.

      REAL ZVANA(NVADIM),ZVAGR(NVADIM)

      INTEGER IPOSTS(0:NSTOP/NFRPOS)
      INTEGER IPISPS(0:NSTOP/NFRISP)
      INTEGER IHISTS(0:NSTOP/NFRHIS)
      INTEGER IRESTS(0:NSTOP/NFRRES)
      INTEGER IGDITS(0:NSTOP/NFRGDI)
      INTEGER ISDITS(0:NSTOP/NFRSDI)
      INTEGER IREFTS(0:NSTOP/NFRREF)
      INTEGER IDHFGTS(0:NSTOP/NFRDHFG)
      INTEGER IDHFZTS(0:NSTOP/NFRDHFZ)
      INTEGER IDHFDTS(0:NSTOP/NFRDHFD)
      INTEGER IDHPTS(0:NSTOP/NFRDHP)
      INTEGER ICANTS(0:NSTOP/NFRCAN)
      INTEGER ICFUTS(0:NSTOP/NFRCFU)
      INTEGER IXFUTS(0:NSTOP/NFRXFU)
      INTEGER IANATS(0:NSIM4DL/NFRANA),IGRATS(0:NSIM4DL/NFRGRA)
      INTEGER IMASSCONS(0:NSTOP/NFRMASSCON)

!        IPOSTS : ARRAY CONTAINING POST-PROCESSING TIME STEPS
!        IHISTS : ARRAY CONTAINING TRAJECTORY TIME STEPS
!        IRESTS : ARRAY CONTAINING RESTART    TIME STEPS
!        IGDITS : GRID POINT DIAGNOSTICS TIME STEPS
!        ISDITS : SPECTRAL DIAGNOSTICS TIME STEPS
!        IDHFGTS : WRITE OUT TIME STEPS FOR GLOBAL MEANS DDH
!        IDHFZTS : WRITE OUT TIME STEPS FOR ZONAL MEANS DDH
!        IDHFDTS : WRITE OUT TIME STEPS FOR LIMITED AREAS DDH
!        IDHPTS : PAS DE TEMPS DE SORTIES IMPRIMEES DES DDH
!        IREFTS : ARRAY CONTAINING SIMULATED OBS. EVENTS STEPS
!        ICANTS : ARRAY CONTAINING COMPAR. MODEL-AN EVENTS STEPS
!        ICFUTS : CONTROLS ACCUMULATED FLUX WRITE-UP
!        IXFUTS : CONTROLS INSTANTANEOUS FLUX WRITE-UP
!        IANATS : ANALYSIS WRITE-OUT EVENTS
!        IGRATS : GRADIENT WRITE-OUT EVENTS
!        IMASSCONS: ARRAY CONTAINING mass conservation fixup time steps

      INTERFACE
#include "user_clock.h"
      END INTERFACE
!      -----------------------------------------------------------------

!*       2.    Prepare occurences of I/O and 3D/4D var events.
!              ----------------------------------------------

      CALL GSTATS(23,0)
      WRITE(NULOUT,'('' START CNT4AD '')')
      CALL MONIO(IPOSTS,IPISPS,IHISTS,IGDITS,ISDITS,IDHFGTS,IDHFZTS,
     &           IDHFDTS,IDHPTS,ICFUTS,IXFUTS,IRESTS,IMASSCONS )
      CALL MONVAR(IREFTS,ICANTS,IANATS,IGRATS)

!* events not implemented
      IDHFGTS(0:NSTOP/NFRDHFG) = 0
      IDHFZTS(0:NSTOP/NFRDHFZ) = 0
      IDHFDTS(0:NSTOP/NFRDHFD) = 0
      IDHPTS (0:NSTOP/NFRDHP)  = 0

! print config

      IF (NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' GRADIENT WRITE-UP, IGRATS '')')
        WRITE(UNIT=NULOUT,FMT='(40I2)')IGRATS
        WRITE(UNIT=NULOUT,FMT='('' HISTORY WRITE-UP, IHISTS '')')
        WRITE(UNIT=NULOUT,FMT='(40I2)')IHISTS
      ENDIF
!      -----------------------------------------------------------

!*       3.    ADJOINT integration.
!              --------------------

      LL3DVAR = NCONF.EQ.151.OR.(NCONF.EQ.131.AND.NSTOP.EQ.0)

      NSTEP = NSTOP


      LLSLOT = .FALSE.
      LLDONE = .FALSE.
      CALL UPDTIM(NSTEP,TSTEP,TSTEP,.FALSE.)
      LLMLPP = LTWSKFZ .AND. IHISTS(NSTEP/NFRHIS).EQ.1
     &                 .AND. MOD(NSTEP,NFRHIS).EQ.0

      ZHOUR = RSTATI/3600.
      IHOUR = NINT(ZHOUR)
      ZTISL = RSTATI
      ZINTMIN = ZTISL-TSTEP/2.
      ZINTMAX = ZTISL+TSTEP/2.
      IACTIM = NACTIM
      NSPLI = 1
      CLCONF(1:9) = '000000000'
      IF (.NOT.LSIMOB.AND.NGMCOS(NGSJOPNT,3).EQ.0)          THEN
! Do nothing
      ELSEIF (.NOT.LSIMOB.AND.NGMCOS(NGSJOPNT,3).EQ.1)      THEN
        IF(NCONF/100.EQ.1) THEN
          IF (LMESSP.AND.LOBSTL) THEN

!       PREPARE TRAJECTORY IN OBSERVATION SPACE

            CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,
     &       PTOTAL_CP=ZCT)
            ZCT=ZCT-RSTART
            ZVT=ZVT-RVSTART
            ZWT=ZWT-RTIMEF
            RSTART=RSTART+ZCT
            RVSTART=RVSTART+ZVT
            RTIMEF=RTIMEF+ZWT
            CALL COPYGOM5T0
            WRITE(NULOUT,'('' NSTEP ='',I6,'' OBSVAD  '',A9,3F8.3)')
     &       NSTEP,CLCONF,ZVT,ZCT,ZWT
            CALL OBSVAD
          ENDIF
          IF (LL3DVAR.OR.RSTATI.GT.ZINTMIN.AND.RSTATI.LE.ZINTMAX) THEN
            IF (LL3DVAR.AND.(LOBSIO.OR.(NOBFNUM.GT.1))) THEN
              CALL OBSIO3AD
              LLDONE = .TRUE.
            ELSE
              LLSLOT=.TRUE.
              NTSLOTNO = IACTIM
              IACTIM = IACTIM-1
              WRITE(UNIT=NULOUT,FMT='('' TIME SLOT NO : '',I3
     &         ,'' NSTEP : '',I3
     &         ,'' MODEL TIME (SINCE START) : '',F6.0)')
     &         NTSLOTNO,NSTEP,RSTATI
              IF (LOBS)      THEN
                CALL OBSPREP('V')
              ENDIF
              IF (LMESSP.AND.LOBSTL) THEN
!     GOM-ARRAYS ALREADY PREPARED
              ELSE
                CLCONF(1:1) = 'B'
                IF(LL3DVAR) THEN
                  CLCONF(2:2) = 'K'
                  CLCONF(3:3) = 'D'
                ELSE
                  CLCONF(2:2) = 'E'
                  CLCONF(3:3) = 'C'
                ENDIF
                CLCONF(6:6) = 'V'
              ENDIF
            ENDIF
          ELSE
            CLCONF(6:6) = '0'
          ENDIF
        ELSE
          CLCONF(6:6) = '0'
        ENDIF
      ELSEIF((.NOT.LSIMOB.AND.NGMCOS(NGSJOPNT,3).EQ.2)
     &         .OR.LSIMOB)                   THEN
        CLCONF(1:9) = 'B00000000'
      ENDIF

      IF(ISDITS(NSTEP/NFRSDI).EQ.1.AND.MOD(NSTEP,NFRSDI).EQ.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' NORMS AT START CNT4AD '')')
        IF (LELAM) THEN
          CALL ESPNORMSM(0)
        ELSE
          CALL SPNORM(0)
        ENDIF
      ENDIF

      IF(.NOT.LLDONE) CALL STEPO(CLCONF)

      IF (.NOT.LSIMOB.AND.NGMCOS(NGSJOPNT,3).EQ.1)          THEN
        CLCON9(1:9) = '000000000'
        IF (LLSLOT.AND..NOT.LLDONE) THEN
          IF (LL3DVAR) THEN
            CLCON9(2:2) = 'G'
            CLCON9(3:3) = 'B'
          ELSE
            CLCON9(2:2) = 'A'
            CLCON9(3:3) = 'A'
          ENDIF
          CLCON9(6:6) = 'V'
        ENDIF
        CALL STEPOAD(CLCON9)
      ENDIF

!       ----- comparison with analysis management ----------------

      IF (LANDIA.AND.NDIAG.NE.0) THEN
        ZDEP=ZHOUR-REAL(IHOUR)
        IF(ZDEP.EQ.0.) THEN
          IF(MOD(IHOUR,NFRCAN).EQ.0) THEN

!   ----- save spa3 and spa2 arrays --------------------------

            IF(LELAM) THEN
              CALL ECAININ(ZVANA)
            ELSE
              CALL CAININ(ZVANA)
            ENDIF

            LFODIA=.TRUE.
            IF(NSIM4D.EQ.0.OR.NSIM4D.EQ.NSIM4DL) THEN
              LMADIA=.TRUE.
            ENDIF
            CLCONF(1:9)='B00000000'
            CALL STEPO(CLCONF)
            IF(LELAM) THEN
              CALL ECOMPMA
            ELSE
              CALL COMPMA
            ENDIF
            IF(NSIM4D.EQ.0.OR.NSIM4D.EQ.NSIM4DL) THEN
              CLCONF(1:1)='A'
              CALL STEPO(CLCONF)
            ENDIF
            LFODIA=.FALSE.
            LMADIA=.FALSE.
            IF(LELAM) THEN
              CALL ECAIN(ZVANA)
            ELSE
              CALL CAIN(ZVANA)
            ENDIF
          ENDIF
        ENDIF
      ENDIF

      IF (LSIMOB) THEN
        IF(NCONF.EQ.101.OR.NCONF.EQ.121.OR.
     &   NCONF.EQ.122.OR.NCONF.EQ.123.OR.    
     &   NCONF.EQ.801.OR.NCONF.EQ.821) THEN

!   ----- Local cost fonction J2 (821) ----------------------

          IF(NCONF.EQ.821.AND.NPSCAL.EQ.2)THEN
            CALL COSGG
          ELSE

!   ----- observation events management ----------------------

            IF(IREFTS(NSTEP/NFRREF).EQ.1.AND.MOD(NSTEP,NFRREF).EQ.0.
     &       .AND.(NCONF.EQ.101.OR.NCONF.EQ.121.OR.NCONF.EQ.122.OR.
     &       NCONF.EQ.123.OR.NCONF.EQ.801.OR.NCONF.EQ.821)) THEN

!   ----- read observations ----------------------------------

              LTRREF=.TRUE.

              IF (NCONF.EQ.801 .AND. NJROPT.NE.1) THEN

! do nothing!!

              ELSE

! read RF file

                IF(NCONF.EQ.821.OR.(NCONF.EQ.801.AND.L801TL))THEN
                  CLCONF(1:1)='V'
                ELSE
                  CLCONF(1:1)='B'
                ENDIF
                CLCONF(2:9)='00000000'
                CALL STEPO(CLCONF)
              ENDIF
              CALL COSTRA
              LTRREF=.FALSE.

            ENDIF
          ENDIF
        ENDIF
      ENDIF

!      ----- Use of NMI before adjoint run (821) -----------------------

      IF(NGNMI.EQ.1)THEN
        CALL CNMIAD
      ENDIF


!       ----- write-up of the gradient --------------------------------


      IF (NCONF.EQ.601 .AND. LLMLPP) THEN
        CLCONF='A00000000'
        IOUTTYPE=NOUTTYPE
        NOUTTYPE=1
        CALL STEPO(CLCONF)
        NOUTTYPE=IOUTTYPE
      ELSEIF (NCONF/100.EQ.1.OR.NCONF/100.EQ.8) THEN
        IF (   (IGRATS(NSIM4D/NFRGRA).EQ.1.AND.
     &   MOD(NSIM4D,NFRGRA).EQ.0  .OR.NSIM4D.EQ.NSIM4DL)
     &   .AND.(IHISTS(NSTEP/NFRHIS).EQ.1.AND.
     &   MOD(NSTEP,NFRHIS).EQ.0)         )THEN

          IF (LGRASCAL) THEN
!              WRITE GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
!              SAVE GRADIENT WITH RESPECT TO STANDARD INNER-PRODUCT
            IF(LELAM) THEN
              CALL ECAININ(ZVANA)
            ELSE
              CALL CAININ(ZVANA)
            ENDIF
!              GET GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
            ZVAGR(:) = 0.0
            IF(LELAM) THEN
              CALL ECAINAD(ZVAGR)
              CALL ECAIN  (ZVAGR)
            ELSE
              CALL CAINAD(ZVAGR)
              CALL CAIN  (ZVAGR)
            ENDIF
            LTWGRA = .TRUE.
            CLCONF(1:9)='A00000000'
            CALL STEPO(CLCONF)
            CALL PPFLUSH
            CALL PPCLOSE
            LTWGRA = .FALSE.
!              FETCH GRADIENT WITH RESPECT TO STANDARD INNER-PRODUCT
            IF (LELAM) THEN
              CALL ECAIN(ZVANA)
            ELSE
              CALL CAIN (ZVANA)
            ENDIF
          ELSE
!              WRITE GRADIENT WITH RESPECT TO IMPLICIT(STANDARD) INNER-PRODUCT
            LTWGRA = .TRUE.
            CLCONF(1:9)='A00000000'
            CALL STEPO(CLCONF)
            CALL PPFLUSH
            CALL PPCLOSE
            LTWGRA = .FALSE.
          ENDIF
        ENDIF
      ENDIF

!* TEMPORAL LOOP
      DO JSTEP=NSTOP2-1,NSTAR2,-1

!*    3.2 Current value of the time step length

        IF(JSTEP.EQ.0.OR.LTWOTL)THEN
          TDT=TSTEP
        ELSE
          TDT=(1.+RKROMA)*TSTEP
        ENDIF

!*    3.3 Reset of time dependant constants (clock,astronomy...)

        CALL UPDTIM(JSTEP,TDT,TSTEP,.FALSE.)

!*    3.4 Reset semi-implicit solver in the multilevel model, and the
!         additional horizontal diffusion operator.

        IF (.NOT.LELAM) THEN
          IF (LSIDG) THEN
            CALL SUHEG
          ENDIF
          IF (NOPGMR.EQ.2) CALL SUHDU
          IF (LSITRIC.AND.(JSTEP.EQ.NSTOP-2.OR.
     &     (JSTEP.EQ.1.AND..NOT.LTWOTL))) THEN
            CALL SUTRIC
          ENDIF
        ELSE
          IF (NFLEVG.GT.1) THEN
            CALL SUEHEL(JSTEP)
          ENDIF
        ENDIF

!*    3.5 Reset YOMCT3

        NSTEP=JSTEP
        LLSLOT=.FALSE.

        IF(ISDITS(NSTEP/NFRSDI).EQ.1.AND.MOD(NSTEP,NFRSDI).EQ.0) THEN
          WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP CNT4AD '',I4)') 
     &     NSTEP
          IF (LELAM) THEN
            CALL ESPNORMSM(0)
          ELSE
            CALL SPNORM(0)
          ENDIF
        ENDIF

!*    3.5.1 Nullify GT3

        IF (LELAM.AND.LE0COTA.AND.
     &   (NSTOP.NE.0)) THEN
          CALL ELSIN0TA
        ENDIF

!*       3.6 Reset time dependent variables

        LLMLPP = LTWSKFZ .AND. IHISTS(JSTEP/NFRHIS).EQ.1
     &   .AND. MOD(JSTEP,NFRHIS).EQ.0

!*       3.66 Prepare for post-processing


        IF(LOPPCNT.AND.LLMLPP .AND. NCONF.EQ.601 .AND..NOT.LFPOS) THEN
          ITIME=JSTEP*TSTEP+0.5
          CALL PPREQ(ITIME,LLNOPPFIL,CLYFILE)
          IF(LLNOPPFIL) THEN
            LLMLPP=.FALSE.
          ENDIF
        ENDIF
!     Initialize CLCONF for call to STEPO (trajectory)

        NSPLI=1
        CLCONF(1:9)='BE0000000'

!     Initialize CLCON9 for call to STEPOAD

        CLCON9(1:9)='0AAA00AAA'

! Real observations

        IF (.NOT.LSIMOB.AND.NGMCOS(NGSJOPNT,3).EQ.1)          THEN
          DO JHSLOT=IHOUR,0,-1
            ZTISL=REAL(JHSLOT)*3600.
            ZINTMIN=ZTISL-TSTEP/2.
            ZINTMAX=ZTISL+TSTEP/2.
            IF (RSTATI.GT.ZINTMIN.AND.RSTATI.LE.ZINTMAX) THEN
              LLSLOT = .TRUE.
              NTSLOTNO = IACTIM
              IACTIM = IACTIM-1
              IF (LMESSP.AND.LOBSTL) THEN
!  GOM-ARRAYS ALREADY PREPARED
              ELSE
                CLCONF(3:3) = 'C'
                CLCONF(6:6) = 'V'
              ENDIF
              WRITE(UNIT=NULOUT,FMT='('' TIME SLOT NO : '',I3
     &         ,'' NSTEP : '',I3
     &         ,'' MODEL TIME (SINCE START) : '',F6.0)')
     &         NTSLOTNO,NSTEP,RSTATI
              IF (LOBS)      THEN
                CALL OBSPREP('V')
              ENDIF
            ENDIF
          ENDDO
          IF(.NOT.LTRAJGP) THEN
            CALL STEPO(CLCONF)
          ENDIF

          IF(LLSLOT) THEN
            CLCON9(6:6)='V'
          ENDIF
          CALL STEPOAD(CLCON9)

!   ----- comparison with analysis management ----------------

          ZHO = RSTATI/3600.
          IHO = NINT(ZHO)
          IF (LANDIA) THEN
            ZDEP=ZHO-REAL(IHO)
            IF(ZDEP.EQ.0.) THEN
              IF(MOD(IHO,NFRCAN).EQ.0) THEN

!   -------  save spa3 and spa2 arrays --------------------------

                IF(LELAM) THEN
                  CALL ECAININ(ZVANA)
                ELSE
                  CALL CAININ(ZVANA)
                ENDIF

                LFODIA=.TRUE.
                IF(NSIM4D.EQ.0.OR.NSIM4D.EQ.NSIM4DL) THEN
                  LMADIA=.TRUE.
                ENDIF
                CLCONF(1:9)='B00000000'
                CALL STEPO(CLCONF)
                CALL COMPMA
                IF(NSIM4D.EQ.0.OR.NSIM4D.EQ.NSIM4DL) THEN
                  CLCONF(1:1)='A'
                  CALL STEPO(CLCONF)
                ENDIF
                LFODIA=.FALSE.
                LMADIA=.FALSE.
                IF(LELAM) THEN
                  CALL ECAIN(ZVANA)
                ELSE
                  CALL CAIN(ZVANA)
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ELSEIF (LSIMOB)                                      THEN

! Simulated observations

!     Trajectory.
          IF(.NOT.LTRAJGP) THEN
            CALL STEPO(CLCONF)
          ENDIF
!     Adjoint integration.
          CALL STEPOAD(CLCON9)

          IF(IREFTS(JSTEP/NFRREF).EQ.1.AND.MOD(JSTEP,NFRREF).EQ.0
     &     .AND.(NCONF.EQ.101.OR.NCONF.EQ.121.OR.NCONF.EQ.122.OR.
     &     NCONF.EQ.123.OR.NCONF.EQ.801.OR.NCONF.EQ.821)) THEN

!* read observations and not trajectory
            LTRREF=.TRUE.
            IF(NCONF.EQ.821.OR.(NCONF.EQ.801.AND.L801TL))THEN
              CLCONF(1:1)='V'
            ELSE
              CLCONF(1:1)='B'
            ENDIF
            CLCONF(2:9)='00000000'
            CALL STEPO(CLCONF)
            CALL COSTRA
            LTRREF=.FALSE.
            IF(NCONF.EQ.821)THEN
              IF(NGNMI.EQ.1)THEN
                CALL CNMIAD
              ENDIF
            ENDIF
          ENDIF

        ELSE
! other values for NGMCOS obsolete
          CALL ABOR1('CNT4AD, OBSOLETE NGMCOS')
        ENDIF

!       ----- write-up of the gradient --------------------------------

        IF (NCONF.EQ.601 .AND. LLMLPP) THEN
          CLCONF='A00000000'
          IOUTTYPE=NOUTTYPE
          NOUTTYPE=1
          CALL STEPO(CLCONF)
          NOUTTYPE=IOUTTYPE
        ELSEIF (NCONF/100.EQ.1.OR.NCONF/100.EQ.8) THEN
          IF (   (IGRATS(NSIM4D/NFRGRA).EQ.1.AND.
     &     MOD(NSIM4D,NFRGRA).EQ.0  .OR.NSIM4D.EQ.NSIM4DL)
     &     .AND.(IHISTS(NSTEP/NFRHIS).EQ.1.AND.
     &     MOD(NSTEP,NFRHIS).EQ.0)         )THEN

            IF (LGRASCAL) THEN
!              WRITE GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
!              SAVE GRADIENT WITH RESPECT TO STANDARD INNER-PRODUCT
              IF(LELAM) THEN
                CALL ECAININ(ZVANA)
              ELSE
                CALL CAININ(ZVANA)
              ENDIF
!              GET GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
              ZVAGR(:) = 0.0
              IF(LELAM) THEN
                CALL ECAINAD(ZVAGR)
                CALL ECAIN  (ZVAGR)
              ELSE
                CALL CAINAD(ZVAGR)
                CALL CAIN  (ZVAGR)
              ENDIF
              LTWGRA = .TRUE.
              CLCONF(1:9)='A00000000'
              CALL STEPO(CLCONF)
              CALL PPFLUSH
              CALL PPCLOSE
              LTWGRA = .FALSE.
!              FETCH GRADIENT WITH RESPECT TO STANDARD INNER-PRODUCT
              IF (LELAM) THEN
                CALL ECAIN(ZVANA)
              ELSE
                CALL CAIN (ZVANA)
              ENDIF
            ELSE
!              WRITE GRADIENT WITH RESPECT TO IMPLICIT(STANDARD) INNER-PRODUCT
              LTWGRA = .TRUE.
              CLCONF(1:9)='A00000000'
              CALL STEPO(CLCONF)
              CALL PPFLUSH
              CALL PPCLOSE
              LTWGRA = .FALSE.
            ENDIF
          ENDIF
        ENDIF

!*       3.10.2 Signal SMS event for completion of post_processing

        IF(LLMLPP) THEN
          IF(NOUTTYPE.NE.2) THEN
            CALL PPFLUSH
            IF( LPPTSF )THEN
              CALL PPCLOSE
            ENDIF
          ENDIF
        ENDIF

      ENDDO

      IF(ISDITS(NSTEP/NFRSDI).EQ.1.AND.MOD(NSTEP,NFRSDI).EQ.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' NORMS AT END CNT4AD '')')
        IF (LELAM) THEN
          CALL ESPNORMSM(0)
        ELSE
          CALL SPNORM(0)
        ENDIF
      ENDIF

      CALL GSTATS(23,1)
!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE CNT4AD
