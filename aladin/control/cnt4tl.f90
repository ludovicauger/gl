SUBROUTINE CNT4TL


#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBFNUM  ,NOBTOTG
USE YOMDIM   , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIMU    ,NSIM4D   ,NFRREF   ,NFRANA   ,&
            &NFRCAN   ,NFRGRA   ,NSIM4DL  ,LTWANA   ,LJCDFI
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,NFRPOS   ,NFRISP   ,&
            &NFRHIS   ,NFRGDI   ,NFRSDI   ,NFRDHFG  ,NFRDHFZ  ,&
            &NFRDHFD  ,NFRDHP   ,NOPGMR   ,NPRINTLEV,NFRMASSCON,&
            &LFDBOP   ,LFROG    ,LTWOTL   ,LFPOS    ,LOBSIO   ,&
            &LSIDG    ,LSITRIC  ,LOBS     ,LMESSP   ,LELAM    ,&
            &LNHDYN
USE YOMCT1   , ONLY : LTRAJGP
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
USE YOMCT3   , ONLY : NSTEP    ,NSPLI
USE YOMDYN   , ONLY : TSTEP    ,TDT      ,RKROMA   ,NSITER
USE YOMLDDH  , ONLY : LHDOUFG  ,LHDOUFZ  ,LHDOUFD  ,LHDOUP
USE YOMCFU   , ONLY : NFRCFU
USE YOMXFU   , ONLY : NFRXFU
USE YOMRES   , ONLY : NFRRES
USE YOMVRTL  , ONLY : L131TL,LOBSTL
USE YOMVFP   , ONLY : LARCHFP
USE YOMSKF   , ONLY : LTWSKFY
USE YOMFHD   , ONLY : LFGPHD
USE YOMPPC   , ONLY : LOPPCNT
USE YOMMP    , ONLY : NOUTTYPE
USE YOMIO    , ONLY : LPPTSF
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YEMCT0   , ONLY : LE0COTA

!  - EXTRA MODULES NECESSARY FOR THE USE OF THE DFI APPLIED TO THE INCREMENTS

USE YOMDFI     , ONLY : NSTDFI
USE YOMJCDFI   , ONLY : RACCSPA3, RACCSPA2, RACCSPA1 &
                       &,RSTOSPA3, RSTOSPA2, RSTOSPA1
USE YOMSP    , ONLY: SPA3, SPD2D
USE YEMSP    , ONLY: SPA1

#ifdef DOC

!**** *CNT4TL*  - Controls tangent linear model at level 4

!     Purpose.
!     --------
!     Controls the temporal loop

!**   Interface.
!     ----------
!        *CALL* *CNT4TL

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
!        Called by CNT3TL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        =04-08-91= Rationalisation of calls to STEPO Philippe Courtier
!        08/03/1993 Additional horizontal diffusion on not stretched sphere
!                   (K. YESSAD).
!        Modified by K. YESSAD    : OCTOBER 1993. Semi-implicit scheme with
!                                   not reduced divergence.
!        Modified by J-N.Thepaut : 10-06-94 Introduction of obs management in
!                                  the TL code
!        K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!        M.Hamrud :95-10-30 (new form of CLCONF)
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        F.Rabier :96-10-09 (post-processing of background+increments)
!        M.Fisher :97-01-31 write increment at intermediate time
!        M. TOLSTYKH  (OCT 1996): Fourier space horizontal diffusion
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        Modified : 97-11-06 P. Le Moigne - Phasing with CY19 of Arpege/Ifs
!        C. Temperton 98-07-16: two-time-level scheme
!        C. Fischer: 98-11-20 - Nullify boundaries for aladin/TL if asked
!        R. El Khatib 99-02-05 ESPNORMSM => SPNORM
!        P. GAUTHIER  99-07-21: introduction of JC-DFI
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER*9 CLCONF
!   1 : configuration of WRTRA      write the trajectory
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of GPC        grid point computations
!   5 : configuration of POS        post processing
!   6 : configuration of OBS        comparison to observations
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations

CHARACTER*120 CLYFILE

INTEGER_M :: IPOSTS(0:NSTOP/NFRPOS)
INTEGER_M :: IPISPS(0:NSTOP/NFRISP)
INTEGER_M :: IHISTS(0:NSTOP/NFRHIS)
INTEGER_M :: IRESTS(0:NSTOP/NFRRES)
INTEGER_M :: IGDITS(0:NSTOP/NFRGDI)
INTEGER_M :: ISDITS(0:NSTOP/NFRSDI)
INTEGER_M :: ICFUTS(0:NSTOP/NFRCFU)
INTEGER_M :: IDHFGTS(0:NSTOP/NFRDHFG)
INTEGER_M :: IDHFZTS(0:NSTOP/NFRDHFZ)
INTEGER_M :: IDHFDTS(0:NSTOP/NFRDHFD)
INTEGER_M :: IDHPTS(0:NSTOP/NFRDHP)
INTEGER_M :: IXFUTS(0:NSTOP/NFRXFU)
INTEGER_M :: IANATS(0:NSIM4DL/NFRANA),IGRATS(0:NSIM4DL/NFRGRA)
INTEGER_M :: IREFTS(0:NSTOP/NFRREF),ICANTS(0:NSTOP/NFRCAN)
INTEGER_M :: IMASSCONS(0:NSTOP/NFRMASSCON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IACTIM, IDIGLST, IOUTTYPE, ISTM1, ISTOP, ITIME,&
 & J, JS, JSITER, JSTEP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOLA, LLCONF, LLDIAB, LLDONE, LLFDBOP, LLMLPP, LLNOPPFIL, LLPLPP,&
 & LLSLOT

!     LOCAL REAL SCALARS
REAL_B :: ZCT, ZVT, ZWT

!        IPOSTS : ARRAY CONTAINING POST-PROCESSING TIME STEPS
!        IHISTS : ARRAY CONTAINING TRAJECTORY TIME STEPS
!        IRESTS : ARRAY CONTAINING RESTART    TIME STEPS
!        IGDITS : GRID POINT DIAGNOSTICS TIME STEPS
!        ISDITS : SPECTRAL DIAGNOSTICS TIME STEPS
!        ICFUTS : CONTROLS ACCUMULATED FLUX WRITE-UP
!        IXFUTS : CONTROLS INSTANTANEOUS FLUX WRITE-UP
!        IDHFGTS : WRITE OUT TIME STEPS FOR GLOBAL MEANS DDH
!        IDHFZTS : WRITE OUT TIME STEPS FOR ZONAL MEANS DDH
!        IDHFDTS : WRITE OUT TIME STEPS FOR LIMITED AREAS DDH
!        IDHPTS : PAS DE TEMPS DE SORTIES IMPRIMEES DES DDH
!        IANATS : ARRAY CONTAINING ITERATIONS FOR WHICH THE ANALYSIS
!        IMASSCONS: ARRAY CONTAINING mass conservation fixup time steps
!        MUST BE WRITTEN ON FILE, POST-PROCESSED TO MODEL LEVELS.


INTERFACE
#include "user_clock.h"
END INTERFACE
!      -----------------------------------------------------------------

!*       1.    Initialize.
!              -----------
CALL GSTATS(22,0)
WRITE(NULOUT,'('' START CNT4TL '')')

LLCONF=NCONF == 151.OR.(NCONF == 131.AND.NSTOP == 0)

!      -----------------------------------------------------------------

!*       2.    Prepare occurences of I/O events.
!              ---------------------------------



CALL MONIO(IPOSTS,IPISPS,IHISTS,IGDITS,ISDITS,IDHFGTS,IDHFZTS,&
           &IDHFDTS,IDHPTS,ICFUTS,IXFUTS,IRESTS,IMASSCONS )
CALL MONVAR(IREFTS,ICANTS,IANATS,IGRATS)

!* events not implemented
DO JS=0,NSTOP/NFRDHFG
  IDHFGTS(JS)=0
ENDDO
DO JS=0,NSTOP/NFRDHFZ
  IDHFZTS(JS)=0
ENDDO
DO JS=0,NSTOP/NFRDHFD
  IDHFDTS(JS)=0
ENDDO
DO JS=0,NSTOP/NFRDHP
  IDHPTS(JS)=0
ENDDO
IF (NPRINTLEV >= 1) THEN
  WRITE(NULOUT,'('' POST-PROCESSING EVENTS, IPOSTS '')')
  WRITE(NULOUT,'(40I2)')IPOSTS
  WRITE(NULOUT,'('' HISTORY WRITE-UP, IHISTS '')')
  WRITE(NULOUT,'(40I2)')IHISTS
  WRITE(NULOUT,'('' AN WRITE-OUT EVENTS, IANATS '')')
  WRITE(NULOUT,'(40I2)') (IANATS(J),J=0,NSIMU/NFRANA)
ENDIF
LLDONE=.FALSE.
IACTIM=1
!      -----------------------------------------------------------------

!*       3.    Tangent-linear integration.
!              ---------------------------


!*    3.1 Main temporal loop

IF(NSTOP2 == NSTOP)THEN
! For final time step (diagnostics, post-processing)
  ISTOP=NSTOP
ELSE
  ISTOP=NSTOP2-1
ENDIF

!     Temporal loop begins ...

TEMPORAL_LOOP: DO JSTEP=NSTAR2,ISTOP
!* not yet implemented
  LLCOLA=.FALSE.

!     .  3.1 Time filtering constraint based on digital filter is being computed

  IF(LJCDFI) THEN

!     .  Update the accumulators

    IDIGLST =  2*NSTDFI
    LLDIAB  = .TRUE.
    IF(JSTEP <= IDIGLST) THEN
      CALL EDIGFIL(JSTEP, IDIGLST, RACCSPA3, RACCSPA2, RACCSPA1, LLDIAB)
      WRITE(NULOUT,FMT='(//,8X,"EDIGFIL called at timestep",3X,I2)')JSTEP
    ENDIF

!     .  Store current model state if t corresponds to the mid-point interval of
!     .  the digital filter

    IF (JSTEP  ==  NSTDFI) THEN
      CALL ECOPSP(RSTOSPA3,RSTOSPA2,RSTOSPA1,SPA3,SPD2D,SPA1)
    ENDIF
  ENDIF

!*    3.2 Current value of the time step length

  IF(JSTEP == 0.OR.LTWOTL)THEN
    TDT=TSTEP
  ELSE
    TDT=(_ONE_+RKROMA)*TSTEP
  ENDIF

!*    3.3 Reset of time dependant constants (clock,astronomy...)

  CALL UPDTIM(JSTEP,TDT,TSTEP,.FALSE.)

!*    3.4 Reset semi-implicit solver in the multilevel model, and the
!         additional horizontal diffusion operator.

  IF (.NOT.LELAM) THEN
    IF (LSIDG) THEN
      CALL SUHEG
    ENDIF
    IF (NOPGMR == 2) CALL SUHDU
    IF (NOPGMR == 4) CALL SUFGPHD
    LFGPHD = .FALSE.
    IF (LSITRIC.AND.(JSTEP == NSTAR2.OR.(JSTEP == 1.AND..NOT.LTWOTL))) THEN
      CALL SUTRIC
    ENDIF
  ELSE
    IF (NFLEVG > 1) THEN
      CALL SUEHEL(JSTEP)
    ENDIF
  ENDIF

!*    3.5 Reset YOMCT3

  NSTEP=JSTEP
  NSPLI=1

!*    3.5.1 Nullify GT3

  IF (LELAM.AND.LE0COTA.AND.(NSTOP /= 0)) THEN
    CALL ELSIN0TA
  ENDIF

!*       3.6 Reset time dependent variables

  LLMLPP = LTWSKFY .AND. IHISTS(JSTEP/NFRHIS) == 1 &
   &.AND. MOD(JSTEP,NFRHIS) == 0

!*       3.66 Prepare for post-processing


  IF(LOPPCNT.AND.LLMLPP.AND..NOT.LFPOS) THEN
    ITIME=JSTEP*TSTEP+_HALF_
    CALL PPREQ(ITIME,LLNOPPFIL,CLYFILE)
    IF(LLNOPPFIL) THEN
      LLMLPP=.FALSE.
    ENDIF
  ENDIF

!*    3.6 Some diagnostics

  ISTM1=JSTEP-1
  IF(ISDITS(JSTEP/NFRSDI) == 1.AND.MOD(JSTEP,NFRSDI) == 0) THEN
    CALL SPNORM(0)
  ENDIF

  IF(JSTEP >= 1) THEN
    IF(IGDITS(ISTM1/NFRGDI) == 1.AND.MOD(ISTM1,NFRGDI) == 0) THEN
!           CALL GPNORM(0)
    ENDIF
  ENDIF

  LLPLPP =IPOSTS(JSTEP/NFRPOS) == 1.AND.MOD(JSTEP,NFRPOS) == 0

  IF(IDHFGTS(JSTEP/NFRDHFG) == 1.AND.MOD(JSTEP,NFRDHFG) == 0) THEN
    LHDOUFG=.TRUE.
  ELSE
    LHDOUFG=.FALSE.
  ENDIF
  IF(IDHFZTS(JSTEP/NFRDHFZ) == 1.AND.MOD(JSTEP,NFRDHFZ) == 0) THEN
    LHDOUFZ=.TRUE.
  ELSE
    LHDOUFZ=.FALSE.
  ENDIF
  IF(IDHFDTS(JSTEP/NFRDHFD) == 1.AND.MOD(JSTEP,NFRDHFD) == 0) THEN
    LHDOUFD=.TRUE.
  ELSE
    LHDOUFD=.FALSE.
  ENDIF

  IF(IDHPTS(JSTEP/NFRDHP) == 1.AND.MOD(JSTEP,NFRDHP) == 0) THEN
    LHDOUP=.TRUE.
  ELSE
    LHDOUP=.FALSE.
  ENDIF

!* 53.7 Manage trajectory

  IF(.NOT.LTRAJGP) THEN
    CLCONF(1:1)='B'
    IF(LLCONF) THEN
      CLCONF(2:2)='K'
    ELSE
      CLCONF(2:2)='E'
    ENDIF
    CLCONF(3:3)='0'
    CLCONF(4:4)='0'
    CLCONF(5:5)='0'
    CLCONF(6:6)='0'
    CLCONF(7:7)='0'
    CLCONF(8:8)='0'
    CLCONF(9:9)='0'
    CALL STEPO(CLCONF)
  ENDIF

!* 3.7 POST-PROCESSING TIME STEP


  IF(LLPLPP.AND.(((IANATS(NSIM4D/NFRANA) == 1 &
   &.AND.MOD(NSIM4D,NFRANA) == 0)&
   &.OR. NSIM4D == NSIM4DL).AND.LARCHFP)) THEN

    CLCONF(1:9)='A00000000'
    LLFDBOP=LFDBOP
    LFDBOP=.FALSE.
    IOUTTYPE=NOUTTYPE
    NOUTTYPE=1
    LTWANA=.TRUE.
    CALL ADD5TO3
    CALL STEPOTL(CLCONF)
    CALL SUB5TO3
    LFDBOP=LLFDBOP
    NOUTTYPE=IOUTTYPE
    LTWANA=.FALSE.
    LLPLPP=.FALSE.
  ELSE
    LLPLPP=.FALSE.
  ENDIF

  IF(LLPLPP) THEN
    IF(L131TL.AND.JSTEP == 0) THEN
      CLCONF(1:1)='I'
    ELSE
      CLCONF(1:1)='0'
    ENDIF

    CLCONF(2:2)='A'
    CLCONF(3:3)='A'
    CLCONF(4:4)='0'
! This configuration is not yet available it should be B
    CLCONF(5:5)='0'
    CLCONF(6:6)='0'
    CLCONF(7:7)='B'
    CLCONF(8:8)='B'
    CLCONF(9:9)='0'

    CALL STEPOTL(CLCONF)

    CALL SPNORM(1)

    CLCONF(1:1)='C'
    CLCONF(2:2)='0'
    CLCONF(3:3)='0'
    IF(JSTEP < NSTOP.OR.(JSTEP == NSTOP.AND.LLCOLA))THEN
      CLCONF(3:3)='A'
      CLCONF(4:4)='A'
    ELSE
      CLCONF(3:3)='0'
      CLCONF(4:4)='0'
    ENDIF
    CLCONF(5:5)='0'
    CLCONF(6:6)='0'

!*       3.7.5 COMPARISON TO OBSERVATIONS WHEN L131TL.

    IF(L131TL) THEN
      LLSLOT=.FALSE.
      LLDONE=.FALSE.
      IF(LLCONF.AND.(LOBSIO.OR.(NOBFNUM > 1))) THEN
        CALL OBSIO3(CLCONF(1:1))
        LLDONE = .TRUE.
      ELSE
        CALL CHKOBTIM(LLSLOT,IACTIM)
        IF(LLSLOT) THEN
          IF(LLCONF) THEN
            CLCONF(2:2)='G'
            CLCONF(3:3)='B'
          ELSE
            CLCONF(2:2)='A'
            CLCONF(3:3)='A'
          ENDIF
          CLCONF(6:6)='V'
        ENDIF
      ENDIF
    ENDIF
    IF(JSTEP < NSTOP)THEN
      CLCONF(7:7)='A'
      CLCONF(8:8)='A'
      CLCONF(9:9)='A'
      LFGPHD = .TRUE.
    ELSE
      CLCONF(7:7)='0'
      CLCONF(8:8)='0'
      CLCONF(9:9)='0'
      LFGPHD = .FALSE.
    ENDIF

    IF(.NOT.LLDONE) THEN
      CALL STEPOTL(CLCONF)
    ENDIF

  ELSE


!* 3.8 ORDINARY TIME STEP

    IF(L131TL.AND.JSTEP == 0) THEN
      CLCONF(1:1)='I'
    ELSEIF (LLMLPP) THEN
      CLCONF(1:1)='A'
    ELSE
      CLCONF(1:1)='0'
    ENDIF


    IF(JSTEP < NSTOP.OR.(JSTEP == NSTOP.AND.LLCOLA))THEN
      CLCONF(2:2)='A'
      CLCONF(3:3)='A'
      CLCONF(4:4)='A'
    ELSE
      CLCONF(2:2)='0'
      CLCONF(3:3)='0'
      CLCONF(4:4)='0'
    ENDIF

    CLCONF(5:5)='0'
    CLCONF(6:6)='0'

!*       3.8.5 COMPARISON TO OBSERVATIONS WHEN L131TL.

    IF(L131TL) THEN
      LLSLOT=.FALSE.
      LLDONE=.FALSE.
      IF(LLCONF.AND.(LOBSIO.OR.(NOBFNUM > 1))) THEN
        CALL OBSIO3(CLCONF(1:1))
        LLDONE = .TRUE.
      ELSE
        CALL CHKOBTIM(LLSLOT,IACTIM)
        IF(LLSLOT) THEN
          IF(LLCONF) THEN
            CLCONF(2:2)='G'
            CLCONF(3:3)='B'
          ELSE
            CLCONF(2:2)='A'
            CLCONF(3:3)='A'
          ENDIF
          CLCONF(6:6)='V'
        ENDIF
      ENDIF
    ENDIF
    IF(JSTEP < NSTOP)THEN
      CLCONF(7:7)='A'
      CLCONF(8:8)='A'
      CLCONF(9:9)='A'
      LFGPHD = .TRUE.
    ELSE
      CLCONF(7:7)='0'
      CLCONF(8:8)='0'
      CLCONF(9:9)='0'
      LFGPHD = .FALSE.
    ENDIF

    IF(LNHDYN.AND.NSITER > 0.AND.JSTEP < NSTOP) THEN
      CLCONF(9:9)='N'
    ENDIF

    IF(.NOT.LLDONE) THEN
      CALL STEPOTL(CLCONF)
    ENDIF

!*       3.8.6 Iteration of the S.-I. solver in non hydrostatic.

    IF(LNHDYN.AND.JSTEP < NSTOP) THEN

      DO JSITER = 1, NSITER
        IF (JSITER < NSITER) THEN
          WRITE(NULOUT,*) 'Ordinary Iteration of S-I: JSITER = ',&
           &JSITER,' NSITER = ',NSITER
          CLCONF(1:9)='0AAN00AAY'
          CALL STEPOTL(CLCONF)
        ELSE
          WRITE(NULOUT,*) 'Last     Iteration of S-I: JSITER = ',&
           &JSITER,' NSITER = ',NSITER
          CLCONF(1:9)='0AAN00AAA'
          CALL STEPOTL(CLCONF)
        ENDIF
      ENDDO

    ENDIF

  ENDIF

!* 3.9 Second part of Matsuno scheme.

  IF (.NOT.LFROG.AND.JSTEP < NSTOP) THEN
    NSPLI=2

!* 53.9 Manage trajectory

    CLCONF(1:1)='B'
    CLCONF(2:2)='E'
    CLCONF(3:3)='F'
    CLCONF(4:4)='0'
    CLCONF(5:5)='0'
    CLCONF(6:6)='0'
    CLCONF(7:7)='0'
    CLCONF(8:8)='0'
    CLCONF(9:9)='0'
    LFGPHD = .FALSE.
    CALL STEPO(CLCONF)

    IF(L131TL.AND.JSTEP == 0) THEN
      CLCONF(1:1)='I'
    ELSEIF (LLMLPP) THEN
      CLCONF(1:1)='A'
    ELSE
      CLCONF(1:1)='0'
    ENDIF
    CLCONF(2:2)='A'
    CLCONF(3:3)='B'
    CLCONF(4:4)='A'
    CLCONF(5:5)='0'
    CLCONF(6:6)='0'
    IF(JSTEP == ISTOP)THEN
      CLCONF(7:7)='D'
    ELSE
      CLCONF(7:7)='A'
    ENDIF
    CLCONF(8:8)='A'
    CLCONF(9:9)='A'
    LFGPHD = .TRUE.

    CALL STEPOTL(CLCONF)
  ENDIF

!*       3.10.2 Signal SMS event for completion of post_processing

  IF(LLPLPP.OR.LLMLPP) THEN
    IF(NOUTTYPE /= 2) THEN
      CALL PPFLUSH
      IF( LPPTSF )THEN
        CALL PPCLOSE
      ENDIF
    ENDIF
  ENDIF
ENDDO TEMPORAL_LOOP

IF(LOBS.AND.LMESSP.AND.NOBTOTG > 0) THEN
  CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
  ZCT=ZCT-RSTART
  ZVT=ZVT-RVSTART
  ZWT=ZWT-RTIMEF
  RSTART=RSTART+ZCT
  RVSTART=RVSTART+ZVT
  RTIMEF=RTIMEF+ZWT
  WRITE(NULOUT,'('' NSTEP ='',I6,'' OBSVTL  '',A9,3F8.3)')&
   &NSTEP,CLCONF,ZVT,ZCT,ZWT
  IF(NCONF == 131)THEN
    IF(LOBSTL)THEN
      CALL OBSVTL
    ENDIF
  ELSE
    CALL OBSV('DI')
  ENDIF
ENDIF

CALL GSTATS(22,1)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CNT4TL
