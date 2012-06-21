SUBROUTINE CNT4AD

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NACTIM
USE YOMECTAB , ONLY : NTSLOTNO ,NTSLOTNOS,NTSLOTNOE,NTSLVSTST
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,NFRPOS   ,NFRISP   ,&
     &NFRHIS   ,NFRGDI   ,NFRSDI   ,NFRDHFG  ,NFRDHFZ  ,&
     &NFRDHFD  ,NFRDHP   ,NOPGMR   ,NFRMASSCON,LTWOTL   ,&
     &LFPOS    ,LOBS     ,LSIMOB   ,LSIDG    ,&
     &LSITRIC  ,NPRINTLEV,&
     &NSTART
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP    ,TDT      
USE YOMRIP   , ONLY : RSTATI
USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NFRREF   ,NFRANA   ,&
           &NFRGRA   ,NSIM4DL  ,LTRREF   ,&
           &LTWGRA   ,LGRASCAL, LJCDFI, LMODERR ,LAVARC
USE YOMHCP   , ONLY : NHECP
USE YOMCFU   , ONLY : NFRCFU
USE YOMXFU   , ONLY : NFRXFU
USE YOMSENS  , ONLY : NJROPT
USE YOMVRTL  , ONLY : L801TL   ,LOBSTL
USE YOMRES   , ONLY : NFRRES
USE YOMSKF   , ONLY : LTWSKFZ
USE YOMPPC   , ONLY : LOPPCNT
USE YOMMP    , ONLY : NOUTTYPE, NPSP
USE YOMIO    , ONLY : LPPTSF
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMSP    , ONLY : SPSP, SPA3, SP5A3    ,SP5A2  ,SP5A1
USE TRAJECTORY, ONLY: LTRAJGP, GET_TRAJ_SPEC
USE YOMCMA   , ONLY : NMXOTP
USE YOMLCZ   , ONLY: L_SOS, L_EOFS, NSTEPS_PER_STATE, STATE_VECTOR_4D, LOCNORM
USE CONTROL_VECTORS

!  - EXTRA MODULES NECESSARY FOR THE USE OF THE DFI APPLIED TO THE INCREMENTS

USE YOMDFI     , ONLY : NSTDFI
USE YOMJCDFI   , ONLY : RSTOSPA3, RSTOSPA2, RSTOSPA1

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
!        F. Rabier  : 98-01-06 call PPFLUSH in nconf 801
!        C. Temperton 98-11-05: adjoint of two-time-level scheme
!        C. Temperton 99-08-16: removed redundant RKROMA
!        P. Gauthier :99-08-10: Jc-dfi (adjoint)
!        C. Temperton 00-03-24: bugfixes for 2TL scheme: RSTATI=>ZSTATI
!        Y. Tremolet  00-08-11: use module TRAJECTORY
!        G. Desroziers : 02-09-16 also treat Aladin mean wind trajectory
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * LOCAL CHARACTER SCALARS:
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
CHARACTER*120 CLYFILE

! * LOCAL TYPE "control_vector":
!   ZVANA : working array containing the model state.
!   ZVAGR : working array containing the gradient.
TYPE(control_vector) :: ZVANA, ZVAGR

! * LOCAL INTEGER ARRAYS:
! - IPOSTS : ARRAY CONTAINING POST-PROCESSING TIME STEPS
INTEGER_M :: IPOSTS(0:NSTOP/NFRPOS)
INTEGER_M :: IPISPS(0:NSTOP/NFRISP)
! - IHISTS : ARRAY CONTAINING TRAJECTORY TIME STEPS
INTEGER_M :: IHISTS(0:NSTOP/NFRHIS)
! - IRESTS : ARRAY CONTAINING RESTART    TIME STEPS
INTEGER_M :: IRESTS(0:NSTOP/NFRRES)
! - IGDITS : GRID POINT DIAGNOSTICS TIME STEPS
INTEGER_M :: IGDITS(0:NSTOP/NFRGDI)
! - ISDITS : SPECTRAL DIAGNOSTICS TIME STEPS
INTEGER_M :: ISDITS(0:NSTOP/NFRSDI)
! - IREFTS : ARRAY CONTAINING SIMULATED OBS. EVENTS STEPS
INTEGER_M :: IREFTS(0:NSTOP/NFRREF)
! - IDHFGTS : WRITE OUT TIME STEPS FOR GLOBAL MEANS DDH
INTEGER_M :: IDHFGTS(0:NSTOP/NFRDHFG)
! - IDHFZTS : WRITE OUT TIME STEPS FOR ZONAL MEANS DDH
INTEGER_M :: IDHFZTS(0:NSTOP/NFRDHFZ)
! - IDHFDTS : WRITE OUT TIME STEPS FOR LIMITED AREAS DDH
INTEGER_M :: IDHFDTS(0:NSTOP/NFRDHFD)
! - IDHPTS : PAS DE TEMPS DE SORTIES IMPRIMEES DES DDH
INTEGER_M :: IDHPTS(0:NSTOP/NFRDHP)
! - ICFUTS : CONTROLS ACCUMULATED FLUX WRITE-UP
INTEGER_M :: ICFUTS(0:NSTOP/NFRCFU)
! - IXFUTS : CONTROLS INSTANTANEOUS FLUX WRITE-UP
INTEGER_M :: IXFUTS(0:NSTOP/NFRXFU)
! - IANATS : ANALYSIS WRITE-OUT EVENTS
INTEGER_M :: IANATS(0:NSIM4DL/NFRANA)
! - IGRATS : GRADIENT WRITE-OUT EVENTS
INTEGER_M :: IGRATS(0:NSIM4DL/NFRGRA)
! - IMASSCONS: ARRAY CONTAINING mass conservation fixup time steps
INTEGER_M :: IMASSCONS(0:NSTOP/NFRMASSCON)
INTEGER_M :: IHECPS(0:NSTOP)

! * LOCAL REAL ARRAYS:
REAL_B, ALLOCATABLE :: ZSPA3(:,:,:), ZSPSP(:)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IACTIM, IDIGLST, IOUTTYPE, ITIME, JSTEP, I
INTEGER_M :: JTSLOT
INTEGER_M :: IAVARE

! * LOCAL LOGICAL SCALARS:
!   LLSLOT: logical switched on if a slot is available.
LOGICAL :: LL3DVAR,  LLMLPP, LLNOPPFIL, LLSLOT, LLFIRST

! * LOCAL REAL SCALARS:
REAL_B :: ZCT, ZVT, ZWT, ZSTATI

!      -----------------------------------------------------------------

INTERFACE
#include "user_clock.h"
END INTERFACE

!      -----------------------------------------------------------------


!*       2.    Prepare occurences of I/O and 3D/4D var events.
!              ----------------------------------------------

CALL GSTATS(23,0)
CALL GSTATS(1829,0)
WRITE(NULOUT,'('' START CNT4AD '')')
CALL MONIO(IPOSTS,IPISPS,IHISTS,IGDITS,ISDITS,IDHFGTS,IDHFZTS,&
     &IDHFDTS,IDHPTS,ICFUTS,IXFUTS,IRESTS,IMASSCONS )
CALL MONVAR(IREFTS,IANATS,IGRATS,IHECPS)

IAVARE = NHECP(0)

!* events not implemented
IDHFGTS(0:NSTOP/NFRDHFG) = 0
IDHFZTS(0:NSTOP/NFRDHFZ) = 0
IDHFDTS(0:NSTOP/NFRDHFD) = 0
IDHPTS (0:NSTOP/NFRDHP)  = 0

! print config

IF (NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' GRADIENT WRITE-UP, IGRATS '')')
  WRITE(UNIT=NULOUT,FMT='(40I2)')IGRATS
  WRITE(UNIT=NULOUT,FMT='('' HISTORY WRITE-UP, IHISTS '')')
  WRITE(UNIT=NULOUT,FMT='(40I2)')IHISTS
ENDIF
!      -----------------------------------------------------------

!*       3.    ADJOINT integration.
!              --------------------

LL3DVAR = (NCONF == 131.AND.NSTOP == 0)

NSTEP = NSTOP

LLSLOT = .FALSE.
ZSTATI=REAL(NINT(NSTEP*TSTEP),JPRB)

LLMLPP = LTWSKFZ .AND. IHISTS(NSTEP/NFRHIS) == 1.AND. MOD(NSTEP,NFRHIS) == 0

IACTIM = NACTIM
CALL GSTATS(1829,1)

IF(ISDITS(NSTEP/NFRSDI) == 1.AND.MOD(NSTEP,NFRSDI) == 0) THEN
  WRITE(UNIT=NULOUT,FMT='('' NORMS AT START CNT4AD '')')
  CALL SPNORM(0)
ENDIF

CLCONF(1:9) = '000000000'
IF (.NOT.LSIMOB) THEN
  IF(NCONF/100 == 1) THEN
    IF (LOBSTL.AND.LOBS) THEN

!       PREPARE TRAJECTORY IN OBSERVATION SPACE

      CALL GSTATS(1829,0)
      CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
      ZCT=ZCT-RSTART
      ZVT=ZVT-RVSTART
      ZWT=ZWT-RTIMEF
      RSTART=RSTART+ZCT
      RVSTART=RVSTART+ZVT
      RTIMEF=RTIMEF+ZWT
      CALL COPYGOM5T0
      CALL GSTATS(1829,1)
      WRITE(NULOUT,'('' NSTEP ='',I6,'' OBSVAD  '',A9,3F8.3)')&
       &NSTEP,CLCONF,ZVT,ZCT,ZWT
      CALL OBSVAD
    ENDIF
    LLFIRST  = .TRUE.
    LLSLOT = .FALSE.
    DO JTSLOT=NACTIM,1,-1
!       DIRECT
      IF(LL3DVAR.OR.NTSLVSTST(JTSLOT) == NSTEP ) THEN
        LLSLOT = .TRUE.
        NTSLOTNO = IACTIM
        IF(LLFIRST) THEN
          LLFIRST  = .FALSE.
          NTSLOTNOS = IACTIM
        ENDIF
        NTSLOTNOE = IACTIM
        IACTIM = IACTIM-1
        WRITE(UNIT=NULOUT,FMT='('' CNT4AD (ADJOINT INTEGRATION);'' &
         &,'' TIME SLOT NO : '',I3 &
         &,'' TO BE USED WITH TIME STEP (NSTEP) : '',I3 &
         &,'' ; MODEL TIME (SINCE START) : '',F6.0)')&
         &NTSLOTNO,NSTEP,ZSTATI
        CALL FLUSH(NULOUT)
        IF (LOBS)      THEN
          CALL OBSPREP('V')
        ENDIF
      ENDIF
    ENDDO
    IF(LLSLOT)   THEN
      NTSLOTNO = NTSLOTNOE
      IF (LOBSTL)  THEN
!       GOM-ARRAYS ALREADY PREPARED
      ELSE
        IF (LTRREF) THEN
          CLCONF(1:9) = 'B00000000'
        ELSE
          CALL GSTATS(15,0)
          CALL GET_TRAJ_SPEC(SP5A3,SP5A2,SP5A1,NSTEP)
          CALL GSTATS(15,1)
        ENDIF
        IF(LL3DVAR) THEN
          CLCONF(2:2) = 'K'
          CLCONF(3:3) = 'D'
        ELSE
          CLCONF(2:2) = 'E'
          CLCONF(3:3) = 'C'
        ENDIF
         CLCONF(6:6) = 'V'
         CALL STEPO(CLCONF)
      ENDIF
    ENDIF
!       ADJOINT
    CLCON9(1:9) = '000000000'
    IF (LLSLOT) THEN
      IF (LL3DVAR) THEN
        CLCON9(2:2) = 'G'
        CLCON9(3:3) = 'B'
      ELSE IF (.NOT.LIDMODEL) THEN
        CLCON9(2:2) = 'A'
        CLCON9(3:3) = 'A'
      ENDIF
      CLCON9(6:6) = 'V'
    ENDIF
    IF (CLCON9(1:9)/='000000000') CALL STEPOAD(CLCON9)
  ENDIF
ELSE
  IF (LTRREF) THEN
    CLCONF(1:9) = 'B00000000'
  ELSE
    CALL GSTATS(15,0)
    CALL GET_TRAJ_SPEC(SP5A3,SP5A2,SP5A1,NSTEP)
    CALL GSTATS(15,1)
  ENDIF
ENDIF

IF (.NOT.LSIMOB) THEN
ELSE
  IF(NCONF == 801) THEN

!   ----- observation events management ----------------------

    IF(IREFTS(NSTEP/NFRREF) == 1.AND.MOD(NSTEP,NFRREF) == _ZERO_ ) THEN

!   ----- read observations ----------------------------------

      LTRREF=.TRUE.

      IF (NJROPT /= 1) THEN

! do nothing!!

      ELSE

! read RF file

        IF(L801TL)THEN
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

IF (LAVARC.AND.IHECPS(NSTEP) == 1) THEN
   WRITE(NULOUT,*) 'adjoint starts: AVARC event at NSTOP event = ',IAVARE
   CALL AVARCAD(IAVARE)
   IAVARE = IAVARE - 1
ENDIF
!      ----- adjoint of Jc-dfi for NSTOP ------------------------------

  IF(LJCDFI) THEN
    IDIGLST =  2*NSTDFI
    CALL EDIGFILAD(NSTEP, IDIGLST, RSTOSPA3, RSTOSPA2, RSTOSPA1, .TRUE.)
  ENDIF

!       ----- write-up of the gradient --------------------------------

IF ((NCONF/100 == 1.OR.NCONF/100 == 8) .AND. LGRASCAL) THEN
  CALL ALLOCATE_CTLVEC(ZVANA)
  CALL ALLOCATE_CTLVEC(ZVAGR)
ENDIF

IF (NCONF == 601.AND. LLMLPP) THEN
  CLCONF='A00000000'
  IOUTTYPE=NOUTTYPE
  NOUTTYPE=1
  CALL STEPO(CLCONF)
  NOUTTYPE=IOUTTYPE
ELSEIF (NCONF/100 == 1.OR.NCONF/100 == 8) THEN
  IF (   (IGRATS(NSIM4D/NFRGRA) == 1.AND.&
   &MOD(NSIM4D,NFRGRA) == 0.OR.NSIM4D == NSIM4DL)&
   &.AND.(IHISTS(NSTEP/NFRHIS) == 1.AND.&
   &MOD(NSTEP,NFRHIS) == 0)         )THEN

    IF (LGRASCAL) THEN
!              WRITE GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
!              SAVE GRADIENT WITH RESPECT TO STANDARD INNER-PRODUCT
      CALL CAININ (ZVANA)
!              GET GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
      ZVAGR = _ZERO_
      CALL CAINAD (ZVAGR)
      CALL CAIN   (ZVAGR)
      LTWGRA = .TRUE.
      CLCONF(1:9)='A00000000'
      CALL STEPO(CLCONF)
      CALL PPFLUSH
      CALL PPCLOSE
      LTWGRA = .FALSE.
!              FETCH GRADIENT WITH RESPECT TO STANDARD INNER-PRODUCT
      CALL CAIN (ZVANA)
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

IF(NSTART /= NSTAR2 .OR.&
  &NSTOP  /= NSTOP2      ) THEN
  WRITE(NULOUT,'('' NSTART, NSTOP ARE DIFFERENT FROM NSTAR2, NSTOP2'')')
  WRITE(NULOUT,'('' NSTART, NSTOP, NSTAR2, NSTOP2: '',4(I5,1X))') &
       &NSTART, NSTOP, NSTAR2, NSTOP2
  WRITE(NULOUT,'('' THEREFORE, TIMESLOT VS TIMESTEP IS RECALCULATED'')')
  CALL TSLVSTST(NSTAR2,NSTOP2,TSTEP,NACTIM,NTSLVSTST)
ENDIF

TEMPORAL_LOOP: DO JSTEP=NSTOP2-1,NSTAR2,-1

!*    3.2 Current value of the time step length

  IF(JSTEP == 0.OR.LTWOTL)THEN
    TDT=TSTEP
  ELSE
    TDT=_TWO_*TSTEP
  ENDIF

!*    3.3 Reset of time dependant constants (clock,astronomy...)

  CALL UPDTIM(JSTEP,TDT,TSTEP,.FALSE.)

!*    3.4 Reset semi-implicit solver in the multilevel model, and the
!         additional horizontal diffusion operator.

  IF (LSIDG) THEN
    CALL SUHEG
  ENDIF
  IF (NOPGMR == 2) CALL SUHDU
  IF (LSITRIC.AND.(JSTEP == NSTOP-2.OR.(JSTEP == 1.AND..NOT.LTWOTL))) THEN
    CALL SUTRIC
  ENDIF

!*    3.5 Reset YOMCT3 etc.

  NSTEP=JSTEP
  LLSLOT=.FALSE.
  ZSTATI=REAL(NINT(NSTEP*TSTEP),JPRB)


  IF(ISDITS(NSTEP/NFRSDI) == 1.AND.MOD(NSTEP,NFRSDI) == 0) THEN
    WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP CNT4AD '',I4)')NSTEP
    CALL SPNORM(0)
  ENDIF

!*       3.6 Reset time dependent variables

  LLMLPP = LTWSKFZ .AND. IHISTS(JSTEP/NFRHIS) == 1 &
   &.AND. MOD(JSTEP,NFRHIS) == 0

!*       3.63 Add the forcing that was saved during the TL integration

  IF (L_SOS) THEN
    IF (MOD((JSTEP+1),NSTEPS_PER_STATE)==0 .AND. JSTEP+1 < NSTOP) THEN
      I = (JSTEP+1)/NSTEPS_PER_STATE
      ALLOCATE (ZSPA3(SIZE(SPA3,1),SIZE(SPA3,2),SIZE(SPA3,3)))
      ZSPA3(:,:,:) = SPA3(:,:,:)
      IF (NPSP==1) THEN
        ALLOCATE (ZSPSP(SIZE(SPSP)))
        ZSPSP(:)   = SPSP(:)
      ENDIF
      CALL CAININAD (STATE_VECTOR_4D(I))
      IF(LOCNORM) CALL LCNORAD
      SPA3(:,:,:) = SPA3(:,:,:) + ZSPA3(:,:,:)
      DEALLOCATE (ZSPA3)
      IF (NPSP==1) THEN
        SPSP(:)   = SPSP(:)   + ZSPSP(:)
        DEALLOCATE (ZSPSP)
      ENDIF
    ENDIF
  ENDIF

!*       3.66 Prepare for post-processing

  IF(LOPPCNT.AND.LLMLPP .AND. NCONF == 601.AND..NOT.LFPOS) THEN
    ITIME=JSTEP*TSTEP+_HALF_
    CALL PPREQ(ITIME,LLNOPPFIL,CLYFILE)
    IF(LLNOPPFIL) THEN
      LLMLPP=.FALSE.
    ENDIF
  ENDIF
!     Initialize CLCONF for call to STEPO (trajectory)

  IF (LTRREF) THEN
    CLCONF(1:9) = 'BE0000000'
  ELSE
    IF(.NOT.LTRAJGP) THEN
      CALL GSTATS(15,0)
      CALL GET_TRAJ_SPEC(SP5A3,SP5A2,SP5A1,NSTEP)
      CALL GSTATS(15,1)
    ENDIF
    CLCONF(1:9)='0E0000000'
  ENDIF

!     Initialize CLCON9 for call to STEPOAD

  CLCON9(1:9)='0AAA00AAA'

  IF (LIDMODEL) THEN
    IF (JSTEP/=0) THEN
      CLCON9(2:2)='0'
      CLCON9(3:3)='0'
    ENDIF
    CLCON9(4:4)='0'
    CLCON9(5:5)='0'
    CLCON9(7:7)='0'
    CLCON9(8:8)='0'
    CLCON9(9:9)='0'
  ENDIF

  IF (LMODERR) CALL ADDMODERRAD

! Real observations

  IF (.NOT.LSIMOB)          THEN
    LLSLOT  = .FALSE.
    LLFIRST = .TRUE.
    CALL GSTATS(1832,0)
    DO JTSLOT=NACTIM,1,-1
      IF(NTSLVSTST(JTSLOT) == NSTEP ) THEN
        LLSLOT = .TRUE.
        NTSLOTNO = IACTIM
        IF(LLFIRST) THEN
          LLFIRST  = .FALSE.
          NTSLOTNOS = IACTIM
        ENDIF
        NTSLOTNOE = IACTIM
        IACTIM = IACTIM-1
        IF (LOBSTL) THEN
!  GOM-ARRAYS ALREADY PREPARED
        ELSE
          CLCONF(3:3) = 'C'
          CLCONF(6:6) = 'V'
        ENDIF
        WRITE(UNIT=NULOUT,FMT='('' CNT4AD (TEMPORAL LOOP);'' &
         &,'' TIME SLOT NO : '',I3 &
         &,'' TO BE USED WITH TIME STEP (NSTEP) : '',I3 &
         &,'' ; MODEL TIME (SINCE START) : '',F6.0)')&
         &NTSLOTNO,NSTEP,ZSTATI
        CALL FLUSH(NULOUT)
        IF (LOBS)      THEN
          CALL OBSPREP('V')
        ENDIF
      ENDIF
    ENDDO
    CALL GSTATS(1832,1)
    IF(.NOT.LTRAJGP) THEN
      CALL STEPO(CLCONF)
    ENDIF

    IF(LLSLOT) THEN
      NTSLOTNO = NTSLOTNOE
      CLCON9(6:6)='V'
    ENDIF
    IF (CLCON9(1:9)/='000000000') CALL STEPOAD(CLCON9)
  ELSE

! Simulated observations

!     Trajectory.
    IF(.NOT.LTRAJGP) THEN
      CALL STEPO(CLCONF)
    ENDIF
!     Adjoint integration.
    CALL STEPOAD(CLCON9)

    IF(IREFTS(JSTEP/NFRREF) == 1.AND.MOD(JSTEP,NFRREF) == 0 &
     &.AND.NCONF == 801) THEN

!* read observations and not trajectory
      LTRREF=.TRUE.
      IF(L801TL)THEN
        CLCONF(1:1)='V'
      ELSE
        CLCONF(1:1)='B'
      ENDIF
      CLCONF(2:9)='00000000'
      CALL STEPO(CLCONF)
      CALL COSTRA
      LTRREF=.FALSE.
    ENDIF
  ENDIF

IF (LAVARC.AND.IHECPS(JSTEP) == 1) THEN
  WRITE(NULOUT,*) 'adjoint run AVARC event at JSTEP = ',JSTEP,' event= '&
 &, IAVARE
  IF (IAVARE < 1) THEN
    CALL ABOR1('AVARC error: IAVARE < 1 ')
  ENDIF
  CALL AVARCAD(IAVARE)
  IAVARE = IAVARE - 1
ENDIF

!     .  3.1  Time filtering constraint based on digital filter is being computed
!     .       Its contribution is added to SPA3, SPA2 and SPA1.

  IF(LJCDFI) THEN
    IDIGLST =  2*NSTDFI
    CALL EDIGFILAD(JSTEP, IDIGLST, RSTOSPA3, RSTOSPA2, RSTOSPA1, .TRUE.)
  ENDIF

!       ----- write-up of the gradient --------------------------------

  IF (NCONF == 601.AND. LLMLPP) THEN
    CLCONF='A00000000'
    IOUTTYPE=NOUTTYPE
    NOUTTYPE=1
    CALL STEPO(CLCONF)
    NOUTTYPE=IOUTTYPE
  ELSEIF (NCONF/100 == 1.OR.NCONF/100 == 8) THEN
    IF (   (IGRATS(NSIM4D/NFRGRA) == 1.AND.&
     &MOD(NSIM4D,NFRGRA) == 0.OR.NSIM4D == NSIM4DL)&
     &.AND.(IHISTS(NSTEP/NFRHIS) == 1.AND.&
     &MOD(NSTEP,NFRHIS) == 0)         )THEN

      IF (LGRASCAL) THEN
!              WRITE GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
!              SAVE GRADIENT WITH RESPECT TO STANDARD INNER-PRODUCT
        CALL CAININ (ZVANA)
!              GET GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
        ZVAGR = _ZERO_
        CALL CAINAD (ZVAGR)
        CALL CAIN   (ZVAGR)
        LTWGRA = .TRUE.
        CLCONF(1:9)='A00000000'
        CALL STEPO(CLCONF)
        CALL PPFLUSH
        CALL PPCLOSE
        LTWGRA = .FALSE.
!  FETCH GRADIENT WITH RESPECT TO STANDARD INNER-PRODUCT
        CALL CAIN (ZVANA)
      ELSE
!  WRITE GRADIENT WITH RESPECT TO IMPLICIT(STANDARD) INNER-PRODUCT
        LTWGRA = .TRUE.
        CLCONF(1:9)='A00000000'
        CALL STEPO(CLCONF)
        CALL PPFLUSH
        CALL PPCLOSE
        LTWGRA = .FALSE.
      ENDIF
    ENDIF
  ENDIF

!*       3.9 Copy state for use as forcing during the tangernt linear integration

  IF (L_EOFS) THEN
    IF (MOD((JSTEP+1),NSTEPS_PER_STATE)==0 .AND. JSTEP+1 < NSTOP) THEN
      I = (JSTEP+1)/NSTEPS_PER_STATE
      STATE_VECTOR_4D(I)%data = 0.0_JPRB
      CALL CAINAD (STATE_VECTOR_4D(I))
    ENDIF
  ENDIF

!* 3.10.2 Signal SMS event for completion of post_processing

  IF(LLMLPP) THEN
    IF(NOUTTYPE /= 2) THEN
      CALL PPFLUSH
      IF( LPPTSF )THEN
        CALL PPCLOSE
      ENDIF
    ENDIF
  ENDIF

ENDDO TEMPORAL_LOOP

IF ((NCONF/100 == 1.OR.NCONF/100 == 8) .AND. LGRASCAL) THEN
  CALL DEALLOCATE_CTLVEC(ZVANA)
  CALL DEALLOCATE_CTLVEC(ZVAGR)
ENDIF

IF(ISDITS(NSTEP/NFRSDI) == 1.AND.MOD(NSTEP,NFRSDI) == 0) THEN
  WRITE(UNIT=NULOUT,FMT='('' NORMS AT END CNT4AD '')')
  CALL SPNORM(0)
ENDIF

CALL GSTATS(23,1)
!      -----------------------------------------------------------------

RETURN
END SUBROUTINE CNT4AD
