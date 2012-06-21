SUBROUTINE CNT4
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NG3D5    ,NSMAX    ,LADER
USE YEMDIM   , ONLY : LECOBI
USE YOMLUN   , ONLY : NULOUT   ,NULFPOS  ,NULERR
USE YOMCT0   , ONLY : CFPNCF   ,LFPART2  ,NCONF    ,NSTOP    ,&
            &NFRPOS   ,NFRISP   ,NFRHIS   ,NFRGDI   ,NFRSDI   ,&
            &NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,NFRDHP   ,NFRCO    ,&
            &NOPGMR   ,NPROC    ,NPRINTLEV,NFRMASSCON,LFDBOP   ,&
            &LSMSSIG  ,LTWOTL   ,LFPOS    ,LAGHIS   ,&
            &LOBSC1   ,LOBSREF  ,LELAM    ,&
            &LFBDAP   ,LSIDG    ,LSITRIC  ,LWRTC    ,&
            &LWRTCFOU ,LSLAG    ,LOBS     ,LNHDYN   ,LFULLIMP ,&
            &LRUBC
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMVAR   , ONLY : NSIMU    ,NSIM4D   ,NFRREF   ,NFRANA   ,&
            &NFRCAN   ,NFRGRA   ,NSIM4DL  ,LTWANA
USE YOMDYN   , ONLY : TSTEP    ,TDT      ,NSITER ,&
            &LSIMPLE_FIRST, LSIMPLE_ITER, LSIMPLE_LAST, NCURRENT_ITER
USE YOMZDI   , ONLY : NFRZFI   ,NFRZDY   ,NFRZGI   ,LZDIFI   ,&
            &LZDIDY   ,LZDIGI   ,LZDIFF
USE YOMLDDH  , ONLY : LSDDH    ,LHDOUFG  ,LHDOUFZ  ,LHDOUFD  ,LHDOUP
USE YOMCFU   , ONLY : NFRCFU   ,LCUMFU   ,LREACFU
USE YOMXFU   , ONLY : NFRXFU   ,LXFU     ,LRESET   ,LREAXFU
USE YOMRES   , ONLY : NFRRES
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPPC   , ONLY : NO2DGGL  ,LOPPCNT
USE YOMPPW   , ONLY : NFMP3E
USE YOMCHK   , ONLY : LECHKEVO ,NFRQCHK
USE YOMPHY   , ONLY : LMPHYS   ,LRAYFM   ,LRAYFM15
USE YOMINI   , ONLY : NEINI    ,LSCRINI
USE YOMFPC   , ONLY : LFPBACK  ,NFPINCR
USE YOMFPCT0 , ONLY : NFPCT0   ,FPINCR
USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE YOMMCC   , ONLY : LMCC03   ,LMCC04
USE YOMFP4L  , ONLY : NDYNFPL
USE YOMMP    , ONLY : MYPROC   ,NOUTTYPE
USE YOMIO    , ONLY : LPPTSF
USE YOMOP    , ONLY : LINC     ,NFDBREF
USE YOEWCOU  , ONLY : NSTPW    ,LWCOU
USE YOMFHD   , ONLY : LFGPHD
USE YOMMASS  , ONLY : LMASCOR
USE YOMSTOPH , ONLY : LSTOPH   ,NFRSTOPH
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
USE YOMSP    , ONLY : SPA3
USE YOMOMPDIST , ONLY : LOMPDIST, GPP, GTF, GT1F, SLBUF1
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL   ,LFINDVSEP
USE YEMCT0   , ONLY : NFRLSG
USE PTRFPB2  , ONLY : NFPVT0
USE YOMXFUB  , ONLY : XFUBUF
USE YOMXFUB  , ONLY : XFUBUF
USE MPL_MODULE
USE YOMSP    , ONLY : SPA3,   SPA2
USE TRAJECTORY, ONLY: STORE_TRAJ_SPEC
#ifdef DOC

!**** *CNT4*  - Controls integration job at level 4

!     Purpose.
!     --------
!     CONTROLS THE INTEGRATION

!**   Interface.
!     ----------
!        *CALL* *CNT4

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
!        =15-01-91= DDH diagnostics output control , Alain Joly
!        =04-08-91= Rationalisation of calls to STEPO Philippe Courtier
!        =25-05-92= Coupled fields output control , Christine Dreveton
!        =15-09-92= Calls to Remark2, Ryad El Khatib
!        =92-11-27  Comparison to observations , J.N. thepaut
!        08/03/1993 Additional horizontal diffusion on not stretched sphere
!                   (K. YESSAD).
!        =24-12-92= Gridpoint evolution diagnostics, Gabor Radnoti
!        Modified by K. YESSAD    : OCTOBER 1993. Semi-implicit scheme with
!                                   not reduced divergence.
!        =10-12-93= Write of trajectory for LTRAJ=.T., F. Rabier
!        =27-10-93= Addition of SMS messages (D. Dent)
!        =27-10-93= Only one Fourier file (M. Hamrud)
!        =10-03-94= Full-POS implementation (R. El Khatib)
!        =27-10-94= cleaning (jn. T.)
!        K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!        Modified by C. Temperton 95-02-06: two-time-level scheme
!        =20-02-95= Frequency of gridpoint diagnostics, PLM and DG
!        =12-04-95= Moving gridpoint diagnostics, DG
!        Modified by T. Stockdale 95-08-25: send ifs fluxes to ocean
!        Modified by M. HAMRUD 95-02-06: New form of CLCONF
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        96-03-08 JJ Morcrette Reorganization call intermittent radiation
!        96-04-26 T Stockdale: Moved call to WRCOE for OASIS2
!        96-05-16 M. Hortal: Filtering of post-proc. geopot. in linear grid
!        Modified by C. Temperton 96-05-16: new semi-implicit solver
!        D. GIARD  (MAY 1996): initial instantaneous fluxes
!        M. TOLSTYKH  (OCT 1996): Fourier space horizontal diffusion
!        M. DEQUE     (MAY 1997): Frozen FMR
!        96-12-09 M.Janiskova: Transmission coefficients for simpl.rad.sch.
!        B. HANSEN    (APR 1997): Restart behaviour and wam coupling.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        R. El Khatib : 98-04-22 call to SUALSPA moved inside RDSPEC
!        R Buizza and L Isaksen 97-11-20:  Stochastic diabatic forcing
!        R. El Khatib : 98-07-02 Write model time and program clock on stderr
!        T. Bergot    98-08   : conf 601 and HISTS
!        C. Temperton 99-08-16: removed redundant RKROMA
!        M. Zitouni : 99-02-15 ECHKEVOSM/ECHKEVODM
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        R. El Khatib : 99-03-09 Simplify fullpos control
!        C. Soci:00-04-05 add array for large scale gradient timesteps managing
!        C. Temperton 00-02-10: NVSEP (used in adjoint of semi-Lagrangian)
!        C. Temperton 00-06-15: NVSEP -> NVSEPC,NVSEPL.
!        D. Giard : 00-07-11 screening during digital filter finalisation
!        R. El Khatib : 00-07-27 fullpos aux. gp fields computed once for all in gridfpos
!        D. Giard : 00-08-24 unification of echkevo
!        Y. Tremolet  00-08-09: use module TRAJECTORY
!        D.Dent       00-09-01 : MPE to MPL conversion
#endif
!     ------------------------------------------------------------------

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: IFLUSHFDB
INTEGER_M, EXTERNAL :: ISHELL


CHARACTER*20 CLSETEV

!     LOCAL INTEGER SCALARS
INTEGER_M :: IACTIM, ICPLEN, IERR, IFILE, IHOUR, IINC,&
             &ILAG, IMIN, IOUTTYPE, IPPTR, IRET, ISTAT, &
             &ISTEP, ISTM1, ISTOP, ISTOPL, ITIME, J, JSITER, &
             &JSTEP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D, LLAGHIS, LLAGPHY, LLCFU, LLCOLA,&
           &LLECH, LLECRAD, LLFDBOP, &
           &LLGPNRM, LLGRID, LLMLPP, LLMLPP9, LLMLPPL, &
           &LLMLPPLG, LLMLPPLO, LLNOPPFIL, LLOVER, LLPISP, &
           &LLPLPP, LLPLPP9, LLRQCFU, LLRQXFU, LLSLOT, &
           &LLSPNRM, LLSTOP, LLSTRC, LLWRRC, LLWRRE, &
           &LLWRRW, LLWRTRA, LLWVTIME, LLXFU, LLFPOS, LLOBSC1

!     LOCAL REAL SCALARS
REAL_B :: ZCT, ZSEC, ZT1, ZT2, ZVT, ZWT

INTERFACE
#include "user_clock.h"
END INTERFACE

!      ----------------------------------------------------------------

CHARACTER*9 CLCONF
CHARACTER*42 CLDAYF
CHARACTER*120 CLYFILE
CHARACTER*20 CLCOMMAND
CHARACTER*10 CLTIMEOD,CLDAT(3)
INTEGER_M :: IVALUES(9)
!   1 : configuration of WRTRA      write the trajectory
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of GPC        grid point computations
!   5 : configuration of POS        post processing
!   6 : configuration of OBS        comparison to observations
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations

!     CLVFP : Full-POS conf. for separate vertical scans - vertical part
!     CLHFP : Full-POS conf. for separate vertical scans - horizontal part

INTEGER_M :: IPOSTS(0:NSTOP/NFRPOS)
INTEGER_M :: IPISPS(0:NSTOP/NFRISP)
INTEGER_M :: IHISTS(0:NSTOP/NFRHIS)
INTEGER_M :: IMASSCONS(0:NSTOP/NFRMASSCON)
INTEGER_M :: IRESTS(0:NSTOP/NFRRES)
INTEGER_M :: IGDITS(0:NSTOP/NFRGDI)
INTEGER_M :: ISDITS(0:NSTOP/MAX(1,NFRSDI))
INTEGER_M :: IDHFGTS(0:NSTOP/NFRDHFG)
INTEGER_M :: IDHFZTS(0:NSTOP/NFRDHFZ)
INTEGER_M :: IDHFDTS(0:NSTOP/NFRDHFD)
INTEGER_M :: IDHPTS(0:NSTOP/NFRDHP)
INTEGER_M :: ICFUTS(0:NSTOP/NFRCFU)
INTEGER_M :: IXFUTS(0:NSTOP/NFRXFU)
INTEGER_M :: IANATS(0:NSIM4DL/NFRANA),IGRATS(0:NSIM4DL/NFRGRA)
INTEGER_M :: IREFTS(0:NSTOP/NFRREF),ICANTS(0:NSTOP/NFRCAN)
INTEGER_M :: ILSGTS(0:NSTOP/NFRLSG)
!        IPOSTS : ARRAY CONTAINING POST-PROCESSING TIME STEPS
!        IPISPS : ARRAY CONTAINING ISP (Animation !) TIME STEPS
!        IHISTS : ARRAY CONTAINING TRAJECTORY TIME STEPS
!        IMASSCONS: ARRAY CONTAINING mass conservation fixup time steps
!        IRESTS : ARRAY CONTAINING RESTART    TIME STEPS
!        IGDITS : GRID POINT DIAGNOSTICS TIME STEPS
!        ISDITS : SPECTRAL DIAGNOSTICS TIME STEPS
!        IDHFGTS : WRITE OUT TIME STEPS FOR GLOBAL MEANS DDH
!        IDHFZTS : WRITE OUT TIME STEPS FOR ZONAL MEANS DDH
!        IDHFDTS : WRITE OUT TIME STEPS FOR LIMITED AREAS DDH
!        IDHPTS : PAS DE TEMPS DE SORTIES IMPRIMEES DES DDH
!        ICFUTS : CONTROLS ACCUMULATED FLUX WRITE-UP
!        IXFUTS : CONTROLS INSTANTANEOUS FLUX WRITE-UP
!        IANATS : ARRAY CONTAINING ITERATIONS FOR WHICH THE ANALYSIS
!        ILSGTS : ARRAY CONTAINING LSG TIMESTEPS
!        MUST BE WRITTEN ON FILE, POST-PROCESSED TO PRESSURE LEVELS.

!      -----------------------------------------------------------

CHARACTER *  7 CPENV
CHARACTER *256 CLSMSNAME
PARAMETER ( CPENV = "SMSNAME" )

!      -----------------------------------------------------------

!*    1.    Initialize
!           ----------
WRITE(NULOUT,'('' START CNT4 '')')
IF(NCONF/100 == 2.OR. NCONF/10 == 12.OR.&
   &NCONF/10  == 32.OR. NCONF/10 == 42.OR.&
   &NCONF/10  == 52.OR. NCONF/10 == 62.OR.&
   &NCONF/10  == 82) THEN
  LL2D=.TRUE.
ELSE
  LL2D=.FALSE.
ENDIF
LLGRID=NSMAX > (NDLON+3)/3
LLSTOP = .FALSE.
LLWRRE = .FALSE.
LLWRRC = .FALSE.
LLWRRW = .FALSE.
LLSTRC = .NOT. LWCOU
LLOBSC1= LOBSC1 .AND. .NOT.LSCRINI

!*       1.1   Initialize accumulation of zonal diagnostics.
!              ---------------------------------------------


IF (LZDIFF) CALL ZODIF0(NFLEVG,1,NDGLG)

!*       1.2   Initial instantaneous fluxes.
!              -----------------------------

LLECRAD=LEPHYS.OR.(LMPHYS.AND.LRAYFM)
IF (LXFU.AND.NCONF == 1.AND.NSTOP > 0) THEN
  TDT=TSTEP
  NSTEP=0
  CALL UPDTIM(0,TDT,TSTEP,.FALSE.)
  IF(LLECRAD) CALL ECRADFR
  IF(LMPHYS.AND.LRAYFM15) THEN
    CALL ECRADFR15
  ENDIF
  CLCONF(1:9)='0AAX00000'
  CALL WRSPEC
  XFUBUF%GPBUF(:)=_ZERO_ ! at least to fill the extension zone (specific to aladin)
  CALL STEPO(CLCONF)
  CALL RDSPEC(LFPOS)
ENDIF

!*       1.3   Reset to 0 coupled fields

IF(NFRCO /= 0) THEN
  CALL SUGCO0DM
ENDIF

!*       1.4   Control reset for instantaneous diagnostics

LRESET=.FALSE.

!*       1.5   Lagged/not lagged physics outputs

LLAGHIS=(LAGHIS.AND..NOT.LAGPHY).AND.(LMPHYS.OR.LEPHYS).AND.(NSTOP > 0)

LLAGPHY=LAGPHY.AND.(NSTOP > 0).AND.(LMPHYS.OR.LEPHYS)
!     -----------------------------------------------------------

!*    2.       Prepare occurences of I/O events.
!           ---------------------------------


CALL MONIO(IPOSTS,IPISPS,IHISTS,IGDITS,ISDITS,IDHFGTS,IDHFZTS,&
           &IDHFDTS,IDHPTS,ICFUTS,IXFUTS,IRESTS,IMASSCONS )
CALL MONVAR(IREFTS,ICANTS,IANATS,IGRATS)
IF (LELAM) THEN
  CALL MOEVAR(ILSGTS)
ENDIF

IF (NPRINTLEV >= 1) THEN
  WRITE(NULOUT,'('' POST-PROCESSING EVENTS, IPOSTS '')')
  WRITE(NULOUT,'(40I2)')IPOSTS
  WRITE(NULOUT,'('' ISP (Animation !) EVENTS, IPISPS '')')
  WRITE(NULOUT,'(40I2)')IPISPS
  WRITE(NULOUT,'('' HISTORY WRITE-UP, IHISTS '')')
  WRITE(NULOUT,'(40I2)')IHISTS
  WRITE(NULOUT,'('' MASS CONSERVATION FIXUP, IMASSCONS '')')
  WRITE(NULOUT,'(40I2)')IMASSCONS
  WRITE(NULOUT,'('' RESTART WRITE-UP, IRESTS '')')
  WRITE(NULOUT,'(40I2)')(IRESTS(J),J=0,NSTOP/NFRRES)
  WRITE(NULOUT,'('' SPECTRUM, ISDITS '')')
  WRITE(NULOUT,'(40I2)')ISDITS
  IF(NCONF == 1) THEN
    WRITE(NULOUT,'('' IDHFGTS '')')
    WRITE(NULOUT,'(40I2)')IDHFGTS
    WRITE(NULOUT,'('' IDHFZTS '')')
    WRITE(NULOUT,'(40I2)')IDHFZTS
    WRITE(NULOUT,'('' IDHFDTS '')')
    WRITE(NULOUT,'(40I2)')IDHFDTS
    WRITE(NULOUT,'('' IDHPTS '')')
    WRITE(NULOUT,'(40I2)')IDHPTS
    WRITE(NULOUT,'('' ICFUTS '')')
    WRITE(NULOUT,'(40I2)')ICFUTS
    WRITE(NULOUT,'('' IXFUTS '')')
    WRITE(NULOUT,'(40I2)')IXFUTS
  ENDIF
  WRITE(NULOUT,'('' AN WRITE-OUT EVENTS, IANATS '')')
  WRITE(NULOUT,'(40I2)') (IANATS(J),J=0,NSIMU/NFRANA)
ENDIF
LLWRTRA=NG3D5 /= 0
IACTIM=1

!      -----------------------------------------------------------

!*    3.       Direct integration.
!              -------------------


!*       3.1   Main temporal loop

IF(NPROC > 1) THEN
  CALL MPL_BARRIER(CDSTRING='CNT4:')
ENDIF
CALL GSTATS(1,0)

IF(NSTOP2 == NSTOP)THEN
! For final time step (diagnostics, post-processing)
  ISTOP=NSTOP
ELSE
  ISTOP=NSTOP2-1
ENDIF
IF ((IHISTS(ISTOP/NFRHIS) == 1.AND.MOD(ISTOP,NFRHIS) == 0).AND.LLAGHIS) THEN
  ILAG=1
ELSE
  ILAG=0
ENDIF
NVSEPC=4
NVSEPL=2
IF (LSLAG.AND.(NCONF == 131.OR.NCONF == 401)) THEN
  LFINDVSEP=.TRUE.
ELSE
  LFINDVSEP=.FALSE.
ENDIF
ISTOPL=NSTOP+ILAG

DO JSTEP=NSTAR2,ISTOP+ILAG

  CALL USER_CLOCK(PTOTAL_CP=ZT1)

!*       3.2   Current value of the time step length

  IF(JSTEP == 0.OR.LTWOTL)THEN
    TDT=TSTEP
  ELSE
    TDT=_TWO_*TSTEP
  ENDIF

!*       3.3   Reset of time dependant constants (clock,astronomy,climatology...)
!         and send atmospheric fluxes to the ocean (if coupling)

  IF(NFRCO /= 0) THEN
    IF(MOD(JSTEP,NFRCO) == 0) THEN
      IF(LMCC03) THEN
        CALL WRCODM
      ENDIF
    ENDIF
  ENDIF

  CALL UPDTIM(JSTEP,TDT,TSTEP,.TRUE.)

!*       3.4   Reset semi-implicit solver in the multilevel model, and the
!              additional horizontal diffusion operator.

  IF (.NOT.LELAM) THEN
    IF (LSIDG) THEN
      CALL SUHEG
    ENDIF
    IF (LSITRIC.AND.(JSTEP == NSTAR2.OR.(JSTEP == 1.AND..NOT.LTWOTL))) THEN
      CALL SUTRIC
    ENDIF
    IF (NOPGMR == 2) CALL SUHDU
    IF (NOPGMR == 4) CALL SUFGPHD
    LFGPHD = .FALSE.

!       3.4.1 Generate new random numbers for Stochastic Physics
!             if LSTOPH is true, and if it is a model integration
!             after time step 0, with frequency NFRSTOPH

    IF (LSTOPH .AND. JSTEP >= 0 .AND. MOD(JSTEP,NFRSTOPH) == 0) THEN
      CALL SURAND2
    ENDIF
  ELSE
    IF (NFLEVG > 1) THEN
      CALL SUEHEL(JSTEP)
    ENDIF
  ENDIF

!*       3.5   Reset YOMCT3

  IF (.NOT.LFPART2) THEN
    NSTEP=JSTEP
  ENDIF

!*       3.5.1 Control of time events for lateral boundary fields


  IF(LECOBI.AND.LELAM.AND.(NSTOP /= 0.OR.NEINI /= 0)) THEN
    IF (NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF == 801.OR.&
     &NCONF == 501.OR.NCONF == 401.OR.&
     &NCONF == 601) THEN
      CALL ELSRW(.FALSE.)
    ENDIF
  ENDIF
!*       3.6 Reset time dependent variables

  LRESET=.FALSE.
  LLSPNRM=ISDITS(JSTEP/MAX(1,NFRSDI)) == 1.AND.MOD(JSTEP,MAX(1,NFRSDI)) == 0
  LLCFU  =ICFUTS(JSTEP/NFRCFU) == 1.AND.MOD(JSTEP,NFRCFU) == 0
  LLXFU  =IXFUTS(JSTEP/NFRXFU) == 1.AND.MOD(JSTEP,NFRXFU) == 0
  LHDOUFG=IDHFGTS(JSTEP/NFRDHFG) == 1.AND.MOD(JSTEP,NFRDHFG) == 0
  LHDOUFZ=IDHFZTS(JSTEP/NFRDHFZ) == 1.AND.MOD(JSTEP,NFRDHFZ) == 0
  LHDOUFD=IDHFDTS(JSTEP/NFRDHFD) == 1.AND.MOD(JSTEP,NFRDHFD) == 0
  LHDOUP =IDHPTS(JSTEP/NFRDHP) == 1.AND.MOD(JSTEP,NFRDHP) == 0
  LLPLPP =IPOSTS(JSTEP/NFRPOS) == 1.AND.MOD(JSTEP,NFRPOS) == 0
  LLPISP =IPISPS(JSTEP/NFRISP) == 1.AND.MOD(JSTEP,NFRISP) == 0
  LLMLPP =IHISTS(JSTEP/NFRHIS) == 1.AND.MOD(JSTEP,NFRHIS) == 0
  LMASCOR =IMASSCONS(JSTEP/NFRMASSCON) == 1.AND.MOD(JSTEP,NFRMASSCON) == 0
  LLRQCFU=((JSTEP > 0).OR.LREACFU).AND.LCUMFU
  LLRQXFU=LXFU.AND.NCONF == 1.AND.(LREAXFU.OR.NSTOP > 0)
  LRESET=(LLMLPP.AND.LFBDAP).OR.(LLRQXFU.AND.LLXFU)
  LLWVTIME=(MOD(JSTEP,NSTPW) == 0).AND.NCONF == 1
  IF (LWCOU.AND.LLSTOP) THEN
    LLSTRC=(MOD(JSTEP-1,NSTPW) == 0).AND.NCONF == 1.AND.LLSTOP &
     &.AND.JSTEP > NSTPW
  ENDIF

  ISTM1=JSTEP-1
  IF (JSTEP >= 1) THEN
    LLGPNRM=IGDITS(ISTM1/NFRGDI) == 1.AND.MOD(ISTM1,NFRGDI) == 0
    LLPLPP9=IPOSTS(ISTM1/NFRPOS) == 1.AND.MOD(ISTM1,NFRPOS) == 0
    LLMLPP9=IHISTS(ISTM1/NFRHIS) == 1.AND.MOD(ISTM1,NFRHIS) == 0
  ELSE
    LLGPNRM=.FALSE.
    LLPLPP9=.FALSE.
    LLMLPP9=.FALSE.
  ENDIF

!*       3.61  Prepare Full post-processing

  IF (LFPOS) THEN
    ITIME=JSTEP*TSTEP+_HALF_
    CALL SU4FPOS(LLPLPP,LLPLPP9,LLAGHIS,ITIME)
  ENDIF

!*       3.62  Diagnostics

  IF(LLSPNRM) CALL SPNORM(0)
!        IF(LLGPNRM) CALL GPNORM(0)

!*       3.63  Fluxes outputs

  IF(LLCFU.AND.LLRQCFU) CALL WRCFUPP
  IF(LLXFU.AND.LLRQXFU) CALL WRXFUPP

!*       3.64  Gridpoint evolution diagnostics

  LLECH= MOD( NINT(JSTEP*TSTEP) , NFRQCHK )  == 0
  IF (LECHKEVO.AND.LLECH) CALL ECHKEVO(JSTEP,TSTEP)

!*       3.65  Not-lagged Full-post-processing on physics and fluxes

  IF (LFPOS.AND.NFPCT0 >= 1.AND.LLPLPP.AND..NOT.LLAGHIS) THEN
    IF(NPHYFPB+NCFUFPB+NXFUFPB+NFPVT0 > 0) THEN
      NDYNFPL=0
      IF (NFPINCR == 1) THEN
!             1st horizontal interpolation with bogussed state (increment=+1.)
        FPINCR=+_ONE_
      ENDIF
      CALL GRIDFPOS (LLPLPP,LLPLPP,LLRQCFU,LLRQXFU,NCFUFPB,&
       &NPHYFPB,NXFUFPB,.FALSE.)
      IF (NFPINCR == 1) THEN
!             2nd horizontal interpolation with boundary conditions (increment=-1.)
        NFPCT0=NFPCT0-1
        IF (NFPCT0 == 1) THEN
          IFILE=9
          IF (.NOT.ALLOCATED(SPA3)) THEN
            CALL SUALSPA
          ENDIF
          CALL SUINIF(IFILE)
          FPINCR=-_ONE_
          CALL GRIDFPOS (LLPLPP,LLPLPP,LLRQCFU,LLRQXFU,&
           &NCFUFPB,NPHYFPB,NXFUFPB,.FALSE.)
        ELSE
          CALL ABOR1('CNT4 : INTERNAL ERROR NFPCT0')
        ENDIF
!             Reset initial state
        NFPCT0=NFPCT0+1
        IFILE=0
        IF (.NOT.ALLOCATED(SPA3)) THEN
          CALL SUALSPA
        ENDIF
        CALL SUINIF(IFILE)
      ENDIF
    ENDIF
  ENDIF

!*       3.66  Prepare for post-processing

  IF(LOPPCNT.AND.(LLPLPP.OR.LLMLPP).AND..NOT.LFPOS) THEN
    ITIME=JSTEP*TSTEP+_HALF_
    CALL PPREQ(ITIME,LLNOPPFIL,CLYFILE)
    IF(LLNOPPFIL) THEN
      LLPLPP=.FALSE.
      LLMLPP=.FALSE.
    ENDIF
  ENDIF

  IF(LLMLPP.AND.NFMP3E > 0) THEN
    LLMLPPL=.TRUE.
  ELSE
    LLMLPPL=.FALSE.
  ENDIF
  IF(LLMLPP.AND.NO2DGGL > 0) THEN
    LLMLPPLG=.TRUE.
  ELSE
    LLMLPPLG=.FALSE.
  ENDIF
  IF(LLPLPP.AND.LFPOS ) THEN
    LLFPOS=.TRUE.
  ELSE
    LLFPOS=.FALSE.
  ENDIF
  IF(LLMLPPL.OR.LLMLPPLG) THEN
    LLMLPPLO=.TRUE.
  ELSE
    LLMLPPLO=.FALSE.
  ENDIF

  LLCOLA= ((LZDIFI.AND.MOD(JSTEP,NFRZFI) == 0).OR.&
   &(LZDIGI.AND.MOD(JSTEP,NFRZGI) == 0).OR.&
   &(LZDIDY.AND.MOD(JSTEP,NFRZDY) == 0).OR.&
   &LSDDH).AND.LADER.OR.LLMLPPLO.OR.(ILAG == 1)

!*       3.7   Post-processing time step

  IF (LLPLPP.AND.&
   &((IANATS(NSIM4D/NFRANA) == 1.AND.MOD(NSIM4D,NFRANA) == 0)&
   &.OR. NSIM4D == NSIM4DL)        ) THEN

!*       3.7.1 Variational analysis on model levels will be written first

    IF(NCONF/100 == 1) THEN
      CLCONF(1:9)='A00000000'
      LTWANA=.TRUE.
      LLFDBOP=LFDBOP
      LFDBOP=.FALSE.
      IOUTTYPE=NOUTTYPE
      NOUTTYPE=1
      CALL STEPO(CLCONF)
      LFDBOP=LLFDBOP
      NOUTTYPE=IOUTTYPE
      LTWANA=.FALSE.
    ENDIF

!*       3.7.2 Post-processing

    IF(LLWRTRA) THEN
      CLCONF(1:1)='T'
    ELSEIF(LLMLPP) THEN
      IF (LLAGHIS) THEN
        IF(LLWRRE) THEN
          CLCONF(1:1)='J'
        ELSE
          CLCONF(1:1)='D'
        ENDIF
      ELSE
        IF(LLWRRE) THEN
          CLCONF(1:1)='F'
        ELSE
          CLCONF(1:1)='A'
        ENDIF
      ENDIF
    ELSEIF(LLWRRE) THEN
      CLCONF(1:1)='R'
    ELSE
      CLCONF(1:1)='0'
    ENDIF

    IF (.NOT.LFPOS) THEN
!        Ordinary post-processing

      CLCONF(2:2)='A'
      CLCONF(3:3)='A'
      CLCONF(4:4)='0'
      CLCONF(5:5)='B'
      CLCONF(6:6)='0'
      CLCONF(7:7)='B'
      CLCONF(8:8)='B'
      CLCONF(9:9)='0'
      IF(LLGRID) CLCONF(9:9)='F'

      IF(LL2D.AND.(NCONF/10 == 12.OR.NCONF/10 == 52)) THEN
        CLCONF(1:1)='T'
      ELSE
!        The PL PP does not work in ECMWF 3D-Var minimisation.
!        I will try to fix the problem sometime.../Erik
        IF(NCONF == 101.OR.NCONF == 131.OR.NCONF/100 == 5) THEN
          write(NULOUT,*) ' CNT4 call to STEPO ',CLCONF,' avoided!!'
          CLCONF(1:1)='T'
        ELSE
          CALL STEPO(CLCONF)
!                 Provisional, but it works !
!                 CALL SPNORM(1)
          CLCONF(1:1)='C'
        ENDIF
      ENDIF

    ELSE
!        Advanced Full Post-processing !!!

      IF (NFPCT0 >= 1) THEN
        IF (NFPINCR == 1) THEN
!               1st horizontal interpolation with bogussed state (increment=+1.)
          FPINCR=+_ONE_
        ENDIF
        CALL DYNFPOS(CLCONF,.TRUE.)
        IF (NFPINCR == 1) THEN
!               2nd horizontal interpolation with boundary conditions (increment=-1.)
          NFPCT0=NFPCT0-1
          IF (NFPCT0 == 1) THEN
            IFILE=9
            IF (.NOT.ALLOCATED(SPA3)) THEN
              CALL SUALSPA
            ENDIF
            CALL SUINIF(IFILE)
            FPINCR=-_ONE_
            CALL DYNFPOS(CLCONF,.TRUE.)
          ELSE
            CALL ABOR1('CNT4 : INTERNAL ERROR NFPCT0')
          ENDIF
!               Reset initial state
          NFPCT0=NFPCT0+1
          IFILE=0
          IF (.NOT.ALLOCATED(SPA3)) THEN
            CALL SUALSPA
          ENDIF
          CALL SUINIF(IFILE)
        ENDIF
      ELSE
        CALL CPREP4(CLCONF,LFPBACK,LLOVER)
        IF (.NOT.LLOVER) THEN
          RETURN
        ENDIF
      ENDIF
    ENDIF

    IF(JSTEP < ISTOPL.OR.(JSTEP == ISTOPL.AND.LLCOLA))THEN
      CLCONF(2:2)='A'
      CLCONF(3:3)='A'
      IF(LLMLPPLG.OR.LLFPOS) THEN
        CLCONF(4:4)='B'
      ELSE
        CLCONF(4:4)='A'
      ENDIF
    ELSE
      CLCONF(2:2)='0'
      CLCONF(3:3)='0'
      CLCONF(4:4)='0'
    ENDIF
    CLCONF(5:5)='0'
    CLCONF(6:6)='0'

!*       3.7.5 Comparison to observations when LLOBSC1 or LOBSREF.

    IF(LLOBSC1.OR.LOBSREF) THEN
      LLSLOT=.FALSE.
      CALL CHKOBTIM(LLSLOT,IACTIM)
      IF(LLSLOT) THEN
        CLCONF(2:2)='A'
        CLCONF(3:3)='A'
        CLCONF(6:6)='V'
      ENDIF
    ENDIF
    IF(JSTEP < ISTOPL)THEN
      IF(LLMLPPL) THEN
        CLCONF(7:7)='C'
        CLCONF(8:8)='C'
      ELSE
        CLCONF(7:7)='A'
        CLCONF(8:8)='A'
      ENDIF

      NCURRENT_ITER=0

      IF (NSITER == 0) THEN
        CLCONF(9:9)='A'
      ELSE IF (NSITER > 0.AND.(LFULLIMP .OR. LNHDYN .OR. LRUBC)) THEN
        CLCONF(9:9)='T'
      ELSE IF(NSITER < 0) THEN
        CALL ABOR1('NEGATIVE NSITER NOT ALLOWED')
      ELSE IF(NSITER > 0)THEN
        CALL ABOR1('NSITER > 0 ONLY FOR LFULLIMP OR LNHDYN')
      ENDIF

      LFGPHD = .TRUE.
    ELSE
      IF(LLMLPPL) THEN
        CLCONF(7:7)='C'
        CLCONF(8:8)='C'
      ELSE
        CLCONF(7:7)='0'
        CLCONF(8:8)='0'
      ENDIF
      CLCONF(9:9)='0'
      LFGPHD = .FALSE.
    ENDIF

    IF(LL2D)THEN
      CLCONF(2:2)='A'
      CLCONF(3:3)='A'
      CLCONF(4:4)='A'
      CLCONF(5:5)='0'
      CLCONF(6:6)='0'
      CLCONF(7:7)='A'
      CLCONF(8:8)='A'
      CLCONF(9:9)='A'
      LFGPHD = .TRUE.
    ENDIF
    IF (CLCONF /= '000000000') THEN
      IF(CLCONF == 'T00000000') THEN
        WRITE(NULOUT,'(A,I6)')'FORCED WRITING OF SPECTRAL TRAJ. ',NSTEP
        CALL STORE_TRAJ_SPEC(SPA3,SPA2,NSTEP)
        IF(LELAM) CALL ECOPTRA('T')
      ELSE
        CALL STEPO(CLCONF)
      ENDIF
    ENDIF

  ELSE


!*       3.8   Ordinary time step

!*       3.8.1 fic HIST

    IF (NCONF == 601.AND. LLMLPP .AND. LLWRTRA) THEN
      CLCONF(1:9)='A00000000'
      CALL STEPO(CLCONF)
    ENDIF

!*       3.8.2 Traj will be written first

    IF(LLWRTRA) THEN
      CLCONF(1:1)='T'
    ELSEIF(LLMLPP) THEN
      IF(LLWRRE) THEN
        CLCONF(1:1)='F'
      ELSE
        CLCONF(1:1)='A'
      ENDIF
    ELSEIF(LLWRRE) THEN
      CLCONF(1:1)='R'
    ELSE
      CLCONF(1:1)='0'
    ENDIF

    IF(JSTEP < ISTOPL.OR.(JSTEP == ISTOPL.AND.LLCOLA))THEN
      CLCONF(2:2)='A'
      CLCONF(3:3)='A'
      IF(LLMLPPLG.OR.LLFPOS.AND..NOT.LL2D) THEN
        CLCONF(4:4)='B'
      ELSE
        CLCONF(4:4)='A'
      ENDIF
    ELSE
      IF ((LLOBSC1.OR.LOBSREF).AND.(JSTEP /= ISTOPL)) THEN
        CLCONF(2:2)='A'
        CLCONF(3:3)='A'
      ELSE
        CLCONF(2:2)='0'
        CLCONF(3:3)='0'
      ENDIF
      CLCONF(4:4)='0'
    ENDIF

    CLCONF(5:5)='0'
    CLCONF(6:6)='0'

!*       3.8.5 Comparison to observations when LLOBSC1 or LOBSREF.

    IF(LLOBSC1.OR.LOBSREF) THEN
      LLSLOT=.FALSE.
      CALL CHKOBTIM(LLSLOT,IACTIM)
      IF(LLSLOT) THEN
        CLCONF(2:2)='A'
        CLCONF(3:3)='A'
        CLCONF(6:6)='V'
      ENDIF
    ENDIF

    IF(JSTEP < ISTOPL)THEN
      IF(LLMLPPL.AND..NOT.LL2D) THEN
        CLCONF(7:7)='C'
        CLCONF(8:8)='C'
      ELSE
        CLCONF(7:7)='A'
        CLCONF(8:8)='A'
      ENDIF

      NCURRENT_ITER=0

      IF (NSITER == 0.OR.LFULLIMP) THEN
        CLCONF(9:9)='A'
      ELSE IF (NSITER > 0.AND.(LFULLIMP .OR. LNHDYN .OR. LRUBC)) THEN
        CLCONF(9:9)='T'
      ELSE IF(NSITER < 0) THEN
        CALL ABOR1('NEGATIVE NSITER NOT ALLOWED')
      ENDIF

      LFGPHD = .TRUE.
    ELSE
      IF(LLMLPPL.AND..NOT.LL2D) THEN
        CLCONF(7:7)='C'
        CLCONF(8:8)='C'
      ELSE
        CLCONF(7:7)='0'
        CLCONF(8:8)='0'
      ENDIF
      CLCONF(9:9)='0'
      LFGPHD = .FALSE.
    ENDIF

    IF(NCONF == 1 .AND. JSTEP == 2 .AND. (LWRTC.OR.LWRTCFOU)) THEN
      CLCONF(1:1)='K'
    ENDIF
    IF (CLCONF /= '000000000') THEN
      IF(CLCONF == 'T00000000') THEN
        WRITE(NULOUT,'(A,I6)')'FORCED WRITING OF SPECTRAL TRAJ. ',NSTEP
        CALL STORE_TRAJ_SPEC(SPA3,SPA2,NSTEP)
        IF(LELAM) CALL ECOPTRA('T')
      ELSE
        CALL STEPO(CLCONF)
      ENDIF
    ENDIF
  ENDIF


!*       3.10  Lagged model-level PP. output

  IF(LLMLPPLO.AND..NOT.LLWRTRA.AND..NOT.LFPOS) THEN
    CLCONF(1:9)='L00000000'
    LFGPHD = .FALSE.
    CALL STEPO(CLCONF)
  ENDIF

  IF (LLAGHIS) THEN
    LLFDBOP=LFDBOP
    IOUTTYPE=NOUTTYPE
    IF(NCONF/100 == 1) THEN
      LFDBOP=.FALSE.
      NOUTTYPE=1
    ENDIF

    IF (LLMLPP.AND.LLRQCFU.AND.LFBDAP) THEN
      CALL WRMLPP('G')
    ENDIF
    IF (LLMLPP9.AND.(LMPHYS.OR.LEPHYS)) THEN
      IF (LLRQXFU.AND.LFBDAP) THEN
        CALL WRMLPP('X')
      ELSE
        CALL WRMLPP('P')
      ENDIF
    ENDIF

    LFDBOP=LLFDBOP
    NOUTTYPE=IOUTTYPE
  ENDIF

!*       3.10.1 Lagged Full-post-processing on physics and fluxes

  IF (LFPOS.AND.NFPCT0 >= 1) THEN
    IF( ((LLPLPP.OR.LLPLPP9).AND.LLAGHIS).OR.&
     &(      LLPLPP       .AND.LLAGPHY)    ) THEN 
      IF(NPHYFPB+NCFUFPB+NXFUFPB > 0) THEN
        NDYNFPL=0
        IF( LAGPHY ) THEN
          LLPLPP9=.TRUE.
        ENDIF
        IF (NFPINCR == 1) THEN
!               1st horizontal interpolation with bogussed state (increment=+1.)
          FPINCR=+_ONE_
        ENDIF
        CALL GRIDFPOS (LLPLPP,LLPLPP,LLRQCFU,LLRQXFU,NCFUFPB,&
         &NPHYFPB,NXFUFPB,.FALSE.)
        IF (NFPINCR == 1) THEN
!               2nd horizontal interpolation with boundary conditions (increment=-1.)
          NFPCT0=NFPCT0-1
          IF (NFPCT0 == 1) THEN
            IFILE=9
            IF (.NOT.ALLOCATED(SPA3)) THEN
              CALL SUALSPA
            ENDIF
            CALL SUINIF(IFILE)
            FPINCR=-_ONE_
            CALL GRIDFPOS (LLPLPP,LLPLPP,LLRQCFU,LLRQXFU,&
             &NCFUFPB,NPHYFPB,NXFUFPB,.FALSE.)
          ELSE
            CALL ABOR1('CNT4 : INTERNAL ERROR NFPCT0')
          ENDIF
!               Reset initial state
          NFPCT0=NFPCT0+1
          IFILE=0
          IF (.NOT.ALLOCATED(SPA3)) THEN
            CALL SUALSPA
          ENDIF
          CALL SUINIF(IFILE)
        ENDIF
      ENDIF
    ENDIF
  ENDIF


!*       3.11.2 Signal SMS event for completion of post_processing

  IF(LSMSSIG) THEN
    IF(LLPLPP.OR.LLMLPP) THEN
      IF(NOUTTYPE == 2) THEN
        ISTAT=IFLUSHFDB(NFDBREF)
        IF(ISTAT /= 0) THEN
          WRITE(NULOUT,'(A,I4)')' ERROR FLUSHING FDB, ERROR= ',ISTAT
        ENDIF
      ELSE
        CALL PPFLUSH
        IF( LPPTSF )THEN
          CALL PPCLOSE
        ENDIF
      ENDIF
      IF(MYPROC == 1) THEN
        ITIME=JSTEP*TSTEP+_HALF_
        IPPTR=INT(REAL(ITIME,JPRB)/3600._JPRB)
        WRITE(CLSETEV,' (''smsmeter step '',I5,''&'') ') IPPTR

        CLSMSNAME="                                             "
        CALL UTIL_CGETENV(CPENV, 'NOSMS', CLSMSNAME, ICPLEN)

        IF (ICPLEN > 0.AND.CLSMSNAME(1:5) /= 'NOSMS') THEN
          IRET=ISHELL(CLSETEV)
          WRITE(UNIT=NULOUT,FMT='('' SMS meter '',I5,'' posted '')') IPPTR
        ELSE
          WRITE(UNIT=NULOUT,&
           &FMT='('' SMS meter '',I5,&
           &'' not posted  because SMSNAME is not defined. LEN='',&
           &I3,A16)') IPPTR, ICPLEN, CLSMSNAME
        ENDIF
      ENDIF
    ENDIF
  ELSE
    IF(LLPLPP.OR.LLMLPP) THEN
      IF(NOUTTYPE /= 2) THEN
        CALL PPFLUSH
        IF( LPPTSF )THEN
          CALL PPCLOSE
        ENDIF
      ENDIF
    ENDIF
  ENDIF
  IF (LFPOS.AND.NFPCT0 >= 1) THEN
    IF (((LLPLPP.OR.LLPLPP9).AND.LLAGHIS).OR.(LLPLPP.AND..NOT.LLAGHIS))  THEN
      OPEN (UNIT=NULFPOS,FILE=CFPNCF,FORM='FORMATTED')
      REWIND(NULFPOS)
      ISTEP=NSTEP
      IF (LINC) THEN
        IINC=NINT(REAL(ISTEP,JPRB)*TSTEP/3600._JPRB)
      ELSE
        IINC=ISTEP
      ENDIF
      WRITE(NULFPOS,'(I6.6)') IINC
      CLOSE(UNIT=NULFPOS,STATUS='KEEP')
    ENDIF
  ENDIF

!*       3.11  Terminate run if STOP signal has been receievd.

!*      3.11  Write accumulated fluxes for OASIS2

  IF(NFRCO /= 0) THEN
    IF((MOD(NSTEP+1,NFRCO) == 0).AND.(NSTEP > 0)) THEN
      IF(LMCC04) THEN
        CALL WRCOEDM
      ENDIF
    ENDIF
  ENDIF

  LLWRRE = .FALSE.
  IF (LSMSSIG .AND. LLSTOP .AND. LLSTRC) THEN
    IF(MYPROC == 1) THEN
!           CALL SYSTEM('smsrestart NSTEP')
      WRITE(CLCOMMAND,'(A,I6)') 'smsrestart ',NSTEP
      IERR=ISHELL(CLCOMMAND)
    ENDIF
    EXIT
  ENDIF

!*       3.12  Set switch to write restart files and if coupled with WAM
!*             delay writing until WAM has been called.

  IF (JSTEP  <  ISTOPL) THEN
    IF (LWCOU) THEN
      IF ( .NOT. LLWRRC ) LLWRRC = IRESTS((JSTEP+1)/NFRRES)  ==  1 &
       &.AND. MOD(JSTEP+1,NFRRES)  ==  0
    ELSE
      LLWRRE  =  IRESTS((JSTEP+1)/NFRRES)  ==  1.AND.&
       &MOD(JSTEP+1,NFRRES)  ==  0.OR. LLWRRC
      LLWRRC = .FALSE.
    ENDIF
  ENDIF

!*       3.13  Check for incoming signals.
!        for ocean-atmosphere runs, this is handled by oasis

  IF(LSMSSIG.AND.(NCONF == 1).AND.(.NOT.LMCC04)) THEN
    CALL SIGCHECK(LLSTOP,LLWRRC)
    IF ((LLSTOP.OR.LLWRRC) .AND. MYPROC == 1 ) THEN
      WRITE(NULOUT,*)" CNT4 - SIGNALS: JSTEP=",JSTEP," NFRRES=",&
       &NFRRES, " LLSTOP=", LLSTOP, " LLWRRC=", LLWRRC
    ENDIF
    IF (.NOT.LWCOU .AND. LLWRRC) THEN
      LLWRRE = .TRUE.
      LLWRRC = .FALSE.
    ENDIF
  ENDIF

!*       3.14  Call the wave coupling

  IF (LLWVTIME) THEN
    CALL GSTATS(38,0)
    LLWRRW = LWCOU .AND.(LLSTOP .OR. LLWRRC)
    CALL WVCOUPLE(TSTEP,NSTPW,LLSTOP,LLWRRW)
    IF (LWCOU .AND. LLWRRW) THEN
      LLWRRE = .TRUE.
      LLWRRC = .FALSE.
    ENDIF
    LLWRRW =  .FALSE.
    CALL GSTATS(38,1)
  ENDIF


!       Write animation file (ISP)

  IF (LLPISP) THEN
    IF (.NOT.LELAM) THEN
      CALL WMOVPH
    ELSE
      CALL EWMOVPH
    ENDIF
  ENDIF

  IF(JSTEP.LT.ISTOPL.AND.(LRUBC.OR.LNHDYN.OR.LFULLIMP).AND.NSITER > 0)THEN

! ITERATION STEP

    DO JSITER=1,NSITER-1

      NCURRENT_ITER=JSITER

      IF(LSIMPLE_ITER)THEN
        CLCONF(1:9)='0AAS00AAS'
      ELSE
        CLCONF(1:9)='0AAT00AAT'
      ENDIF

      CALL SPNORM(0)
      CALL FLUSH(NULOUT)
      CALL STEPO(CLCONF)

    ENDDO

! LAST STEP

    NCURRENT_ITER=NSITER

    IF(LSIMPLE_LAST)THEN
      CLCONF(1:9)='0AAS00AAA'
    ELSE
      CLCONF(1:9)='0AAT00AAA'
    ENDIF

    CALL SPNORM(0)
    CALL FLUSH(NULOUT)
    CALL STEPO(CLCONF)

  ENDIF


  CALL USER_CLOCK(PTOTAL_CP=ZT2)
  CALL DATE_AND_TIME(CLDAT(1),CLTIMEOD,CLDAT(3),IVALUES)
  ZSEC   = REAL(NSTEP,JPRB)*TSTEP +_HALF_
  IHOUR  = INT( ZSEC/3600._JPRB )
  IMIN   = INT( (ZSEC-REAL(IHOUR,JPRB)*3600._JPRB)/60._JPRB )
  WRITE (UNIT=CLDAYF,&
   &FMT='(1X,A,'':'',A,'':'',A,'' STEP'',I5,'' H='',I4,'':'',&
   &I2.2,'' +CPU='',F7.3)')&
   &CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6)&
   &,NSTEP,IHOUR,IMIN,ZT2-ZT1
  IF (MYPROC == 1) THEN
    WRITE(NULERR,*) CLDAYF
  ENDIF
  WRITE (UNIT=NULOUT, FMT='(A42)') CLDAYF
ENDDO        ! End of main loop over time steps

IF ( ((LLOBSC1.AND.LOBS) .OR. &
   ( ((NCONF == 131).AND.LOBSREF) .AND. &
     .NOT.(LOBSREF.AND.L131TL.AND.LOBSTL) ) )     ) THEN
  CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
  ZCT=ZCT-RSTART
  ZVT=ZVT-RVSTART
  ZWT=ZWT-RTIMEF
  RSTART=RSTART+ZCT
  RVSTART=RVSTART+ZVT
  RTIMEF=RTIMEF+ZWT
  WRITE(NULOUT,'('' NSTEP ='',I6,'' OBSV    '',A9,3F8.3)')&
   &NSTEP,CLCONF,ZVT,ZCT,ZWT
  CALL OBSV('DI')
  CALL UPDOBS(1)
ENDIF

IF (LFINDVSEP) THEN
  WRITE(NULOUT,'('' COMPUTED VALUE OF NVSEPC IS'',I4)') NVSEPC
  WRITE(NULOUT,'('' COMPUTED VALUE OF NVSEPL IS'',I4)') NVSEPL
ENDIF
LFINDVSEP=.FALSE.

IF (LOMPDIST) THEN
  IF (ALLOCATED(GPP)    ) DEALLOCATE(GPP)
  IF (ALLOCATED(GTF)    ) DEALLOCATE(GTF)
  IF (ALLOCATED(GT1F)   ) DEALLOCATE(GT1F)
  IF (ALLOCATED(SLBUF1) ) DEALLOCATE(SLBUF1)
ENDIF

!     ------------------------------------------------------------------

CALL GSTATS(1,1)

RETURN
END SUBROUTINE CNT4
