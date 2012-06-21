      SUBROUTINE CNT4


      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NG3D5    ,
     &            NSMAX    ,LADER
      USE YEMDIM   , ONLY : LECOBI
      USE YOMDIMO  , ONLY : NOBFNUM
      USE YOMLUN   , ONLY : NULOUT   ,NULFPOS  ,NULERR
      USE YOMCT0   , ONLY : CFPNCF   ,LFPART2  ,NCONF    ,NSTOP    ,
     &            NFRPOS   ,NFRISP   ,NFRHIS   ,NFRGDI   ,NFRSDI   ,
     &            NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,NFRDHP   ,NFRCO    ,
     &            NOPGMR   ,NPROC    ,NPRINTLEV,NFRMASSCON,LFDBOP   ,
     &            LSMSSIG  ,LFROG    ,LTWOTL   ,LFPOS    ,LAGHIS   ,
     &            LTRAJ    ,LOBSC1   ,LOBSREF  ,LOBSIO   ,LELAM    ,
     &            LFBDAP   ,LSIDG    ,LMESSP   ,LSITRIC  ,LWRTC    ,
     &            LNHDYN   ,LRUBC
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMVAR   , ONLY : NSIMU    ,NSIM4D   ,NFRREF   ,NFRANA   ,
     &            NFRCAN   ,NFRGRA   ,NSIM4DL  ,LTWANA
      USE YOMDYN   , ONLY : NSITER   ,TSTEP    ,TDT      ,RKROMA
      USE YOMZDI   , ONLY : NFRZFI   ,NFRZDY   ,NFRZGI   ,LZDIFI   ,
     &            LZDIDY   ,LZDIGI   ,LZDIFF
      USE YOMLDDH  , ONLY : LSDDH    ,LHDOUFG  ,LHDOUFZ  ,LHDOUFD  ,
     &            LHDOUP
      USE YOMCFU   , ONLY : NFRCFU   ,LCUMFU   ,LREACFU
      USE YOMXFU   , ONLY : NFRXFU   ,LXFU     ,LRESET   ,LREAXFU
      USE YOMRES   , ONLY : NFRRES
      USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
      USE YOMPPC   , ONLY : NO2DGGL  ,LOPPCNT
      USE YOMPPW   , ONLY : NFMP3E
      USE YOMCHK   , ONLY : LECHKEVO ,NFRQCHK
      USE YOMPHY   , ONLY : LMPHYS   ,LRAYFM   ,LRAYFM15
      USE YOMINI   , ONLY : NEINI
      USE YOMFPC   , ONLY : CFPFMT   ,LFPBACK  ,LFPSPEC
      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE YOMVFP   , ONLY : LARCHFP
      USE YOMMCC   , ONLY : LMCC03   ,LMCC04
      USE YOMFP4L  , ONLY : NDYNFPL
      USE YOMMP    , ONLY : MYPROC   ,NOUTTYPE
      USE YOMIO    , ONLY : LPPTSF
      USE YOMOP    , ONLY : LINC     ,NFDBREF
      USE YOEWCOU  , ONLY : NSTPW    ,LWCOU
      USE YOMFHD   , ONLY : LFGPHD
      USE YOMMASS  , ONLY : LMASCOR
      USE YOMNMIA  , ONLY : LACUMTND
      USE YOMSTOPH , ONLY : LSTOPH   ,NFRSTOPH
      USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
      USE YOMVRTL  , ONLY : L131TL   ,LOBSTL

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
!        Modified : 97-11-06 P. Le Moigne - Phasing with CY19 of Arpege/Ifs
!        R. El Khatib : 98-04-22 call to SUALSPA moved inside RDSPEC
!        R Buizza and L Isaksen 97-11-20:  Stochastic diabatic forcing
!        R. El Khatib : 98-07-02 Write model time and program clock on stderr
!        T. Bergot    98-08   : conf 601 and HISTS
!        C. Fischer : 98-09-01 Conf 601 and HISTS
!        C. Fischer : 98-12-02 Coupling in E401 and E501
!        M. Zitouni : 99-02-15 ECHKEVOSM/ECHKEVODM
#endif
!     ------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
      CHARACTER*20 CLSETEV



      INTERFACE
#include "user_clock.h"
      END INTERFACE

!      ----------------------------------------------------------------

      CHARACTER*9 CLCONF
      CHARACTER*42 CLDAYF
      CHARACTER*120 CLYFILE
      CHARACTER*20 CLCOMMAND
      CHARACTER*10 CLTIMEOD,CLDAT(3)
      INTEGER IVALUES(9)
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

      INTEGER IPOSTS(0:NSTOP/NFRPOS)
      INTEGER IPISPS(0:NSTOP/NFRISP)
      INTEGER IHISTS(0:NSTOP/NFRHIS)
      INTEGER IMASSCONS(0:NSTOP/NFRMASSCON)
      INTEGER IRESTS(0:NSTOP/NFRRES)
      INTEGER IGDITS(0:NSTOP/NFRGDI)
      INTEGER ISDITS(0:NSTOP/MAX(1,NFRSDI))
      INTEGER IDHFGTS(0:NSTOP/NFRDHFG)
      INTEGER IDHFZTS(0:NSTOP/NFRDHFZ)
      INTEGER IDHFDTS(0:NSTOP/NFRDHFD)
      INTEGER IDHPTS(0:NSTOP/NFRDHP)
      INTEGER ICFUTS(0:NSTOP/NFRCFU)
      INTEGER IXFUTS(0:NSTOP/NFRXFU)
      INTEGER IANATS(0:NSIM4DL/NFRANA),IGRATS(0:NSIM4DL/NFRGRA)
      INTEGER IREFTS(0:NSTOP/NFRREF),ICANTS(0:NSTOP/NFRCAN)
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
!        MUST BE WRITTEN ON FILE, POST-PROCESSED TO PRESSURE LEVELS.

!      -----------------------------------------------------------

      CHARACTER *  7 CPENV
      CHARACTER *256 CLSMSNAME
      PARAMETER ( CPENV = "SMSNAME" )

!      -----------------------------------------------------------


!*    1.    Initialize
!           ----------
      WRITE(NULOUT,'('' START CNT4 '')')
      LLCONF=NCONF.EQ.151.OR.(NCONF.EQ.131.AND.NSTOP.EQ.0)
     &                   .OR.(NCONF.EQ.1.AND.LOBSC1.AND.NSTOP.LE.1)
      IF(NCONF/100.EQ.2  .OR. NCONF/10.EQ.12.OR.
     &   NCONF/10 .EQ.32 .OR. NCONF/10.EQ.42.OR.
     &   NCONF/10 .EQ.52 .OR. NCONF/10.EQ.62.OR.
     &   NCONF/10 .EQ.82) THEN
        LL2D=.TRUE.
      ELSE
        LL2D=.FALSE.
      ENDIF
      LLGRID=NSMAX.GT.(NDLON+3)/3
      LLSTOP = .FALSE.
      LLWRRE = .FALSE.
      LLWRRC = .FALSE.
      LLWRRW = .FALSE.
      LLSTRC = .NOT. LWCOU

!*       1.1   Initialize accumulation of zonal diagnostics.
!              ---------------------------------------------


      IF (LZDIFF) CALL ZODIF0(NFLEVG,1,NDGLG)

!*       1.2   Initial instantaneous fluxes.
!              -----------------------------

      LLECRAD=LEPHYS.OR.(LMPHYS.AND.LRAYFM)
      IF (LXFU.AND.NCONF.EQ.1.AND.NSTOP.GT.0) THEN
        TDT=TSTEP
        NSTEP=0
        CALL UPDTIM(0,TDT,TSTEP,.FALSE.)
        IF(LLECRAD) CALL ECRADFR
        IF(LMPHYS.AND.LRAYFM15) THEN
          CALL ECRADFR15
        ENDIF
        CLCONF(1:9)='0AAX00000'
        CALL WRSPEC 
        CALL STEPO(CLCONF)
        CALL RDSPEC(LFPOS)
      ENDIF

!*       1.3   Reset to 0 coupled fields

      IF(NFRCO.NE.0) CALL SUGCO0SM

!*       1.4   Control reset for instantaneous diagnostics

      LRESET=.FALSE.

!*       1.5   Lagged/not lagged physics outputs

      LLAGHIS=(LAGHIS.AND..NOT.LAGPHY).AND.(LMPHYS.OR.LEPHYS).AND.
     &        (NSTOP.GT.0)
   
      LLAGPHY=LAGPHY.AND.(NSTOP.GT.0).AND.(LMPHYS.OR.LEPHYS)  
!     -----------------------------------------------------------

!*    2.       Prepare occurences of I/O events.
!           ---------------------------------


      CALL MONIO(IPOSTS,IPISPS,IHISTS,IGDITS,ISDITS,IDHFGTS,IDHFZTS,
     &           IDHFDTS,IDHPTS,ICFUTS,IXFUTS,IRESTS,IMASSCONS )
      CALL MONVAR(IREFTS,ICANTS,IANATS,IGRATS)

      IF (NPRINTLEV.GE.1) THEN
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
        IF(NCONF.EQ.1) THEN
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
      LLWRTRA=NG3D5.NE.0
      LLDONE=.FALSE.
      IACTIM=1

!      -----------------------------------------------------------

!*    3.       Direct integration.
!              -------------------


!*       3.1   Main temporal loop

      IF(LMESSP.AND.NPROC.GT.1) THEN
        CALL MPE_BARRIER(IERR)
        IF (IERR.LT.0) CALL ABOR1('cnt4 : MPE_BARRIER error')
      ENDIF
      CALL GSTATS(1,0)

      IF(NSTOP2.EQ.NSTOP)THEN
! For final time step (diagnostics, post-processing)
        ISTOP=NSTOP
      ELSE
        ISTOP=NSTOP2-1
      ENDIF
      IF ((IHISTS(ISTOP/NFRHIS).EQ.1.AND.MOD(ISTOP,NFRHIS).EQ.0).AND.
     &    LLAGHIS) THEN
        ILAG=1
      ELSE
        ILAG=0
      ENDIF
      ISTOPL=NSTOP+ILAG
      
      DO JSTEP=NSTAR2,ISTOP+ILAG
      
        CALL USER_CLOCK(PTOTAL_CP=ZT1)


!*       3.2   Current value of the time step length

        IF(JSTEP.EQ.0.OR.LTWOTL)THEN
          TDT=TSTEP
        ELSE
          TDT=(1.+RKROMA)*TSTEP
        ENDIF


!*       3.3   Reset of time dependant constants (clock,astronomy,climatology...)
!         and send atmospheric fluxes to the ocean (if coupling)


        IF(NFRCO.NE.0) THEN
          IF(MOD(JSTEP,NFRCO).EQ.0) THEN
            IF(LMCC03) THEN
              IF(LMESSP) THEN
                CALL WRCODM
              ELSE
                CALL WRCOSM
              ENDIF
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
          IF (LSITRIC.AND.(JSTEP.EQ.NSTAR2.OR.
     &     (JSTEP.EQ.1.AND..NOT.LTWOTL))) THEN
            CALL SUTRIC
          ENDIF
          IF (NOPGMR.EQ.2) CALL SUHDU
          IF (NOPGMR.EQ.4) CALL SUFGPHD
          LFGPHD = .FALSE.

!       3.4.1 Generate new random numbers for Stochastic Physics
!             if LSTOPH is true, and if it is a model integration
!             after time step 0, with frequency NFRSTOPH

          IF (LSTOPH.AND..NOT.LACUMTND.AND.
     &       JSTEP.GE.0.AND.MOD(JSTEP,NFRSTOPH).EQ.0) THEN
            CALL SURAND2
          ENDIF
        ELSE
          IF (NFLEVG.GT.1) THEN
            CALL SUEHEL(JSTEP)
          ENDIF
        ENDIF

!*       3.5   Reset YOMCT3

        IF (.NOT.LFPART2) THEN
          NSTEP=JSTEP
        ENDIF
        NSPLI=1

!*       3.5.1 Control of time events for lateral boundary fields


        IF(LECOBI.AND.LELAM.
     &   AND.(NSTOP.NE.0.OR.NEINI.NE.0)) THEN
          IF (NCONF/100.EQ.0.OR.NCONF/100.EQ.2.OR.NCONF.EQ.801.OR.
     &     NCONF.EQ.501.OR.NCONF.EQ.401.OR.
     &     NCONF.EQ.601) THEN
            CALL ELSRW(.FALSE.)
          ENDIF
        ENDIF
!*       3.6 Reset time dependent variables

        LRESET=.FALSE.
        LLFGAT=LOBSC1.AND.NINT(REAL(NSTOP)*TSTEP/60.).EQ.360
     &   .AND.NINT(REAL(JSTEP)*TSTEP/60.).EQ.180
        LLSPNRM=ISDITS(JSTEP/MAX(1,NFRSDI)).EQ.1
     &   .AND.MOD(JSTEP,MAX(1,NFRSDI)).EQ.0
        LLCFU  =ICFUTS(JSTEP/NFRCFU).EQ.1.AND.MOD(JSTEP,NFRCFU).EQ.0
        LLXFU  =IXFUTS(JSTEP/NFRXFU).EQ.1.AND.MOD(JSTEP,NFRXFU).EQ.0
        LHDOUFG=IDHFGTS(JSTEP/NFRDHFG).EQ.1.AND.MOD(JSTEP,NFRDHFG).EQ.0
        LHDOUFZ=IDHFZTS(JSTEP/NFRDHFZ).EQ.1.AND.MOD(JSTEP,NFRDHFZ).EQ.0
        LHDOUFD=IDHFDTS(JSTEP/NFRDHFD).EQ.1.AND.MOD(JSTEP,NFRDHFD).EQ.0
        LHDOUP =IDHPTS(JSTEP/NFRDHP).EQ.1.AND.MOD(JSTEP,NFRDHP).EQ.0
        LLPLPP =IPOSTS(JSTEP/NFRPOS).EQ.1.AND.MOD(JSTEP,NFRPOS).EQ.0
        LLPISP =IPISPS(JSTEP/NFRISP).EQ.1.AND.MOD(JSTEP,NFRISP).EQ.0
        LLMLPP =IHISTS(JSTEP/NFRHIS).EQ.1.AND.MOD(JSTEP,NFRHIS).EQ.0
        LMASCOR =IMASSCONS(JSTEP/NFRMASSCON).EQ.1.AND.
     &   MOD(JSTEP,NFRMASSCON).EQ.0
        LLRQCFU=((JSTEP.GT.0).OR.LREACFU).AND.LCUMFU
        LLRQXFU=((JSTEP.GT.0).OR.LREAXFU.OR.(NEINI.EQ.1)).AND.LXFU
        LRESET=(LLMLPP.AND.LFBDAP).OR.(LLRQXFU.AND.LLXFU)
        LLWVTIME=(MOD(JSTEP,NSTPW).EQ.0).AND.NCONF.EQ.1
        IF (LWCOU.AND.LLSTOP) THEN
          LLSTRC=(MOD(JSTEP-1,NSTPW).EQ.0).AND.NCONF.EQ.1.AND.LLSTOP
     &     .AND.JSTEP.GT.NSTPW
        ENDIF

        ISTM1=JSTEP-1
        IF (JSTEP.GE.1) THEN
          LLGPNRM=IGDITS(ISTM1/NFRGDI).EQ.1.AND.MOD(ISTM1,NFRGDI).EQ.0
          LLPLPP9=IPOSTS(ISTM1/NFRPOS).EQ.1.AND.MOD(ISTM1,NFRPOS).EQ.0
          LLMLPP9=IHISTS(ISTM1/NFRHIS).EQ.1.AND.MOD(ISTM1,NFRHIS).EQ.0
        ELSE
          LLGPNRM=.FALSE.
          LLPLPP9=.FALSE.
          LLMLPP9=.FALSE.
        ENDIF


!*       3.61  Prepare Full post-processing

        IF (LFPOS) THEN
          ITIME=JSTEP*TSTEP+0.5
          CALL SU4FPOS(LLPLPP,LLPLPP9,LLAGHIS,ITIME)
        ENDIF


!*       3.62  Diagnostics


        IF(LLSPNRM) THEN
          IF (LELAM) THEN
            CALL ESPNORMSM(0)
          ELSE
            CALL SPNORM(0)
          ENDIF
        ENDIF

        IF(JSTEP.GE.1) THEN
!        IF(LLGPNRM) CALL GPNORM(0)
        ENDIF

!*       3.63  Fluxes outputs


        IF(LLCFU.AND.LLRQCFU) CALL WRCFUPP
        IF(LLXFU.AND.LLRQXFU) CALL WRXFUPP

!*       3.64  Gridpoint evolution diagnostics

        LLECH= MOD( NINT(JSTEP*TSTEP) , NFRQCHK ) .EQ.0
        IF (LECHKEVO.AND.LLECH) THEN
          IF (LMESSP) THEN
            CALL ECHKEVODM(JSTEP,TSTEP)
          ELSE
            CALL ECHKEVOSM(JSTEP,TSTEP)
          ENDIF
        ENDIF

!*       3.65  Not-lagged Full-post-processing on physics and fluxes


        IF (LFPOS.AND.LLPLPP.AND..NOT.LLAGHIS) THEN
          IF (.NOT.((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM')
     &     .AND.LFPSPEC).AND..NOT.LFPART2) THEN
            IF(NPHYFPB+NCFUFPB+NXFUFPB.GT.0) THEN
              NDYNFPL=0
              CALL GRIDFPOS (LLPLPP,LLPLPP,LLRQCFU,LLRQXFU,
     &         NCFUFPB,NPHYFPB,NXFUFPB,.FALSE.)
            ENDIF
          ENDIF
        ENDIF

!*       3.66  Prepare for post-processing


        IF(LOPPCNT.AND.(LLPLPP.OR.LLMLPP).AND..NOT.LFPOS) THEN
          ITIME=JSTEP*TSTEP+0.5
          CALL PPREQ(ITIME,LLNOPPFIL,CLYFILE)
          IF(LLNOPPFIL) THEN
            LLPLPP=.FALSE.
            LLMLPP=.FALSE.
          ENDIF
        ENDIF

        IF(LLMLPP.AND.NFMP3E.GT.0) THEN
          LLMLPPL=.TRUE.
        ELSE
          LLMLPPL=.FALSE.
        ENDIF
        IF(LLMLPP.AND.NO2DGGL.GT.0) THEN
          LLMLPPLG=.TRUE.
        ELSE
          LLMLPPLG=.FALSE.
        ENDIF
        IF(LLMLPPL.OR.LLMLPPLG) THEN
          LLMLPPLO=.TRUE.
        ELSE
          LLMLPPLO=.FALSE.
        ENDIF

        LLCOLA= ((LZDIFI.AND.MOD(JSTEP,NFRZFI).EQ.0).OR.
     &   (LZDIGI.AND.MOD(JSTEP,NFRZGI).EQ.0).OR.
     &   (LZDIDY.AND.MOD(JSTEP,NFRZDY).EQ.0).OR.
     &   LSDDH).AND.LADER.OR.LLMLPPLO.OR.(ILAG.EQ.1)

!*       3.7   Post-processing time step


        IF (LLPLPP.AND.
     &   ((IANATS(NSIM4D/NFRANA).EQ.1.AND.MOD(NSIM4D,NFRANA).EQ.0)
     &   .OR. NSIM4D.EQ.NSIM4DL)        ) THEN

!*       3.7.1 Variational analysis on model levels will be written first

          IF(NCONF/100.EQ.1 .AND. LARCHFP) THEN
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

          IF(LTRAJ.OR.LLFGAT) THEN
            CLCONF(1:9)='T00000000'
            CALL STEPO(CLCONF)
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

            IF(LL2D.AND.(NCONF/10.EQ.12.OR.NCONF/10.EQ.52)) THEN
              CLCONF(1:1)='T'
            ELSE   
!        The PL PP does not work in ECMWF 3D-Var minimisation.
!        I will try to fix the problem sometime.../Erik
              IF(NCONF.EQ.101.OR. 
     &         NCONF.EQ.131.OR.NCONF/100.EQ.5) THEN
                write(NULOUT,*) ' CNT4 call to STEPO ',CLCONF
     &           ,' avoided!!'
                CLCONF(1:1)='T'
              ELSE
                CALL STEPO(CLCONF)        
                IF (LELAM) THEN
                  CALL ESPNORMSM(1)
                ELSE
!                 Provisional, but it works !
!                 CALL SPNORM(1)
                ENDIF
                CLCONF(1:1)='C'
              ENDIF
            ENDIF

          ELSE
!        Advanced Full Post-processing !!!

            IF (.NOT.((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM')
     &          .AND.LFPSPEC).AND..NOT.LFPART2) THEN
              CALL DYNFPOS(CLCONF,.TRUE.)
            ELSE
              CALL CPREP4(CLCONF,LFPBACK,LLOVER)
              IF (.NOT.LLOVER) THEN
                RETURN
              ENDIF
            ENDIF
          ENDIF

          IF(JSTEP.LT.ISTOPL.OR.(JSTEP.EQ.ISTOPL.AND.LLCOLA))THEN
            CLCONF(2:2)='A'
            CLCONF(3:3)='A'
            IF(LLMLPPLG) THEN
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

!*       3.7.5 Comparison to observations when LOBSC1 or LOBSREF.

          IF(LOBSC1.OR.LOBSREF) THEN
            LLSLOT=.FALSE.
            LLDONE=.FALSE.
            IF(LLCONF.AND.(LOBSIO.OR.(NOBFNUM.GT.1))) THEN
              IF(JSTEP.LT.1) THEN
                CALL OBSIO3(CLCONF(1:1))
              ENDIF
              LLDONE = .TRUE.
            ELSE
              CALL CHKOBTIM(LLSLOT,IACTIM)
              IF(LLSLOT) THEN
                CLCONF(2:2)='A'
                CLCONF(3:3)='A'
                CLCONF(6:6)='V'
              ENDIF
            ENDIF
          ENDIF
          IF(JSTEP.LT.ISTOPL)THEN
            IF(LLMLPPL) THEN
              CLCONF(7:7)='C'
              CLCONF(8:8)='C'
            ELSE
              CLCONF(7:7)='A'
              CLCONF(8:8)='A'
            ENDIF
            CLCONF(9:9)='A'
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
          IF(.NOT.LLDONE) THEN
            IF (CLCONF.NE.'000000000') CALL STEPO(CLCONF)
          ENDIF

        ELSE


!*       3.8   Ordinary time step

!*       3.8.1 fic HIST

          IF (NCONF.EQ.601 .AND. LLMLPP .AND. LLWRTRA) THEN
            CLCONF(1:9)='A00000000'
            CALL STEPO(CLCONF)
          ENDIF

!*       3.8.2 Traj will be written first


          IF(LTRAJ.OR.LLFGAT) THEN
            CLCONF(1:1)='T'
            CLCONF(2:2)='0'
            CLCONF(3:3)='0'
            CLCONF(4:4)='0'
            CLCONF(5:5)='0'
            CLCONF(6:6)='0'
            CLCONF(7:7)='0'
            CLCONF(8:8)='0'
            CLCONF(9:9)='0'
            LFGPHD = .FALSE.
            CALL STEPO(CLCONF)
          ENDIF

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

          IF(JSTEP.LT.ISTOPL.OR.(JSTEP.EQ.ISTOPL.AND.LLCOLA))THEN
            CLCONF(2:2)='A'
            CLCONF(3:3)='A'
            IF(LLMLPPLG.AND..NOT.LL2D) THEN
              CLCONF(4:4)='B'
            ELSE
              CLCONF(4:4)='A'
            ENDIF
          ELSE
            IF ((LOBSC1.OR.LOBSREF).AND.(JSTEP.NE.ISTOPL)) THEN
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

!*       3.8.5 Comparison to observations when LOBSC1 or LOBSREF.

          IF(LOBSC1.OR.LOBSREF) THEN
            LLSLOT=.FALSE.
            LLDONE=.FALSE.
            IF(LLCONF.AND.(LOBSIO.OR.(NOBFNUM.GT.1))) THEN
              IF(JSTEP.LT.1) THEN
                CALL OBSIO3(CLCONF(1:1))
              ENDIF
              LLDONE = .TRUE.
            ELSE
              CALL CHKOBTIM(LLSLOT,IACTIM)
              IF(LLSLOT) THEN
                CLCONF(2:2)='A'
                CLCONF(3:3)='A'
                CLCONF(6:6)='V'
              ENDIF
            ENDIF
          ENDIF

          IF(JSTEP.LT.ISTOPL)THEN
            IF(LLMLPPL.AND..NOT.LL2D) THEN
              CLCONF(7:7)='C'
              CLCONF(8:8)='C'
            ELSE
              CLCONF(7:7)='A'
              CLCONF(8:8)='A'
            ENDIF
            CLCONF(9:9)='A'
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

          IF((LNHDYN.OR.LRUBC).AND.NSITER.GT.0.AND.JSTEP.LT.ISTOPL) THEN

!*          JSITER = 0

            CLCONF(9:9)='N'
          ENDIF

          IF(NCONF.EQ.1 .AND. JSTEP.EQ.1 .AND. LWRTC) THEN
            CLCONF(1:1)='K'
          ENDIF 
          IF(.NOT.LLDONE) THEN
            IF (CLCONF.NE.'000000000') CALL STEPO(CLCONF)
          ENDIF

!*       3.8.6 Iteration of the S.-I. solver in non hydrostatic.

          IF((LNHDYN.OR.LRUBC).AND.JSTEP.LT.ISTOPL) THEN

            DO JSITER = 1, NSITER
              IF (JSITER.LT.NSITER) THEN
                WRITE(NULOUT,*) 'Ordinary Iteration of S-I: JSITER = ',
     &           JSITER,' NSITER = ',NSITER
                CLCONF(1:9)='0AAN00AAY'
                CALL STEPO(CLCONF)
              ELSE
                WRITE(NULOUT,*) 'Last     Iteration of S-I: JSITER = ',
     &           JSITER,' NSITER = ',NSITER
                CLCONF(1:9)='0AAN00AAA'
                CALL STEPO(CLCONF)
              ENDIF
            ENDDO

          ENDIF

        ENDIF

!*       3.9 Second part of Matsuno scheme.

        IF (.NOT.LFROG.AND.JSTEP.LT.ISTOPL) THEN
          NSPLI=2
          IF(LLMLPP)THEN
            CLCONF(1:1)='A'
          ELSE
            CLCONF(1:1)='0'
          ENDIF
          CLCONF(2:2)='A'
          CLCONF(3:3)='A'
          CLCONF(4:4)='A'
          CLCONF(5:5)='0'
          CLCONF(6:6)='0'
          CLCONF(7:7)='A'
          CLCONF(8:8)='A'
          CLCONF(9:9)='A'
          LFGPHD = .TRUE.

          CALL STEPO(CLCONF)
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
          IF(NCONF/100.EQ.1) THEN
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


        IF( (LFPOS.AND.((LLPLPP.OR.LLPLPP9).AND.LLAGHIS)).OR.
     &      (LFPOS.AND.(LLPLPP.AND.LLAGPHY))) THEN 
          IF (.NOT.((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM')
     &              .AND.LFPSPEC).AND..NOT.LFPART2) THEN
            IF(NPHYFPB+NCFUFPB+NXFUFPB.GT.0) THEN
              NDYNFPL=0
              IF( LAGPHY ) THEN
                LLPLPP9=.TRUE.
              ENDIF
              CALL GRIDFPOS (LLPLPP,LLPLPP9,LLRQCFU,LLRQXFU,
     S         NCFUFPB,NPHYFPB,NXFUFPB,LAGPHY)
            ENDIF
          ENDIF
        ENDIF


!*       3.10.2 Signal SMS event for completion of post_processing

        IF(LSMSSIG) THEN
          IF(LLPLPP.OR.LLMLPP) THEN
            IF(NOUTTYPE.EQ.2) THEN
              ISTAT=IFLUSHFDB(NFDBREF)
              IF(ISTAT.NE.0) THEN
                WRITE(NULOUT,'(A,I4)')
     &           ' ERROR FLUSHING FDB, ERROR= ',ISTAT
              ENDIF
            ELSE
              CALL PPFLUSH
              IF( LPPTSF )THEN
                CALL PPCLOSE
              ENDIF
            ENDIF                
            IF(MYPROC.EQ.1) THEN
              ITIME=JSTEP*TSTEP+0.5
              IPPTR=INT(REAL(ITIME)/3600.)
              WRITE(CLSETEV,' (''smsmeter step '',I5,''&'') ') IPPTR

              CLSMSNAME="                                             "
              CALL UTIL_CGETENV(CPENV, 'NOSMS', CLSMSNAME, ICPLEN)

              IF (ICPLEN.GT.0.AND.CLSMSNAME(1:5).NE.'NOSMS') THEN
                IRET=ISHELL(CLSETEV)
                WRITE(UNIT=NULOUT,
     &           FMT='('' SMS meter '',I5,'' posted '')') IPPTR
              ELSE
                WRITE(UNIT=NULOUT,
     &           FMT='('' SMS meter '',I5,
     &           '' not posted  because SMSNAME is not defined. LEN='',
     &           I3,A16)') IPPTR, ICPLEN, CLSMSNAME
              ENDIF
            ENDIF
          ENDIF
        ELSE
          IF(LLPLPP.OR.LLMLPP) THEN
            IF(NOUTTYPE.NE.2) THEN
              CALL PPFLUSH
              IF( LPPTSF )THEN
                CALL PPCLOSE
              ENDIF
            ENDIF
          ENDIF
        ENDIF
        IF (.NOT.((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM')
     &   .AND.LFPSPEC).AND..NOT.LFPART2) THEN
          IF (LFPOS.AND.(((LLPLPP.OR.LLPLPP9).AND.LLAGHIS) .OR.
     &     (LLPLPP.AND..NOT.LLAGHIS))  )  THEN
            OPEN (UNIT=NULFPOS,FILE=CFPNCF,FORM='FORMATTED')
            REWIND(NULFPOS)
            ISTEP=NSTEP
            IF (LINC) THEN
              IINC=NINT(REAL(ISTEP)*TSTEP/3600.)
            ELSE
              IINC=ISTEP
            ENDIF
            WRITE(NULFPOS,'(I6.6)') IINC
            CLOSE(UNIT=NULFPOS,STATUS='KEEP')
          ENDIF
        ENDIF

!*       3.11  Terminate run if STOP signal has been receievd.

!*      3.11  Write accumulated fluxes for OASIS2

        IF(NFRCO.NE.0) THEN
          IF((MOD(NSTEP+1,NFRCO).EQ.0).AND.(NSTEP.GT.0)) THEN
            IF(LMCC04) THEN
!obsolete     IF( LMESSP )THEN
                CALL WRCOEDM
!obsolete     ELSE
!obsolete       CALL WRCOESM
!obsolete     ENDIF
            ENDIF
          ENDIF
        ENDIF

        LLWRRE = .FALSE.
        IF (LSMSSIG .AND. LLSTOP .AND. LLSTRC) THEN
          IF(MYPROC.EQ.1) THEN
!           CALL SYSTEM('smsrestart NSTEP')
            WRITE(CLCOMMAND,'(A,I6)') 'smsrestart ',NSTEP
            IERR=ISHELL(CLCOMMAND)
          ENDIF
          EXIT
        ENDIF

!*       3.12  Set switch to write restart files and if coupled with WAM
!*             delay writing until WAM has been called.

        IF (JSTEP .LT. ISTOPL) THEN
          IF (LWCOU) THEN
            IF ( .NOT. LLWRRC ) LLWRRC = IRESTS((JSTEP+1)/NFRRES) .EQ. 1
     &                                  .AND. MOD(JSTEP+1,NFRRES) .EQ. 0
          ELSE
            LLWRRE  =  IRESTS((JSTEP+1)/NFRRES) .EQ. 1 .AND.
     &                 MOD(JSTEP+1,NFRRES) .EQ. 0 .OR. LLWRRC
            LLWRRC = .FALSE.
          ENDIF
        ENDIF

!*       3.13  Check for incoming signals.
!        for ocean-atmosphere runs, this is handled by oasis

        IF(LSMSSIG.AND.(NCONF.EQ.1).AND.(.NOT.LMCC04)) THEN
          CALL SIGCHECK(LLSTOP,LLWRRC)
          IF ((LLSTOP.OR.LLWRRC) .AND. MYPROC.EQ.1 ) THEN
            WRITE(NULOUT,*)" CNT4 - SIGNALS: JSTEP=",JSTEP," NFRRES=",
     &      NFRRES, " LLSTOP=", LLSTOP, " LLWRRC=", LLWRRC
          ENDIF
          IF (.NOT.LWCOU .AND. LLWRRC) THEN
            LLWRRE = .TRUE.
            LLWRRC = .FALSE.
          ENDIF
        ENDIF

!*       3.14  Call the wave coupling

        IF (LLWVTIME) THEN
          LLWRRW = LWCOU .AND.(LLSTOP .OR. LLWRRC)
          CALL WVCOUPLE(TSTEP,NSTPW,LLSTOP,LLWRRW)
           IF (LWCOU .AND. LLWRRW) THEN
             LLWRRE = .TRUE.
             LLWRRC = .FALSE.
           ENDIF
           LLWRRW =  .FALSE.
        ENDIF


!       Write animation file (ISP)

        IF (LLPISP) THEN
          IF (.NOT.LELAM) THEN
            CALL WMOVPH
          ELSE
            CALL EWMOVPH
          ENDIF
        ENDIF

        CALL USER_CLOCK(PTOTAL_CP=ZT2)
        CALL DATE_AND_TIME(CLDAT(1),CLTIMEOD,CLDAT(3),IVALUES)
        ZSEC   = REAL(NSTEP)*TSTEP +0.5
        IHOUR  = INT( ZSEC/3600. )
        IMIN   = INT( (ZSEC-REAL(IHOUR)*3600.)/60. )
        WRITE (UNIT=CLDAYF,
     &     FMT='(1X,A,'':'',A,'':'',A,'' STEP'',I5,'' H='',I4,'':'',
     &     I2.2,'' +CPU='',F7.3)')
     &     CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6)
     &     ,NSTEP,IHOUR,IMIN,ZT2-ZT1
        IF ((LMESSP.AND.MYPROC.EQ.1).OR..NOT.LMESSP) THEN
          WRITE(NULERR,*) CLDAYF
        ENDIF
        WRITE (UNIT=NULOUT, FMT='(A42)') CLDAYF

      ENDDO

      IF(LOBSC1.OR.((NCONF.EQ.131).AND.(LOBSREF)).AND.LMESSP
     & .AND..NOT.(LOBSREF.AND.L131TL.AND.LOBSTL)) THEN
        CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,
     &   PTOTAL_CP=ZCT)
        ZCT=ZCT-RSTART
        ZVT=ZVT-RVSTART
        ZWT=ZWT-RTIMEF
        RSTART=RSTART+ZCT
        RVSTART=RVSTART+ZVT
        RTIMEF=RTIMEF+ZWT
        WRITE(NULOUT,'('' NSTEP ='',I6,'' OBSV    '',A9,3F8.3)')
     &   NSTEP,CLCONF,ZVT,ZCT,ZWT
        CALL OBSV('DI')
        CALL UPDOBS(1)
      ENDIF
!     ------------------------------------------------------------------

      CALL GSTATS(1,1)

      RETURN
      END SUBROUTINE CNT4
