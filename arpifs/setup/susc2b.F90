SUBROUTINE SUSC2B

!**** *SUSC2B*  Initialize control of calc in gridpoint space

!     Purpose.
!     -------
!           Initialize YOMSC2, the module that controls the
!           grid - point calculations under SCAN2M.
!           Also prepare memory buffers.

!     Interface.
!     ---------
!        *CALL*  *SUSC2B*

!        Explicit arguments : None
!        ------------------
!        Implicit arguments :
!        ------------------
!        see above "USE MODULE"

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Author.
!     ------
!        Mats Hamrud  * ECMWF *
!        Original  : 91-01-15

!     Modifications.
!     -------------
!        G.Mozdzynski: 03-6-25 allow radiation interpolation when lslag=f
!        M.Hamrud    : 03-08-01 GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Janiskova: 11-11-03 perturbation of skin temperature for lin.phys.
!        M.Tudor       03-10-31 allocate GFLPT 
!        R. El Khatib 04-05-24 Allocate MASK_SL1 anytime because it is argument of subroutine
!        K. Yessad    04-07-06 Allocate GPNHBUF in susc2b instead of suesc2.
!        K. Yessad    04-07-07 Compute NFGPNH and the pointers of PTRGPPC now in susc2b.
!        20-Feb-2005 J. Vivoda 3TL Eul PC scheme (GFLPC)
!        D.Salmond     22-Nov-2005 Mods for coarser/finer physics
!        G. Desroziers 16-Mar-06 Reduced number of channels for sigmab random. if LECMWF=.F.
!        G. Desroziers 02-June-06 Add SSMI channels for sigmab random. if LECMWF=.F.
!        N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!        M. Janiskova  10-Apr-08 fields for the linearized LW radiation
!        30-Jun-2008 J. Masek    Auxiliary quantities for SLHD interpolators.
!        K. Yessad (Sep 2008): prune enhanced diffusion (lfrein), rm lpc_xidt.
!        13-Oct-2008 J. Masek    Fix for NUNDEFLD=1 case.
!        K.Yessad (Aug 2009): remove NTRSLTYPE/=2 cases
!        K. Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!        K. Yessad (Aug 2009): use RIPI, RSLD
!        K. Yessad (Nov 2009): prune lpc_old.
!        K. Yessad (Jan 2010): revised code for obs horiz interpolator (first draft)
!        H.Varella : 2010-04-20 Divergence included
!        04-Dec-2009 H. Hersbach Add +2 to NFLDOBB1
!        M. Janiskova  21-Sep-09 fields for TL/AD of non-orog.gravity wave
!        O. Spaniel  27-Sep-10 fix the array allocation size for NSLCORE
!        G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!        F. Vana  22-Feb-2011: Auxiliary quantities for horizontal turbulence.
!        R. El Khatib 20-Aug-2012 GAUXBUF removed and replaced by HFPBUF
!        T.Wilhelmsson (Aug 2011): Move some allocations to new routine SUSC2C
!        K. Yessad (July 2013): Allocation of FTHSOR moved there.
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        F. Vana  28-Nov-2013 : Redesigned trajectory handling
!        J. Masek, 2013-11: Allocation of ACRANEB2 intermittent storage.
! End Modifications
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARDIM   , ONLY : JPSLWIDE
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : LOUTPUT, MY_REGION_NS, MY_REGION_EW
USE YOMMP    , ONLY : YRMP
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCST   , ONLY : RPI, RA
USE YOMCT0   , ONLY : LR2D, NCONF, LALLOPR, NPRINTLEV, LSLAG, LTWOTL, LELAM, &
 & LOBSC1, LOBS, NSTOP, LNHDYN, LSFORC
USE YOMGEM   , ONLY : YRGEM
USE YEMGEO   , ONLY : YREGEO
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMDYN   , ONLY : YRDYN
USE YOMIOS   , ONLY : NPCKFCF, NPCKFXF, NPCKFGN  
USE YOMSC2   , ONLY : NFLDSLB1, NFLDSLB15, NFLDSLB2
USE YOMSLREP , ONLY : LSLADREP
USE YOMCFU   , ONLY : NFDCFU, LCUMFU
USE YOMXFU   , ONLY : NFDXFU, LXFU
USE YOMGFUB  , ONLY : GFUBUF
USE YOMXFUB  , ONLY : XFUBUF
USE YOMTNH   , ONLY : NLENNH95B,TRAJNH
USE YOMTRC   , ONLY : GDEOSI, GUEOSI, GMU0, GMU0_MIN, GMU0_MAX, GDEOTI, GDEOTI2, GUEOTI, GUEOTI2, &
 &                    GEOLT, GEOXT, GRPROX, GMIXP, GFLUXC, GRSURF
USE YOMIOP   , ONLY : NPCKFT95
USE YOMIOPNH , ONLY : NG3NH95, LTRAJNH
USE YOMRCOEF , ONLY : LRCOEF, NG3SR, NPCKFSR, NLENGSRB, SOLRAD, NLENGTRB, &
 & LGLOBRAD, THERRAD, TRWEIGHT, TRMATSUM   
USE GRIDPOINT_BUFFERS_MIX , ONLY : ALLOCATE_GRIDPOINT_BUFFER  
USE YOPHNC   , ONLY : LETRAJP, LERADLW2, &
 & LENCLD2, LEGWWMS2
USE YOMSRFTLAD,ONLY : GPTSKIN0, GPTSKIN9
USE YOMSPHYHIST, ONLY : GPHIST
USE YOMPHY   , ONLY : YRPHY
USE YOMSLPHY , ONLY : YRSLPHY
USE YOMINI   , ONLY : LDFI
USE YOMGPPCB , ONLY : GPPCBUF
USE PTRGPPC  , ONLY : NFGPPC, MGPPC, &
 & MGPPCF_U, MGPPCF_V, MGPPCF_T, MGPPCF_SPD, MGPPCF_SVD, MGPPCF_SP, &
 & MGPPCF_UP, MGPPCF_VP, MGPPCF_TP, MGPPCF_GFLP, MGPPCF_NHX, MGPPCF_CP, &
 & MGPPCF_CPSI, MGPPCF_BBC, MGPPC5, MGPPCF_U5, MGPPCF_V5, MGPPCF_T5, &
 & MGPPCF_SPD5, MGPPCF_SVD5, MGPPCF_SP5
USE YOEWCOU  , ONLY : LWCOU
USE YOMLDDH  , ONLY : LSDDH
USE YOMPPC   , ONLY : LMOVPH
USE YOMWM    , ONLY : FTHSOR
USE EINT_MOD , ONLY : YROB, YROA, YRSL, YRAD, YRRI

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IU, JL, IDWIDE, ISLWM2, ILEN, IS, &
 & IFLDSGSR, INUMLEV, IFLDSNH95, &
 & ISLWIDE, INFGPPC, INFGPPC5, IDGSAH, IDGENH

LOGICAL :: LLP

REAL(KIND=JPRB) :: ZDL, ZISLWM2, ZLTRAJ, ZRAPVMAX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "slcset.intfb.h"
#include "suptrgppc.intfb.h"
#include "suslad1.intfb.h"
#include "suslad2.intfb.h"
#include "suslb.intfb.h"
#include "suslb2.intfb.h"

!    -------------------------------------------------------------------
!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSC2B',0,ZHOOK_HANDLE)
ASSOCIATE(NDGUXL=>YRDIM%NDGUXL, NDGLG=>YRDIM%NDGLG, NDLSUR=>YRDIM%NDLSUR, &
 & NDLUXG=>YRDIM%NDLUXG, NDGUNG=>YRDIM%NDGUNG, NDGUXG=>YRDIM%NDGUXG, &
 & NDGSUR=>YRDIM%NDGSUR, NDLUNG=>YRDIM%NDLUNG, NDGENL=>YRDIM%NDGENL, &
 & NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, NDGSAG=>YRDIM%NDGSAG, &
 & NDGENG=>YRDIM%NDGENG, NDSUR1=>YRDIM%NDSUR1, NDLON=>YRDIM%NDLON, &
 & NDGSAL=>YRDIM%NDGSAL, NPROMM=>YRDIM%NPROMM, &
 & NPTRFLOFF=>YRMP%NPTRFLOFF, NFRSTLAT=>YRMP%NFRSTLAT, &
 & MYFRSTACTLAT=>YRMP%MYFRSTACTLAT, NONL=>YRMP%NONL, NFRSTLOFF=>YRMP%NFRSTLOFF, &
 & MYLSTACTLAT=>YRMP%MYLSTACTLAT, NSTA=>YRMP%NSTA, &
 & NPTRFRSTLAT=>YRMP%NPTRFRSTLAT, NLSTLAT=>YRMP%NLSTLAT, &
 & NVTEND=>YRSLPHY%NVTEND, &
 & NLOENG=>YRGEM%NLOENG, NGPTOT=>YRGEM%NGPTOT, RSTRET=>YRGEM%RSTRET, &
 & VMAX1=>YRDYN%VMAX1, VMAX2=>YRDYN%VMAX2, TSTEP=>YRDYN%TSTEP, &
 & EDELY=>YREGEO%EDELY, EDELX=>YREGEO%EDELX, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NSORAYFR=>YRPHY%NSORAYFR, NRAY=>YRPHY%NRAY, NTHRAYFR=>YRPHY%NTHRAYFR, &
 & NRAUTOEV=>YRPHY%NRAUTOEV, LRAY=>YRPHY%LRAY, LRPROX=>YRPHY%LRPROX)

!*        2. INITIALIZE YOMSC2.
!            -----------------

CALL GSTATS(1939,0)

!*        2.1   CONTROL FOR SCAN2, START ADRESSES FOR ROWS IN BUFFERS ETC.

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

IDWIDE=NDGLG/2 

!*        2.2   INTERPOLATION BUFFERS SETUP, NUMBER OF BUFFERS ETC.

!         2.2.1 Computation of NFLDSLB1.

IF ( NCONF/100  ==  7 ) THEN
  NFLDSLB1 = 0
  NFLDSLB2 = 0
  NFLDSLB15 = 0
ELSE  
  IF (LR2D) THEN
    CALL SUSLB2
  ELSE
    CALL SUSLB
  ENDIF
ENDIF

!         2.2.2 Computation of YR...%NSLWIDE.

! ky: calculation of all the YR...%NSLWIDE must be now done there.
!     Each value can be computed independently.
!     - SL scheme required: YRSL%NSLWIDE > 2 (depending on VMAX2)
!     - Eulerian scheme (or no advection scheme if no temporal advance): YRSL%NSLWIDE=0.
!     - AD of SL scheme required and LSLADREP=T: YRAD%NSLWIDE=YRSL%NSLWIDE*2; otherwise YRAD%NSLWIDE=0.
!     - Obs interpolator required: YROB%NSLWIDE=2; otherwise YROB%NSLWIDE=0.
!     - AD of Obs interpolator required: YROA%NSLWIDE=4; otherwise YROA%NSLWIDE=0.
!     - Radiation interpolator required: YRRI%NSLWIDE=2; otherwise YRRI%NSLWIDE=0.

IF ( NCONF/100  ==  7 ) THEN

  ! * configurations between 700 and 799.

  ! ky: no longer used in the obs interpolator;
  !     the former value "3" can probably be now replaced by 0.
  YRSL%NSLWIDE = 3
  ISLWIDE=YRSL%NSLWIDE

ELSE

  ! * configurations between 1 and 699 or between 801 and 999.

  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      ZLTRAJ=1._JPRB
    ELSE
      ZLTRAJ=2._JPRB
    ENDIF
    IF (LELAM) THEN
      IF ( LSFORC ) THEN
        YRSL%NSLWIDE = IDWIDE
      ELSE
        ISLWM2=INT(ZLTRAJ*VMAX2*TSTEP*RSTRET/MIN(EDELX,EDELY))
        YRSL%NSLWIDE = ISLWM2 + 2
      ENDIF
      ISLWIDE=YRSL%NSLWIDE
    ELSE
      ZDL=ZLTRAJ*VMAX2*TSTEP*RSTRET/RA
      IF (ZDL > (0.5_JPRB*RPI)) THEN
        WRITE(NULOUT,*)'VMAX2 OR TSTEP TOO BIG, TAKE LOWER VALUES.'
        CALL ABOR1('SUSC2B : ABOR1 CALLED')
      ENDIF
      ZISLWM2 = ZDL * (REAL(NDGLG,JPRB) + 0.5_JPRB)/RPI
      ISLWM2 = CEILING(ZISLWM2)
      YRSL%NSLWIDE = ISLWM2 + NDGSUR
      ISLWIDE=YRSL%NSLWIDE
      ! ----------------------------------------------------------
      ! recompute VMAX1, VMAX2 to take full advantage of YRSL%NSLWIDE:
      ZRAPVMAX=VMAX1/VMAX2
      ZDL = REAL(ISLWM2,JPRB) * RPI/(REAL(NDGLG,JPRB) + 0.5_JPRB)
      IF (TSTEP /= 0.0_JPRB) THEN
        VMAX2 = ZDL * RA/(ZLTRAJ * TSTEP * RSTRET)
        VMAX1 = MIN(ZRAPVMAX * VMAX2, 250.0_JPRB)
        WRITE(NULOUT,'('' REVISED VALUES:'',&
         & '' VMAX1  = '',F6.2,'' VMAX2  = '',F6.2)') VMAX1,VMAX2  
      ENDIF
      ! ----------------------------------------------------------
    ENDIF

  ELSE

    IF (LOBSC1.OR. NCONF/100 == 1) THEN
      ! ky: no longer used in the obs interpolator;
      !     the former value "3" can probably be now replaced by 0.
      YRSL%NSLWIDE = 3
    ELSE
      YRSL%NSLWIDE = 0
    ENDIF
    ISLWIDE=YRSL%NSLWIDE

  ENDIF

ENDIF

!         2.2.3 Allocate arrays based on YR[OB,SL,AD]%NSLWIDE and initialised 
!               in SLCSET, call SLCSET.

IF (LSLAG.OR.LOBS.OR.NCONF/100 == 7) THEN  ! WHAT ABOUT LOBSC1 ???

  IF( LOBS )THEN

    ! ideally yrob%nslwide should be computed as a function of nobshor
    ! assume nobshor=203 (12 points interp) as this requires the larger halo
    YROB%CVER='OB'
    ! NSLWIDE=2 is required for slint and slinttl interpolations
    YROB%NSLWIDE=2
    IDGSAH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-YROB%NSLWIDE)-NFRSTLOFF
    IDGENH = MIN(NDGENG,NDGENL+NFRSTLOFF+YROB%NSLWIDE)-NFRSTLOFF
    CALL SLCSET(YROB,MY_REGION_NS,MY_REGION_EW,&
     & NDGLG,NDLON,NDGSAG,NDGENG,NDGSAL,NDGENL,IDGSAH,IDGENH,&
     & NDGUXL,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
     & NDSUR1,NDLSUR,NDGSUR,NGPTOT,&
     & NPTRFLOFF,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
     & NSTA,NONL,NLOENG,NPTRFRSTLAT,NFRSTLAT,NLSTLAT,&
     & YRCSGLEG%RMU,YRCSGLEG%RSQM2)

    YROA%CVER='OA'
    ! NSLWIDE=4 i.e. double required for slintad interpolations
    ! note only the basic slcset initialisation is required
    YROA%NSLWIDE=YROB%NSLWIDE*2
    IDGSAH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-YROA%NSLWIDE)-NFRSTLOFF
    IDGENH = MIN(NDGENG,NDGENL+NFRSTLOFF+YROA%NSLWIDE)-NFRSTLOFF
    CALL SLCSET(YROA,MY_REGION_NS,MY_REGION_EW,&
     & NDGLG,NDLON,NDGSAG,NDGENG,NDGSAL,NDGENL,IDGSAH,IDGENH,&
     & NDGUXL,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
     & NDSUR1,NDLSUR,NDGSUR,NGPTOT,&
     & NPTRFLOFF,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
     & NSTA,NONL,NLOENG,NPTRFRSTLAT,NFRSTLAT,NLSTLAT,&
     & YRCSGLEG%RMU,YRCSGLEG%RSQM2,LDCSETONLY=.TRUE.)

    YRSL%NSLWIDE=MAX(YROB%NSLWIDE,YRSL%NSLWIDE) ! ky: is it still useful?
    YRSL%NSLWIDE=MAX(YROA%NSLWIDE,YRSL%NSLWIDE) ! ky: is it still useful?

  ENDIF


  ! * slcset is called to compute a halo based on a standard or double halo width

  ! * call of slcset for a halo based on a standard halo width
  YRSL%CVER='SL'
  ISLWIDE=YRSL%NSLWIDE
  IDGSAH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-YRSL%NSLWIDE)-NFRSTLOFF
  IDGENH = MIN(NDGENG,NDGENL+NFRSTLOFF+YRSL%NSLWIDE)-NFRSTLOFF
  CALL SLCSET(YRSL,MY_REGION_NS,MY_REGION_EW,&
   & NDGLG,NDLON,NDGSAG,NDGENG,NDGSAL,NDGENL,IDGSAH,IDGENH,&
   & NDGUXL,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NDSUR1,NDLSUR,NDGSUR,NGPTOT,&
   & NPTRFLOFF,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
   & NSTA,NONL,NLOENG,NPTRFRSTLAT,NFRSTLAT,NLSTLAT,&
   & YRCSGLEG%RMU,YRCSGLEG%RSQM2)

  IF (LSLADREP.AND.LSLAG.AND.(NCONF == 131.OR.NCONF == 401&
     & .OR.NCONF == 601.OR.NCONF == 801)) THEN  
    ! * call of slcset for a halo based on a double standard halo width
    YRAD%CVER='AD'
    YRAD%NSLWIDE=YRSL%NSLWIDE*2
    ISLWIDE=YRAD%NSLWIDE
    IDGSAH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-YRAD%NSLWIDE)-NFRSTLOFF
    IDGENH = MIN(NDGENG,NDGENL+NFRSTLOFF+YRAD%NSLWIDE)-NFRSTLOFF
    CALL SLCSET(YRAD,MY_REGION_NS,MY_REGION_EW,&
     & NDGLG,NDLON,NDGSAG,NDGENG,NDGSAL,NDGENL,IDGSAH,IDGENH,&
     & NDGUXL,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
     & NDSUR1,NDLSUR,NDGSUR,NGPTOT,&
     & NPTRFLOFF,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
     & NSTA,NONL,NLOENG,NPTRFRSTLAT,NFRSTLAT,NLSTLAT,&
     & YRCSGLEG%RMU,YRCSGLEG%RSQM2)

    CALL SUSLAD1
    ! Initialise constant arrays for SL adjoint interpolations
    CALL SUSLAD2

  ENDIF

ENDIF

ISLWIDE=MAX(ISLWIDE,YRRI%NSLWIDEN,YRRI%NSLWIDES)

!*        2.3   CHECKINGS

IF (YRSL%NSLWIDE > JPSLWIDE) THEN
  WRITE(NULOUT,'('' YRSL%NSLWIDE ='',I4 ,'' JPSLWIDE ='',I4)') YRSL%NSLWIDE,JPSLWIDE
  CALL ABOR1(' SUSC2B 2.2a: YRSL%NSLWIDE too big: reduce VMAX2 or increase JPSLWIDE')
ENDIF
IF (ISLWIDE > JPSLWIDE) THEN
  WRITE(NULOUT,'('' ISLWIDE ='',I4 ,'' JPSLWIDE ='',I4)') ISLWIDE,JPSLWIDE
  CALL ABOR1(' SUSC2B 2.2b: insufficient value of JPSLWIDE')
ENDIF
IF( YRSL%NSLWIDE > IDWIDE )THEN
  WRITE(NULOUT,'('' SUSC2B : YRSL%NSLWIDE > IDWIDE, '',2I6)')YRSL%NSLWIDE,IDWIDE
  CALL ABOR1(' SUSC2B 2.2c: YRSL%NSLWIDE > IDWIDE')
ENDIF

!*        2.4   PRINTS ON OUTPUT

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' Module YOMSC2'')')
  WRITE(NULOUT,'(''ISLWIDE ='',I4 &
   & ,'' NFLDSLB1 ='',I4,'' NFLDSLB2 ='',I4,'' NFLDSLB15 ='',I4)') &
   & ISLWIDE,NFLDSLB1,NFLDSLB2,NFLDSLB15
ENDIF

!    -------------------------------------------------------------------

!*        3.  BUFFER ALLOCATIONS.
!         -----------------------

!*        3.2   TIMESTEP T - DT

!*        3.2.2 INTER TIMESTEP HISTORY VARIABLES FOR SIMPL. PHYSICS

ALLOCATE (GPHIST(NGPBLKS))
DO JL=1,NGPBLKS
  IF (LENCLD2 .AND. LETRAJP) THEN
    !  Cloud characteristics for simple cloud scheme used in the TL only
    ALLOCATE(GPHIST(JL)%YA5(NPROMA,NFLEVG))
    ALLOCATE(GPHIST(JL)%YL5(NPROMA,NFLEVG))
    ALLOCATE(GPHIST(JL)%YI5(NPROMA,NFLEVG))
  ENDIF
  IF (LERADLW2) THEN
    ! Longwave radiation for TL/AD
    ALLOCATE(GPHIST(JL)%RADLWM (NPROMA,0:NFLEVG))
    ALLOCATE(GPHIST(JL)%RADLWM5(NPROMA,0:NFLEVG))
  ENDIF
  IF (LEGWWMS2) THEN
    ! Non-orographic gravity wave scheme for TL/AD
    ALLOCATE(GPHIST(JL)%TGWDWMSU (NPROMA,NFLEVG))
    ALLOCATE(GPHIST(JL)%TGWDWMSU5(NPROMA,NFLEVG))
    ALLOCATE(GPHIST(JL)%TGWDWMSV (NPROMA,NFLEVG))
    ALLOCATE(GPHIST(JL)%TGWDWMSV5(NPROMA,NFLEVG))
  ENDIF
ENDDO

!*        3.2.5 PERTURBATION OF SKIN TEMPERATURE FOR LINEARIZED PHYSICS

IF (LETRAJP) THEN
  ALLOCATE(GPTSKIN0(NPROMA,NGPBLKS))
  ALLOCATE(GPTSKIN9(NPROMA,NGPBLKS))
ENDIF

!*        3.2.6 RADIATION COEFFICIENTS

!         Solar radiation coefficients and correction for
!         thermal radiation

IF (LRCOEF) THEN

  IFLDSGSR = NG3SR*NFLEVG
  ILEN=0
  DO JL=1,NGPTOT,NPROMA
    IS=MIN(NGPTOT-JL+1,NPROMA)
    ILEN=ILEN+(IS+NPCKFSR-1)/NPCKFSR
  ENDDO
  NLENGSRB = ILEN    * IFLDSGSR

  ALLOCATE(SOLRAD(NLENGSRB))
  IF (LLP) WRITE(IU,9) 'SOLRAD ',SIZE(SOLRAD),SHAPE(SOLRAD)

!          Matrix of thermal radiation coefficients
!          (warning: it is supposed that npckfthr has to be 1 !!!)

  NLENGTRB = NGPBLKS

  INUMLEV=(NFLEVG+1)*(NFLEVG+1)

  IF (LGLOBRAD) THEN
    ALLOCATE(THERRAD(1,INUMLEV))
    THERRAD(:,:)=0.0_JPRB
    IF (LLP) WRITE(IU,9) 'THERRAD ',SIZE(THERRAD),SHAPE(THERRAD)

    ALLOCATE(TRWEIGHT(NFLEVG+1,NFLEVG+1))
    TRWEIGHT(:,:)=0.0_JPRB
    IF(LLP) WRITE(IU,9) 'TRWEIGHT ',SIZE(TRWEIGHT),SHAPE(TRWEIGHT)

    ALLOCATE(TRMATSUM(NFLEVG+1,NFLEVG+1))
    TRMATSUM(:,:)=0.0_JPRB
    IF(LLP) WRITE(IU,9) 'TRMATSUM ',SIZE(TRMATSUM),SHAPE(TRMATSUM)
  ELSE
    ALLOCATE(THERRAD(NLENGTRB,INUMLEV))
    THERRAD(:,:)=0.0_JPRB
    IF (LLP) WRITE(IU,9) 'THERRAD ',SIZE(THERRAD),SHAPE(THERRAD)
  ENDIF

ENDIF

!*        3.2.7   TIMESTEP T-DT FOR TRAJECTORY
!                 (NON-HYDROSTATIC AND ITERATION IN NHS)

IF(LNHDYN.AND.LTRAJNH) THEN
  IFLDSNH95 = NG3NH95*NFLEVG+1
  ILEN=0
  DO JL=1,NGPTOT,NPROMA
    IS=MIN(NGPTOT-JL+1,NPROMA)
    ILEN=ILEN+(IS+NPCKFT95-1)/NPCKFT95
  ENDDO
  NLENNH95B = ILEN    * IFLDSNH95
  ALLOCATE(TRAJNH(NLENNH95B,0:NSTOP))
  IF(LLP) WRITE(IU,9) 'TRAJNH ',SIZE(TRAJNH),SHAPE(TRAJNH)
ENDIF


!*        3.3   ISP  WORK ARRAYS

IF (LMOVPH) THEN
  ALLOCATE(FTHSOR(NGPTOT))
  IF (LLP) WRITE(IU,9) 'FTHSOR   ',SIZE(FTHSOR   ),SHAPE(FTHSOR   )
  FTHSOR=0._JPRB
ENDIF

!*        3.4   FLUXES WORK ARRAYS

IF (LCUMFU) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GFUBUF',GFUBUF,NFDCFU,NPCKFCF)
ENDIF

IF (LXFU) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('XFUBUF',XFUBUF,NFDXFU,NPCKFXF)
ENDIF

!*        3.5   Buffer SAVTEND

IF(LSLAG) THEN
  ALLOCATE(YRSLPHY%SAVTEND(NPROMA,NFLEVG,NVTEND,NGPBLKS))
  IF (LLP) WRITE(IU,9) 'SAVTEND  ',SIZE(YRSLPHY%SAVTEND  ),SHAPE(YRSLPHY%SAVTEND  )
  YRSLPHY%SAVTEND(:,:,:,:) = 0.0_JPRB
ENDIF

!*        3.6   MODELS WITH PC scheme (GPPCBUF)

! * Compute NFGPPC and the pointers of PTRGPPC.

NFGPPC=0

CALL SUPTRGPPC(MGPPC,&
 & MGPPCF_U,MGPPCF_V,MGPPCF_T,MGPPCF_SPD,MGPPCF_SVD,MGPPCF_SP,&
 & MGPPCF_CP,MGPPCF_CPSI,&
 & MGPPCF_NHX,MGPPCF_UP,MGPPCF_VP,MGPPCF_TP,MGPPCF_GFLP,MGPPCF_BBC, &
 & INFGPPC)
IF (NPRINTLEV >= 1) THEN
  WRITE(UNIT=IU,FMT='('' MGPPC ='',I6)') MGPPC
  WRITE(UNIT=IU,FMT='('' MGPPCF_U ='',I6)') MGPPCF_U
  WRITE(UNIT=IU,FMT='('' MGPPCF_V ='',I6)') MGPPCF_V
  WRITE(UNIT=IU,FMT='('' MGPPCF_T ='',I6)') MGPPCF_T
  WRITE(UNIT=IU,FMT='('' MGPPCF_SPD ='',I6)') MGPPCF_SPD
  WRITE(UNIT=IU,FMT='('' MGPPCF_SVD ='',I6)') MGPPCF_SVD
  WRITE(UNIT=IU,FMT='('' MGPPCF_SP ='',I6)') MGPPCF_SP
  WRITE(UNIT=IU,FMT='('' MGPPCF_CP ='',I6)') MGPPCF_CP
  WRITE(UNIT=IU,FMT='('' MGPPCF_CPSI ='',I6)') MGPPCF_CPSI
  WRITE(UNIT=IU,FMT='('' MGPPCF_NHX ='',I6)') MGPPCF_NHX
  WRITE(UNIT=IU,FMT='('' MGPPCF_UP ='',I6)') MGPPCF_UP
  WRITE(UNIT=IU,FMT='('' MGPPCF_VP ='',I6)') MGPPCF_VP
  WRITE(UNIT=IU,FMT='('' MGPPCF_TP ='',I6)') MGPPCF_TP
  WRITE(UNIT=IU,FMT='('' MGPPCF_GFLP ='',I6)') MGPPCF_GFLP
  WRITE(UNIT=IU,FMT='('' MGPPCF_BBC ='',I6)') MGPPCF_BBC
ENDIF

IF( NCONF == 131 .OR. NCONF == 401 .OR. NCONF == 501 .OR. &
 & NCONF == 601 .OR. NCONF == 801 )THEN
  ! * This is required for all configurations calling CPGTL or CPGAD.
  CALL SUPTRGPPC(MGPPC5,&
   & MGPPCF_U5,MGPPCF_V5,MGPPCF_T5,MGPPCF_SPD5,MGPPCF_SVD5,MGPPCF_SP5,&
   ! this line to be updated
   & MGPPCF_CP,MGPPCF_CPSI,&
   & MGPPCF_NHX,MGPPCF_UP,MGPPCF_VP,MGPPCF_TP,MGPPCF_GFLP,MGPPCF_BBC, &
   & INFGPPC5)
  IF (NPRINTLEV >= 1) THEN
    WRITE(UNIT=IU,FMT='('' MGPPC5 ='',I6)') MGPPC5
    WRITE(UNIT=IU,FMT='('' MGPPCF_U5 ='',I6)') MGPPCF_U5
    WRITE(UNIT=IU,FMT='('' MGPPCF_V5 ='',I6)') MGPPCF_V5
    WRITE(UNIT=IU,FMT='('' MGPPCF_T5 ='',I6)') MGPPCF_T5
    WRITE(UNIT=IU,FMT='('' MGPPCF_SPD5 ='',I6)') MGPPCF_SPD5
    WRITE(UNIT=IU,FMT='('' MGPPCF_SVD5 ='',I6)') MGPPCF_SVD5
    WRITE(UNIT=IU,FMT='('' MGPPCF_SP5 ='',I6)') MGPPCF_SP5
  ENDIF
ENDIF

NFGPPC=INFGPPC
WRITE(UNIT=IU,FMT='('' NFGPPC ='',I6)') NFGPPC

! * Allocate GPPCBUF.

! ky: this test should be consistent with the one done for SI setup (SUDYN)
!     and what is done in CNT4.
IF ( (NFGPPC > 0.AND.((NSTOP > 0).OR.LDFI.OR.(NSTOP==0.AND.LSDDH).OR. &
  & (NSTOP==0.AND.LWCOU))) ) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GPPCBUF',GPPCBUF,NFGPPC,NPCKFGN)
ELSE
  NULLIFY(GPPCBUF%GPBUF)
ENDIF

!*        3.7 GLOBAL STORAGE FOR INTERMITTENT ACRANEB2 RADIATION SCHEME

IF (LRAY.AND.NRAY > 1 ) THEN

  ! storage for solar gaseous transmissions
  IF (NSORAYFR /= 1) THEN
    ALLOCATE(GDEOSI  (NPROMM,0:NFLEVG,2,NGPBLKS))
    ALLOCATE(GUEOSI  (NPROMM,0:NFLEVG,2,NGPBLKS))
    ALLOCATE(GMU0    (NPROMM,NSORAYFR  ,NGPBLKS))
    ALLOCATE(GMU0_MIN(NPROMM           ,NGPBLKS)) 
    ALLOCATE(GMU0_MAX(NPROMM           ,NGPBLKS))
    IF (LLP) THEN 
      WRITE(IU,9) 'GDEOSI   ',SIZE(GDEOSI  ),SHAPE(GDEOSI  )
      WRITE(IU,9) 'GUEOSI   ',SIZE(GUEOSI  ),SHAPE(GUEOSI  ) 
      WRITE(IU,9) 'GMU0     ',SIZE(GMU0    ),SHAPE(GMU0    )
      WRITE(IU,9) 'GMU0_MIN ',SIZE(GMU0_MIN),SHAPE(GMU0_MIN)
      WRITE(IU,9) 'GMU0_MAX ',SIZE(GMU0_MAX),SHAPE(GMU0_MAX)
    ENDIF
  ENDIF

  ! storage for gaseous transmissions
  IF (NTHRAYFR /= 1) THEN
    ALLOCATE(GRSURF  (NPROMM,         NGPBLKS))
    ALLOCATE(GDEOTI  (NPROMM,0:NFLEVG,NGPBLKS))
    ALLOCATE(GDEOTI2 (NPROMM,0:NFLEVG,NGPBLKS))
    ALLOCATE(GUEOTI  (NPROMM,0:NFLEVG,NGPBLKS))
    ALLOCATE(GUEOTI2 (NPROMM,0:NFLEVG,NGPBLKS))
    ALLOCATE(GEOXT   (NPROMM,  NFLEVG,NGPBLKS))
    IF (LLP) THEN
      WRITE(IU,9) 'GRSURF   ',SIZE(GRSURF ),SHAPE(GRSURF )
      WRITE(IU,9) 'GDEOTI   ',SIZE(GDEOTI ),SHAPE(GDEOTI )
      WRITE(IU,9) 'GDEOTI2  ',SIZE(GDEOTI2),SHAPE(GDEOTI2)
      WRITE(IU,9) 'GUEOTI   ',SIZE(GUEOTI ),SHAPE(GUEOTI )
      WRITE(IU,9) 'GUEOTI2  ',SIZE(GUEOTI2),SHAPE(GUEOTI2)
      WRITE(IU,9) 'GEOXT    ',SIZE(GEOXT  ),SHAPE(GEOXT  )
    ENDIF
    IF (LRPROX) THEN
      ALLOCATE(GEOLT (NPROMM,  NFLEVG,NGPBLKS))
      ALLOCATE(GRPROX(NPROMM,0:NFLEVG,NGPBLKS))
      IF (LLP) THEN
        WRITE(IU,9) 'GEOLT    ',SIZE(GEOLT ),SHAPE(GEOLT )
        WRITE(IU,9) 'GRPROX   ',SIZE(GRPROX),SHAPE(GRPROX)
      ENDIF
    ENDIF
  ENDIF

  ! storage for bracketing weights and offset
  IF ((NRAUTOEV == 0.AND.NTHRAYFR          /= 1).OR. &
   &  (NRAUTOEV >  0.AND.NTHRAYFR*NRAUTOEV /= 1)) THEN
    ALLOCATE(GMIXP (NPROMM,0:NFLEVG,NGPBLKS))
    ALLOCATE(GFLUXC(NPROMM,0:NFLEVG,NGPBLKS))
    IF (LLP) THEN
      WRITE(IU,9) 'GMIXP    ',SIZE(GMIXP ),SHAPE(GMIXP )
      WRITE(IU,9) 'GFLUXC   ',SIZE(GFLUXC),SHAPE(GFLUXC)
    ENDIF
  ENDIF

ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!    -------------------------------------------------------------------

CALL GSTATS(1939,1)
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSC2B',1,ZHOOK_HANDLE)
END SUBROUTINE SUSC2B
