SUBROUTINE SUDIM1

!     ----------------------------------------------------------------------
!**** *SUDIM1 * - Setting up of the dimensioning of the model. Part 1.

!     Purpose.
!     --------
!           Initialization of YOMDIM, and some prints
!           Some other module dimensioning variables are set-up too (not always related with geometry)

!**   Interface.
!     ----------
!        *CALL* *SUDIM1*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      Modified by Y.Bouteloup  : 02-03-29
!       - xxO3ABC => climatological ozone profiles
!      Modified by F. Bouyssel  : 02-06-25 introduction of NVCLIH
!      Modified by K. YESSAD    : 02-10-23
!       - Allow NTCMAX=NDLON/2.
!       - replace SUDIM by SUDIM1 in all prints.
!       - print all error diagnostics on NULERR.
!      Modified by P.Smolikova  : 02-09-30 option NVDVAR=4 for d4 in NH
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      Modified by JJMorcrette 02-09-30 ECMWF PAR, UV, CAPE
!      Modified by C. Moussy   03-10-01:
!       - Initialisation YxNL%LCOUPLING, YEXT_NL(JGFL)%LCOUPLING
!      Modified by F. Vana      : 03-08-20 LUVDER = .true. when SLHD
!      Modified by M. Tudor     : 03-10-06 
!       - MF part of NVCLIN removed, NVCLIH modified
!      Modified 03-11-01 by J. Bidlot: NVWV decreased from 8 to 5
!                                      (Charnock, U10, V10, air density, Zi/L)
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified by M. Tudor     : 03-10-17 
!       - moved 3D variables from NVCLIH to GFL
!      Modified by P. Marquet   : 02-07-17 add VCLIA for aerosol files
!      Modified by Y. Seity     : 04-11-18 add AROME GFL 
!      Modified by C. Temperton : 04-01-30 Fix for shallow water equations
!      M.Hortal      01-Dec-2003 NVEXTRDYN: Extra-fields coming from dynamics
!      Modified by A. Tompkins: 11-02-04 Added 2 to NVDIAG for new TCLW,TCIW
!      G. Radnoti    12-Aug-2004 LUVDER=T in nconf=131 when LJC
!      Y.Tremolet    27-Jul-2004 Model error setup
!      R. Engelen    17-Mar-2005 Greenhouse gases in GFL
!      D.Tan         14-Mar-2005 Aeolus setup (under PILOT)
!      A. Untch      March 2005: Aerosols in GFL 
!      20-Feb-2005 J. Vivoda     3TL Eul PC scheme, GWADV scheme for PC_FULL
!      Modified by G. Hello : 05-04-25 lground option (ee927 for arome + surfex)
!      May-2005    C. Payan   : default (and if LECMWF) NUSE_ECCI values
!                               modification by namdim
!      Modified by A. Alias : 31-08-05 GMGEC/EAC modif. (M. Deque grid point nudging)
!      Oct-2005    Y. Bouteloup : Introduce YCVGQ  
!                                 (Moisture convergence for French physics)
!      S. Serrar    : 05-06-23 CO2 surface fluxes added (NVSF)
!      JJMorcrette   10-05-2006  MODIS albedo
!      JJMorcrette 20060510 MODIS albedo
!      JJMorcrette 20060726 Add 2 to NVDIAG for clear-sky PAR and TOA inc.solar radiation
!      JJMorcrette   10-05-2006  MODIS albedo
!      S. Serrar     07-09-2006  tracers used for diagnostics only (GEMS)
!      M.Hamrud      01-Jul-2006 Revised surface fields
!      Modified by A. Alias : 10-03-06 correct value of NVCLIU if LNUDPG
!      Modified by A. Alias : 20-03-06 default for YSDSAT and YCVV
!      Modified by K. Yessad (Oct 2006): do some cleanings and a lot of
!       'hidden bugs' fixes (GFL attr.) during the merge of CY31T2 and CY31R2.
!      28-Sep-2006 M. Bellus : defaults for prognostic covection fields (ALARO0)
!      Modified by A. Alias : 30-11-06 Introduction of severals vertical layers 
!                                      in deep SOIL (LTPROF)
!      Modified by K. Yessad: 31-01-2007: modularisation and big cleanings.
!      J.Haseler     27-Feb-2007 Modify defaults for LTRAJIO and LGPINGP
!      JJMorcrette   20060925    DU, BC, OM, SO2, VOL, SOA climatological flds
!      JJMorcrette   20061020    diagnostic of aerosol physical fluxes
!      22-Mar-2007 S.Serrar  : defaults for ERA40 GFL fields
!      02-MAY-2008 S.Serrar  : check non consistent values for NERA40
!      18-Dec-2007   Y. Seity : add Hail
!      Modified by A. Alias : 19-10-07 Setup of NTOTFNUDG
!      G.Balsamo     20081016    add lake and ocean dimensions
!      JJMorcrette   20090217    PP of aerosol and UV processor output fields
!      Y.Tremolet    27-Jan-2009 Model error for stratosphere
!      30-Jun-2008 J. Masek   New SLHD interpolators.
!      Modified by K Yessad : 15-Sep-08 Prune conf 951.
!      A. Fouilloux  09/09/2009: remove call to sudimo
!      K. Yessad (Aug 2009): prune conf 912, externalise conf 911.
!      15-Oct-2009 Y. Bouteloup : add radiative cloud water and ice (YIRAD and YLRAD)
!      Modified by A. Alias : 15-Oct-09 new keys in MCC : LCURR , LGELATO
!      K. Yessad (Jan 2010): remove useless variables.
!      F. Vana    22-Feb-2011 LUVDER = .true. when 3D turbulence
!      H. Hersbach   20110401: auxiliary diagnostic radiation fields
!      J.Hague     21-Mar-11: YDGOM Derived Type added
!      J. Hague May-2011:   NUSE_ECCI Setup moved to SUGOMS
!      R. El Khatib 10-Aug-2011 NIOLEVG management
!      K. YESSAD (Nov 2011): move GFL set-up in SUGFL1.
!      K. YESSAD (Nov 2011): move (NFLSUL,NFLSA,NFLEN) calc. from SUDIM2 to SUDIM1.
!      R. El Khatib 22-Mar-2012 Fix uninitialized variables + bounds checking issue
!      K. Yessad (Apr 2012): optimise calculation of NRLEVX (final value comp. in SUVERT).
!      G. Mozdzynski Aug-2011: support higher order interpolation
!      E. Holm Jul-2012: Model error forcing setting for L137
!      M. Diamantakis Jun-2012: support Bermejo & Conde quasi-monotone mass fixer
!     ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMARG   , ONLY : NULIM    ,NARGS    ,NUTMAX   ,NUCMAX   ,NUDGL    ,&
 & NUDLON   ,NUFLEV   ,NUSMAX   ,NUSTTYP  ,USTRET  
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NFAUX    ,NFC2D    ,&
 & NPROMA   ,NPPM     ,NVARMAX  ,NMSMAX   ,NSMAX    ,&
 & NCMAX    ,NTCMAX   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,&
 & NDLUXG   ,NTMAX    ,NRLEVX   ,LVOR     ,&
 & LADER    ,LUVDER   ,LSPT     ,NUNDEFLD ,LOPTPROMA,NTOTFNUDG,& 
 & NFLSUL   ,NFLSA    ,NFLEN    ,NIOLEVG  ,NSTENCILWIDE
USE YOMPLDSW , ONLY : LOPT_SCALAR
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMSLPHY , ONLY : LSLPHY   ,NVTEND
USE YOMCT0   , ONLY : LR3D     ,LR2D     ,NCONF    ,LSLAG    ,LFPART2  ,LNHDYN   ,&
 & LELAM    ,LVERCOR  ,LPC_FULL,LIOLEVG  ,LECMWF
USE YOMDPHY  , ONLY : NVXP     ,NVXP2    ,NCXP     ,NCSI     ,NCOM      ,&
 & NCSNEC   ,&
 & NTILES   ,NVEXTR   ,NVXTR2   ,NCEXTR   ,NVCLIS   ,NTOZ1D   ,NTOZ2D   ,&
 & NTOZ3D   ,NTSSG    ,NVEXTRDYN,LTPROF   ,LDIRCLSMOD  ,NVEXTRRAD
USE YOMMCC   , ONLY : N923     ,LMCC01   ,LMCC02   ,LMCC03   ,LMCC04   ,&
 & LMCCEC   ,LMCCIEC  ,LMCCICEIC,NOACOMM  ,&
 & LMCC05   ,NFRCPL   ,LCURR   ,LGELATO, LMCC01_MSE, LNEMOCOUP, LNEMOFLUXNC, &
 & LNEMO1WAY
USE YOMPHY   , ONLY : LMPHYS   ,LGWDC    ,LNEBCO   ,LNEBN    ,LOZONE   ,&
 & LSOLV
USE YOMPHYDS , ONLY : JPVXP    ,JPCXP
USE YOEPHY   , ONLY : LEO3CH   ,LEOCML   ,LOCMLTKE
USE YOMFPC
USE YOMFPG   , ONLY : NFPMAX
USE YOMGEM   , ONLY : NSTTYP   ,NHTYP    ,REFLCAPE ,REFLKUO  ,REFLRHC  ,&
 & RMUCEN   ,RLOCEN   ,RSTRET   ,RNLGINC
USE YOMMODERR, ONLY : NTYPE_MODERR, NDIM_MODERR, NSERR, LFGMODERR, &
 & ALPHAQ, WEAK4D_INTERV, TSTEP_ERR, NORDER_MODERR, NPRTMODERR, &
 & ALPHAQ_T,ALPHAQ_D,ALPHAQ_V,ALPHAQ_Q,ALPHAQ_O
USE YOMCOSJO , ONLY : NPRTBINS
USE YOMJQ    , ONLY : LJQVCOR, LJQHCOR, LJQZERO, NLEVERR0, NLEVERR1
USE YOMDYNA  , ONLY : LSLHD, LSLHD_STATIC, L3DTURB
USE YOMNUD   , ONLY : NFNUDG   ,LNUDST   ,LNUDG    ,LNUDSM   ,&
 & LNUDRM   ,LNUDSD   ,LNUDTG   ,LNUDQG   ,LNUDUG   ,LNUDVG   ,LNUDPG
USE YOMVAR   , ONLY : LREPRO4DVAR, LMODERR, LJC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),SAVE :: IPROM2
INTEGER(KIND=JPIM) :: IPROMA, INS_ZON

REAL(KIND=JPRB) :: ZEPS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namdim.h"
#include "namdphy.h"
#include "nammcc.h"
#include "namgem.h"
#include "namfpc.h"
#include "nammoderr.h"

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIM1',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       0. DEFINE SOME THRESHOLDS.
!        --------------------------

ZEPS=1.E-12_JPRB

!     ------------------------------------------------------------------
!*       1. SET DEFAULT VALUES AND MODIFY THEM.
!           -----------------------------------

!*       1.1 SET DEFAULT VALUES.

!        1.1.1 Set implicit default values

NDGLG =32
NDLON =64
NFLEVG=19
NIOLEVG=19
NSMAX =21
NCMAX = 1
NTMAX = 1
NTCMAX= MIN(6,NSMAX)

IF(LOPT_SCALAR) THEN
  NPROMA=50
ELSE
  NPROMA=2047
ENDIF
IPROMA=NPROMA

NDGUNG= 1
NDGUXG= NDGLG
NDLUNG= 1
NDLUXG= NDLON

! provisional value to avoid uninitialised value in configurations which do not call SUVERT;
! recomputed in SUVERT when actually useful
NRLEVX=1

NFAUX =0
NPPM=4

NFC2D=1

NMSMAX = NSMAX
NTCMAX= MIN(NTCMAX,NMSMAX)

NVXP=0
NVXP2=0

NCSI=0
NCSNEC=0
NCXP=0
NTILES=0
NCOM=0
NVEXTR=0
NVEXTRRAD=0
NVEXTRDYN=0
NVXTR2=0
NCEXTR=0
NTSSG=0
NVCLIS=0
NTOZ1D=0
NTOZ2D=0
NTOZ3D=0
NVTEND=0
LDIRCLSMOD=.FALSE.
LTPROF=.FALSE.

LSPT = .TRUE.

! Set default for index to be used for unused/undefined fields
NUNDEFLD=-99999999

! Set default max stencil width / 2
NSTENCILWIDE=2

!        1.1.3 Read NAMFPC.

NFPCLI=0
NFPSURFEX=0
CALL POSNAM(NULNAM,'NAMFPC')
READ(NULNAM,NAMFPC)
IF (LFPART2) NFPCLI=0

!        1.1.4 Modify default values according to LECMWF
!              and to some values read in namelist NAMFPC.

IF (LECMWF) THEN
  IF(NARGS > 0.OR.LFPART2) THEN
    IF (LFPART2) THEN
      NSMAX=NFPMAX(1)
    ELSE
      NSMAX=NUSMAX
    ENDIF
  ENDIF
  IF(ANY(SPREAD(NCONF,1,4) == (/1,302,601,801/))) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
    IF (LEOCML) NCOM=35 !KPP
    IF (LOCMLTKE) NCOM=9 !TKE
  ELSEIF (NCONF == 501.OR.NCONF == 401) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
    IF (LEOCML) NCOM=35 !KPP
    IF (LOCMLTKE) NCOM=9 !TKE
  ELSEIF (NCONF == 131) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
    IF (LEOCML) NCOM=35 !KPP
    IF (LOCMLTKE) NCOM=9 !TKE
  ENDIF
  IF ((NCONF == 1.OR.NCONF == 302).AND.LEO3CH) THEN
    NTOZ3D=0
    NTOZ2D=1
    NTOZ1D=0
    NVCLIS=8
  ENDIF
ELSE
  IF (NARGS /= 0.OR.LFPART2) THEN
    NDGLG=NUDGL
    NDLON=NUDLON
    NFLEVG = NUFLEV
    NIOLEVG = NUFLEV
    NSMAX = NUSMAX
    NTMAX = NUTMAX
    NCMAX = NUCMAX
    IF (ANY(SPREAD(NCONF,1,4) == (/1,302,601,801/))) THEN
      IF (ABS(USTRET-1.0_JPRB) <= ZEPS) THEN
        NCMAX = NUSMAX
        NUCMAX = NUSMAX
        NTMAX = NUSMAX
        NUTMAX = NUSMAX
      ENDIF
    ELSEIF (NCONF == 701) THEN
      NCMAX = NUSMAX
      NUCMAX = NUSMAX
    ENDIF
    IF (LELAM) THEN
      NMSMAX=NUSTTYP
      NVARMAX=NMSMAX
      NDLUNG=NULIM(3)
      NDLUXG=NULIM(4)
      NDGUNG=NULIM(5)
      NDGUXG=NULIM(6)
    ENDIF
  ENDIF

  IF (NCONF == 701) THEN
    NVXP2=4
    IF (LSOLV) THEN
      NVXP2=NVXP2+3
    ENDIF
    NVXP2=NVXP2+4
  ENDIF
ENDIF

IF (.NOT. LELAM) THEN
  NMSMAX =NSMAX
  NVARMAX=NSMAX
ENDIF

!*       1.2 READ NAMELISTS THEN OVERWRITE WITH COMMAND LINE ARGUMENT

!        1.2.1  Read NAMDIM

CALL POSNAM(NULNAM,'NAMDIM')
READ(NULNAM,NAMDIM)

IF (NPROMA==0) NPROMA=IPROMA  ! restore default nproma

! WE NEED THE ACTUAL NFLEVG AT THIS POINT WHEN GRID POINT NUDGING
NTOTFNUDG=0
IF(LNUDG) THEN
  IF(LNUDST)NTOTFNUDG=NTOTFNUDG+1
  IF(LNUDSM)NTOTFNUDG=NTOTFNUDG+1
  IF(LNUDRM)NTOTFNUDG=NTOTFNUDG+1
  IF(LNUDSD)NTOTFNUDG=NTOTFNUDG+1
  IF(LNUDTG)NTOTFNUDG=NTOTFNUDG+NFLEVG
  IF(LNUDQG)NTOTFNUDG=NTOTFNUDG+NFLEVG
  IF(LNUDUG)NTOTFNUDG=NTOTFNUDG+NFLEVG
  IF(LNUDVG)NTOTFNUDG=NTOTFNUDG+NFLEVG
  IF(LNUDPG)NTOTFNUDG=NTOTFNUDG+1
  NTOTFNUDG=NTOTFNUDG*NFNUDG
ENDIF

!        1.2.3  Some consistency checks and resettings for dimensioning variables.

IF (.NOT.LFPART2) THEN
  IPROM2=NPROMA
ELSE
  NPROMA=IPROM2
ENDIF

! Determine whether NPROMA is negative and set LOPTPROMA

LOPTPROMA=(NPROMA > 0) .AND. (.NOT.LREPRO4DVAR)
NPROMA=IABS(NPROMA)

!        1.2.4  Read NAMDPHY and NAMMCC.

CALL POSNAM(NULNAM,'NAMDPHY')
READ(NULNAM,NAMDPHY)

LCURR=.FALSE.
LGELATO=.FALSE.
CALL POSNAM(NULNAM,'NAMMCC')
READ(NULNAM,NAMMCC)

!        1.2.5  Some consistency checks and resettings for command line variables.

IF (NARGS /= 0.OR.LFPART2) THEN
  IF (NSMAX /= NUSMAX) THEN
    NSMAX=NUSMAX
    WRITE(NULOUT,*) 'NSMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NDGLG /= NUDGL) THEN
    NDGLG=NUDGL
    WRITE(NULOUT,*) 'NDGLG  OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NDLON /= NUDLON) THEN
    NDLON=NUDLON
    WRITE(NULOUT,*) 'NDLON   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (LIOLEVG) THEN
    IF (NFLEVG /= NUFLEV) THEN
      NFLEVG=NUFLEV
      WRITE(NULOUT,*) 'NFLEVG   OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NIOLEVG /= NUFLEV) THEN
      NIOLEVG=NUFLEV
      WRITE(NULOUT,*) 'NIOLEVG   OVERWRITTEN BY COMMAND LINE'
    ENDIF
  ENDIF
  IF (NCMAX /= NUCMAX) THEN
    NCMAX=NUCMAX
    WRITE(NULOUT,*) 'NCMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NTMAX /= NUTMAX) THEN
    NTMAX=NUTMAX
    WRITE(NULOUT,*) 'NTMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF

  ! * ALADIN SETTINGS
  IF (LELAM) THEN
    IF (NMSMAX /= NUSTTYP) THEN
      NMSMAX=NUSTTYP
      WRITE(NULOUT,*) 'NMSMAX   OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDLUNG /= NULIM(3)) THEN
      NDLUNG=NULIM(3)
      WRITE(NULOUT,*) 'NDLUNG  OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDLUXG /= NULIM(4)) THEN
      NDLUXG=NULIM(4)
      WRITE(NULOUT,*) 'NDLUXG  OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDGUNG /= NULIM(5)) THEN
      NDGUNG=NULIM(5)
      WRITE(NULOUT,*) 'NDGUNG  OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDGUXG /= NULIM(6)) THEN
      NDGUXG=NULIM(6)
      WRITE(NULOUT,*) 'NDGUXG  OVERWRITTEN BY COMMAND LINE'
    ENDIF
  ENDIF
ELSE
  IF (LIOLEVG) THEN
    NIOLEVG=NFLEVG
  ENDIF
ENDIF

!*       1.3 MISCELLANEOUS CHECKINGS AND RESETTINGS.

!        1.3.1  Model error setup, and reading of namelist NAMMODERR.

! Model error setup
NTYPE_MODERR=0
NDIM_MODERR=0
NSERR=0
LFGMODERR=.FALSE.
ALPHAQ=0.0_JPRB
ALPHAQ_T=1.0_JPRB
ALPHAQ_D=1.0_JPRB
ALPHAQ_V=1.0_JPRB
ALPHAQ_Q=0.0_JPRB
ALPHAQ_O=0.0_JPRB
WEAK4D_INTERV=0.0_JPRB
LJQVCOR=.TRUE.
LJQHCOR=.TRUE.
LJQZERO=.FALSE.
TSTEP_ERR=3600.0_JPRB
NPRTMODERR=0
NPRTBINS=1
NORDER_MODERR=0
NLEVERR1=NFLEVG+1
NLEVERR0=NFLEVG+1

IF (LMODERR) THEN
  NTYPE_MODERR=2
  NSERR=NSMAX
  ALPHAQ=0.3_JPRB
  NPRTMODERR=1

  ! Model error forcing only in stratosphere
  IF (NFLEVG==91) THEN
    NLEVERR1=18  ! 10 hPa
    NLEVERR0=28  ! 40 hPa
  ELSEIF (NFLEVG==137) THEN
    NLEVERR1=29  ! 10 hPa
    NLEVERR0=45  ! 40 hPa
  ELSEIF (NFLEVG==60) THEN
    NLEVERR1=11  !  5 hPa
    NLEVERR0=17  ! 20 hPa
  ELSE
    CALL ABOR1('SUDIM1: Model error levels not defined for this vertical resolution.')
  ENDIF

  CALL POSNAM(NULNAM,'NAMMODERR')
  READ(NULNAM,NAMMODERR)

  IF (NTYPE_MODERR/=2) THEN
    NLEVERR1=NFLEVG+1
    NLEVERR0=NFLEVG+1
  ENDIF

  IF (NSERR<0) NSERR=NSMAX

  WRITE(NULOUT,*)'NTYPE_MODERR=',NTYPE_MODERR
  WRITE(NULOUT,*)'WEAK4D_INTERV=',WEAK4D_INTERV
  WRITE(NULOUT,*)'LFGMODERR=',LFGMODERR
  WRITE(NULOUT,*)'NSERR=',NSERR
  WRITE(NULOUT,*)'ALPHAQ=',ALPHAQ
  WRITE(NULOUT,*)'ALPHAQ_T,ALPHAQ_D,ALPHAQ_V,ALPHAQ_Q,ALPHAQ_O=', &
                & ALPHAQ_T,ALPHAQ_D,ALPHAQ_V,ALPHAQ_Q,ALPHAQ_O
  WRITE(NULOUT,*)'TSTEP_ERR=',TSTEP_ERR
  WRITE(NULOUT,*)'LJQVCOR,LJQHCOR=',LJQVCOR,LJQHCOR
  WRITE(NULOUT,*)'NORDER_MODERR=',NORDER_MODERR
  WRITE(NULOUT,*)'NPRTMODERR=',NPRTMODERR
  WRITE(NULOUT,*)'NLEVERR0,NLEVERR1=',NLEVERR0,NLEVERR1

  IF (NTYPE_MODERR<1) CALL ABOR1('SUDIM1: NTYPE_MODERR<1 no model error.')
  IF (NTYPE_MODERR>3) CALL ABOR1('SUDIM1: NTYPE_MODERR invalid.')
  IF (ALPHAQ<=0.0_JPRB) CALL ABOR1('SUDIM1: ALPHAQ negative.')
  IF (NSERR>NSMAX) CALL ABOR1('SUDIM1: NSERR>NSMAX')
  IF (TSTEP_ERR<0.0_JPRB) CALL ABOR1('SUDIM1: TSTEP_ERR<0.')
  IF (WEAK4D_INTERV<0.0_JPRB) CALL ABOR1('SUDIM1: WEAK4D_INTERV<0.')
ENDIF

!        1.3.2  Miscellaneous checkings and resettings.

IF (LELAM) THEN
  INS_ZON=NMSMAX
ELSE
  INS_ZON=NSMAX
ENDIF
IF (INS_ZON == 0) NTCMAX=0

LUVDER=.FALSE.

WRITE(UNIT=NULOUT,FMT='('' SUDIM1 PRINTOUTS'',//)')
IF(LR3D .OR. ANY(SPREAD(NCONF,1,2) == (/701,901/))) THEN  
  NFC2D =1
  IF( LECMWF.AND.NCONF==1..AND.(.NOT.LNHDYN) ) THEN
    LVOR=.FALSE.
  ELSE
    LVOR=.TRUE.
  ENDIF
  IF(LSLAG) THEN
    IF (LVERCOR.OR.LNHDYN.OR.(LSLHD.AND..NOT.LSLHD_STATIC) &
      & .OR.(NCONF == 131.AND.LJC).OR.L3DTURB) THEN
      LUVDER=.TRUE.
    ELSE
      LUVDER=.FALSE.
    ENDIF
  ELSE
    LUVDER=.TRUE.
  ENDIF
  IF(NCONF == 701)THEN
    LADER=.FALSE.
  ELSE
    LADER=.TRUE.
  ENDIF
  IF (NCONF == 701) THEN
    IF (LSOLV) THEN
      NVXP2=7
    ELSE
      NVXP2=4
    ENDIF
    NVXP2=NVXP2+4
  ENDIF
ELSEIF(LR2D) THEN  
  NCSI=0
  NCSNEC=0
  NTILES=0
  NCOM=0
  NFLEVG=1
  NIOLEVG=1
  LSPT = .FALSE.
  NFC2D = 1
  LVOR=.TRUE.
  LADER=.TRUE.
  LUVDER=.NOT.LSLAG
ELSEIF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) THEN
  LSPT = .FALSE.
  NFC2D =0
  NTSSG=0
  NVCLIS=0
  NTILES=0
  NCOM=0
  NFLEVG=1
  NIOLEVG=1
  LVOR=.FALSE.
  LADER=.FALSE.
  LUVDER=.FALSE.
ELSE
  WRITE(UNIT=NULERR,FMT='('' SUDIM1: CONFIGURATION NOT EXPECTED'')')
  CALL ABOR1('SUDIM1: part 1.3.3 CONFIGURATION NOT EXPECTED')
ENDIF

IF (NCONF == 923) THEN
  NFAUX=1
ENDIF

IF( LSLPHY ) THEN
  IF(LPC_FULL)THEN
    NVTEND=8
  ELSE
    NVTEND=4
  ENDIF
ENDIF

!        1.3.3  Compute NFLSUL, NFLSA and NFLEN from the final value of NFLEVG.

IF(LR2D) THEN
  NFLSUL=0
ELSE
  IF(LSLAG) THEN
    NFLSUL=1
  ELSE
    NFLSUL=0
  ENDIF
ENDIF
NFLSA=1-NFLSUL
NFLEN=NFLEVG+NFLSUL

!        1.3.4  Tests of consistency between YOMPHY and YOMDPHY

IF (NTSSG == 1) THEN
  WRITE(UNIT=NULERR,FMT='('' SUDIM1: NTSSG == 1 IS NOT IMPLEMENTED FOR DM'')')
  CALL ABOR1('SUDIM1: NTSSG == 1 IS NOT IMPLEMENTED FOR MESSAGE PASSING')
ENDIF
IF (LOZONE) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 4) THEN
    WRITE(UNIT=NULERR,FMT='('' SUDIM1: LOZONE INCONSISTENT WITH YOMDPHY'')')
    CALL ABOR1('SUDIM1: LOZONE INCONSISTENT WITH YOMDPHY ')
  ENDIF
ENDIF
IF (LMPHYS.AND.(LNEBN.AND.(LNEBCO.OR.LGWDC))) THEN
  WRITE(NULERR,&
   & FMT='('' LNEBN INCONSISTENT WITH OTHER CLOUDINESS SCHEMES '')')  
  WRITE(NULOUT,*) 'LNEBN=',LNEBN,' LNEBCO='&
   & ,LNEBCO,' LGWDC=',LGWDC  
  CALL ABOR1('SUDIM1: pb LNEBN')
ENDIF
IF(NVEXTR < NVEXTRDYN) THEN
  WRITE(NULERR,*) ' SUDIM1: NVEXTR=',NVEXTR,' NVEXTRDYN=',NVEXTRDYN
  CALL ABOR1('SUDIM1: NVEXTR can not be < NVEXTRDYN')
ENDIF
IF (NTSSG > 0.AND..NOT.LMCC01)THEN
  WRITE(UNIT=NULERR,FMT='('' SUDIM1: NTSSG MUST BE 0 IF UPDCLISM NOT CALLED'')')
  CALL ABOR1('SUDIM1: NTSSG MUST BE 0 IF UPDCLISM IS NOT CALLED')
ENDIF

!        1.3.5  Tests of consistency in settings for ozone (ECMWF)

IF (LEO3CH) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 8) THEN
    WRITE(NULERR,FMT='('' LEO3CH=.T. BUT NTOZ2D=0 AND NTOZ3D=0 '',&
     & '' OR NVCLIS /= 8! '')')  
    CALL ABOR1('SUDIM1: pb LEO3CH')
  ENDIF
ENDIF

CALL GSTATS(1934,0)

!*       1.6  Verify values of NCMAX and NTMAX

! NTMAX will be checked in SUGEM1 too.

NCMAX = MAX(NCMAX,NSMAX)
IF (LELAM) NCMAX = MAX(NCMAX,NMSMAX)
NTMAX = MAX(NTMAX,NSMAX)

!*       1.7  Check value of NTCMAX

! * The allowed values for NTCMAX are:
!   - all values NTCMAX <= NSMAX in ARPEGE/IFS.
!   - all values NTCMAX <= NMSMAX in ALADIN.
!   - NTCMAX=NDLON/2 if INS_ZON>0: for informatic validation only,
!     to check that the grid-point fields produced by LRETCFOU=T are identical
!     to the fields written by LWRTCFOU=T in this case.

IF (.NOT.((NTCMAX <= INS_ZON).OR.(NTCMAX == NDLON/2))) THEN
  WRITE (NULERR,*) ' SUDIM1: NTCMAX must be either <= NSMAX '&
   & ,' (or NMSMAX in ALADIN) or equal to NDLON/2;'&
   & ,' other values are not allowed.'  
  CALL ABOR1(' SUDIM1: pb NTCMAX ')
ENDIF

!*       1.8  CHECK THAT PHYSICS DIMENSIONING CONSISTANT WITH PARDIM

IF(NVXP > JPVXP) THEN
  WRITE(NULERR,'(''NVXP MUST BE SMALLER OR EQ. TO JPVXP'')')
  CALL ABOR1(' SUDIM1: PROBLEM WITH NVXP ')
ENDIF
IF(NCXP > JPCXP) THEN
  WRITE(NULERR,'(''NCXP MUST BE SMALLER OR EQ. TO JPCXP'')')
  CALL ABOR1(' SUDIM1: PROBLEM WITH NCXP ')
ENDIF

!*       1.9  CHECK NUMBER OF LEVELS

IF (NFLEVG > NIOLEVG) THEN
  WRITE(NULERR,'(''NFLEVG BIGGER THAN NIOLEVG'')')
  WRITE(NULOUT,'('' NFLEVG = '',I3,'' NIOLEVG = '',I3)') NFLEVG,NIOLEVG
  CALL ABOR1(' SUDIM1: NFLEVG BIGGER THAN NIOLEVG ')
ENDIF

CALL GSTATS(1934,1)

!     ------------------------------------------------------------------
!*       2. PRINTINGS.
!           ----------

!*       2.1  Print physic's dimensioning

WRITE(NULOUT,*) '      PHYSICS DIMENSIONING IN SUDIM1 '
WRITE(NULOUT,*) ' NVXP = ',NVXP,' NVXP2 = ',NVXP2
WRITE(NULOUT,*) ' NCXP = ',NCXP,' NTILES = ',NTILES  
WRITE(NULOUT,*)& 
 & ' NVEXTR = ',NVEXTR,' NVEXTRRAD = ',NVEXTRRAD,' NVXTR2 = ',NVXTR2,&
 & ' NVTEND =',NVTEND,' NVEXTRDYN = ',NVEXTRDYN
WRITE(NULOUT,*) ' NCEXTR= ',NCEXTR
WRITE(NULOUT,*)' NVCLIS = ',NVCLIS,' NTSSG = ',NTSSG, &
 & ' NTOZ1D = ',NTOZ1D,' NTOZ2D = ',NTOZ2D,' NTOZ3D = ',NTOZ3D, &
 & ' LTPROF = ',LTPROF,' NTOTFNUDG = ',NTOTFNUDG
WRITE(NULOUT,*) ' LDIRCLSMOD = ',LDIRCLSMOD

!*       2.2  Print vertical dimensions

WRITE(NULOUT,*) '      VERTICAL DIMENSIONING IN SUDIM1 '
WRITE(UNIT=NULOUT,FMT='('' NFLEVG ='',I6,&
 & '' NFLSUL='',I6,'' NFLSA ='',I6,'' NFLEN ='',I6)')&
 & NFLEVG,NFLSUL,NFLSA,NFLEN

!*       2.3  Print other dimensions

WRITE(NULOUT,*) '      OTHER DIMENSIONING IN SUDIM1 '
WRITE(NULOUT,*) 'NSTENCILWIDE=',NSTENCILWIDE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIM1',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIM1
