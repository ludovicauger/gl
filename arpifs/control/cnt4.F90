SUBROUTINE CNT4(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,YDGOM5,YDODB)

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   R. El Khatib : 02-01-17 Fix to initialize E-zone in CFU buffers
!   J.Vivoda (03-2002) PC schemes for NH dynamics (LPC_XXXX keys)
!   V.Guidard&C.Fischer: 02-09-30 3dfgat coupling switched on
!   P.Smolikova 02-09-30 : GPPAUX for d4 in NH
!   A.Bogatchev 03-04-06 : Phasing to CY26
!   R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!   R. El Khatib : 03-04-17 Fullpos improvments
!   01-Oct-2003 M. Hamrud           CY28 Cleaning
!   09-Jun-2004 J. Masek            NH cleaning (LPC_NOTR, LFULLIMP)
!   30-Jun-2004 K. Yessad  Simplification of PC scheme.
!   01-Sep-2004 P. Termonia call to SPMCUF
!   T. Kovacic    04-03-01 Diagnostics on physical tendencies
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   Y.Tremolet    18-Mar-2004 Model error changes
!   R Buizza      09-Mar-2005 Add call to SUHDFVAREPS to run with variable hor-diff in VAREPS
!   R. El Khatib : 05-02-21 specific frequency array to reset instant. fluxes
!   V.Guidard & C.Fischer: 01-Apr-2004 Jk event: call to EVARJKINI 
!   K. Yessad     08-Feb-2005 SI scheme for ARPEGE NH model
!   K. Yessad     21-Apr-2005 cleanings for SPNORM-printings.
!   G. Desroziers and K. Yessad (sept 2005):
!    - split option LTRAJHR into LTRAJHR_ALTI and LTRAJHR_SURF.
!    - adapt option LTRAJHR to METEO-FRANCE configurations.
!   A. Alias     : Jul-2005 GMGEC/EAC modifs.
!                Modification in coupling calls (NFRCPL instead of NFRCO)
!   M. Deque 05-07   Introduction of CORMASS2
!   J.Berner     07-09-2006 new stochastic physics update 
!   M. Drusch     17-Jan-2007 introduce nconf = 302
!   A. Alias     : Mar-2007 Mass Correction in ALADIN : CORMASS3B (M.Deque)
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   Y. Seity     : 11-Jan-2008 add CDCONF(1:1)='S' for surfex output files 
!   Y.Tremolet    17-Nov-2008 Jc-DFI diagnostics in outer loop
!   F. Vana   13-Jan-2009 removed special set up of specHD when SLHD
!   S. Riette     18-May-2009 mean cls wind added
!   A. Alias     : Aug-2009 Arguments added/modified to MONIO for surfex output files 
!                  CDCONF(1:1)='S' for surfex only/ CDCONF(1:1)='Q' for surfex and hist files
!                  CDCONF(1:1)='L' for surfex and LLWRRE files
!                  LCALLSFX added to allow at NSTEP=0 to call SURFEX only one time
!   K. Yessad (Aug 2009): remove LSITRIC option
!   K. Yessad (Dec 2009): CLCONF(4:4)='A' for corrector step too.
!   S. Riette     24-fev-2010 computation of gusts over NXGSTPERIOD seconds
!   K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!   N. Wedi (Nov 2011): removed suhdfvareps
!   A. Geer (Mar 2012): LPREMPOBS option lost with GOM cleaning
!   K. Yessad (Feb 2012): various contributions.
!   R. El Khatib : 01-Mar-2012 LFPOS => NFPOS
!   R. El Khatib : 16-Jul-2012 Fullpos move away from STEPO
!   R. El Khatib : 31-Aug-2012 Remove argument to DYNFPOS
!   R. El Khatib : 25-Apr-2013 Remove Fullpos in last call to STEPO
!   J Hague      : 01-Aug-2013 Add L_OOPS for OOPS testing
!   P.Marguinaud : 10-Oct-2013 IO server sync, remove calls to WRCFUPP & WRXFUPP
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   F. Bouttier  : 28-Nov-2013 add LGUSTBYPOS gust trigger mechanism
!   F. Vana         5-Dec-2013 arguments update for GET_TRAJ_SPEC
!   R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!   R. El khatib 16-May-2014 Optimization of in-line/off-line post-processing reproducibility
!   P.Marguinaud : 10-Oct-2014 Read coupling files with the IO server
!   P.Marguinaud 10-Oct-2014 Fix bug when (LFPPACKING=F)
!   R. El Khatib 12-Dec-2014 replace odb routine util_cgetenv by f2003 intrinsic get_environment_variable
!   K. Yessad (July 2014): Move some variables.
!   F. Vana  05-Mar-2015  Support for single precision
!   R. El Khatib : 01-Dec-2014 EC_DATE_AND_TIME
!   R. El Khatib : 03-Jul-2015 Modularization
!   A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument
!   R. El Khatib : 10-Dec-2015 KSTEP to SIGPOST, GRIDFPOS, DYNFPOS
!   R. El Khatib 07-Mar-2016 Pruning of ISP
!   O. Marsden    August 2016 Removed use of SPA3
! End Modifications
!      ----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : LNHDYN   ,NCONF, N3DINI,&
 & NFRPOS   ,NFRHIS   ,NFRSFXHIS  ,NFRGDI   ,NFRSDI   ,&
 & NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,NFRDHP     ,NFRCO    ,LARPEGEF ,&
 & NFRMASSCON,LFDBOP   ,&
 & LSMSSIG  , LTWOTL   ,NFPOS    ,LIFSMIN  ,&
 & LOBSC1   ,LOBSREF  ,LELAM    ,LNF      ,LR2D     ,&
 & LWRTCFOU ,LSLAG    ,LOBS    ,NFRCORM, LCALLSFX
USE YOMRIP   , ONLY : YRRIP
USE YOMDYNA  , ONLY : LPC_FULL
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMVAR   , ONLY : NSIMU    ,NSIM4D   ,NFRREF   ,NFRANA   ,&
 & NFRGRA   ,NSIM4DL  ,LTWANA  ,LMODERR  ,LJCDFI
USE YOMDYN   , ONLY : YRDYN
USE YEMDYN   , ONLY : YREDYN
USE YOMLDDH  , ONLY : YRLDDH
USE YOMCFU   , ONLY : YRCFU
USE YOMXFU   , ONLY : YRXFU, JPFUXT
USE YOMPPC   , ONLY : NRSACCFRQ, NRSACCOFF
USE YOMRES   , ONLY : NFRRES
USE YOEPHY   , ONLY : YREPHY
USE YOMCHK   , ONLY : LECHKEVO ,NFRQCHK
USE YOMPHY   , ONLY : YRPHY
USE YOMINI   , ONLY : LDFI     ,LSCRINI
USE YOMMCC   , ONLY : YRMCC
USE YOMMP0   , ONLY : MYPROC   ,NOUTTYPE ,NPROC    ,NPRINTLEV
USE YOEWCOU  , ONLY : YREWCOU
USE STOPH_MIX, ONLY : YRSTOPH
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
USE YOEPHLI  , ONLY : YREPHLI
USE YOMXFUB  , ONLY : XFUBUF
USE YOMGFUB  , ONLY : GFUBUF
USE MPL_MODULE, ONLY: MPL_BARRIER
USE YOMECTAB , ONLY : YECVAR
USE TRAJECTORY_MOD, ONLY: LTRAJGP, LTRAJHR,LTRAJHR_ALTI,&
 & LREADGPTRAJ, LTRAJSAVE,&
 & GET_TRAJ_SPEC, READ_TRAJECTORY
USE YOMTRAJ  , ONLY : TRAJEC
USE YOMSIG   , ONLY : RESTART
USE YOMMODERR, ONLY : NTYPE_MODERR, NDIM_MODERR, NPRTMODERR,&
 & SPMODERR, GPMODERR
USE YOMJQ    , ONLY : LSTATMERR
USE YOMDFI   , ONLY : NSTDFI, NOFFSETDFI
USE YOMJCDFI , ONLY : NSUBDFI
USE YOMVAREPS, ONLY : LVAREPS
USE YOMCHET  , ONLY : GCHETN
USE YOMMCUF  , ONLY : LMCUF
USE YOM_YGFL , ONLY : YGFL
USE YEMJK    , ONLY : LEJK
USE YOMGWDIAG , ONLY : PRINT_GWDIAG,LGWDIAGS_ON
USE YOMGRIB  , ONLY : NGRBQ
USE GMV_SUBS_MOD
USE YOMCOMPO  , ONLY : YRCOMPO
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_NORM
USE ELBC0A_MOD,ONLY : NFRLSG
USE ELBC0B_MOD,ONLY : YRELBC0B
USE YOMIO_SERV,ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : NIO_SERV_HDR_TYPE_CLO
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPC   , ONLY : LFPPACKING, L_READ_MODEL_DATE
USE FA_MOD   , ONLY : JD_SIZ
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE YOMFP_SERV,ONLY : FP_SERV_C001, &
                    & NFP_SERV_SYN_TYPE_STO, &
                    & NFP_SERV_SYN_TYPE_CLO
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD, ONLY : DBASE

!      ----------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM5
CLASS(DBASE)        ,INTENT(INOUT) :: YDODB

CHARACTER (LEN = 9)  ::  CLCONF
CHARACTER (LEN = 20) ::  CLCOMMAND
CHARACTER (LEN = 1)  ::  CLENV

CHARACTER (LEN = 7) ::  CL_CPENV
CHARACTER (LEN = 8) ::  CL_CPENV_ECF
PARAMETER ( CL_CPENV = "SMSNAME" )
PARAMETER ( CL_CPENV_ECF = "ECF_NAME" )
INTEGER(KIND=JPIM) :: IACTIM, ILAG,&
 & IOUTTYPE, ISTEP, IDTIME, &
 & ISTOP, ITIME, J, JSTEP, JSITER, JJ, JGFL, IDIGLST, IPERSUB, ISUB

LOGICAL :: LLCFU, LLCOLA,&
 & LLECH, LLECRAD, LLFDBOP,&
 & LLMLPP, LLSMLPP, &
 & LLPLPP, LLRQCFU, LLRQXFU, LLSLOT,&
 & LLSPNRM, LLGPNRM, LLSTOP, LLSTRC, LLWRRC, LLWRRE,&
 & LLWRRW, LLWRTRA, LLWVTIME, LLXFU, LLOBSC1,&
 & LLTLEVOL,LLASTRAJ,LLEVS,LLAGHIS, LLMASCOR,&
 & LLMEAN, LLXGSTTS, LLIFI, LLSWAP, LLELSRW,&
 & LLTIMER, LLDATER,&
 & LLBEFORE, LLFPOSPHY, LLFPOSXFU, LLNEMOUPD

REAL(KIND=JPRD) :: ZCT, ZT1, ZT2, ZVT, ZWT
REAL(KIND=JPRB) :: ZMDLTIME

! - IPOSTS : ARRAY CONTAINING POST-PROCESSING TIME STEPS
INTEGER(KIND=JPIM) :: IPOSTS(0:YRRIP%NSTOP/NFRPOS)
! - IHISTS : ARRAY CONTAINING TRAJECTORY TIME STEPS
INTEGER(KIND=JPIM) :: IHISTS(0:YRRIP%NSTOP/NFRHIS)
! - ISFXHISTS : ARRAY CONTAINING TRAJECTORY TIME STEPS FOR SURFACE
INTEGER(KIND=JPIM) :: ISFXHISTS(0:YRRIP%NSTOP/NFRSFXHIS)
! - IMASSCONS: ARRAY CONTAINING mass conservation fixup time steps
INTEGER(KIND=JPIM) :: IMASSCONS(0:YRRIP%NSTOP/NFRMASSCON)
! - IRESTS : ARRAY CONTAINING RESTART TIME STEPS
INTEGER(KIND=JPIM) :: IRESTS(0:YRRIP%NSTOP/NFRRES)
! - IGDITS : GRID POINT DIAGNOSTICS TIME STEPS
INTEGER(KIND=JPIM) :: IGDITS(0:YRRIP%NSTOP/MAX(1,NFRGDI))
! - ISDITS : SPECTRAL DIAGNOSTICS TIME STEPS
INTEGER(KIND=JPIM) :: ISDITS(0:YRRIP%NSTOP/MAX(1,NFRSDI))
! - IDHFGTS : WRITE OUT TIME STEPS FOR GLOBAL MEANS DDH
INTEGER(KIND=JPIM) :: IDHFGTS(0:YRRIP%NSTOP/NFRDHFG)
! - IDHFZTS : WRITE OUT TIME STEPS FOR ZONAL MEANS DDH
INTEGER(KIND=JPIM) :: IDHFZTS(0:YRRIP%NSTOP/NFRDHFZ)
! - IDHFDTS : WRITE OUT TIME STEPS FOR LIMITED AREAS DDH
INTEGER(KIND=JPIM) :: IDHFDTS(0:YRRIP%NSTOP/NFRDHFD)
! - IDHPTS : PAS DE TEMPS DE SORTIES IMPRIMEES DES DDH
INTEGER(KIND=JPIM) :: IDHPTS(0:YRRIP%NSTOP/NFRDHP)
! - ICFUTS : CONTROLS ACCUMULATED FLUX WRITE-UP
INTEGER(KIND=JPIM) :: ICFUTS(0:YRRIP%NSTOP/YRCFU%NFRCFU)
! - IXFUTS : CONTROLS INSTANTANEOUS FLUX WRITE-UP
INTEGER(KIND=JPIM) :: IXFUTS(0:YRRIP%NSTOP/YRXFU%NFRXFU)
! - IRAZTS : CONTROLS INSTANTANEOUS FLUX RESET
INTEGER(KIND=JPIM) :: IRAZTS(0:YRRIP%NSTOP/YRXFU%NFRRAZ)
! - IANATS : ARRAY CONTAINING ITERATIONS FOR WHICH THE ANALYSIS
INTEGER(KIND=JPIM) :: IANATS(0:NSIM4DL/NFRANA)
INTEGER(KIND=JPIM) :: IGRATS(0:NSIM4DL/NFRGRA)
INTEGER(KIND=JPIM) :: IREFTS(0:YRRIP%NSTOP/NFRREF)
! - ILSGTS : ARRAY CONTAINING LSG TIMESTEPS
INTEGER(KIND=JPIM) :: ILSGTS(0:YRRIP%NSTOP/NFRLSG)

INTEGER(KIND=JPIM) :: IDATEF(JD_SIZ)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL :: L_OOPS=.FALSE.

!      ----------------------------------------------------------------

#include "user_clock.h"
#include "abor1.intfb.h"
#include "save_merr_tend.intfb.h"
#include "chkobtim.intfb.h"
#include "cormass2.intfb.h"
#include "cormass3b.intfb.h"
#include "cormassdry.intfb.h"
#include "dealmod.intfb.h"
#include "digfil.intfb.h"
#include "dynfpos.intfb.h"
#include "chkevo.intfb.h"
#include "ecradfr.intfb.h"
#include "ecradfr15.intfb.h"
#include "elsrw.intfb.h"
#include "evarjkini.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "gridfpos.intfb.h"
#include "moevar.intfb.h"
#include "monio.intfb.h"
#include "monvar.intfb.h"
#include "obsv.intfb.h"
#include "ppclose.intfb.h"
#include "ppflush.intfb.h"
#include "reset_accfie_vareps.intfb.h"
#include "sigcheck.intfb.h"
#include "spnorm.intfb.h"
#include "stepo.intfb.h"
#include "stepo_oops.intfb.h"
#include "su4fpos.intfb.h"
#include "sucpl0.intfb.h"
#include "sueheg.intfb.h"
#include "suhdu.intfb.h"
#include "suheg.intfb.h"
#include "sunhsi.intfb.h"
#include "surand2.intfb.h"
#include "updobs.intfb.h"
#include "updtim.intfb.h"
#include "wrcoe.intfb.h"
#include "wrcom.intfb.h"
#include "wrcpl.intfb.h"
#include "writechet.intfb.h"
#include "wvcouple.intfb.h"
#include "spmcuf.intfb.h"
#include "gridpoint_norm.intfb.h"
!#include "couplo4_definitions.intfb.h"
#include "add_moderr_tl.intfb.h"
#include "predynfpos.intfb.h"
#include "chem_init.intfb.h"
#include "chem_massdia.intfb.h"
#include "couplnemo.intfb.h"
#include "updnemoocean.intfb.h"
#include "sugco0.intfb.h"
#include "io_serv_sync.intfb.h"
#include "erlbc_post_req.intfb.h"
#include "pregpfpos.intfb.h"
#include "gridfpos_savefu.intfb.h"
#include "suppdate.intfb.h"
#include "posnam.intfb.h"
#include "sigpost.intfb.h"
#include "logdis.intfb.h"
#include "gribioflush.intfb.h"
#include "fpwrncf.intfb.h"

#include "namoops.nam.h"
#include "fp_serv_sync.intfb.h"
#include "suinif_fp.intfb.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNT4',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDSPEC=>YDFIELDS%YRSPEC, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NCHEM=>YGFL%NCHEM, NDIM=>YGFL%NDIM, NUMFLDS=>YGFL%NUMFLDS, &
 & YCOMP=>YGFL%YCOMP, &
 & LCUMFU=>YRCFU%LCUMFU, LREACFU=>YRCFU%LREACFU, NFRCFU=>YRCFU%NFRCFU, &
 & LCHEM_DIA=>YRCOMPO%LCHEM_DIA, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GMASSINC=>YRDYN%GMASSINC, LFINDVSEP=>YRDYN%LFINDVSEP, &
 & LGPMASCOR=>YRDYN%LGPMASCOR, LMASCOR=>YRDYN%LMASCOR, LMASDRY=>YRDYN%LMASDRY, &
 & LRHDI_LASTITERPC=>YRDYN%LRHDI_LASTITERPC, LSIDG=>YRDYN%LSIDG, &
 & LSTRHD=>YRDYN%LSTRHD, NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & NSITER=>YRDYN%NSITER, NVSEPC=>YRDYN%NVSEPC, NVSEPL=>YRDYN%NVSEPL, &
 & LESIDG=>YREDYN%LESIDG, &
 & LTLEVOL=>YREPHLI%LTLEVOL, &
 & LAGPHY=>YREPHY%LAGPHY, LEPHYS=>YREPHY%LEPHYS, &
 & LFPOS_EC_PHYS=>YREPHY%LFPOS_EC_PHYS, &
 & LFPOS_ACC_RESET=>YREPHY%LFPOS_ACC_RESET, &
 & LWCOU=>YREWCOU%LWCOU, LWSTOKES=>YREWCOU%LWSTOKES, NSTPW=>YREWCOU%NSTPW, &
 & GFL=>YDGFL%GFL, &
 & YT0=>YDGMV%YT0, YT9=>YDGMV%YT9, YPH9=>YDGMV%YPH9, &
 & LHDOUFD=>YRLDDH%LHDOUFD, LHDOUFG=>YRLDDH%LHDOUFG, LHDOUFZ=>YRLDDH%LHDOUFZ, &
 & LHDOUP=>YRLDDH%LHDOUP, LSDDH=>YRLDDH%LSDDH, &
 & LMCC03=>YRMCC%LMCC03, LMCC04=>YRMCC%LMCC04, LMCC05=>YRMCC%LMCC05, &
 & LMULTIYR=>YRMCC%LMULTIYR, LNEMOCOUP=>YRMCC%LNEMOCOUP, NFRCPL=>YRMCC%NFRCPL, &
 & NOACOMM=>YRMCC%NOACOMM, &
 & NSTOP=>YRRIP%NSTOP, TDT=>YRRIP%TDT, TSTEP=>YRRIP%TSTEP, &
 & LSTOPH_CASBS=>YRSTOPH%LSTOPH_CASBS, &
 & LSTOPH_SPBS=>YRSTOPH%LSTOPH_SPBS, &
 & LGUSTBYPOS=>YRXFU%LGUSTBYPOS, LREAXFU=>YRXFU%LREAXFU, LRESET=>YRXFU%LRESET, &
 & LXFU=>YRXFU%LXFU, LXMWINDCLS=>YRXFU%LXMWINDCLS, LXXDIAGH=>YRXFU%LXXDIAGH, &
 & LXXGST=>YRXFU%LXXGST, MEANPERIOD=>YRXFU%MEANPERIOD, NFRRAZ=>YRXFU%NFRRAZ, &
 & NFRXFU=>YRXFU%NFRXFU, NMEANSTEPS=>YRXFU%NMEANSTEPS, &
 & NXGSTPERIOD=>YRXFU%NXGSTPERIOD, NXGSTTS=>YRXFU%NXGSTTS, &
 & LECOBI=>YRELBC0B%LECOBI, LMPHYS=>YRPHY%LMPHYS, LRAYFM=>YRPHY%LRAYFM, &
 & LRAYFM15=>YRPHY%LRAYFM15)

!      ----------------------------------------------------------------

!*    1.    Initialize
!           ----------

WRITE(NULOUT,*)'START CNT4, NSIM4D=',NSIM4D

CALL GSTATS(1845,0)
IF(MYPROC==1.AND.LSMSSIG.AND.IO_SERV_C001%NPROC_IO == 0)CALL SIGMASTER()
CALL GSTATS(1845,1)

CALL GET_ENVIRONMENT_VARIABLE('EC_DATE_AND_TIME', CLENV)
! EC_DATE_AND_TIME =  0 : no date nor time
! EC_DATE_AND_TIME =  1 : time only
! EC_DATE_AND_TIME = -1 : date only
! EC_DATE_AND_TIME =  any other value : date and time
LLTIMER = (CLENV /= '0').AND.(CLENV /= '-1')
LLDATER = (CLENV /= '0').AND.(CLENV /= '1')

LLSTOP = .FALSE.
LLWRRE = .FALSE.
LLWRRC = .FALSE.
LLWRRW = .FALSE.
LLSTRC = .NOT. LWCOU
LLTLEVOL = (NCONF/100 == 5.AND.LTLEVOL)
LLOBSC1= LOBSC1 .AND. .NOT.LSCRINI
LFPOS_ACC_RESET=.FALSE.

CALL POSNAM(NULNAM,'NAMOOPS')
READ(NULNAM,NAMOOPS)

!! SPA3 should no longer be in use (from CY43R3)
!!IF (L_OOPS) THEN
!!  YDSPEC=SPA3
!!ENDIF

!*       1.2   Initial instantaneous fluxes.

LLECRAD=LEPHYS.OR.(LMPHYS.AND.LRAYFM)
IF (LXFU.AND.(NCONF == 1.OR.NCONF == 302).AND.NSTOP > 0 .AND. LNF .AND. (.NOT. FP_SERV_C001%LFP_SERVER)) THEN
  TDT=TSTEP
  NSTEP=0
  CALL UPDTIM(YDGEOMETRY,YDFIELDS%YRSURF,0,TDT,TSTEP,.FALSE.)
#ifdef WITH_NEMO
  IF(LMCC04.AND.LNEMOCOUP) THEN
    CALL GSTATS(32,0)
    CALL UPDNEMOOCEAN(NPROMA,NGPTOT,0,YDFIELDS%YRSURF)
    CALL GSTATS(32,1)
  ENDIF
#endif
  IF(LLECRAD) CALL ECRADFR(YDDIM)
  IF(LMPHYS.AND.LRAYFM15) THEN
    CALL ECRADFR15(YDDIM)
  ENDIF
  CLCONF(1:9)='0AAX00000'
  RESTART=CLCONF(1:1)
  XFUBUF=0.0_JPRB ! at least to fill the extension zone (LAM models)
  IF(L_OOPS) THEN
    CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF)
  ELSE
    CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF, YDVARBC,YDGOM5,YDODB)
  ENDIF
  ! Make sure Physics will be called at least once for NSTEP=0 (SURFEX)
  LCALLSFX=.TRUE.  ! Return to normal step configuration
ENDIF
IF (LCUMFU.AND.(NCONF == 1.OR.NCONF == 302).AND.NSTOP > 0 .AND. LNF) THEN
  GFUBUF=0.0_JPRB
ENDIF

!*       1.3   Reset to 0 coupled fields

IF(NFRCPL > 0.AND.NFRCPL <= NSTOP) THEN
   CALL SUCPL0(YDGEOMETRY)
ENDIF

!*       1.5   Lagged/not lagged physics outputs

LLAGHIS=(.NOT.LAGPHY).AND.(LMPHYS.OR.LEPHYS).AND.(NSTOP > 0)
   
!      ----------------------------------------------------------------

!*    2.       Prepare occurences of I/O events.
!           ---------------------------------

CALL MONIO(IPOSTS,IHISTS,ISFXHISTS,IGDITS,ISDITS,IDHFGTS,IDHFZTS,&
 & IDHFDTS,IDHPTS,ICFUTS,IXFUTS,IRESTS,IMASSCONS,IRAZTS)
CALL MONVAR(IREFTS,IANATS,IGRATS)
IF (LELAM) THEN
  CALL MOEVAR(ILSGTS)
ENDIF

IF (NPRINTLEV >= 1) THEN
  WRITE(NULOUT,'('' POST-PROCESSING EVENTS, IPOSTS '')')
  WRITE(NULOUT,'(40I2)')IPOSTS
  WRITE(NULOUT,'('' HISTORY WRITE-UP, IHISTS '')')
  WRITE(NULOUT,'(40I2)')IHISTS
  WRITE(NULOUT,'('' HISTORY SURFACE WRITE-UP, ISFXHISTS '')')
  WRITE(NULOUT,'(40I2)')ISFXHISTS
  WRITE(NULOUT,'('' MASS CONSERVATION FIXUP, IMASSCONS '')')
  WRITE(NULOUT,'(40I2)')IMASSCONS
  WRITE(NULOUT,'('' RESTART WRITE-UP, IRESTS '')')
  WRITE(NULOUT,'(40I2)')(IRESTS(J),J=0,NSTOP/NFRRES)
  WRITE(NULOUT,'('' SPECTRUM, ISDITS '')')
  WRITE(NULOUT,'(40I2)')ISDITS
  IF(NCONF == 1.OR.NCONF == 302) THEN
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
    WRITE(NULOUT,'('' IRAZTS '')')
    WRITE(NULOUT,'(40I2)')IRAZTS
  ENDIF
  WRITE(NULOUT,'('' AN WRITE-OUT EVENTS, IANATS '')')
  WRITE(NULOUT,'(40I2)') (IANATS(J),J=0,NSIMU/NFRANA)
ENDIF
LLWRTRA=.NOT.(NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF == 302)
IACTIM=1

!antje Chemistry not called in minimization
IF (NCHEM > 0 .AND. NCONF /= 131 ) THEN
  CALL CHEM_INIT(YDGEOMETRY)
ENDIF

!IF (LCOUPLO4_ENV) THEN
!  CALL COUPLO4_DEFINITIONS 
!ENDIF

!      ----------------------------------------------------------------

!*    3.       Direct integration.
!              -------------------

CALL GSTATS(737,0)
IF(NPROC > 1) THEN
  CALL MPL_BARRIER(CDSTRING='CNT4:')
ENDIF
CALL GSTATS(737,1)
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

IF (LSLAG.AND.(NCONF == 131.OR.NCONF == 401.OR.NCONF == 601.OR.NCONF == 801)) THEN  
  LFINDVSEP=.TRUE.
ELSE
  LFINDVSEP=.FALSE.
ENDIF

JSTEP = NSTAR2

DO 

  IF (FP_SERV_C001%LFP_SERVER) THEN
    CALL SUINIF_FP (FP_SERV_C001, YDGEOMETRY, YDFIELDS%YRGFL, YDFIELDS%YRSURF, JSTEP)
  ENDIF

  IF (JSTEP > ISTOP) EXIT

  CALL USER_CLOCK(PTOTAL_CP=ZT1)

  !*     3.1    Time filtering constraint based on digital filter is being computed.

  IF (LJCDFI.AND.NCONF==1) THEN
    ISUB=1
    ! Step should be local to subwindow
    IF (NSUBDFI>1) THEN
      IPERSUB=NSTOP/NSUBDFI
      ISTEP=MOD(JSTEP,IPERSUB)
      ISUB=JSTEP/IPERSUB+1
      ! Add final contribution to previous subwindow if needed
      IF (ISTEP==0.AND.ISUB>1) THEN
        WRITE(NULOUT,*)'CNT4: Calling DIGFIL, jstep,istep=',JSTEP,IPERSUB,ISUB-1
        CALL DIGFIL(YDGEOMETRY,YDGFL, IPERSUB, IDIGLST, ISUB-1, &
             &      YDFIELDS%YRSPEC%SP3D, YDFIELDS%YRSPEC%SP2D, YDFIELDS%YRSPEC%SP1D, .TRUE.)  !! were SPA3
      ENDIF
    ELSE
      ISTEP=JSTEP-NOFFSETDFI
    ENDIF
    IDIGLST=2*NSTDFI
    IF (ISTEP>=0 .AND. ISTEP<=IDIGLST .AND. ISUB<=NSUBDFI) THEN
      IF (NSUBDFI>1) WRITE(NULOUT,*)'CNT4: Calling DIGFIL, jstep,istep=',JSTEP,ISTEP,ISUB
      CALL DIGFIL(YDGEOMETRY,YDGFL, ISTEP, IDIGLST, ISUB, YDFIELDS%YRSPEC%SP3D, YDFIELDS%YRSPEC%SP2D, YDFIELDS%YRSPEC%SP1D, .TRUE.)  !! was SPA3
    ENDIF
  ENDIF

  !*     3.2   Current value of the time step length

  IF(JSTEP == 0.OR.LTWOTL)THEN
    TDT=TSTEP
  ELSE
    TDT=2.0_JPRB*TSTEP
  ENDIF

  !*     3.3   Reset of time dependant constants
  !            (clock,astronomy,climatology...)
  !            and send atmospheric fluxes to the ocean (if coupling)

  IF(NFRCPL > 0.AND.NFRCPL <= NSTOP) THEN
    IF(MOD(JSTEP,NFRCPL) == 0) THEN
      IF(LMCC03) THEN
        CALL WRCPL(YDGEOMETRY)
      ENDIF
    ENDIF
    IF(JSTEP == ISTOP+ILAG) THEN
      IF(LMCC05) THEN
        CALL WRCOM(YDGEOMETRY,YDFIELDS%YRSURF)
      ENDIF
    ENDIF
  ENDIF

  IF(NFRCORM /= 0 .AND. .NOT.LELAM) THEN
    IF(JSTEP /= 0.AND.NFRCORM > 0.AND.(MOD(JSTEP,NFRCORM) == 0)) THEN
      CALL CORMASS2(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3
    ENDIF
    IF(JSTEP /= 0.AND.NFRCORM < 0.AND.(MOD(JSTEP*TSTEP,ABS(NFRCORM)*3600._JPRB) == 0)) THEN
      CALL CORMASS2(YDGEOMETRY,YDFIELDS%YRSPEC) !! was SPA3
    ENDIF
  ENDIF
  IF(NFRCORM /= 0 .AND. LELAM) THEN
    IF(JSTEP /= 0.AND.NFRCORM > 0.AND.(MOD(JSTEP,NFRCORM) == 0)) THEN
      CALL CORMASS3B(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3
    ENDIF
    IF(JSTEP /= 0.AND.NFRCORM < 0.AND.(MOD(JSTEP*TSTEP,ABS(NFRCORM)*3600._JPRB) == 0)) THEN
      CALL CORMASS3B(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3
    ENDIF
  ENDIF

  CALL UPDTIM(YDGEOMETRY,YDFIELDS%YRSURF,JSTEP,TDT,TSTEP,.TRUE.)
  ! Update ocean fields from if previus time step was a coupled time step
  ! or we are at the beginning of the run.
#ifdef WITH_NEMO
  IF(LMCC04.AND.LNEMOCOUP) THEN
    IF(NSTAR2/=0) THEN
      LLNEMOUPD=(MOD(JSTEP-1,NFRCO)==0).AND.(JSTEP>NSTAR2)
    ELSE
      LLNEMOUPD=((MOD(JSTEP-1,NFRCO)==0).AND.(JSTEP-1>0)).OR.(JSTEP==0)
    ENDIF
    IF(LLNEMOUPD) THEN
      CALL GSTATS(32,0)
      CALL UPDNEMOOCEAN(NPROMA,NGPTOT,JSTEP,YDFIELDS%YRSURF)
      CALL GSTATS(32,1)
    ENDIF
  ENDIF
#endif

  !*     3.4   Reset semi-implicit solver in the multilevel model, and the
  !            additional horizontal diffusion operator.

  IF (NSTOP > 0.OR.LDFI) THEN
    IF (.NOT.LELAM) THEN

      ! * SI scheme:
      IF (LNHDYN) THEN
        CALL SUNHSI(YDGEOMETRY,NULOUT,.FALSE.)
      ELSE
        IF (LSIDG) THEN
          CALL SUHEG(YDGEOMETRY)
        ENDIF
      ENDIF

      ! * HD scheme:
      IF (LSTRHD) THEN
        ! * This call to SUHDU actually does something in a leap-frog scheme if
        !   TDT=2*TSTEP for the current jstep, and TDT=TSTEP for the previous
        !   one
        CALL SUHDU(YDGEOMETRY)
      ENDIF

    ELSE

      ! * SI scheme:
      IF (NSTOP > 0) THEN
        IF (LNHDYN) THEN
          CALL SUNHSI(YDGEOMETRY,NULOUT,.FALSE.)
        ELSE
          IF (LESIDG) CALL SUEHEG(YDGEOMETRY)
        ENDIF
      ENDIF

    ENDIF
  ENDIF

  !      3.5 Generate new random numbers for Stochastic Physics
  !          if LSTOPH_* is true, and if it is a model integration
  !          after time step 0 (or after initial step when restarted)

  IF ((LSTOPH_SPBS.OR.LSTOPH_CASBS) .AND. JSTEP > NSTAR2) THEN
    CALL SURAND2(YDGEOMETRY,JSTEP)
  ENDIF

  !*     3.6   Reset YOMCT3

  NSTEP=JSTEP
  ZMDLTIME=REAL(JSTEP,KIND=JPRB)*TSTEP+0.5_JPRB

  ! Forcing spectral fields with interpolated trajectory
  IF (LIFSMIN.AND.LTRAJHR.AND.LTRAJSAVE) THEN
    LLASTRAJ=.FALSE.
    CALL READ_TRAJECTORY(YDGEOMETRY,YDFIELDS,YDMTRAJ,NSTEP,LLASTRAJ,LREADGPTRAJ)
    !!!    LTRAJRESET=.false.
    !   Recomputing SLAG and PHYS trajectories.
    !   Using the fact that just after READ_TRAJECTORY, spectral traj is still
    !   there even if LTRAJGP.
    CALL GSTATS(15,0)
    IF (LTRAJHR_ALTI) THEN
      CALL GET_TRAJ_SPEC(YDGEOMETRY,TRAJEC(NSTEP),YDGMV,YDGMV5,YDFIELDS%YRSPEC,NSTEP)  !! was SPA3
    ENDIF

    CALL GSTATS(15,1)
  ENDIF

  !*     3.7   Control of time events for lateral boundary fields
  IF (LELAM) THEN
   LLELSRW = (LECOBI.AND.(NSTOP /= 0.OR.LDFI)) .AND. (&
         & NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF == 801.OR.&
         & NCONF == 302.OR.NCONF == 501.OR.NCONF == 401.OR.     ((&
         & NCONF/100 == 1).AND.(NSTOP>0)).OR.NCONF == 601)
  ELSE
   LLELSRW = .FALSE.
  ENDIF
  LLELSRW = LLELSRW .AND. (.NOT. FP_SERV_C001%LFP_SERVER)

  IF (LLELSRW) THEN
    LLIFI = .FALSE.
    CALL ELSRW(YDGEOMETRY,YDFIELDS,YDMTRAJ,LLIFI, LLSWAP)
  ENDIF

  !*     3.8   Reset time dependent variables

  LLSPNRM=ISDITS(JSTEP/MAX(1,NFRSDI)) == 1.AND.MOD(JSTEP,MAX(1,NFRSDI)) == 0
  LLGPNRM=IGDITS(JSTEP/MAX(1,NFRGDI)) == 1.AND.MOD(JSTEP,MAX(1,NFRGDI)) == 0
  LLCFU  =ICFUTS(JSTEP/NFRCFU) == 1.AND.MOD(JSTEP,NFRCFU) == 0
  LLXFU  =IXFUTS(JSTEP/NFRXFU) == 1.AND.MOD(JSTEP,NFRXFU) == 0
  LRESET =IRAZTS(JSTEP/NFRRAZ) == 1.AND.MOD(JSTEP,NFRRAZ) == 0
  LHDOUFG=IDHFGTS(JSTEP/NFRDHFG) == 1.AND.MOD(JSTEP,NFRDHFG) == 0
  LHDOUFZ=IDHFZTS(JSTEP/NFRDHFZ) == 1.AND.MOD(JSTEP,NFRDHFZ) == 0
  LHDOUFD=IDHFDTS(JSTEP/NFRDHFD) == 1.AND.MOD(JSTEP,NFRDHFD) == 0
  LHDOUP =IDHPTS(JSTEP/NFRDHP) == 1.AND.MOD(JSTEP,NFRDHP) == 0
  LLPLPP =IPOSTS(JSTEP/NFRPOS) == 1.AND.MOD(JSTEP,NFRPOS) == 0.AND.(NFPOS /= 0)
  LLMLPP =IHISTS(JSTEP/NFRHIS) == 1.AND.MOD(JSTEP,NFRHIS) == 0
  ! Do post-processing caclulations so that min/max fields are correct 
  ! even though it the the output might be switched of on the next line  
  LFPOS_EC_PHYS=LLPLPP
  ! switch off post processing at first step unless a multiyear run
  IF(NSTAR2/=0.AND..NOT.LMULTIYR)THEN
    LLPLPP = LLPLPP.AND.JSTEP/=NSTAR2
    LLMLPP = LLMLPP.AND.JSTEP/=NSTAR2
  ENDIF
  LLSMLPP =ISFXHISTS(JSTEP/NFRSFXHIS) == 1.AND.MOD(JSTEP,NFRSFXHIS) == 0
  LLMASCOR=IMASSCONS(JSTEP/NFRMASSCON) == 1.AND.MOD(JSTEP,NFRMASSCON) == 0
  LLRQCFU=((JSTEP > 0).OR.LREACFU).AND.LCUMFU
  LLRQXFU=LXFU.AND.(NCONF == 1.OR.NCONF == 302).AND.(LREAXFU.OR.NSTOP > 0)
  LLWVTIME=(MOD(JSTEP,NSTPW) == 0).AND.(NCONF == 1.OR.NCONF == 302)
  IF (LWCOU.AND.LLSTOP) THEN
    LLSTRC=(MOD(JSTEP-1,NSTPW) == 0).AND.(NCONF == 1.OR.NCONF == 302).AND.LLSTOP&
     & .AND.JSTEP > NSTPW
  ENDIF
  IF (LXMWINDCLS) THEN !WE WANT TO COMPUTE MEAN CLS WIND
    !IF WE SAVE HISTORY FILE THIS TIME STEP, WE REINIT MEAN CALCUL
    IF(LLMLPP) THEN
      NMEANSTEPS=0
    ENDIF
    !IF WE WILL SAVE HISTORY FILE IN THE NEXT MEANPERIOD SECONDS
    LLMEAN=.FALSE.
    DO JJ=0,MAX(0,NINT(REAL(MEANPERIOD,JPRB)/TSTEP)-1)
      IF(JSTEP+JJ+1<=ISTOP) THEN
        IF(IHISTS((JSTEP+JJ+1)/NFRHIS)==1.AND.MOD(JSTEP+JJ+1,NFRHIS) == 0) THEN
          LLMEAN=.TRUE.
        ENDIF
      ENDIF
    ENDDO
    IF (LLMEAN) THEN
      NMEANSTEPS=NMEANSTEPS+1
    ENDIF
    !IF WE RESET FLUXES WE WILL TRUNC THE MEAN PERIOD, SO NMEANSTEPS=1
    IF (NMEANSTEPS/=0 .AND. LRESET) THEN
      NMEANSTEPS=1
    ENDIF
  ENDIF
  !IF WE WANT TO COMPUTE MAX GUST OVER A DEFINED PERIOD (NXGSTPERIOD)
  IF((LXXGST.OR.LXXDIAGH) .AND. NXGSTPERIOD>0) THEN
    !IF WE SAVE HISTORY OR FULLPOS FILE THIS TIME STEP, WE REINIT MAX CALCULATION
    IF(LLMLPP) NXGSTTS=0
    IF(LLPLPP.AND.LGUSTBYPOS) NXGSTTS=0
    !IF WE WILL SAVE HISTORY OR FULLPOS FILE IN THE NEXT NXGSTPERIOD SECONDS
    LLXGSTTS=.FALSE.
    DO JJ=0,MAX(0,NINT(REAL(NXGSTPERIOD,JPRB)/TSTEP)-1)
      IF(JSTEP+JJ+1<=ISTOP) THEN
        IF(IHISTS((JSTEP+JJ+1)/NFRHIS)==1.AND.MOD(JSTEP+JJ+1,NFRHIS) == 0) THEN
          LLXGSTTS=.TRUE.
        ENDIF
        IF(IPOSTS((JSTEP+JJ+1)/NFRPOS)==1.AND.MOD(JSTEP+JJ+1,NFRPOS) == 0) THEN
          IF(LGUSTBYPOS) LLXGSTTS=.TRUE.
        ENDIF
      ENDIF
    ENDDO
    IF (LLXGSTTS) THEN
      NXGSTTS=NXGSTTS+1
    ENDIF
    !IF WE RESET FLUXES WE WILL TRUNC THE MAX PERIOD, SO NXGSTTS=1
    IF (NXGSTTS/=0 .AND. LRESET) THEN
      NXGSTTS=1
    ENDIF
  ENDIF

  ! 3.8.0.2 Prepare for Jk

  IF (LEJK) CALL EVARJKINI(YDGEOMETRY,YDGFL,YDGFL5,YDFIELDS%YRSPEC)

  !*     3.8.1  Prepare Full post-processing

  ITIME=INT(ZMDLTIME)

  IF (LLPLPP) THEN
    CALL GSTATS(29,0)
    CALL SU4FPOS(YDGEOMETRY,ITIME)
    CALL GSTATS(29,1)
  ENDIF

  !*     3.8.2.0  Massfixer

  IF( LMASCOR.AND.LLMASCOR ) THEN
    IF( LMASDRY ) THEN
      DO JGFL=1,NUMFLDS
        IF (YCOMP(JGFL)%LGP .AND. YCOMP(JGFL)%IGRBCODE == NGRBQ) THEN
          CALL CORMASSDRY(YDGEOMETRY,YDFIELDS%YRSPEC,GFL,NDIM,JGFL,JSTEP,LGPMASCOR)  !! was SPA3
          EXIT
        ENDIF
      ENDDO
    ELSE
      CALL CORMASSDRY(YDGEOMETRY,YDFIELDS%YRSPEC,GFL,NDIM,1,JSTEP,LGPMASCOR) !! was SPA3
    ENDIF
  ELSE
    GMASSINC=0.0_JPRB
  ENDIF

  !*     3.8.2.1  Diagnostics

  !* chemistry mass diagnostics
  IF ( LCHEM_DIA .AND. NCONF /= 131 ) THEN
    CALL CHEM_MASSDIA(YDGEOMETRY,YDGFL,YDSURF,YDFIELDS%YRSPEC)  !! was SPA3
  ENDIF

  IF (LLSPNRM) THEN
    IF (LMODERR.AND.JSTEP==0) THEN
      LLEVS=(NPRTMODERR>=2)
      DO JJ=1,NDIM_MODERR
        CALL SPECTRAL_NORM (SPMODERR(JJ),'CNT4 MODERR')
        CALL GRIDPOINT_NORM(YDGEOMETRY,GPMODERR(JJ),'CNT4 MODERR',LLEVS)
      ENDDO
    ENDIF
    IF (NSITER > 0) THEN
      WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP CNT4 (PREDICTOR) '',I4)')JSTEP
    ELSE
      WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP CNT4 '',I4)')JSTEP
    ENDIF
    IF(L_OOPS) THEN
      CALL SPNORM(YDGEOMETRY,YDSPEC)
    ELSE
      CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3
    ENDIF
  ENDIF
  IF (LLGPNRM.OR.LLTLEVOL) THEN
    CALL GPNORM_GFL(YDGEOMETRY,YDGFL)
  ENDIF
  IF (LMCUF) CALL SPMCUF(YDGEOMETRY,YDFIELDS)

  IF(LGWDIAGS_ON) CALL PRINT_GWDIAG(YDGEOMETRY)

  !*     3.8.4  Gridpoint evolution diagnostics

  LLECH= MOD( NINT(JSTEP*TSTEP) , NFRQCHK )  == 0
  IF (LECHKEVO.AND.LLECH) CALL CHKEVO(YDGEOMETRY,YDSPEC,JSTEP,TSTEP)

  LLCOLA=(LSDDH.OR.LWCOU).AND.(NSTOP > 0)

  !*     3.8.5  Resetting of accumulated fields check

  IF (NRSACCFRQ>0) THEN
     LFPOS_ACC_RESET=MOD(NINT(JSTEP*TSTEP)+3600*NRSACCOFF,3600*NRSACCFRQ)==0
     WRITE(NULOUT,'(A,L4)')'RESET OF ACCUMULATION FIELDS NEXT TIME STEP : ',&
       & LFPOS_ACC_RESET
  ENDIF

  !*     3.9   Post-processing time step

  IF (LLPLPP.AND.((&
     & IANATS(NSIM4D/NFRANA) == 1.AND.MOD(NSIM4D,NFRANA) == 0)&
     & .OR. NSIM4D == NSIM4DL)        ) THEN  

    !*   3.9.1 Variational analysis on model levels will be written first

    IF(NCONF/100 == 1.OR.LLTLEVOL) THEN
      CLCONF(1:9)='A00000000'
      RESTART=CLCONF(1:1)
      LTWANA=.TRUE.
      LLFDBOP=LFDBOP
      LFDBOP=.FALSE.
      IOUTTYPE=NOUTTYPE
      NOUTTYPE=1
!J---for OOPS Testiong---
      IF(L_OOPS) THEN
        CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF)
      ELSE
        CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF,YDVARBC,YDGOM5,YDODB)
      ENDIF
!J------------------
      IF (LLTLEVOL) THEN
        CALL PPFLUSH
        CALL PPCLOSE
      ENDIF
      LFDBOP=LLFDBOP
      NOUTTYPE=IOUTTYPE
      LTWANA=.FALSE.
    ENDIF

    !*   3.9.2 Post-processing

    IF(LLWRTRA) THEN
      CLCONF(1:1)='T'
      RESTART=CLCONF(1:1)
    ELSEIF(LLMLPP) THEN
      IF(LLWRRE) THEN
        CLCONF(1:1)='F'
        RESTART='R'
      ELSE
        IF(LLSMLPP) THEN
          CLCONF(1:1)='Q'
        ELSE
          CLCONF(1:1)='A'
        ENDIF
        RESTART=CLCONF(1:1)
      ENDIF
    ELSEIF(LLSMLPP) THEN
      IF(LLWRRE) THEN
        CLCONF(1:1)='L'
      ELSE
        CLCONF(1:1)='S'
      ENDIF
      RESTART=CLCONF(1:1)
    ELSEIF(LLWRRE) THEN
      CLCONF(1:1)='R'
      RESTART=CLCONF(1:1)
    ELSE
      CLCONF(1:1)='0'
      RESTART=CLCONF(1:1)
    ENDIF

    ! Finish the current model outputs :
    IF (CLCONF(1:1) /= '0') THEN 
      IF(L_OOPS) THEN
        CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF(1:1)//'00000000')
      ELSE
        CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF(1:1)//'00000000', YDVARBC,YDGOM5,YDODB)
      ENDIF
    ENDIF

    ! Physical fields pre-packing
    LLFPOSPHY=.TRUE.
    LLFPOSXFU=LLRQXFU.OR.(NFPVT0 > 0)
    LLBEFORE=.TRUE.
    IF (LFPPACKING.AND.NSTOP > 0) THEN
      CALL PREGPFPOS(YDGEOMETRY,YDFIELDS%YRSURF,LLBEFORE,LLFPOSPHY,LLFPOSXFU,LLRQCFU)
    ELSEIF(NSTOP > 0) THEN
      CALL GRIDFPOS_SAVEFU(YDGEOMETRY,LLRQCFU,LLRQXFU,KSAVE=1_JPIM)
    ENDIF

    ! Compute output date for FA. For grib the model date is used.
    IF (LARPEGEF) THEN
      IF (L_READ_MODEL_DATE) THEN
        IDTIME=0
      ELSE
        IDTIME=1-N3DINI
      ENDIF
      IF (LXFU) THEN
        CALL SUPPDATE(IDTIME,KEVENTTS=YRXFU%NRAZTS,KDIME=JPFUXT,KFREVENT=NFRRAZ,K1EVENT=YRXFU%N1RAZ,KPPDATE=IDATEF)
      ELSE
        CALL SUPPDATE(KDTIME=IDTIME,KDIME=1,KPPDATE=IDATEF)
      ENDIF
    ENDIF

    !*     3.8.5  Not-lagged Full-post-processing on physics and fluxes
    CALL GRIDFPOS(YDGEOMETRY,YDFIELDS%YRSURF,LLRQCFU,LLRQXFU,.FALSE.,IDATEF,KSTEP=NSTEP)

    ! Prepare input data for post-processing
      CALL GSTATS(30,0)
    IF(L_OOPS) THEN
      CALL PREDYNFPOS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,LLBEFORE,YDFIELDS%YRSPEC,.TRUE.)  !! was SPA3
    ELSE
      CALL PREDYNFPOS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,LLBEFORE,YDFIELDS%YRSPEC)
    ENDIF

    CALL DYNFPOS(YDGEOMETRY,YDFIELDS,NSTEP,IDATEF,KSTEP=NSTEP)

    IF (LARPEGEF) CALL FPWRNCF(KSTEP=NSTEP)

    ! Recover input data after post-processing
    LLBEFORE=.FALSE.
    IF (LFPPACKING.AND.NSTOP > 0) THEN
      CALL PREGPFPOS(YDGEOMETRY,YDFIELDS%YRSURF,LLBEFORE,LLFPOSPHY,LLFPOSXFU,LLRQCFU)
    ELSEIF(NSTOP > 0) THEN
      CALL GRIDFPOS_SAVEFU(YDGEOMETRY,LLRQCFU,LLRQXFU,KSAVE=0_JPIM)
    ENDIF
    IF(L_OOPS) THEN
      CALL PREDYNFPOS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,LLBEFORE,YDFIELDS%YRSPEC,.TRUE.)  !! was SPA3
    ELSE
      CALL PREDYNFPOS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,LLBEFORE,YDFIELDS%YRSPEC)
    ENDIF
      CALL GSTATS(30,1)
    ! Do not re-do the current model outputs
     CLCONF(1:1)= '0'

    IF(LVAREPS) THEN
      ! Re-set accumulated gp fields if VAREPS (the time-step check is inside RESET_ACCFIE_VAREPS)
      CALL RESET_ACCFIE_VAREPS(YDGEOMETRY,YDFIELDS%YRSURF,JSTEP)
    ENDIF

    IF(JSTEP <= NSTOP .AND. NSTOP/=0 .AND. (.NOT. FP_SERV_C001%LFP_SERVER)) THEN
      ! ky: caution: for NSTOP=0, this sequence of STEPO requires that:
      !     - the setup of SI scheme is done in SUDYN.
      !     - GPPCBUF is allocated in SUSC2B if a PC scheme is switched on.
      CLCONF(2:3)='AA'
      CLCONF(4:4)='A'
    ELSE
      CLCONF(2:4)='000'
    ENDIF
    CLCONF(5:6)='00'

    !*   3.9.3 Comparison to observations when LLOBSC1 or LOBSREF.

    IF(LLOBSC1.OR.LOBSREF) THEN
      LLSLOT   = .FALSE.
      CALL CHKOBTIM(YDGEOMETRY,LLSLOT,IACTIM)
      IF(LLSLOT) THEN
        YECVAR%NTSLOTNO = YECVAR%NTSLOTNOS
        CLCONF(2:3)='AA'
        CLCONF(6:6)='V'
      ENDIF
    ENDIF

    IF((JSTEP < NSTOP) .AND. (.NOT. FP_SERV_C001%LFP_SERVER))THEN
      CLCONF(7:8)='AA'
      IF (NSITER == 0) THEN
        CLCONF(9:9)='A'
      ELSEIF (NSITER > 0) THEN
        IF (LRHDI_LASTITERPC) THEN
          CLCONF(9:9)='I' ! no horizontal diffusion
        ELSE
          CLCONF(9:9)='A'
        ENDIF
      ELSEIF(NSITER < 0) THEN
        CALL ABOR1('NEGATIVE NSITER NOT ALLOWED')
      ENDIF
    ELSE
      CLCONF(7:9)='000'
    ENDIF

    IF (LR2D) CLCONF(2:9)='AAA00AAA'
    IF (CLCONF=='T00000000') CLCONF(2:4)='AAA'

    NCURRENT_ITER=0
!J---for OOPS Testiong---
    IF (CLCONF/='000000000') THEN
      IF(L_OOPS) THEN
        CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF)
      ELSE
        CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF, YDVARBC,YDGOM5,YDODB)
      ENDIF
    ENDIF
!J----------------------

  ELSE

    !*   3.10  Ordinary time step (predictor if PC scheme).

    !*   3.10.1 fic HIST

    IF (NCONF == 601.AND. LLMLPP .AND. LLWRTRA) THEN
      CLCONF(1:9)='A00000000'
      RESTART=CLCONF(1:1)
      IF(L_OOPS) THEN
        CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF)
      ELSE
        CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF, YDVARBC,YDGOM5,YDODB)
      ENDIF
    ENDIF

    !*   3.10.2 Traj will be written first

    IF(LLWRTRA) THEN
      CLCONF(1:1)='T'
      RESTART=CLCONF(1:1)
    ELSEIF(LLMLPP) THEN
      IF(LLWRRE) THEN
        CLCONF(1:1)='F'
        RESTART='R'
      ELSE
        IF(LLSMLPP) THEN
          CLCONF(1:1)='Q'
        ELSE
          CLCONF(1:1)='A'
        ENDIF
        RESTART=CLCONF(1:1)
      ENDIF
    ELSEIF(LLSMLPP) THEN
      IF(LLWRRE) THEN
        CLCONF(1:1)='L'
      ELSE
        CLCONF(1:1)='S'
      ENDIF
      RESTART=CLCONF(1:1)
    ELSEIF(LLWRRE) THEN
      CLCONF(1:1)='R'
      RESTART=CLCONF(1:1)
    ELSE
      CLCONF(1:1)='0'
      RESTART=CLCONF(1:1)
    ENDIF

    IF (FP_SERV_C001%LFP_SERVER) THEN
      CLCONF (2:9) = '00000000'
    ELSE
      IF(JSTEP < NSTOP.OR.(JSTEP == NSTOP.AND.LLCOLA)) THEN
        ! ky: caution: for NSTOP=0, this sequence of STEPO requires that:
        !     - the setup of SI scheme is done in SUDYN.
        !     - GPPCBUF is allocated in SUSC2B if a PC scheme is switched on.
        CLCONF(2:3)='AA'
        CLCONF(4:4)='A'
      ELSE
        IF ((LLOBSC1.OR.LOBSREF).AND.(JSTEP /= NSTOP)) THEN
          CLCONF(2:3)='AA'
        ELSE
          CLCONF(2:3)='00'
        ENDIF
        CLCONF(4:4)='0'
      ENDIF

      CLCONF(5:6)='00'

      !*   3.10.3 Comparison to observations when LLOBSC1 or LOBSREF.

      IF(LLOBSC1.OR.LOBSREF) THEN
        LLSLOT   = .FALSE.
        CALL CHKOBTIM(YDGEOMETRY,LLSLOT,IACTIM)
        IF(LLSLOT) THEN
          YECVAR%NTSLOTNO = YECVAR%NTSLOTNOS
          CLCONF(2:3)='AA'
          CLCONF(6:6)='V'
        ENDIF
      ENDIF

      IF(JSTEP < NSTOP)THEN
        CLCONF(7:8)='AA'
        IF (NSITER == 0) THEN
          CLCONF(9:9)='A'
        ELSEIF (NSITER > 0) THEN
          IF (LRHDI_LASTITERPC) THEN
            CLCONF(9:9)='I' ! no horizontal diffusion
          ELSE
            CLCONF(9:9)='A'
          ENDIF
        ELSEIF(NSITER < 0) THEN
          CALL ABOR1('NEGATIVE NSITER NOT ALLOWED')
        ENDIF
      ELSE
        CLCONF(7:9)='000'
      ENDIF

      IF((NCONF == 1.OR.NCONF == 302) .AND. JSTEP == NSTOP .AND. LWRTCFOU) THEN
        CLCONF(1:1)='W'
        RESTART=CLCONF(1:1)
      ENDIF
      IF (CLCONF=='T00000000') CLCONF(2:4)='AAA'

      IF(LPC_FULL)CALL SETUP_PH9_PRED(YT0,YT9,YPH9)

    ENDIF


    NCURRENT_ITER=0

!J---for OOPS Testiong---
    IF (CLCONF/='000000000')THEN
      IF(L_OOPS) THEN
        CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF)
      ELSE
        CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF, YDVARBC,YDGOM5,YDODB)
      ENDIF
    ENDIF
!J-------------------------

  ENDIF ! pp or ordinary (predictor) timestep

  !       3.11    Corrector step

  IF( (JSTEP < NSTOP .AND. NSITER > 0).AND.&
   & .NOT.(LSMSSIG .AND. LLSTOP .AND. LLSTRC) ) THEN

    ! ITERATION STEP

    CALL SETUP_PH9_CORR(YT0,YT9,YPH9)

    DO JSITER=1,NSITER-1

      NCURRENT_ITER=JSITER

      IF (LRHDI_LASTITERPC) THEN
        CLCONF(1:9)='0AAA00AAI' ! no horizontal diffusion
        RESTART=CLCONF(1:1)
      ELSE
        CLCONF(1:9)='0AAA00AAA'
        RESTART=CLCONF(1:1)
      ENDIF

      IF(LLSPNRM) THEN
        WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP CNT4 (CORRECTOR) '',I4)')JSTEP
        WRITE(NULOUT,'(A,I4)') ' Corrector step number ',NCURRENT_ITER
        IF(L_OOPS) THEN
          CALL SPNORM(YDGEOMETRY,YDSPEC)
        ELSE
          CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)
        ENDIF
      ENDIF
      IF(L_OOPS) THEN
        CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF)
      ELSE
        CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF, YDVARBC,YDGOM5,YDODB)
      ENDIF

    ENDDO

    ! LAST STEP

    NCURRENT_ITER=NSITER

    CLCONF(1:9)='0AAA00AAA'
    RESTART=CLCONF(1:1)

    IF(LLSPNRM) THEN
      WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP CNT4 (CORRECTOR) '',I4)')JSTEP
      WRITE(NULOUT,'(A,I4)') ' Last corrector step number ',NCURRENT_ITER
      CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)
    ENDIF
    IF(L_OOPS) THEN
      CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF)
    ELSE
      CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF, YDVARBC,YDGOM5,YDODB)
    ENDIF

  ENDIF ! PC corrector timestep

  !*     3.12  MODERR

  IF (LSTATMERR.AND.CLCONF(4:4)/='0') CALL SAVE_MERR_TEND(YDGEOMETRY,YDGFL,YDFIELDS%YRSPEC,JSTEP)

  IF (LMODERR.AND.NTYPE_MODERR==2) CALL ADD_MODERR_TL(YDGEOMETRY,YDFIELDS,SPMODERR,GPMODERR,NSTEP)

  !*     3.14   Lagged Full-post-processing on physics and fluxes

  IF (LLPLPP) THEN
    IF (LAGPHY .AND. (NSTOP > 0) .AND. LEPHYS) THEN
      CALL GSTATS(17,0)
      CALL GRIDFPOS(YDGEOMETRY,YDFIELDS%YRSURF,LLRQCFU,LLRQXFU,.TRUE.,IDATEF,KSTEP=NSTEP)
      IF (LARPEGEF) CALL FPWRNCF(KSTEP=NSTEP)
      CALL GSTATS(17,1)
    ENDIF
  ENDIF

  !*       3.15   Signal SMS event for completion of post_processing

  IF((LLPLPP .OR. LLMLPP) .AND. IO_SERV_C001%NPROC_IO == 0) THEN
    ! Flush Grib I/Os
    IF (.NOT.LARPEGEF) THEN
      CALL GRIBIOFLUSH
    ENDIF
    ! Post signal of pp event
    CALL SIGPOST(ITIME)
  ENDIF

  !*    3.16  Write accumulated fluxes for OASIS2
  !*          In the case of inline NEMO coupling skip this step.

  IF(NFRCO /= 0 .AND. .NOT.LNEMOCOUP) THEN
    IF((MOD(NSTEP+1,NFRCO) == 0).AND.(NSTEP < NSTOP)) THEN
      IF(LMCC04) THEN
        IF (NOACOMM == 5) THEN
#ifdef WITH_OASIS
          CALL PUTOASIS3(NSTEP)
#endif
        ELSE
          CALL WRCOE(YDGEOMETRY)
        ENDIF
      ENDIF
    ENDIF
  ENDIF

  LLWRRE = .FALSE.
  IF (LSMSSIG .AND. LLSTOP .AND. LLSTRC) THEN
    IF(MYPROC == 1) THEN
      ! CALL SYSTEM('smsrestart NSTEP')
      WRITE(CLCOMMAND,'(A,I6)') 'smsrestart ',NSTEP
      CALL SYSTEM(CLCOMMAND)
    ENDIF
    EXIT
  ENDIF

  !*     3.17  Set switch to write restart files and if coupled with WAM
  !*           delay writing until WAM has been called.

  IF (JSTEP  <  NSTOP) THEN
    IF (LWCOU) THEN
      IF ( .NOT. LLWRRC ) LLWRRC = IRESTS((JSTEP+1)/NFRRES)  ==  1&
       & .AND. MOD(JSTEP+1,NFRRES)  ==  0  
    ELSE
      LLWRRE  =  IRESTS((JSTEP+1)/NFRRES)  ==  1.AND.&
       & MOD(JSTEP+1,NFRRES)  ==  0.OR. LLWRRC  
      LLWRRC = .FALSE.
    ENDIF
  ENDIF

  !*     3.18  Check for incoming signals.
  !      for ocean-atmosphere runs, this is handled by oasis

  IF(LSMSSIG.AND.(NCONF == 1.OR.NCONF == 302).AND.(.NOT.LMCC04)) THEN
    CALL SIGCHECK(LLSTOP,LLWRRC)
    IF ((LLSTOP.OR.LLWRRC) .AND. MYPROC == 1 ) THEN
      WRITE(NULOUT,*)" CNT4 - SIGNALS: JSTEP=",JSTEP," NFRRES=",&
       & NFRRES, " LLSTOP=", LLSTOP, " LLWRRC=", LLWRRC  
    ENDIF
    IF (.NOT.LWCOU .AND. LLWRRC) THEN
      LLWRRE = .TRUE.
      LLWRRC = .FALSE.
    ENDIF
  ENDIF

  !*     3.19  Call the wave coupling

  IF (LLWVTIME) THEN
    IF(NSTEP > 0.AND.LWCOU) CALL GSTATS(38,0)
    LLWRRW = LWCOU .AND.(LLSTOP .OR. LLWRRC)
    CALL WVCOUPLE(YDGEOMETRY,YDFIELDS%YRSURF,TSTEP,NSTOP,NSTPW,LLSTOP,LLWRRW)
    IF (LWCOU .AND. LLWRRW) THEN
      LLWRRE = .TRUE.
      LLWRRC = .FALSE.
    ENDIF
    LLWRRW =  .FALSE.
    IF(NSTEP > 0.AND.LWCOU) CALL GSTATS(38,1)
  ENDIF

  !*     3.20  Coupling to NEMO

#ifdef WITH_NEMO
  IF(NFRCO /= 0 .AND. LNEMOCOUP .AND. LMCC04) THEN
    CALL GSTATS(32,0)
    ! Coupling to NEMO except at timestep NSTAR2 
    ! where we reset the fluxes to zero to avoid 
    ! double counting
    IF(NSTEP == NSTAR2) THEN
      CALL SUGCO0

      IF (LWCOU) THEN
        CALL UPDNEMOSTRESS
      ENDIF
    ELSEIF(MOD(NSTEP,NFRCO) == 0) THEN
      IF (LWCOU) THEN
        CALL UPDNEMOFIELDS(LWSTOKES)
        CALL UPDNEMOSTRESS
      ENDIF
      CALL COUPLNEMO(YDGEM,NSTEP)
    ENDIF
    CALL GSTATS(32,1)
  ENDIF
#endif

  CALL USER_CLOCK(PTOTAL_CP=ZT2)

  CALL LOGDIS(NSTEP,ZMDLTIME,ZT1,ZT2,LLTIMER,LLDATER)

  !*     3.22  Diagnostics on physical tendencies

  IF (GCHETN%LFREQD) THEN
    CALL WRITECHET(NSTEP)
  ENDIF


  !* Send close signal to IO server tasks

  IF (IO_SERV_C001%LSENTFLD) THEN
    CALL IO_SERV_SYNC (IO_SERV_C001, NIO_SERV_HDR_TYPE_CLO, 'close')
    IO_SERV_C001%LSENTFLD = .FALSE.
  ENDIF

  IF (FP_SERV_C001%LSENTFLD) THEN
    CALL FP_SERV_SYNC (FP_SERV_C001, NFP_SERV_SYN_TYPE_CLO, 'close')
    FP_SERV_C001%LSENTFLD = .FALSE.
  ENDIF

  !* 

  IF (LLELSRW .AND. IO_SERV_C001%LIO_SERV_RD) THEN
    IF (LLSWAP .OR. (NSTEP == 0)) THEN
      CALL ERLBC_POST_REQ(YDGEOMETRY,YDGFL,YDGFL5)
    ENDIF
  ENDIF

  IF (.NOT. FP_SERV_C001%LFP_SERVER) THEN
    JSTEP = JSTEP + 1
  ENDIF

ENDDO        ! End of main loop over time steps (JSTEP)

IF (FP_SERV_C001%LFP_CLIENT) THEN
  CALL FP_SERV_SYNC (FP_SERV_C001, NFP_SERV_SYN_TYPE_STO, 'exit', LDSTOP=.FALSE.)
ENDIF


!      ----------------------------------------------------------------

!*    4.       Miscellaneous.
!              --------------

IF (LIFSMIN.AND.LTRAJGP.AND.LTRAJHR.AND.LTRAJSAVE) THEN
  LLASTRAJ=.TRUE.
  CALL READ_TRAJECTORY(YDGEOMETRY,YDFIELDS,YDMTRAJ,NSTAR2,LLASTRAJ,LREADGPTRAJ)
ENDIF

IF ( ((LLOBSC1.AND.LOBS) .OR. (((&
   & NCONF == 131).AND.LOBSREF) .AND.&
   & .NOT.(LOBSREF.AND.L131TL.AND.LOBSTL) ) )     ) THEN  
  CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
  ZCT=ZCT-RSTART
  ZVT=ZVT-RVSTART
  ZWT=ZWT-RTIMEF
  RSTART=RSTART+ZCT
  RVSTART=RVSTART+ZVT
  RTIMEF=RTIMEF+ZWT
  WRITE(NULOUT,'('' NSTEP ='',I6,'' OBSV    '',A9,3F8.3)')&
   & NSTEP,CLCONF,ZVT,ZCT,ZWT  
  IF(LLOBSC1) CALL DEALMOD
  CALL OBSV(YDVARBC,YDGOM5,YDODB,'DI')
  CALL UPDOBS(1)
ENDIF

IF (LFINDVSEP) THEN
  WRITE(NULOUT,'('' COMPUTED VALUE OF NVSEPC IS'',I4)') NVSEPC
  WRITE(NULOUT,'('' COMPUTED VALUE OF NVSEPL IS'',I4)') NVSEPL
ENDIF
LFINDVSEP=.FALSE.

CALL GSTATS(1,1)

IF (.NOT.LLSTOP) THEN
  RESTART=CLCONF(1:1)
ENDIF

! Finalize NEMO and close NEMO files.

#ifdef WITH_NEMO
IF (LMCC04.AND.LNEMOCOUP) CALL NEMOGCMCOUP_FINAL
#endif

!      ----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CNT4',1,ZHOOK_HANDLE)
END SUBROUTINE CNT4
