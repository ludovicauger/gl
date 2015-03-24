SUBROUTINE SU0PHY(KULOUT)

!**** *SU0PHY*   - Initialize common YOxPHY controlling physics

!     Purpose.
!     --------
!           Initialize YOxPHY, the common that includes the
!           basic switches for the physics of the model.

!**   Interface.
!     ----------
!        *CALL* *SU0PHY(...) from SU0YOMA

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!        or

!        Documentation ARPEGE (depending on which physics will be used)

!     Author.
!     -------
!      J.-J. Morcrette                    *ECMWF*
!      J.-F. Geleyn for the ARPEGE rewriting.
!      Original : 91-11-12

!     Modifications.
!     --------------
!      Modified by E. Bazile      : 2003-02-13 LFPCOR
!      Modified by E. Bazile      : 2003-02-18 LNOIAS
!      Modified by M. Janiskova : 2003-05 set-up for ECMWF stat.cloud scheme
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      P. Viterbo   ECMWF   03-12-2004  Include user-defined RTHRFRTI
!      Modified by Y Seity      : 2004-11-16 For AROME setup, default values
!          for namarphy keys,read namarphy, switch off arp/ald physics keys
!      Modified by R. Brozkova : 2004-11 modifs for Xu-Randall cloud. scheme
!      P. Marquet and F. Bouyssel : 2004-08-18 (Lopez)
!      G. Hello : 2005-04-25 Lground initialization (surfex and arome)
!      Y. Seity : 2005-09-25 LRDUST, LORILAM and LUSECHEM initialisation for AROME
!      T. Kovacic : 2006-03-17 LPHCDPI, NPHY, LBUFLUX; for DDH and BUDGET
!      Modified by F. Bouyssel  : 2005-01-25 Change default of LNSMLIS
!      D.Salmond     22-Nov-2005 Mods for coarser/finer physics
!      P. Lopez      14-02-2006  Added switch LTRACLNPH for including
!                                tracers in linearized physics
!      R.Brozkova : pre ALARO 0 modset: mixing lengths computation
!      Modified by GMGEC/EAC   : 2006-03 list of modif.
!                   and new cloud model : 2006-03-03
!      Modified by E. Bazile    : 2006-04-11 Add LPBLE in case of LECT
!      Modified by E. Bazile    : 2006-04-20 Add LADJCLD,LCVPPKF, LECTFL
!      JF. Gueremy : LZ0HSREL initialised (used in ACHMT)
!      Modified by F. Bouyssel  : 2006-10-30 Add LAUTONEB, LSSD
!      Modified by F. Vana     : 2006-01-30 LPTKE
!      Modifed by D. Banciu    : 2006-08-31 LND2DIFF
!      M. Bellus : 28-Sep-2006 ALARO-0 phasing: L3MT,LCVPRO,LCDDPRO,LSCMF,
!                  LVOIGT,LVFULL,LPIL,LPHSPSH,LSMROT,LSMNIMBT,LSMTPS,
!                  L1DRHCRI,LGWRHCRI,NSMTBOT,NSMDNEB,NPRAG,NPRAC,NPRRI,
!                  LSTRAPRO,LNEWSTAT ; removed duplicity in LPBLE
!      JJMorcrette 20060721 MODIS albedo
!      G. Balsamo  20070115 New Hydrology (Van Genuchten+Orog. runoff)
!      M. Drusch   20070925 Wave model re-initialization
!      R. Brozkova: 20070219   : Cleaning cond./evap. switches.
!      E. Bazile :  20070510   : New logical LNEBECT, LEDMF
!      Modified by A.Alias : 2007/03 LMLH/LNODIFQC added
!                              P. Marquet : ACNEBR,ACDIFUS
!      R. El Khatib: 31-Aug-2007 Initialise uninitialised variable
!      Modified by P. Tulet    : add LRCO2
!      E. Bazile : 20080221    : New logical LCVGQKF
!      Y. Seity: 10-02-2008 Put LSOLV and LFGEL T for AROME Assim with LAROME T
!      S. Malardel : Feb 2008 add switch for MFSHAL in NAMARPHY/YOMARPHY
!      F. Bouyssel : Mars 2008 add LACDIFUS
!      Modified by A.Alias : 2008/04 Printing LZ0HSREL added
!      F. Bouyssel : May 2008 add LFLUSO, LFLCHCE, LFLWEG, NITERFL
!      F. Bouyssel : June 2008 add LO3FL
!      Y. Bouteloup : Juil 2008 add LECSHAL and LECDEEP
!      F. Bouyssel : Sept 2008 remove LFLCHCE, LFLWEG
!      F. Bouyssel : Oct 2008 removal of abort linked with ozone
!      D. Banciu   : Oct 2008 Additional checking for LENTCH
!      M. Janiskova: 2008-05-01 switches for new TL/AD lw radiation
!      S. Boussetta/G.Balsamo May 2009 Add variable LAI
!      C. Wittmann : 2009-03 add LACPANMX
!      E. Bazile   : July 2009 Switch for 2 microphysics
!      JF. Gueremy  : Aug 2009 New logical LNCVPGY,LDIFCEP,LSQRML
!      M. Leutbecher: 20081009 clipping of humidity at initial time (LECLIP*T0 )
!      I. Bastak Duran, F. Vana : 12-Oct-2009 p/eTKE switches update
!      K. Yessad (Jan 2010): remove useless variables.
!      I. Bastak Duran, F. Vana : 22-Feb-2011 TOUCANS switches update
!      P. Marguinaud : 29-Jun-2010 Add KSURFEXCTL flag (disable SURFEX surface scheme)
!      S. Boussetta/G.Balsamo Nov 2010 Add CTESSEL and RLAIINT
!      Y. Bouteloup  : 4-jan-2011 Add LEDKF
!      A. Alias  (Feb 2011) : test on LSFXLSM and LMSE use
!      M. Mokhtari (Feb 2011): add the key LMDUST
!      I. Bastak Duran, F. Vana : 15-Mar-2011 TOUCANS switches update
!      F. Bouyssel : Dec 2010 Modification of LADJCLD default
!      Y. Bouteloup : Feb 2011 add LRMU0M
!      Y. Boutelooup 01/04/2001 : NCALLRAD no call to radiation scheme at last time step
!      O.Riviere June 2011: New options for MF simplified physics
!      N.Semane+P.Bechtold 04-10-2012 LREASUR RESET TO .TRUE. FOR LAQUA
!      JF. Gueremy : Nov 2011 Dry Conv. Adj. (LAJUCV)
!      R. El Khatib : 01-Mar-2012 LFPSPEC => NFPOS
!      I. Bastak Duran, F. Vana : 26-Jan-2012 : LCOEFK_RIM for Ri_moist/Ri_s1
!      R. Brozkova 02/2012      : options for microphysics and cloudiness.
!      R. El Khatib : 26-Jul-2012 NFPOS==927 replaced by NFPOS/10==92
!      JJMorcrette 20110726 AEROU9
!      E. Bazile 12/2012      : LGLACIERS for soil inertia of ice cap.
!      F. Vana  15-Mar-2013  Removed NEPHYS_PCFULL, fix for lin. phys used in c001.
!      2013-11, J. Masek: Introduction of ACRANEB2 scheme.
!      Y. Bouteloup 28-11-2013 LEFB for EFB parameterization
!      Y. Bouteloup (January 2014) : change initialization of LEDKFI from .TRUE. to .FALSE.
!      M. Janiskova : May 2013 Set-up for ECMWF simplified surface scheme
!      K. Yessad (July 2013): move YOMRCOEF setup in SU0PHY (formerly in SUDIM2).
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      JJMorcrette 20130709 AEROU17
!      F. Vana & M. Kharoutdinov 09-Feb-2015: Setup for super-parametrization scheme.
!      A. Agusti-Panareda   09-08-2013  Add LBFASCO2 flag for GPP/REC flux adjustment
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMPHY   , ONLY : NBITER   ,NOIR     ,NDPSFI   ,NPHYREP  ,NRAUTOEV ,&
 & LMPHYS   ,LREASUR  ,&
 & LCAPE    ,LCVGQD   ,LCVGQM   ,LCONDWT  ,LCVPP    ,LCVDD    ,&
 & LNEIGE   ,LRNUMX   ,LCLSATUR ,LCVRA    ,LGWD     ,&
 & LGWDC    ,LHMTO    ,LNEBCO   ,LNEBN    ,LNEBR    ,LQXRTGH  ,LHUCN    ,LACPANMX,&
 & LOZONE   ,LRAY     ,LRAYFM   ,LRAYFM15 ,LRMU0M   ,&
 & LRRMES   ,LSFHYD   ,LSNV     ,LSOLV    ,LFGEL    ,&
 & LSLC     ,LRRGUST  ,LRELAXW  ,&
 & LAEROSEA ,LAEROLAN ,LAEROSOO ,LAERODES ,LAEROVOL ,LAEROSUL ,LRELAXT  ,&
 & LO3ABC   ,LO3FL    ,LECSHAL  ,LECDEEP  ,LSTRA    ,LSTRAS   ,LTHERMO  ,LVDIF    ,&
 & LRAYLU   ,LREWS    ,LRPROX   ,LRMIX    ,LRSTAB   ,LRSTAER  ,&
 & LRAYPL   ,LCVLIS   ,LCVCAS   ,LVGSN    ,&
 & LNEBNXR  ,LFPCOR   ,LNOIAS   ,CGMIXLEN ,LPRGML   ,LGLT     ,&
 & LNEWD    ,LRTPP    ,LRTDL    ,LDIFCONS ,LECT     ,LEFB     ,&
 & LECTQ1   ,LECTREP  ,LCVPGY   ,LPROCLD  ,LEVAPP   ,LCOLLEC  ,&
 & LPTKE    ,L3MT     ,LGPCMT   ,&
 & LCVPRO   ,LCDDPRO  ,LENTCH   ,LCDDEVPRO,&
 & LSCMF    ,LVOIGT   ,LVFULL   ,LPHCDPI  ,&
 & NPHY     ,JPHYEC   ,JPHYMF   ,JPHYARO  ,JPBP002  ,LAJUCV   ,&
 & LPBLE    ,LNEBGR   ,LNEBGY   ,LCVRAV3  ,LZ0HSREL ,LBLVAR   ,&
 & LADJCLD  ,LSSD     ,LCVPPKF  ,LEDKF    ,LEDKFI   ,LECTFL , LECTFL0, &
 & LPHSPSH  ,LSMNIMBT ,LSMGCDEV ,LXRCDEV  ,LRKCDEV  ,LRCVOTT  ,NDIFFNEB ,&
 & LSMTPS   ,NSMTBOT  ,LNEBCV   ,LNEBINS  ,NIMELIT  ,NTHRAYFR, NRAY     ,&
 & NSMDNEB  ,NPRAC    ,NPRRI    ,LSTRAPRO, LNEWSTAT,&
 & LNEBECT  ,LMLH     ,LNODIFQC ,LCVGQKF , LACDIFUS,&
 & LFLUSO   ,NITERFL  ,LCOEFKTKE,LCOEFK_QNSE,LAFGD_A,&
 & LDIFCEXP ,LSQRML   ,LNCVPGY  ,L2MICRO  ,LCVGQP   ,LSMOOTHMELT,&
 & LCOEFK_CCH02A      ,LCOEFK_TOMS, LCOEFK_THS1,NCALLRAD ,&
 & LSMITH_CDEV        ,LNEB_FP  ,LGLACIERS,&
 & LSEDSTA  ,LSEDLAG  ,LSEDCL   ,LFSVAR   ,LFSFIX , LA0MPS ,LARPMPS  ,&
 & LCOEFK_RIM         ,LCOEFK_SCC,LCOEFK_PL
USE YOMARPHY , ONLY : LMPA    ,LMICRO   ,LTURB    ,&
 & LMSE  ,LKFBCONV ,LKFBD    ,LKFBS ,LMFSHAL    ,LUSECHEM ,&
 & LINITCHEM, LINITDUST, LINITORILAM, &
 & LORILAM  ,LRDUST, LRDEPOS, LRCO2, LBUFLUX ,CCOUPLING, &
 & LSURFEX_CRITICAL, LSURFEX_KFROM, NSURFEX_ITER, LMDUST
USE YOMMSE   , ONLY : NSURFEXCTL, NSURFEXCTLMAX
USE YOEPHY   , ONLY : YREPHY
USE YOEWCOU  , ONLY : YREWCOU
USE YOECLDP  , ONLY : YRECLDP
USE YOPHLC   , ONLY : YRPHLC
USE YOMCT0   , ONLY : LECMWF    ,NCONF    ,LR3D     ,LR2D     ,&
 & LRETCFOU ,LWRTCFOU, LAROME,NFPOS,LSCREEN,LSFXLSM ,LSLPHY
USE YOMVRTL  , ONLY : L131TL
USE YOPHNC   , ONLY : YRPHNC
USE YOEPHLI  , ONLY : YREPHLI
USE YOMNCL   , ONLY : YRNCL
USE YOELWRAD , ONLY : YRELWRAD
USE YOEGWDWMS, ONLY : YREGWDWMS
USE YOMSRFTLAD, ONLY : YRSRFTLAD
USE YOMVAR   , ONLY : LREPRO4DVAR
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS   ,LTRAJPST ,  LPROCLDTL, &
 & LSMOOTHD ,LSMOOTHA ,LSMOOTHB ,LCVRASP  ,LGWDSPNL,  LSTRASPN,&
 & LGWDSP   ,LRAYSP   ,LSTRASP  ,LVDIFSP  ,LVDIFSPNL, LRRMESSP,&
 & LCLOUDS  ,RHCRIT1S ,RHCRIT2S, LMICROTL , LCVRASBM,&
 & TADJ, LCONSENTH,LAPPROXCONV, LMELTTL,LMELTNL,LTRAJRAIN,LTRAJCOND,&
 & LNEBCVPPKF, DELTAH, LCOLLECTL, LEVAPTL, RMINEVP, LSMOOTHEVP,&
 & RMODULQCPROG, LIGELREPRO
USE YOMRCOEF , ONLY : YRRCOEF
USE YOMDYNA  , ONLY : LGWADV, L3DTURB
USE YOMDYNCORE,ONLY : LAQUA, LHELDSUAREZ
USE YOMCOAPHY, ONLY : YRCOAPHY
USE YOM_YGFL , ONLY : YGFL
USE CRMDIMS  , ONLY : crmbufsize

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IERR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "suscm.intfb.h"

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), POINTER :: NLWFR, NLOOPLW, NCO2CLIMYY1, NCO2CLIMYY2, &
 & NCO2CLIMN1, NCO2CLIMN2, NCO2CLIMFRQ, NSTPW, NPRACCL, NPHYINT

LOGICAL, POINTER :: LWLCLHR, LOPTLWPR, LETRAJP, LETRAJPT, LERADI2, LERADS2, &
 & LERADSW2, LERADLW2, LERADN2, LERADFL2, LEDCLD2, LENCLD2, LEVAPLS2, &
 & LEVDIF2, LEGWDG2, LECUMF2, LECOND2, LEGWWMS2, LEQNGT2, LESURF2, &
 & LEKPERT, LEKPERTS, LENOPERT, LTRACLNPH, LEPHYS, LECOND, LECUMF, LEDCLD, &
 & LEEVAP, LEGWDG, LEOZOC, LEQNGT, LERADI, LERADS, LESICE, LESURF, LEGWWMS, &
 & LEVDIF, LE4ALB, LEVGEN, LESSRO, LELAIV, LESN09, LECTESSEL, LEAGS, LEFLAKE, &
 & LEPCLD, LAGPHY, LEO3CH, LO3CH_OLDVER, LO3CH_BMS, LECO2DIU, LNEEONLINE, LBFASCO2, LWCOU, LWCOU2W, &
 & LWCUR, LWSTOKES, LBUD23, LBUDCYCLE, LEMETHOX, LERAIN, LVDFTRAC, LMFTRAC, & 
 & LMFSCAV, LEOCWA, LEOCCO, LEOCML, LEOCLAKE, LEOBC, LEOBCICE, LEOLAKESST, &
 & LOCMLTKE, LEOCSA, LEOCLA, LECURR, LESMOSS, LEMWAVE, &
 & LECLIPQT0, LECLIPCLDT0, LDUCTDIA, LEGBRAD, LERAINGG, LESMOS, INVML, &
 & LSPHLC, LVDFLC, LSDRLC, LZMCON, LKEXP, LVDFDS, LSDRDS, LREGWWMS, LREGSF, &
 & LNCLIN, LREGCL, LRCOEF, LTLADDIA, LGLOBRAD, LSPCRM

REAL(KIND=JPRB), POINTER :: RLAIINT, RSOUTW, RNORTW, RDEGREW, RTHRFRTI, &
 & RCLDTOPP, RNORTHML, RSOUTHML, REASTML, RWESTML, ALPHA, AH0, USTARL, USTARS, &
 & ALANDZ0, ASEAZ0

#include "namtrajp.nam.h"
#include "namphy.nam.h"
#include "namarphy.nam.h"
#include "naephy.nam.h"
#include "naphlc.nam.h"
#include "namsimphl.nam.h"
#include "namrcoef.nam.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU0PHY',0,ZHOOK_HANDLE)
ASSOCIATE(NG3SR=>YRRCOEF%NG3SR, NGMTR=>YRRCOEF%NGMTR, NLATRD=>YRRCOEF%NLATRD, &
 & NLATWR=>YRRCOEF%NLATWR, &
 & LWFRSTIME=>YREWCOU%LWFRSTIME, LWFLUX=>YREWCOU%LWFLUX, &
 & NADV_WAVE=>YREWCOU%NADV_WAVE, &
 & LUVPOUT=>YGFL%LUVPOUT, LAEROUT=>YGFL%LAEROUT, NAEROUT=>YGFL%NAEROUT, &
 & NNOGW=>YGFL%NNOGW, NUVP=>YGFL%NUVP)

! Associate pointers for variables in namelist NAMTRAJP
LETRAJP         => YRPHNC%LETRAJP
LETRAJPT        => YRPHNC%LETRAJPT
NLWFR           => YRELWRAD%NLWFR
NLOOPLW         => YRELWRAD%NLOOPLW
LERADI2         => YRPHNC%LERADI2
LERADS2         => YRPHNC%LERADS2
LERADSW2        => YRPHNC%LERADSW2
LERADLW2        => YRPHNC%LERADLW2
LERADN2         => YRPHNC%LERADN2
LERADFL2        => YRPHNC%LERADFL2
LOPTLWPR        => YRELWRAD%LOPTLWPR
LWLCLHR         => YRELWRAD%LWLCLHR
LEDCLD2         => YRPHNC%LEDCLD2
LENCLD2         => YRPHNC%LENCLD2
LEVAPLS2        => YRPHNC%LEVAPLS2
LEVDIF2         => YRPHNC%LEVDIF2
LEGWDG2         => YRPHNC%LEGWDG2
LECUMF2         => YRPHNC%LECUMF2
LECOND2         => YRPHNC%LECOND2
LEGWWMS2        => YRPHNC%LEGWWMS2
LREGWWMS        => YREGWDWMS%LREGWWMS
LEQNGT2         => YRPHNC%LEQNGT2
LESURF2         => YRPHNC%LESURF2
LREGSF          => YRSRFTLAD%LREGSF
LEKPERT         => YRPHNC%LEKPERT
LEKPERTS        => YRPHNC%LEKPERTS
LENOPERT        => YREPHLI%LENOPERT
LNCLIN          => YRNCL%LNCLIN
LREGCL          => YRNCL%LREGCL
LTRACLNPH       => YRPHNC%LTRACLNPH


! Associate pointers for variables in namelist NAEPHY
LEPHYS          => YREPHY%LEPHYS
LECOND          => YREPHY%LECOND
LECUMF          => YREPHY%LECUMF
LEDCLD          => YREPHY%LEDCLD
LEEVAP          => YREPHY%LEEVAP
LEGWDG          => YREPHY%LEGWDG
LEOZOC          => YREPHY%LEOZOC
LEQNGT          => YREPHY%LEQNGT
LERADI          => YREPHY%LERADI
LERADS          => YREPHY%LERADS
LESICE          => YREPHY%LESICE
LESURF          => YREPHY%LESURF
LEGWWMS         => YREPHY%LEGWWMS
LEVDIF          => YREPHY%LEVDIF
LE4ALB          => YREPHY%LE4ALB
LEVGEN          => YREPHY%LEVGEN
LESSRO          => YREPHY%LESSRO
LELAIV          => YREPHY%LELAIV
LESN09          => YREPHY%LESN09
LECTESSEL       => YREPHY%LECTESSEL
LEAGS           => YREPHY%LEAGS
RLAIINT         => YREPHY%RLAIINT
LEFLAKE         => YREPHY%LEFLAKE
LEPCLD          => YREPHY%LEPCLD
LAGPHY          => YREPHY%LAGPHY
LEO3CH          => YREPHY%LEO3CH
LO3CH_OLDVER    => YREPHY%LO3CH_OLDVER
LO3CH_BMS       => YREPHY%LO3CH_BMS
LECO2DIU        => YREPHY%LECO2DIU
LNEEONLINE      => YREPHY%LNEEONLINE
LBFASCO2        => YREPHY%LBFASCO2
NCO2CLIMYY1     => YREPHY%NCO2CLIMYY1
NCO2CLIMYY2     => YREPHY%NCO2CLIMYY2
NCO2CLIMN1      => YREPHY%NCO2CLIMN1
NCO2CLIMN2      => YREPHY%NCO2CLIMN2
NCO2CLIMFRQ     => YREPHY%NCO2CLIMFRQ
LWCOU           => YREWCOU%LWCOU
LWCOU2W         => YREWCOU%LWCOU2W
LWCUR           => YREWCOU%LWCUR
LWSTOKES        => YREWCOU%LWSTOKES
LBUD23          => YREPHY%LBUD23
LBUDCYCLE       => YREPHY%LBUDCYCLE
LEMETHOX        => YREPHY%LEMETHOX
LERAIN          => YREPHY%LERAIN
LVDFTRAC        => YREPHY%LVDFTRAC
LMFTRAC         => YREPHY%LMFTRAC
LMFSCAV         => YREPHY%LMFSCAV
LEOCWA          => YREPHY%LEOCWA
LEOCCO          => YREPHY%LEOCCO
LEOCML          => YREPHY%LEOCML
LEOCLAKE        => YREPHY%LEOCLAKE
LEOBC           => YREPHY%LEOBC
LEOBCICE        => YREPHY%LEOBCICE
LEOLAKESST      => YREPHY%LEOLAKESST
LOCMLTKE        => YREPHY%LOCMLTKE
LEOCSA          => YREPHY%LEOCSA
LEOCLA          => YREPHY%LEOCLA
NSTPW           => YREWCOU%NSTPW
RSOUTW          => YREWCOU%RSOUTW
RNORTW          => YREWCOU%RNORTW
RDEGREW         => YREWCOU%RDEGREW
LECURR          => YREPHY%LECURR
LESMOSS         => YREPHY%LESMOSS
RTHRFRTI        => YREPHY%RTHRFRTI
RCLDTOPP        => YRECLDP%RCLDTOPP
NPHYINT         => YRCOAPHY%NPHYINT
LEMWAVE         => YREPHY%LEMWAVE
LECLIPQT0       => YREPHY%LECLIPQT0
LECLIPCLDT0     => YREPHY%LECLIPCLDT0
LDUCTDIA        => YREPHY%LDUCTDIA
LEGBRAD         => YREPHY%LEGBRAD
NPRACCL         => YREPHY%NPRACCL
LERAINGG        => YREPHY%LERAINGG
LSPCRM          => YREPHY%LSPCRM
LESMOS          => YREPHY%LESMOS
RNORTHML        => YREPHY%RNORTHML
RSOUTHML        => YREPHY%RSOUTHML
REASTML         => YREPHY%REASTML
RWESTML         => YREPHY%RWESTML
INVML           => YREPHY%INVML

! Associate pointers for variables in namelist NAPHLC
LSPHLC          => YRPHLC%LSPHLC
LVDFLC          => YRPHLC%LVDFLC
LSDRLC          => YRPHLC%LSDRLC
LZMCON          => YRPHLC%LZMCON
LKEXP           => YRPHLC%LKEXP
LVDFDS          => YRPHLC%LVDFDS
LSDRDS          => YRPHLC%LSDRDS
ALPHA           => YRPHLC%ALPHA
AH0             => YRPHLC%AH0
USTARL          => YRPHLC%USTARL
USTARS          => YRPHLC%USTARS
ALANDZ0         => YRPHLC%ALANDZ0
ASEAZ0          => YRPHLC%ASEAZ0

! Associate pointers for variables in namelist NAPHLC
LRCOEF          => YRRCOEF%LRCOEF
LTLADDIA        => YRRCOEF%LTLADDIA
LGLOBRAD        => YRRCOEF%LGLOBRAD


!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

LECO2DIU=.FALSE.
LNEEONLINE=.TRUE.
LBFASCO2=.FALSE.
LEO3CH=.FALSE.
LO3CH_OLDVER=.FALSE.
LO3CH_BMS=.FALSE.

!*       1.1.1 Set default values for Meteo-France physics
!              -------------------------------------------

LMPHYS=.FALSE.
LREASUR=.TRUE.
LSMOOTHMELT=.FALSE.
CGMIXLEN='Z'
LPRGML=.FALSE.
LCAPE=.FALSE.
LCVGQD=.FALSE.
LCVGQM=.FALSE.
LCVGQP=.FALSE.
LCONDWT=.FALSE.
LCVCAS=.FALSE.
LCVLIS=.FALSE.
LCVPP=.FALSE.
LCVPPKF=.FALSE.
LEDKF=.FALSE.
LEDKFI=.FALSE.
LCVGQKF=.TRUE.
LCVDD=.FALSE.
LNEIGE=.TRUE.
LRNUMX=.FALSE.
LACPANMX=.FALSE.
LCLSATUR=.FALSE.
LGLACIERS=.FALSE.
LRRGUST=.FALSE.
LO3ABC=.FALSE.
LO3FL=.FALSE.
LECSHAL=.FALSE.
LECDEEP=.FALSE.
LAEROSEA=.FALSE.
LAEROLAN=.FALSE.
LAEROSOO=.FALSE.
LAERODES=.FALSE.
LAEROVOL=.FALSE.
LAEROSUL=.FALSE.
LRELAXT=.FALSE.
LRELAXW=.FALSE.
LE4ALB=.FALSE.
LEVGEN=.FALSE.
LESSRO=.FALSE.
LELAIV=.FALSE.
LECTESSEL=.FALSE.
RLAIINT=0.0_JPRB
LEFLAKE=.FALSE.
LEOCML=.FALSE.
LEOBC=.FALSE.
LEOBCICE=.FALSE.
LEOCLAKE=.FALSE.
LEOLAKESST=.FALSE.
LOCMLTKE=.FALSE.
LESMOSS=.FALSE.
LESN09=.FALSE.
LGLT=.FALSE.
LNEWD=.FALSE.
LDIFCONS=.FALSE.
LECT=.FALSE.
LEFB=.FALSE.
LECTQ1=.FALSE.
LECTREP=.TRUE.
LECTFL=.FALSE.
LECTFL0=.FALSE.
LPBLE=.FALSE.
LCVPGY=.FALSE.
L3MT=.FALSE.
LGPCMT=.FALSE.
LRCVOTT=.FALSE.

LCVRA=.FALSE.
LGWDC=.FALSE.
LGWD=.FALSE.
LHMTO=.FALSE.
LNEBCO=.FALSE.
LNEBN=.FALSE.
LNEBNXR=.FALSE.
LNEBR=.FALSE.
LNEBECT=.FALSE.
LNEB_FP=.FALSE.
LQXRTGH=.FALSE.
LHUCN=.FALSE.
LOZONE=.FALSE.
LRAYFM=.FALSE.
LRMU0M=.FALSE.
LRAYFM15=.FALSE.
LRRMES=.FALSE.
LSFHYD=.FALSE.
LSNV=.FALSE.
LSOLV=.FALSE.
LFGEL=.FALSE.
LSLC=.FALSE.
LSTRA=.FALSE.
LSTRAS=.FALSE.
LTHERMO=.FALSE.
LVDIF=.FALSE.
LVGSN=.FALSE.
LFPCOR=.FALSE.
LNOIAS=.FALSE.
LPHCDPI=.FALSE.
LBLVAR=.FALSE.
LACDIFUS=.FALSE.
LFLUSO=.FALSE.
L2MICRO=.FALSE.

LZ0HSREL=.FALSE.

NBITER=2
NITERFL=6
NDPSFI=0
NPHYREP=1
NOIR=0
NCALLRAD=0

! ---------------------------------------------------
! ACRANEB radiation
! ---------------------------------------------------
LRAY=.FALSE.
LRAYLU=.FALSE.
LREWS=.FALSE.
LRPROX=.FALSE.
LRMIX=.FALSE.
LRSTAB=.FALSE.
LRSTAER=.TRUE.
LRTPP=.FALSE.
LRTDL=.FALSE.
LRAYPL=.FALSE.
LVOIGT=.FALSE.
LVFULL=.FALSE.
NRAY=1
NRAUTOEV=0
NTHRAYFR=-1

! ---------------------------------------------------
! ALARO turbulence (TOUCANS)
! ---------------------------------------------------
LPTKE      =.FALSE.
LCOEFKTKE  =.FALSE.
LCOEFK_QNSE=.FALSE.
LCOEFK_CCH02A=.TRUE.
LCOEFK_TOMS=.FALSE.
LCOEFK_THS1=.TRUE.
LCOEFK_RIM=.FALSE.
LCOEFK_PL=.FALSE.
LCOEFK_SCC=.FALSE.
LAFGD_A    =.TRUE.

! ---------------------------------------------------
! ALARO-0 (cloud)
! ---------------------------------------------------
LSTRAPRO=.FALSE.
LNEWSTAT=.TRUE.
LPHSPSH=.FALSE. ! Pseudo Historic Surface Precip Sensible Heat Flux
LSMTPS=.FALSE.
LSMGCDEV=.FALSE.
LXRCDEV=.FALSE.
LRKCDEV=.FALSE.
LNEBCV=.FALSE.
LNEBINS=.FALSE.
LSMNIMBT=.FALSE.
NSMTBOT=0 ! interpolate
NSMDNEB=2 ! gradient limitation
NDIFFNEB=0
NIMELIT=1
NPRAC=1
NPRRI=1

! ---------------------------------------------------
! ALARO-0 (microphysics)
! ---------------------------------------------------
LSEDSTA=.TRUE.
LSEDLAG=.FALSE.
LSEDCL=.FALSE.
LFSVAR=.TRUE.
LFSFIX=.FALSE.
LA0MPS=.TRUE.
LARPMPS=.FALSE.
! ---------------------------------------------------
! ALARO-0 (prognostic convection)
! ---------------------------------------------------
LCVPRO=.FALSE.
LCDDPRO=.FALSE.
LENTCH=.FALSE.
LCDDEVPRO=.TRUE.
LSCMF=.FALSE.

! - - - - - - - - - - - - - - - - - - - - - - - - - -
! Cloud and precipitation prognostic scheme (Lopez) :
! - - - - - - - - - - - - - - - - - - - - - - - - - -

LPROCLD=.FALSE.
LSMITH_CDEV=.FALSE.
LEVAPP=.TRUE.
LCOLLEC=.TRUE.
LADJCLD=.FALSE.
LSSD=.FALSE.

!AROME physics
LMPA=.FALSE.
LMICRO=.FALSE.
LTURB=.FALSE.
LMSE=.FALSE.
NSURFEXCTL=NSURFEXCTLMAX
NSURFEX_ITER=1
LKFBCONV=.FALSE.
LKFBD=.FALSE.
LKFBS=.FALSE.
LMFSHAL=.FALSE.
LUSECHEM=.FALSE.
LINITCHEM=.FALSE.
LINITDUST=.FALSE.
LINITORILAM=.FALSE.
LORILAM=.FALSE.
LRDUST=.FALSE.
LRDEPOS=.FALSE.
LRCO2=.FALSE.
LBUFLUX=.TRUE.
CCOUPLING='E'
LSURFEX_CRITICAL=.FALSE.
LSURFEX_KFROM=.FALSE.
LMDUST=.FALSE.
! - - - - - - - - - - -
! Module YOMPHY :
! - - - - - - - - - - -

LAJUCV=.FALSE.
LNEBGR=.FALSE.
LNEBGY=.FALSE.

LCVRAV3=.FALSE.

LMLH=.FALSE.
LNODIFQC=.FALSE.
LDIFCEXP=.FALSE.
LSQRML=.FALSE.
LNCVPGY=.FALSE.

!*    1.1.2  Set default values for simplified physical parametrization
!            of Meteo-France
!     -----------------------------------------------------------------

LSIMPH=.FALSE.
LTRAJPS=.FALSE.
LTRAJPST=.FALSE.
LSMOOTHD=.FALSE.
LSMOOTHA=.FALSE.
LSMOOTHB=.FALSE.
LCLOUDS=.FALSE.

LCVRASP=.FALSE.
LGWDSP=.FALSE.
LGWDSPNL=.FALSE.
LRAYSP=.FALSE.
LSTRASP=.FALSE.
LSTRASPN=.FALSE.
LVDIFSP=.FALSE.
LVDIFSPNL=.FALSE.
LRRMESSP=.FALSE.
LMELTTL=.FALSE.
LMELTNL=.FALSE.
LEVAPTL=.FALSE.
LTRAJRAIN=.FALSE.
LTRAJCOND=.FALSE.
LNEBCVPPKF=.FALSE.
DELTAH=0.3_JPRB
LCOLLECTL=.FALSE.
RMINEVP=10.0E-15
LSMOOTHEVP=.TRUE.
LPROCLDTL=.FALSE.
RHCRIT1S=0.7_JPRB
RHCRIT2S=0.7_JPRB
LPROCLDTL=.FALSE.
LMICROTL=.FALSE.
LCVRASBM=.FALSE.
TADJ=70.0_JPRB
LCONSENTH=.FALSE.
LAPPROXCONV=.TRUE.
LRCOEF=.FALSE.
LTLADDIA=.FALSE.
LGLOBRAD=.FALSE.
RMODULQCPROG=0.75_JPRB
LIGELREPRO=.TRUE.

!*    1.2.1  Set default values for ECMWF physics package
!            --------------------------------------------

LEPHYS=.FALSE.
LAGPHY=.TRUE.

LECOND=.FALSE.
LEPCLD=.FALSE.
LECUMF=.FALSE.
LEDCLD=.FALSE.
LEEVAP=.TRUE.
LEGWDG=.FALSE.
LEGWWMS=.FALSE.
LEOZOC=.FALSE.
LEQNGT=.FALSE.
LERADI=.FALSE.
LERADS=.FALSE.
LESICE=.TRUE.
LESURF=.FALSE.
LEVDIF=.FALSE.
LEOCWA=.FALSE.
LEOCCO=.FALSE.
LEOCSA=.FALSE.
LEOCLA=.FALSE.
LEMETHOX=.FALSE.
LBUD23=.FALSE.
LBUDCYCLE=.FALSE.
LECURR=.FALSE.
LVDFTRAC=.TRUE.
LMFTRAC=.TRUE.
LMFSCAV=.FALSE.
LERAIN=.FALSE.
LEMWAVE=.FALSE.
LEGBRAD=.FALSE.
LECLIPQT0=.FALSE.
LECLIPCLDT0=.FALSE.
LE4ALB=.FALSE.
LEVGEN=.FALSE.
LESSRO=.FALSE.
LELAIV=.TRUE.
LECTESSEL=.FALSE.
RLAIINT=0.0_JPRB
LEFLAKE=.FALSE.
LEOCML=.FALSE.
LEOBC=.FALSE.
LEOBCICE=.FALSE.
LOCMLTKE=.FALSE.
LESMOSS=.FALSE.
LESN09=.FALSE.
LDUCTDIA=.FALSE.
RTHRFRTI=0.0_JPRB
NPHYINT=0
LESMOS=.FALSE.
NPRACCL=21600
LERAINGG=.FALSE.
LSPCRM=.FALSE.

!-------------------------------------------------------
! pressure above which cloud scheme is not called
RCLDTOPP=100.0_JPRB

!--------------------------------------------------------

!*     1.2.2  Set-up linearized physical parametrization of ECMWF
!             ---------------------------------------------------

LETRAJP = .FALSE.
LETRAJPT= .FALSE.
LERADI2 = .FALSE.
LERADS2 = .FALSE.
LERADSW2= .FALSE.
LERADLW2= .FALSE.
LERADN2 = .FALSE.
LERADFL2= .FALSE.
LEDCLD2 = .FALSE.
LENCLD2 = .FALSE.
LEVAPLS2= .FALSE.
LEVDIF2 = .FALSE.
LEGWDG2 = .FALSE.
LECUMF2 = .FALSE.
LECOND2 = .FALSE.
LEGWWMS2= .FALSE.
LEQNGT2 = .FALSE.
LESURF2 = .FALSE.

LEKPERT = .FALSE.
LEKPERTS= .FALSE. 
LNCLIN  = .FALSE.
LREGCL  = .FALSE.
LREGWWMS = .FALSE.
LREGSF  = .FALSE.
LWLCLHR = .FALSE.
LTRACLNPH = .TRUE.

! No perturbation of surface arrays
LENOPERT = .TRUE.

! Frequency of calling TL/AD of LW radiation
NLWFR = 4

! Using few shorter loops inside of nproma-loop for TL/AD of LW radiation
LOPTLWPR = .FALSE.
NLOOPLW  = 3

!     LOGICAL FOR THE VERT DIFF SCHEME VDIFLCZ USED IN CONF 601

LSPHLC  = .FALSE.
LVDFLC  = .FALSE.
LVDFDS  = .TRUE.
LSDRLC  = .TRUE.
LSDRDS  = .FALSE.
LZMCON  = .TRUE.
LKEXP   = .TRUE.
ALPHA   = 3._JPRB
AH0     = 1000.0_JPRB
USTARL  = 0.5_JPRB
USTARS  = 0.2_JPRB
ALANDZ0 = 0.05_JPRB
ASEAZ0  = 0.0005_JPRB

NSTPW=2
!     NSTPW=30

LWCOU=.FALSE.
LWCOU2W=.FALSE.
LWCUR=.FALSE.
LWSTOKES=.FALSE.
LWFLUX=.FALSE.

!  Setup for 1.5 degree resolution wave model
!  This is obsolete since the introduction of wvwaminit
!  in suwcou (RNORTW,RSOUTW,RDEGREW should be removed from namelist
!  naephy but they are still produced by prepIFS when generating
!  ifsnam.fc.h for a forecast run).

RNORTW= 81.0_JPRB
RSOUTW=-81.0_JPRB
RDEGREW=1.5_JPRB

! Boundaries of the ocean mixed layer domain

RSOUTHML=-40.0_JPRB
RNORTHML=40.0_JPRB
RWESTML=0.0_JPRB
REASTML=360.0_JPRB

INVML=.FALSE.

!  Default setup for wave model
LWFRSTIME=.TRUE.
NADV_WAVE=0

!        1.3 Modify default values according to LECMWF

IF (LECMWF) THEN
  LEPCLD=.TRUE.
  LEVDIF=.TRUE.
  LEOCWA=.TRUE.
  LEOCCO=.TRUE.
  LEOCSA=.TRUE.
  LEOCLA=.TRUE.
  LESURF=.TRUE.
  LECOND=.FALSE.
  LECUMF=.TRUE.
  LMFSCAV=.TRUE.
  LEEVAP=.TRUE.
  LEGWDG=.TRUE.
  LEGWWMS=.TRUE.
  LEOZOC=.TRUE.
  LEQNGT=.TRUE.
  LERADI=.TRUE.
  LERADS=.TRUE.
  LESICE=.TRUE.
  LEDCLD=.TRUE.
  NCO2CLIMYY1=0_JPIM
  NCO2CLIMYY2=0_JPIM
  NCO2CLIMN1=0_JPIM
  NCO2CLIMN2=0_JPIM
  NCO2CLIMFRQ=0_JPIM
  LEMETHOX=.TRUE.
  LE4ALB=.TRUE.
  LEVGEN=.TRUE.
  LESSRO=.TRUE.
  LELAIV=.TRUE.
  LECTESSEL=.TRUE.
  LEAGS=.FALSE.
  RLAIINT=0.0_JPRB
  LEFLAKE=.TRUE.
  LEOCML=.FALSE.
  LEOBC=.FALSE.
  LEOBCICE=.FALSE.
  LEOCLAKE=.FALSE.
  LEOLAKESST=.TRUE.
  LOCMLTKE=.FALSE.
  IF (LOCMLTKE) THEN
    LEOCWA=.FALSE.
    LEOCML=.FALSE.
  ENDIF
  LESMOSS=.FALSE.
  LESN09=.TRUE.
  RSOUTHML=-40._JPRB
  RNORTHML=40._JPRB
  RWESTML=0._JPRB
  REASTML=360._JPRB
  INVML=.FALSE.
  IF(NCONF == 1.OR.NCONF == 302) THEN
    LEPHYS=.TRUE.
  ENDIF
  IF(NCONF == 131) THEN
    LERADI2 = .TRUE.
    LERADS2 = .TRUE.
    LEVDIF2 = .TRUE.
    LEGWDG2 = .TRUE.
    LECUMF2 = .TRUE.
    LECOND2 = .TRUE.
    IF(L131TL) THEN
      LEPHYS=.TRUE.
      LECOND=.TRUE.
      LEPCLD=.FALSE.
    ENDIF
    LSPHLC=.TRUE.
    LVDFLC=.TRUE.
    LSDRLC=.TRUE.
    LZMCON=.TRUE.
    LKEXP =.TRUE.
  ENDIF
  IF (NCONF == 401 .OR. NCONF == 501) THEN
    LEPHYS = .TRUE.
    LECOND = .TRUE.
    LEPCLD = .FALSE.

    LETRAJP = .TRUE.
    LERADI2 = .TRUE.
    LERADS2 = .TRUE.
    LEVDIF2 = .TRUE.
    LEGWDG2 = .TRUE.
    LECUMF2 = .TRUE.
    LECOND2 = .TRUE.
  ENDIF

  IF(NCONF == 601.OR.NCONF == 801) THEN

!      Full physics when computing the trajectory

    LEPHYS=.TRUE.

!      Simple scheme for TL and ADJ

    LSPHLC  = .TRUE.
    LVDFLC  = .TRUE.
    LVDFDS  = .TRUE.
    LSDRLC  = .TRUE.
    LSDRDS  = .TRUE.
    LZMCON  = .TRUE.
    LKEXP   = .TRUE.
    ALPHA   = 3._JPRB
    AH0     = 1000.0_JPRB
    USTARL  = 0.5_JPRB
    USTARS  = 0.2_JPRB
    ALANDZ0 = 0.05_JPRB
    ASEAZ0  = 0.0005_JPRB

  ENDIF
  NPHY = JPHYEC
ELSE
  IF (LR3D.OR.(NCONF == 701)) THEN
    LAGPHY=.FALSE.
    LCVCAS=.TRUE.
    LCVDD=.TRUE.
    LCVLIS=.TRUE.
    LCVPP=.TRUE.
    LCVRA=.TRUE.
    LFGEL=.TRUE.
    LGWD=.TRUE.
    LHMTO=.TRUE.
    LMPHYS=.TRUE.
    LNEBN=.TRUE.
    LNEBNXR=.FALSE.
    LNEIGE=.TRUE.
    LRAY=.TRUE.
    LRAYLU=.TRUE.
    LRAYPL=.TRUE.
    LRRMES=.TRUE.
    LSFHYD=.TRUE.
    LSOLV=.TRUE.
    LSTRA=.TRUE.
    LTHERMO=.TRUE.
    LVDIF=.TRUE.
    NPHY = JPHYMF
    IF ( L3MT.OR.LGPCMT.OR.LSTRAPRO ) NPHY = JPBP002
    IF(LAROME.AND. NFPOS/10 /= 92) THEN
!     Switch off MF physics in AROME forecast:
!     (I hope we shall be able to drop the test on NFPOS in the future. REK)
      LCVRA=.FALSE.
      LGWD=.FALSE.
      LGWDC=.FALSE.
      LNEBCO=.FALSE.
      LNEBN=.FALSE.
      LNEBR=.FALSE.
      LOZONE=.FALSE.
      LRAY=.FALSE.
      LRAYLU=.FALSE.
      LRAYPL=.FALSE.
      LRAYFM=.FALSE.
      LRAYFM15=.FALSE.
      LRRMES=.FALSE.
      LSFHYD=.FALSE.
      LSNV=.FALSE.
      LSOLV=.FALSE.
      LFGEL=.FALSE.
      LSTRA=.FALSE.
      LSTRAS=.FALSE.
      LVDIF=.FALSE.
      !initialisation of AROME's physic ones
      LMPA=.TRUE.
      LMICRO=.FALSE.
      LTURB=.FALSE.
      LMSE=.FALSE.
      LKFBCONV=.FALSE.
      LUSECHEM=.FALSE.
      LKFBD=.FALSE.
      LKFBS=.FALSE.
      LMFSHAL=.FALSE.
      LUSECHEM=.FALSE.
      LORILAM=.FALSE.
      LRDUST=.FALSE.
      LINITCHEM=.FALSE.
      LINITDUST=.FALSE.
      LINITORILAM=.FALSE.
      LRDEPOS=.FALSE.
      LRCO2=.FALSE.
      NPHY = JPHYARO
      IF (LSCREEN .OR. (NCONF == 131)) THEN
        LSOLV=.TRUE.
        LFGEL=.TRUE.
      ENDIF
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

CALL POSNAM(NULNAM,'NAMPHY')
READ(NULNAM,NAMPHY)

!  Control of NCALLRAD
IF ((NCALLRAD /= 0).AND.(NCALLRAD /= 2)) THEN
  WRITE(NULOUT,'("SU0PHY: NCALLRAD MUST BE 0 OR 2")')
  WRITE(NULOUT,'("SU0PHY: NCALLRAD=",I2)')NCALLRAD
  CALL ABOR1('SUECRAD: NCALLRAD MUST BE 0 OR 2')
ENDIF

CALL POSNAM(NULNAM,'NAMARPHY')
READ(NULNAM,NAMARPHY)
IF(LMSE) THEN
  LSOLV=.FALSE.
  LFGEL=.FALSE.
  LSNV=.FALSE.
  LVGSN=.FALSE.
  WRITE(NULOUT,'('' INFO -old isba-lsolv,lfgel,lsnv,lvgsn- reset to .F. '', &
                 &'' when using lground i.e. surfex '')')
ENDIF

IF(LSFXLSM.AND..NOT.LMSE) THEN
  WRITE(NULOUT,FMT='('' LMSE/LSFXLSM switches not COHERENT : LMSE='',L5,&
   & '' LSFLSM='',L5)') LMSE,LSFXLSM
    CALL ABOR1(' SU0PHY: LSFXLSM/LMSE')
ENDIF

CALL POSNAM(NULNAM,'NAEPHY')
READ(NULNAM,NAEPHY)

NNOGW=0
IF(LEGWWMS) NNOGW=2
NUVP=0
IF(LUVPOUT) NUVP=2
NAEROUT=0
IF(LAEROUT) NAEROUT=17
IF(LR2D) THEN
  LREASUR=.FALSE.
ENDIF
IF(LAQUA) THEN
  LREASUR=.TRUE. 
  WRITE(NULOUT,'('' INFO - LREASUR RESET TO .TRUE. FOR LAQUA '')')
ENDIF
IF(.NOT.(LEPHYS.OR.LMPHYS.or.LHELDSUAREZ.or.LAQUA)) THEN
  LAGPHY=.FALSE.
  LSLPHY=.FALSE.
  WRITE(NULOUT,'('' INFO - LSLPHY RESET TO .FALSE. '')')
ENDIF
IF((.NOT.LEPHYS).AND.LEPCLD) THEN
  ! LEPCLD must be off when LEPHYS=.F. 
  ! (to set properly thermodynamic activity for GFL fields)
  LEPCLD=.FALSE.
  WRITE(NULOUT,'('' WARNING - LEPCLD RESET TO .FALSE. '')')
ENDIF
IF(LEPCLD) THEN
  LECOND=.FALSE.
ENDIF
IF(LAGPHY.AND.NDPSFI /= 0) THEN
  NDPSFI=0
  WRITE(NULOUT,'('' WARNING - NDPSFI RESET TO 0 '')')
ENDIF

IF(LWCOU2W .AND. LWCOU) THEN
  LWSTOKES=.TRUE.
  IF(LOCMLTKE) LWFLUX=.TRUE.  ! currently the only reason to return the wave fluxes is if LOCMLTKE is true
ENDIF

IF(.NOT. LWSTOKES) THEN
  LEOCLA=.FALSE.
ENDIF

CALL POSNAM(NULNAM,'NAPHLC')
READ(NULNAM,NAPHLC)

CALL POSNAM (NULNAM,'NAMTRAJP')
READ (NULNAM,NAMTRAJP)

! To run 4D-Var in bit reproducible mode, computation of cloudy
! effects on LW radiation must be done for all levels, i.e.
! re-setting LWLCLHR to false
IF (LREPRO4DVAR) THEN
  LWLCLHR = .FALSE.
ENDIF

CALL POSNAM(NULNAM,'NAMSIMPHL')
READ(NULNAM,NAMSIMPHL)

CALL POSNAM(NULNAM,'NAMRCOEF')
READ(NULNAM,NAMRCOEF)

!-------------------------------------------------
! Initialize profile extractions for the Single Column Model .
!-------------------------------------------------

CALL SUSCM(KULOUT)

!     ------------------------------------------------------------------

!*       3.    Do tests of consistency.
!              ------------------------

IERR=0

! * Test that adequate physics is activated when at least one of the
!   options LRETCFOU, LWRTCFOU, LRCOEF,is set to .TRUE.
IF( LWRTCFOU .AND. ((.NOT.LMPHYS).OR.LEPHYS.OR.LAGPHY) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
   & 'LWRTC, LWRTCFOU ',&
   & 'require the following options for physics:'
  WRITE(KULOUT,'(1X,A)') '         - LMPHYS=.TRUE. '
  WRITE(KULOUT,'(1X,A)') '         - LEPHYS=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LAGPHY=.FALSE. '
  IF(.NOT.LRAYSP) THEN
    WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: option ',&
     & ' LWRTCFOU ',&
     & 'require the following option for simplified physics:'
    WRITE(KULOUT,'(1X,A)') '         - LRAYSP=.TRUE. '
  ENDIF
ENDIF
IF( LRETCFOU .AND. ((.NOT.(LMPHYS.OR.LSIMPH)).OR.LEPHYS.OR.LAGPHY) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: option ',&
   & ' LRETCFOU ',&
   & 'require the following options for physics:'
  WRITE(KULOUT,'(1X,A)') '         - LMPHYS=.TRUE. or LSIMPH=.TRUE.'
  WRITE(KULOUT,'(1X,A)') '         - LEPHYS=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LAGPHY=.FALSE. '
ENDIF
IF( LRCOEF .AND. ((.NOT.LMPHYS).OR.LEPHYS.OR.LAGPHY) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
   & 'LRCOEF ',&
   & 'require the following options for physics:'
  WRITE(KULOUT,'(1X,A)') '         - LMPHYS=.TRUE. '
  WRITE(KULOUT,'(1X,A)') '         - LEPHYS=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LAGPHY=.FALSE. '
  IF(.NOT.LRAYSP) THEN
    WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
     & 'LRCOEF ',&
     & 'require the following option for simplified physics:'
    WRITE(KULOUT,'(1X,A)') '         - LRAYSP=.TRUE. '
  ENDIF
ENDIF

! * Test that options LRETCFOU, LWRTCFOU are set to .FALSE.
!   when at least LRCOEF=.TRUE.
IF( (LRCOEF) .AND. (LRETCFOU.OR.LWRTCFOU) ) THEN
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
   & 'LRCOEF ',&
   & 'require that:'
  WRITE(KULOUT,'(1X,A)') '         - LRETCFOU=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LWRTCFOU=.FALSE. '
ENDIF

! * Use NDPSFI=1 when not available or inconsistent with some other options?
IF(LGWADV .AND. (NDPSFI==1)) THEN
  ! * these two options actually can run together on an informatic
  !   point of view, but the current assumptions done with LGWADV=T
  !   are that a particle which is on the Earth surface remains
  !   on the Earth surface; this is equivalent to assume that "etadot_surf"
  !   is always zero. This condition is satisfied when NDPSFI=0
  !   but not when NDPSFI=1 which gives a non-zero value to "etadot_surf".
  !   So one forbids combination "LGWADV .AND. (NDPSFI==1)" which leads
  !   to inconsistencies in the model at the surface.
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
   & 'NDPSFI=1 ',&
   & 'require that:'
  WRITE(KULOUT,'(1X,A)') '         - LGWADV=.FALSE. '
ENDIF

! Test for Super-Parametrization scheme
IF (LSPCRM) THEN
  IF (crmbufsize == 0) THEN
    IERR=IERR+1
    WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
    WRITE(KULOUT,'(1X,A,A,A)') ' When asking for super-parametrization ', &
   &  'make sure your code is compilled ', &
   &  'with SPCRM option for cpp pre-processing. '
  ENDIF
  IF (.NOT. LEPHYS) THEN
    IERR=IERR+1
    WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
    WRITE(KULOUT,'(1X,A,A)') ' The super-parametrization package ', &
   &  'is only available for ECMWF physics so far!'
  ENDIF
  WRITE(KULOUT,'(1X,A,A)') '*** SUPER-PARAMETRIZATION CRM ',&
   & 'SCHEME IS ACTIVATED. *** '
  WRITE(KULOUT,'(1X,A)') &
   & 'NOTE: All the other moist processes are turned off then.'
ENDIF


! TESTS FOR ALARO-0 (prognostic convection)
IF (LCVPRO) THEN
  LCDDPRO=.TRUE.
  IF (NCONF /= 1)THEN
    WRITE(KULOUT,'(1X, A)') 'WARNING: LCVPRO requires NCONF=1'
    LCVPRO=.FALSE.
    LCDDPRO=.FALSE.
  ENDIF
ENDIF
IF (LENTCH.AND.((.NOT.LCVPRO).OR.(.NOT.LCDDPRO))) THEN
  LENTCH=.FALSE.
  WRITE(KULOUT,'(1X, A)') 'WARNING: LENTCH requires BOTH LCVPRO AND LCDDPRO TRUE'
ENDIF

! TESTS FOR ALARO (TKE scheme)
IF (LCOEFKTKE.AND.(.NOT.LPTKE)) THEN
  ! * When emulated TKE is required, the (TKE) solver must be active too
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A)') &
   & ' SU0PHY: LCOEFKTKE=.T. has only meaning when LPTKE=.T.'
ENDIF
IF (LCOEFK_TOMS.AND.(.NOT.LCOEFKTKE)) THEN
  ! * TOM terms can be computed only with full TKE scheme
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A)') &
   & ' SU0PHY: TOMs can be activated only when full TKE scheme (LCOEFKTKE=.T.)'
ENDIF
IF (LCOEFK_RIM.AND.(.NOT.LCOEFKTKE)) THEN
  ! * When Ri_moist is used, the full TKE must be active too
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A)') &
   & ' SU0PHY: LCOEFK_RIM=.T. has only meaning when LCOEFKTKE=.T.'
ENDIF
IF (LCOEFK_TOMS.AND.( (TRIM(CGMIXLEN) /= 'EL1').AND. &
   & (TRIM(CGMIXLEN) /= 'EL2').AND.(TRIM(CGMIXLEN) /= 'EL3').AND. &
   & (TRIM(CGMIXLEN) /= 'EL4').AND.(TRIM(CGMIXLEN) /= 'EL5') )) THEN
  ! * TOM terms can be computed only with a TKE mixing length
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A)') &
   & ' SU0PHY: TOMs can be activated only with TKE-type mixing lengths '
ENDIF

! * Tests for 3D turbulence.
IF (L3DTURB.AND.(.NOT.LCOEFK_QNSE)) THEN
  ! * For the moment the only extensible turbulence scheme to 3D is the QNSE
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A)') &
   & ' SU0PHY: The only 3D turb extension works currently with LCOEFK_QNSE=.T.'
ENDIF

! * Use simplified physics with LMPA=T?
IF(LMPA.AND.LSIMPH) THEN
  ! * Simplified physics is not consistent with AROME physics
  !   concerning most of the physical parameterizations.
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A)') ' SU0PHY: LMPA and LSIMPH cannot be both to T.'
ENDIF

! * Choice for shallow convection in Arome
IF(LMPA.AND.LKFBCONV.AND.LKFBS.AND.LMFSHAL) THEN
  ! * Only one shallow convection scheme should be switch on
  IERR=IERR+1
  WRITE(KULOUT,'(1X,A,I3,A)') ' ! SU0PHY: ERROR NR ',IERR,' !!!'
  WRITE(KULOUT,'(1X,A)') ' SU0PHY: LKFBS and LMFSHAL cannot be both to T.'
ENDIF

IF (IERR >= 1) THEN
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SU0PHY: ABOR1 CALLED')
ENDIF

!     ------------------------------------------------------------------

!*       4.    Compute some YOMRCOEF dimensions.
!              ---------------------------------

IF (LRCOEF) THEN
  NG3SR=17
  NGMTR=1
ELSE
  NG3SR=0
  NGMTR=0
ENDIF

NLATWR=0
NLATRD=0

!     ------------------------------------------------------------------

!*       5.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMPHY '')')
WRITE(UNIT=KULOUT,FMT='('' LMPHYS= '',L5,'' LREASUR = '',L5)')LMPHYS,LREASUR
WRITE(UNIT=KULOUT,FMT='('' LCONDWT='',L5,'' LCVPP = '',L5,&
 & '' LCVPPKF = '',L5,'' LEDKF = '',L5,'' LEDKFI = '',L5,'' LCVGQKF = '',L5,&
 & '' LNEIGE = '',L5,'' LRNUMX = '',L5,'' LCLSATUR = '',L5,&
 & '' LVOIGT = '',L5,'' LVFULL = '',L5,&
 & '' LACPANMX = '',L5,&
 & '' LCVDD = '',L5,'' LCAPE= '',L5,&
 & '' LCVGQD= '',L5,'' LCVGQM= '',L5,'' LCVGQP= '',L5,&
 & '' LCVLIS = '',L5,'' LCVCAS= '',L5,'' LO3ABC= '',L5,'' LO3FL= '',L5,  &
 & '' LECSHAL = '',L5,'' LECDEEP= '',L5, &
 & '' LAEROSEA = '',L5,'' LAEROLAN = '',L5,'' LAEROSOO = '',L5, &
 & '' LAERODES = '',L5,'' LAEROVOL = '',L5,'' LAEROSUL = '',L5, &
 & '' LRELAXT  = '',L5,'' LRELAXW  = '',L5,&
 & '' LSLC = '',L5,'' LRRGUST= '',L5, &
 & '' LNEWD = '',L5,'' LGLT= '',L5,'' LDIFCONS= '',L5, &
 & '' LECT = '',L5,'' LEFB = '',L5,'' LECTFL = '',L5,'' LECTFL0 = '',L5,&
 & '' LPBLE = '',L5,'' LCVPGY= '',L5, &
 & '' LPTKE= '',L5,'' L3MT= '',L5 ,'' LGPCMT= '',L5 ,'' LACDIFUS = '',L5,'' LZ0HSREL= '',L5, &
 & '' LFLUSO= '',L5, '' L2MICRO= '',L5 ,&
 & '' LECTQ1= '',L5,'' LECTREP= '',L5, &
 & '' LPROCLDTL= '',L5, &
 & '' LCOEFKTKE= '',L5,'' LCOEFK_QNSE= '',L5,'' LAFGD_A= '',L5, &
 & '' LCOEFK_CCH02A= '',L5,'' LCOEFK_TOMS= '',L5,'' LCOEFK_THS1= '',L5, &
 & '' LCOEFK_SCC= '',L5,'' LCOEFK_PL= '',L5, &
 & '' LCOEFK_RIM= '',L5,'' LGLACIERS= '',L5)')&
 & LCONDWT,LCVPP,LCVPPKF,LEDKF,LEDKFI,LCVGQKF,LNEIGE,LRNUMX,LCLSATUR,&
 & LVOIGT,LVFULL,LACPANMX,LCVDD,&
 & LCAPE,LCVGQD,LCVGQM,LCVGQP,LCVLIS,LCVCAS,LO3ABC,LO3FL, &
 & LECSHAL,LECDEEP,LAEROSEA,LAEROLAN,LAEROSOO, &
 & LAERODES,LAEROVOL,LAEROSUL,LRELAXT,LRELAXW,LSLC,LRRGUST,LNEWD,LGLT,&
 & LDIFCONS,LECT,LEFB,LECTFL,LECTFL0,LPBLE,LCVPGY,LPTKE,L3MT,LGPCMT,&
 & LACDIFUS,LZ0HSREL,LFLUSO, L2MICRO,&
 & LECTQ1,LECTREP,LPROCLDTL,LCOEFKTKE,LCOEFK_QNSE,LAFGD_A,&
 & LCOEFK_CCH02A,LCOEFK_TOMS,LCOEFK_THS1,LCOEFK_SCC,LCOEFK_PL,&
 & LCOEFK_RIM,LGLACIERS
WRITE(UNIT=KULOUT,FMT='('' LCVRA = '',L5 ,'' LFPCOR = '',L5&
 & ,'' LNOIAS = '',L5 &
 & ,'' LGWD = '',L5,'' LHMTO = '',L5,'' LRAY = '',L5 &
 & ,'' LSFHYD = '',L5,'' LSTRA = '',L5,'' LTHERMO = '',L5,/&
 & ,'' LVDIF = '',L5,'' LNEBCO = '',L5,'' LNEBECT = '',L5,'' LNEB_FP = '',L5,/&
 & ,'' LRRMES = '',L5,'' LOZONE = '',L5,'' LNEBR = '',L5,/&
 & ,'' LSNV = '',L5,'' LSOLV = '',L5,'' LFGEL = '',L5,/&
 & ,'' LVGSN ='',L5,/&
 & ,'' LNEBN = '',L5,'' LNEBNXR = '',L5,'' LQXRTGH = '',L5,'' LSTRAS = '',L5,/&
 & ,'' LHUCN = '',L5,'' LGWDC = '',L5,'' LRAYFM = '',L5,'' LRAYFM15 = '',L5,/&
 & ,'' LRMU0M = '',L5,'' LRAYLU = '',L5,'' LRPROX = '',L5 /&
 & ,'' LRSTAER = '',L5,'' LRTPP = '',L5,'' LRAYPL = '',L5 &
 & )')&
 & LCVRA,LFPCOR,LNOIAS,LGWD,LHMTO,LRAY,LSFHYD,LSTRA,LTHERMO,LVDIF,LNEBCO,&
 & LNEBECT,LNEB_FP,LRRMES,LOZONE,LNEBR,LSNV,LSOLV,LFGEL,LVGSN,&
 & LNEBN,LNEBNXR,LQXRTGH,LSTRAS,LHUCN,LGWDC,&
 & LRAYFM,LRAYFM15,LRMU0M,LRAYLU,LRPROX,LRSTAER,LRTPP,LRAYPL
IF ( NRAY == 1 ) THEN
  WRITE(UNIT=KULOUT,FMT='('' LREWS  = '',L5,'' LRSTAB = '',L5)') LREWS,LRSTAB
  WRITE(UNIT=KULOUT,FMT='('' LRMIX  = '',L5,'' LRTDL  = '',L5)') LRMIX,LRTDL
ELSE
  IF ( NTHRAYFR < 0 ) THEN
    WRITE(KULOUT,'('' NTHRAYFR (to be modified in SUDYN) = '',I5)') &
     & NTHRAYFR
  ELSE
    WRITE(KULOUT,'('' NTHRAYFR = '',I5)') NTHRAYFR
  ENDIF
ENDIF
WRITE(UNIT=KULOUT,FMT='('' NBITER = '',I2,'' NDPSFI = '',I2,'' NPHYREP = '',I2)') &
 & NBITER,NDPSFI,NPHYREP
WRITE(UNIT=KULOUT,FMT='('' NOIR = '',I2,'' NRAY = '',I1)') NOIR,NRAY
WRITE(UNIT=KULOUT,FMT='('' NRAUTOEV= '',I2)') NRAUTOEV
WRITE(UNIT=KULOUT,FMT='('' NPHYINT = '',I2)') NPHYINT
WRITE(UNIT=KULOUT,FMT='('' NITERFL = '',I2)') NITERFL
WRITE(UNIT=KULOUT,FMT='('' NCALLRAD= '',I2)') NCALLRAD

WRITE(UNIT=KULOUT,FMT='('' - - - - - - - - - -'')')
WRITE(UNIT=KULOUT,FMT='('' COMMON YOMPHY'')')
WRITE(UNIT=KULOUT,FMT='('' - - - - - - - - - -'')')
WRITE(UNIT=KULOUT,FMT='(&
 & '' LAJUCV  = '',L5,'' LCVRAV3 = '',L5, &
 & '' LNEBGR  = '',L5,'' LNEBGY  = '',L5 &
 & )') LAJUCV,LCVRAV3, LNEBGR, LNEBGY
WRITE(UNIT=KULOUT,FMT='(&
 & '' LMLH    = '',L5,'' LNODIFQC= '',L5,'' LDIFCEXP= '',L5, &
 & '' LSQRML  = '',L5,'' LNCVPGY = '',L5 &
 & )') LMLH, LNODIFQC, LDIFCEXP, LSQRML, LNCVPGY

WRITE(UNIT=KULOUT,FMT='('' - - - - - - - - -'')')
WRITE(UNIT=KULOUT,FMT='('' MICROPHYSICS KEY '')')
WRITE(UNIT=KULOUT,FMT='('' - - - - - - - - -'')')
WRITE(UNIT=KULOUT,FMT='(  '' LPROCLD = '',L5 &
 &,'' LEVAPP  = '',L5,'' LCOLLEC = '',L5,'' LSMITH_CDEV = '',L5 &
 &,'' LADJCLD  = '',L5,'' LSSD = '',L5,'' LSMOOTHMELT='',L5)')&
 &LPROCLD,LEVAPP,LCOLLEC,LSMITH_CDEV,LADJCLD,LSSD,LSMOOTHMELT

WRITE(UNIT=KULOUT,FMT='(  '' LSEDSTA = '',L5 &
 &,'' LSEDLAG  = '',L5,'' LSEDCL = '',L5,'' LFSVAR = '',L5 &
 &,'' LFSFIX  = '',L5,'' LA0MPS = '',L5,'' LARPMPS ='',L5)')&
 &LSEDSTA,LSEDLAG,LSEDCL,LFSVAR,LFSFIX,LA0MPS,LARPMPS

WRITE(UNIT=KULOUT,FMT='('' ALARO-0 cloud '')')
WRITE(UNIT=KULOUT,FMT='('' LSTRAPRO = '',L5 &
  &,'' LNEWSTAT = '',L5,'' LPHSPSH = '',L5  &
  &,'' LSMTPS = '',L5 ,'' LSMNIMBT = '',L5 &
  &,'' LSMGCDEV = '',L5 ,'' LXRCDEV = '',L5,'' LRKCDEV = '',L5 &
  &,'' LNEBCV = '',L5 ,'' LNEBINS = '',L5  &
  &,'' NSMTBOT = '',I2,'' NSMDNEB = '',I2,'' NDIFFNEB = '',I2 &
  &,'' NPRAC = '',I2,'' NPRRI = '',I2 &
  &) ')LSTRAPRO,LNEWSTAT,LPHSPSH,LSMTPS, LSMNIMBT,LSMGCDEV,LXRCDEV, &
  &    LRKCDEV,LNEBCV,LNEBINS,NSMTBOT,NSMDNEB,NDIFFNEB,NPRAC,NPRRI

WRITE(UNIT=KULOUT,FMT='('' ALARO-0 prognostic convection  '')')
WRITE(UNIT=KULOUT,&
  &FMT='('' LCVPRO ='',L1,'' LCDDPRO ='',L1,'' LSCMF ='',L1, &
      & '' LCDDEVPRO ='',L1,'' LENTCH ='',L1, &
      & '' LRCVOTT ='',L1,'' NIMELIT ='',I2)') &
  &    LCVPRO,LCDDPRO,LSCMF,LCDDEVPRO,LENTCH,LRCVOTT,NIMELIT

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMSIMPHL '')')
WRITE(UNIT=KULOUT,FMT='('' LSIMPH= '',L5,'' LTRAJPS = '',L5 &
 & ,'' LTRAJPST = '',L5 &
 & ,'' LSMOOTHD = '',L5,'' LSMOOTHA = '',L5,'' LSMOOTHB = '',L5 &
 & ,'' LCLOUDS = '',L5 )')&
 & LSIMPH,LTRAJPS,LTRAJPST,LSMOOTHD,LSMOOTHA, &
 & LSMOOTHB,LCLOUDS
WRITE(UNIT=KULOUT,FMT='('' LCVRASP = '',L5,'' LGWDSP = '',L5 &
 & ,'' LRAYSP = '',L5,'' LSTRASP = '',L5,'' LVDIFSP = '',L5 &
 & ,'' LVDIFSPNL = '',L5,'' LRRMESSP = '',L5,'' LSTRASPN = '',L5&
 & ,'' LPROCLDTL = '',L5,'' LMICROTL = '',L5,''LCOLLECTL = '',L5&
 & ,'' LEVAPTL   = '',L5,'' LMELTNL  = '',L5,''LMELTTL   = '',L5&
 & ,'' LSMOOTHEVP= '',L5,'' LTRAJRAIN= '',L5,''LTRAJCOND = '',L5&
 & ,'' LNEBCVPPKF= '',L5)')&
 & LCVRASP,LGWDSP,LRAYSP,LSTRASP,LVDIFSP,LVDIFSPNL,LRRMESSP,&
 & LSTRASPN, LPROCLDTL,LMICROTL,LCOLLECTL,LEVAPTL,LMELTNL,&
 & LMELTTL,LSMOOTHEVP,LTRAJRAIN,LTRAJCOND,LNEBCVPPKF
WRITE(UNIT=KULOUT,FMT='('' COMMON YOMRCOEF '')')
WRITE(UNIT=KULOUT,FMT='('' LRCOEF= '',L5 &
 & ,'' LTLADDIA = '',L5,'' LGLOBRAD = '',L5)')&
 & LRCOEF,LTLADDIA,LGLOBRAD

! TEST OF CONSISTENCY FOR RADIATION SCHEMES

IF (LMPHYS) THEN
  IF((LRAY.AND.LRAYFM).OR.(LRAY.AND.LRAYFM15).OR.(LRAYFM15.AND.LRAYFM)) THEN
    WRITE(NULOUT,'('' WARNING - 2 RADIATION SCHEMES... '')')
    CALL ABOR1('SU0PHY: ABOR1 CALLED')
  ENDIF
  IF ( LRAY ) THEN
    IF ( NRAY < 1.OR.NRAY > 2 ) THEN
      WRITE(NULOUT,'(A)') 'NRAY must be 1 or 2!'
      CALL ABOR1(' SU0PHY: ABOR1 CALLED')
    ENDIF
    IF ( NRAY == 1.AND.LMPA ) THEN
      WRITE(NULOUT,'(A)') 'Old ACRANEB radiation not available in AROME!'
      WRITE(NULOUT,'(A)') 'Set NRAY=2 to use ACRANEB2 instead.'
      CALL ABOR1('SU0PHY: ABOR1 CALLED')
    ENDIF
    IF ( NRAY == 2.AND.LMPA.AND.(.NOT.LMSE) ) THEN
      WRITE(NULOUT,'(A)') &
       & 'ACRANEB2 radiation in AROME cannot run without LMSE!'
      CALL ABOR1('SU0PHY: ABOR1 CALLED')
    ENDIF
    IF ( NRAY > 1.AND.NTHRAYFR == 0 ) THEN
      WRITE(NULOUT,'(A)') 'NTHRAYFR must not be 0!'
      CALL ABOR1('SU0PHY: ABOR1 CALLED')
    ENDIF 
    IF ( NRAUTOEV < 0 ) THEN
      WRITE(NULOUT,'(A)') 'NRAUTOEV must not be negative!'
      CALL ABOR1('SU0PHY: ABOR1 CALLED')
    ELSEIF ( NRAY == 1.AND.NRAUTOEV > 1 ) THEN
      WRITE(NULOUT,'(A)') 'For NRAY=1, NRAUTOEV must be 0 or 1!'
      CALL ABOR1('SU0PHY: ABOR1 CALLED')
    ENDIF
    IF ( NRAY > 1.AND.NRAUTOEV == 0.AND.(.NOT.LRPROX) ) THEN
      WRITE(NULOUT,'(A)') 'ACRANEB2 statistical model (NRAY>1, NRAUTOEV=0)'
      WRITE(NULOUT,'(A)') 'must be used with LRPROX=.T.!'
      CALL ABOR1('SU0PHY: ABOR1 CALLED')
    ENDIF
  ENDIF
ENDIF

!     TESTS OF CONSISTENCY INSIDE YOMPHY

IF(LSTRAS.AND.LRNUMX)THEN
  WRITE(NULOUT,FMT='('' ACPLUIS AND LRNUMX ARE NOT COMPATIBLE''&
   & ,''      FOR THE MOMENT'')')
  CALL ABOR1('SU0PHY: ABOR1 CALLED')
ENDIF

IF((LSMGCDEV.AND.LXRCDEV).OR.(LSMGCDEV.AND.LRKCDEV).OR.&
 &(LXRCDEV.AND.LRKCDEV))THEN
  WRITE(NULOUT,FMT='('' WARNING - 2 CONDENSATION SCHEMES ...''&
   & ,'' Choose Smith-Gerard OR Xu-Randall-type OR Rasch-Kristjansson! '')')
  CALL ABOR1('SU0PHY: ABOR1 CALLED')
ENDIF

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMARPHY '')')
WRITE(UNIT=KULOUT,FMT='('' LMPA = '',L5, &
 & '' LMICRO = '',L5,'' LTURB = '',L5, &
 & '' LMSE = '',L5,'' NSURFEXCTL = '',I5,'' NSURFEX_ITER = '',I5,'' LKFBCONV = '',L5,&
 & '' LKFBD = '',L5,'' LKFBS = '',L5,&
 & '' LMFSHAL = '',L5,&
 & '' LUSECHEM = '',L5,'' LORILAM = '',L5,'' LRDUST = '',L5,&
 & '' LINITCHEM = '',L5,'' LINITORILAM = '',L5,'' LINITDUST = '',L5,&
 & '' LRDEPOS = '',L5,'' LRCO2 = '',L5)')&
 & LMPA,LMICRO,LTURB,LMSE,NSURFEXCTL,NSURFEX_ITER,LKFBCONV,LKFBD,LKFBS,LMFSHAL,LUSECHEM,&
 & LORILAM,LRDUST,LINITCHEM,LINITORILAM,LINITDUST,LRDEPOS,LRCO2


WRITE(UNIT=KULOUT,FMT='('' COMMON YOEPHY '')')
WRITE(UNIT=KULOUT,FMT='('' LEPHYS = '',L5, &
 & '' LECOND = '',L5,'' LECUMF = '',L5 &
 & )')&
 & LEPHYS,LECOND,LECUMF
WRITE(UNIT=KULOUT,FMT='('' LECLIPQT0 = '',L5,'' LECLIPCLDT0 = '',L5)')&
 & LECLIPQT0, LECLIPCLDT0
WRITE(NULOUT,'("RCLDTOPP=",F10.2)') RCLDTOPP
WRITE(UNIT=KULOUT,FMT='('' LEDCLD = '',L5,'' LEGWDG = '',L5 &
 & ,'' LEGWWMS = '',L5,'' LEOZOC = '',L5,'' LEQNGT = '',L5 &
 & ,'' LBUDCYCLE = '',L5,'' LMFSCAV = '',L5,'' LNEEONLINE = '',L5 &
 & ,'' LBFASCO2 = '',L5 &
 & ,'' LEO3CH = '',L5,'' LO3CH_OLDVER = '',L5,'' LECO2DIU = '',L5)')&
 & LEDCLD,LEGWDG,LEGWWMS,LEOZOC,LEQNGT,LBUDCYCLE,LMFSCAV,LNEEONLINE,&
 & LBFASCO2,LEO3CH,LO3CH_OLDVER,LECO2DIU
WRITE(UNIT=KULOUT,FMT='('' LERADI = '',L5 &
 & ,'' LESURF = '',L5,'' LEVDIF = '',L5 &
 & ,'' LEOCWA = '',L5,'' LEOCCO = '',L5,'' LEOCSA = '',L5 &
 & ,'' LEOCLA = '',L5,'' LECURR = '',L5,'' RTHRFRTI = '',F7.2 &
 & )')&
 & LERADI,LESURF,LEVDIF,LEOCWA,LEOCCO,LEOCSA,LEOCLA,LECURR,RTHRFRTI
WRITE(UNIT=KULOUT,FMT='('' LEPCLD = '',L5,'' LEMETHOX= '',L5 &
 & ,'' LE4ALB = '',L5,'' LEVGEN = '',L5,'' LESSRO = '',L5 &
 & ,'' LELAIV = '',L5,'' LECTESSEL = '',L5 &
 & ,'' LEFLAKE = '',L5,'' LEOCML = '',L5,''LEOBC = '',L5 &
 & ,'' LEOBCICE = '',L5,'' LOCMLTKE = '',L5 &
 & ,'' LESMOSS = '',L5,'' LSPCRM = '',L5  &
 & ,'' LESN09 = '',L5,'' LDUCTDIA = '',L5,'' RLAIINT = '',F7.2 &
 & ,'' LEOCLAKE = '',L5,'' LEOLAKESST= '',L5 &
 & )') &
 & LEPCLD,LEMETHOX,LE4ALB,LEVGEN,LESSRO,LELAIV,LECTESSEL,&
 & LEFLAKE,LEOCML,LEOBC,LEOBCICE,LOCMLTKE,LESMOSS,LSPCRM,&
 & LESN09,LDUCTDIA,RLAIINT,LEOCLAKE,LEOLAKESST

WRITE(UNIT=KULOUT,FMT='('' LERAIN = '',L5,'' LEMWAVE = '',L5)') &
  & LERAIN,LEMWAVE
WRITE(UNIT=KULOUT,FMT='('' LEGBRAD = '',L5,'' NPRACCL = '',I5,''s'')') LEGBRAD,NPRACCL
WRITE(UNIT=KULOUT,FMT='('' LERAINGG = '',L5)') LERAINGG 

! Do not allow storage of trajectory in TL physics if tracers
! are to be included in linearized physics (temporary)
IF (LETRAJP .AND. LETRAJPT .AND. LTRACLNPH) THEN
  WRITE(UNIT=KULOUT,FMT='('' CAUTION : STORAGE OF TRAJECTORY IN LINEAR. PHYSICS NOT YET '')')
  WRITE(UNIT=KULOUT,FMT='('' IMPLEMENTED FOR TRACERS: LETRAJPT WILL BE RESET TO .FALSE. '')')
ENDIF

IF (LETRAJP) THEN
  WRITE(UNIT=KULOUT,FMT='('' ======================== '')')
  WRITE(UNIT=KULOUT,FMT='('' LINEAR PHYSICS ACTIVATED '')')
  WRITE(UNIT=KULOUT,FMT='('' ======================== '')')
  WRITE(UNIT=KULOUT,FMT='('' LERADI2 = '',L4 &
   & ,'' LERADS2 = '',L4 &
   & )')&
   & LERADI2,LERADS2
  WRITE(UNIT=KULOUT,FMT='('' LERADSW2='',L4 &
   & ,'' LERADLW2= '',L4 &
   & ,'' LERADN2 = '',L4 &
   & ,'' LERADFL2= '',L4 &
   & )')&
   & LERADSW2,LERADLW2,LERADN2,LERADFL2
  WRITE(UNIT=KULOUT,FMT='('' NLWFR   = '',I4 &
   & ,'' NLOOPLW = '',I4 &
   & ,'' LOPTLWPR= '',L4 &
   & ,'' LWLCLHR = '',L4 &
   & )')&
   & NLWFR,NLOOPLW,LOPTLWPR,LWLCLHR
  WRITE(UNIT=KULOUT,FMT='('' LEDCLD2 = '',L4 &
   & ,'' LENCLD2 = '',L4 &
   & ,'' LEVAPLS2= '',L4 &
   & ,'' LREGCL  = '',L4 &
   & ,'' LNCLIN  = '',L4 &
   & )')&
   & LEDCLD2,LENCLD2,LEVAPLS2,LREGCL,LNCLIN
  WRITE(UNIT=KULOUT,FMT='('' LECUMF2 = '',L4 &
   & ,'' LECOND2 = '',L4    &
   & )')&
   & LECUMF2,LECOND2
  WRITE(UNIT=KULOUT,FMT='('' LEVDIF2 = '',L4 &
   & ,'' LEGWDG2 = '',L4 &
   & ,'' LEGWWMS2= '',L4 &
   & ,'' LREGWWMS= '',L4 &
   & ,'' LEQNGT2 = '',L4 &
   & )')&
   & LEVDIF2,LEGWDG2,LEGWWMS2,LREGWWMS,LEQNGT2
  WRITE(UNIT=KULOUT,FMT='('' LESURF2 = '',L4 &
   & ,'' LREGSF  = '',L4 &
   & ,'' LEKPERT = '',L4 &
   & ,'' LEKPERTS = '',L4 &
   & ,'' LENOPERT = '',L4 &
   & )')&
   & LESURF2,LREGSF,LEKPERT,LEKPERTS,LENOPERT
  WRITE(UNIT=KULOUT,FMT='('' ======================== '')')
  WRITE(UNIT=KULOUT,FMT='('' LETRAJPT = '',L4)')LETRAJPT
  WRITE(UNIT=KULOUT,FMT='('' ======================== '')')
  WRITE(UNIT=KULOUT,FMT='('' LTRACLNPH = '',L4)')LTRACLNPH
  WRITE(UNIT=KULOUT,FMT='('' ======================== '')')
ELSE
  WRITE(UNIT=KULOUT,FMT='('' ============================ '')')
  WRITE(UNIT=KULOUT,FMT='('' LINEAR PHYSICS NOT ACTIVATED '')')
  WRITE(UNIT=KULOUT,FMT='('' ============================ '')')
  WRITE(UNIT=KULOUT,FMT='('' LENCLD2 = '',L4)')LENCLD2
  WRITE(UNIT=KULOUT,FMT='('' LEVAPLS2= '',L4)')LEVAPLS2
ENDIF

WRITE(UNIT=KULOUT,FMT='('' LSPHLC = '',L5,'' LVDFLC = '',L5 &
 & ,'' LVDFDS = '',L5,'' LSDRLC = '',L5,'' LSDRDS = '',L5)')&
 & LSPHLC,LVDFLC,LVDFDS,LSDRLC,LSDRDS
WRITE(UNIT=KULOUT,FMT='('' LZMCON = '',L5,'' LKEXP  = '',L5)')&
 & LZMCON,LKEXP
WRITE(UNIT=KULOUT,FMT='('' ALPHA  = '',E16.6)') ALPHA
WRITE(UNIT=KULOUT,FMT='('' AH0    = '',E16.6,''m'')') AH0
WRITE(UNIT=KULOUT,FMT='('' USTARL = '',E16.6,''m s-1'')') USTARL
WRITE(UNIT=KULOUT,FMT='('' USTARS = '',E16.6,''m s-1'')') USTARS
WRITE(UNIT=KULOUT,FMT='('' ALANDZ0= '',E16.6,''m'')') ALANDZ0
WRITE(UNIT=KULOUT,FMT='('' ASEAZ0 = '',E16.6,''m'')') ASEAZ0

IF (LAGPHY) THEN
  WRITE(UNIT=KULOUT,FMT='('' LAGPHY = '',L5,'' THE PHYSICS PAC&
   & KAGE IS CALLED AFTER THE DYNAMICS IN LAGGED MODE'')')LAGPHY
ELSE
  WRITE(UNIT=KULOUT,FMT='('' LAGPHY = '',L5,'' THE PHYSICS PAC&
   & KAGE IS CALLED BEFORE THE DYNAMICS '')')LAGPHY
ENDIF
WRITE(UNIT=KULOUT,FMT=*) 'CGMIXLEN=',TRIM(CGMIXLEN)
WRITE(UNIT=KULOUT,FMT='('' LPRGML = '',L4)') LPRGML

IF (LGPCMT .AND. .NOT.LNCVPGY) THEN
  WRITE(NULOUT,'("SU0PHY: IF LGPCMT=T, LNCVPGY MUST BE T")')
  CALL ABOR1('SU0PHY: IF LGPCMT=T, LNCVPGY MUST BE T')
ENDIF

WRITE(KULOUT,'('' YOMRCOEF DIMENSIONS '')')
WRITE(UNIT=KULOUT,FMT='('' NG3SR = '',I6,'' NGMTR = '',I6)') NG3SR,NGMTR

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SU0PHY',1,ZHOOK_HANDLE)
END SUBROUTINE SU0PHY
