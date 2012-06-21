SUBROUTINE SU0PHY(KULOUT)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMPHY   , ONLY : NBITER   ,NOIR, NDPSFI, NPHYREP ,LMPHYS   ,LREASUR  ,&
            &LCAPE    ,LCONDWT  ,LCVPP    ,LCVDD    ,LCVEVAP  ,&
            &LHUNEG   ,LNECPP   ,LNEIGE   ,&
            &LRNUMX   ,L2PHYS   ,LANALYS  ,LCVRA    ,LGWD     ,&
            &LGWDC    ,LHMTO    ,LNEBCO   ,LNEBN    ,LNEBR    ,&
            &LNEBT    ,LOZONE   ,LRAY     ,LRAYFM   ,LRAYFM15 ,&
            &LRRMES   ,LSFHYD   ,LSNV     ,LSOLV    ,LFGEL    ,&
            &LSRCON   ,&
            &LSTRA    ,LSTRAS   ,LSUCV    ,LSUST    ,LTHERMO  ,&
            &LVDIF    ,&
            &LTCOEFK  ,LTCVIMP  ,LTDIFUS  ,LTDRAC   ,LTDRAG   ,&
            &LTDRME   ,LTDRO    ,LTDROV   ,LTHMT    ,LTNEBC   ,&
            &LTNEBR   ,LTNEBT   ,LTOZONE  ,LTPLUIE  ,LTPLUIS  ,&
            &LTRANEB  ,LTRADIN  ,LTSOL    ,LTSUP    ,LTTQSAT  ,&
            &LTVEG    ,LRAYLU   ,LRAYPL   ,LFGELS   ,LCVLIS   ,&
            &LCVCAS
USE YOEPHY   , ONLY : NDBUG    ,LEPHYS   ,LEOCON   ,LEAERO   ,&
            &LECOND   ,LECUMF   ,LEDCLD   ,LEEVAP   ,LEGWDG   ,&
            &LEOZOC   ,LEQNGT   ,LERADC   ,LERADI   ,LERADS   ,&
            &LESATU   ,LESHCV   ,LESICE   ,LESURF   ,LEVDIF   ,&
            &LEDYNT   ,LEZERO   ,LEDBUG   ,LTEAERO  ,LTECOND  ,&
            &LTECUMF  ,LTEDCLD  ,LTEEVAP  ,LTEGWDG  ,LTEOZOC  ,&
            &LTEQNGT  ,LTERADI  ,LTERADS  ,LTESATU  ,LTESHCV  ,&
            &LTESICE  ,LTESURF  ,LTEVDIF  ,LAGPHY   ,LEPCLD   ,&
            &LEO3CH   ,LBUD23   ,LEMETHOX
USE YOEWCOU  , ONLY : NSTPW    ,RSOUTW   ,RNORTW   ,RDEGREW  ,&
            &LWCOU    ,LWCOU2W
USE YOPHLC   , ONLY : NVDFLC   ,ALPHA    ,AH0      ,USTARL   ,&
            &USTARS   ,ALANDZ0  ,ASEAZ0   ,LSPHLC   ,LVDFLC   ,&
            &LSDRLC   ,LCZDEB   ,LZMCON   ,LKEXP    ,LVDFDS   ,&
            &LSDRDS
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LRETC    ,LWRTC    ,&
            &LRETCFOU ,LWRTCFOU
USE YOMCT0B  , ONLY : LECMWF
USE YOMNMIA  , ONLY : LNMIRQ   ,LNMIDB   ,LTIDCEP
USE YOMINI   , ONLY : NEINI
USE YOMDFI   , ONLY : NEDFI
USE YOMVRTL  , ONLY : L131TL
USE YOPHNC   , ONLY : LETRAJP  ,LERADI2  ,LERADS2  ,LEDCLD2  ,&
            &LEVDIF2  ,LEGWDG2  ,LECUMF2  ,LECUBM2  ,LECOND2  ,&
            &LEQNGT2  ,LESURF2  ,LEKPERT
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LIOTRPS  ,LSMOOTHD ,&
            &LSMOOTHA ,LCVRASP  ,LGWDSP   ,LRAYSP   ,LSTRASP  ,&
            &LVDIFSP  ,LCLOUDS
USE YOMRCOEF , ONLY : LRCOEF   ,LIORC    ,LTLADDIA ,LGLOBRAD

#ifdef DOC

!**** *SU0PHY*   - Initialize common YOxPHY controlling physics

!     Purpose.
!     --------
!           Initialize YOxPHY, the common that includes the
!           basic switches for the physics of the model.

!**   Interface.
!     ----------
!        *CALL* *SU0PHY(KULOUT) from SU0YOMA

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY, YOEPHY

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
!        J.-J. Morcrette                    *ECMWF*
!        J.-F. Geleyn for the ARPEGE rewriting.

!     Modifications.
!     --------------
!        Original : 91-11-12
!        Modified 92-02-22 by M. Deque (tests of consistency with *YOMDPHY*)
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified 94-02-28 by M.  Deque  : Shallow convection clouds
!        Modified 93-10-28 by Ph. Dandin : FMR scheme with MF physics
!        Modified 93-08-24 by D. Giard (test of consistency with digital filter)
!        Modified by M. Hamrud    : 93-06-05 Make use of LECMWF for ECMWF
!        Modified 95-11-27 by M. Deque (2nd call to APLPAR)
!        Modified 96-01-10 by M. Janiskova (logical switches for simpl.ph.par.)
!        Modified 97-02-28 by J.M. Piriou (cloudiness scheme switch LNEBN)
!        Modified 97-04-17 by J.M. Piriou (default values)
!        Modified by F. Rabier    : 96-09-25 Full physics set-up for 801 job
!        Modified by G. Hello     : 97-07-31 Full MF physics set-up for 801
!        Modified by M. Deque     : 97-05-25 Frozen FMR
!        Modified by E.Bazile     : 97-11-18 Soil freezing (LFGEL)
!        Modified by M. Deque     : 98-01-05 Cleaning of NDPSFI
!        Modified by M. Janiskova : 98-11-18 Full MF physics set-up for 131
!                                 : 99-02-21 Set-up for radiation coef.
!        Modified by C. Jakob     : 98-04    Methane oxidation
!        Modified by T. Bergot    : 98-08  Full MF physics set-up for 601
!        Modified by E.Bazile     : 99-02-12 Superficial soil freezing (LFGELS)
!        Modified by L. Gerard    : 98-12-07 LSRCON
!        Modified by J.M. Piriou  : 99-04-19 Moon radiation
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified by J.M. Piriou  : 99-06-18 LCVLIS and LCVCAS
!        Modified by J.M. Piriou  : 99-07-07 Introduce reproductibility in physics (NPHYREP).
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT



!     LOCAL INTEGER SCALARS
INTEGER_M :: NEXPBT95, NG2D95, NG3D95, NG3P95, NG3S95, NPCKFT95

!     LOCAL LOGICAL SCALARS
LOGICAL :: LIOTRPH

#include "namphy.h"
#include "naephy.h"
#include "naphlc.h"
#include "namtrajp.h"
#include "namsimphl.h"
#include "namrcoef.h"
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!*       1.1.1 Set default values for Meteo-France physics
!              -------------------------------------------

LMPHYS=.FALSE.
LREASUR=.TRUE.

LCAPE=.FALSE.
LCONDWT=.FALSE.
LCVCAS=.FALSE.
LCVLIS=.FALSE.
LCVPP=.TRUE.
LCVDD=.FALSE.
LCVEVAP=.TRUE.
LHUNEG=.TRUE.
LNECPP=.FALSE.
LNEIGE=.TRUE.
LRNUMX=.FALSE.
L2PHYS=.FALSE.

LANALYS=.FALSE.
LCVRA=.FALSE.
LGWDC=.FALSE.
LGWD=.FALSE.
LHMTO=.FALSE.
LNEBCO=.FALSE.
LNEBN=.FALSE.
LNEBR=.FALSE.
LNEBT=.FALSE.
LOZONE=.FALSE.
LRAY=.FALSE.
LRAYLU=.FALSE.
LRAYPL=.TRUE.
LRAYFM=.FALSE.
LRAYFM15=.FALSE.
LRRMES=.FALSE.
LSFHYD=.FALSE.
LSNV=.FALSE.
LSOLV=.FALSE.
LFGEL=.FALSE.
LFGELS=.FALSE.
LSRCON=.FALSE.
LSTRA=.FALSE.
LSTRAS=.FALSE.
LSUCV=.FALSE.
LSUST=.FALSE.
LTHERMO=.FALSE.
LVDIF=.FALSE.

LTCOEFK=.FALSE.
LTCVIMP=.FALSE.
LTDIFUS=.FALSE.
LTDRAC=.FALSE.
LTDRAG=.FALSE.
LTDRME=.FALSE.
LTDRO=.FALSE.
LTDROV=.FALSE.
LTHMT=.FALSE.
LTNEBC=.FALSE.
LTNEBR=.FALSE.
LTNEBT=.FALSE.
LTOZONE=.FALSE.
LTPLUIE=.FALSE.
LTPLUIS=.FALSE.
LTRANEB=.FALSE.
LTRADIN=.FALSE.
LTSOL=.FALSE.
LTSUP=.FALSE.
LTTQSAT=.FALSE.
LTVEG=.FALSE.

NBITER=2
NDPSFI=0
NPHYREP=0
NOIR=1

!*    1.1.2  Set default values for simplified physical parametrization
!            of Meteo-France
!     -----------------------------------------------------------------

LSIMPH=.FALSE.
LTRAJPS=.FALSE.
LIOTRPS=.FALSE.
LSMOOTHD=.FALSE.
LSMOOTHA=.FALSE.
LCLOUDS=.FALSE.

LCVRASP=.FALSE.
LGWDSP=.FALSE.
LRAYSP=.FALSE.
LSTRASP=.FALSE.
LVDIFSP=.FALSE.

LRCOEF=.FALSE.
LIORC=.FALSE.
LTLADDIA=.FALSE.
LGLOBRAD=.FALSE.

!*    1.2.1  Set default values for ECMWF physics package
!            --------------------------------------------

LEPHYS=.FALSE.
LAGPHY=.TRUE.
LEOCON=.FALSE.
LEDYNT=.TRUE.
LEZERO=.FALSE.

LEAERO=.FALSE.
LECOND=.FALSE.
LEPCLD=.FALSE.
LECUMF=.FALSE.
LEDCLD=.FALSE.
LEEVAP=.TRUE.
LEGWDG=.FALSE.
LEOZOC=.FALSE.
LEQNGT=.FALSE.
LERADC=.FALSE.
LERADI=.FALSE.
LERADS=.FALSE.
LESATU=.FALSE.
LESHCV=.FALSE.
LESICE=.TRUE.
LESURF=.FALSE.
LEVDIF=.FALSE.
LEMETHOX=.FALSE.

!*     1.2.2  Set-up linearized physical parametrization of ECMWF
!             ---------------------------------------------------

LETRAJP = .FALSE.
LERADI2 = .FALSE.
LERADS2 = .FALSE.
LEDCLD2 = .FALSE.
LEVDIF2 = .FALSE.
LEGWDG2 = .FALSE.
LECUMF2 = .FALSE.
LECUBM2 = .FALSE.
LECOND2 = .FALSE.
LEQNGT2 = .FALSE.
LESURF2 = .FALSE.
LEKPERT = .FALSE.

!     LOGICAL FOR THE VERT DIFF SCHEME VDIFLCZ USED IN CONF 601

LSPHLC  = .FALSE.
LVDFLC  = .FALSE.
LVDFDS  = .TRUE.
LSDRLC  = .TRUE.
LSDRDS  = .FALSE.
LCZDEB  = .FALSE.
LZMCON  = .TRUE.
LKEXP   = .TRUE.
ALPHA   = 3._JPRB
AH0     = 1000.0_JPRB
USTARL  = _HALF_
USTARS  = 0.2_JPRB
ALANDZ0 = 0.05_JPRB
ASEAZ0  = 0.0005_JPRB
NVDFLC  = 1

LEDBUG=.FALSE.
NDBUG=-1
NSTPW=2
!     NSTPW=30

LTEAERO=.FALSE.
LTECOND=.FALSE.
LTECUMF=.FALSE.
LTEDCLD=.FALSE.
LTEGWDG=.FALSE.
LTEOZOC=.FALSE.
LTEQNGT=.FALSE.
LTERADI=.FALSE.
LTERADS=.FALSE.
LTESATU=.FALSE.
LTESHCV=.FALSE.
LTESICE=.FALSE.
LTESURF=.FALSE.
LTEVDIF=.FALSE.
LWCOU=.FALSE.
LWCOU2W=.FALSE.

!  Setup for 3 degree resolution wave model

!     RNORTW= 72.0
!     RSOUTW=-63.0
!     RDEGREW=3.0

!  Setup for 1.5 degree resolution wave model

RNORTW= 81.0_JPRB
RSOUTW=-81.0_JPRB
RDEGREW=1.5_JPRB

!        1.3 Modify default values according to LECMWF


IF (LECMWF) THEN
  IF(NCONF == 1) THEN
    LEPHYS=.TRUE.
    LEPCLD=.TRUE.
    LEVDIF=.TRUE.
    LESURF=.TRUE.
    LECOND=.FALSE.
    LECUMF=.TRUE.
    LEEVAP=.TRUE.
    LEGWDG=.TRUE.
    LEOZOC=.TRUE.
    LEQNGT=.TRUE.
    LERADC=.FALSE.
    LERADI=.TRUE.
    LERADS=.TRUE.
    LESICE=.TRUE.
    LEAERO=.TRUE.
    LEDCLD=.TRUE.
    LEDYNT=.TRUE.
    LEZERO=.FALSE.
    LESATU=.TRUE.
    LEO3CH=.FALSE.
    LEMETHOX=.TRUE.
  ENDIF
  IF(NCONF == 131) THEN
    IF(L131TL) THEN
      LEPHYS=.TRUE.
      LEVDIF=.TRUE.
      LESURF=.TRUE.
      LECOND=.TRUE.
      LECUMF=.TRUE.
      LEEVAP=.TRUE.
      LEGWDG=.TRUE.
      LEOZOC=.TRUE.
      LEQNGT=.TRUE.
      LERADC=.FALSE.
      LERADI=.TRUE.
      LERADS=.TRUE.
      LESICE=.TRUE.
      LEAERO=.TRUE.
      LEDCLD=.TRUE.
      LEDYNT=.TRUE.
      LEZERO=.FALSE.
      LESATU=.TRUE.
    ENDIF
    LSPHLC=.TRUE.
    LVDFLC=.TRUE.
    LSDRLC=.TRUE.
    LZMCON=.TRUE.
    LKEXP =.TRUE.
  ENDIF
  IF(NCONF == 601.OR.NCONF == 801) THEN

!      Full physics when computing the trajectory

    LEPHYS=.TRUE.
    LEPCLD=.TRUE.
    LEVDIF=.TRUE.
    LESURF=.TRUE.
    LECOND=.FALSE.
    LECUMF=.TRUE.
    LEEVAP=.TRUE.
    LEGWDG=.TRUE.
    LEOZOC=.TRUE.
    LEQNGT=.TRUE.
    LERADC=.FALSE.
    LERADI=.TRUE.
    LERADS=.TRUE.
    LESICE=.TRUE.
    LEAERO=.TRUE.
    LEDCLD=.TRUE.
    LEDYNT=.TRUE.
    LEZERO=.FALSE.
    LESATU=.TRUE.
    LEO3CH=.FALSE.
    LEMETHOX=.TRUE.

!      Simple scheme for TL and ADJ

    LSPHLC  = .TRUE.
    LVDFLC  = .TRUE.
    LVDFDS  = .TRUE.
    LSDRLC  = .TRUE.
    LSDRDS  = .TRUE.
    LCZDEB  = .FALSE.
    LZMCON  = .TRUE.
    LKEXP   = .TRUE.
    ALPHA   = 3._JPRB
    AH0     = 1000.0_JPRB
    USTARL  = _HALF_
    USTARS  = 0.2_JPRB
    ALANDZ0 = 0.05_JPRB
    ASEAZ0  = 0.0005_JPRB
    NVDFLC  = 1

    LEDBUG=.FALSE.
    NDBUG=-1
  ENDIF
ELSE
  IF ((NCONF == 1).OR.(NCONF == 131).OR.(NCONF == 701)&
   &.OR.(NCONF == 351).OR.(NCONF == 801)&
   &.OR.(NCONF == 601)) THEN
    LMPHYS=.TRUE.
    LTHERMO=.TRUE.
    LVDIF=.TRUE.
    LRAY=.TRUE.
    LRAYLU=.TRUE.
    LRAYPL=.TRUE.
    LGWD=.TRUE.
    LCVRA=.TRUE.
    LSTRA=.TRUE.
    LSFHYD=.TRUE.
    LNEBT=.FALSE.
    LNEBN=.TRUE.
    LNEIGE=.TRUE.
    LHMTO=.TRUE.
    LAGPHY=.FALSE.
    LSOLV=.TRUE.
    LFGEL=.TRUE.
  ENDIF
  IF ((NCONF == 1).OR.(NCONF == 131).OR.(NCONF == 601)&
   &.OR.(NCONF == 801)) THEN
    LNEBCO=.FALSE.
  ENDIF
  IF ((NCONF == 401).OR.(NCONF == 501)) THEN
    LAGPHY=.FALSE.
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------


CALL POSNAM(NULNAM,'NAMPHY')
READ(NULNAM,NAMPHY)

CALL POSNAM(NULNAM,'NAEPHY')
READ(NULNAM,NAEPHY)
IF(    NCONF == 121.OR.NCONF == 122.OR.NCONF == 123 &
   &.OR.NCONF == 201.OR.NCONF == 202.OR.NCONF == 203 &
   &.OR.NCONF == 321.OR.NCONF == 322.OR.NCONF == 323 &
   &.OR.NCONF == 421.OR.NCONF == 422.OR.NCONF == 423 &
   &.OR.NCONF == 521.OR.NCONF == 522.OR.NCONF == 523 &
   &.OR.NCONF == 621.OR.NCONF == 622.OR.NCONF == 623 &
                                    &)THEN
  LREASUR=.FALSE.
ENDIF
IF(.NOT.(LEPHYS.OR.LMPHYS)) THEN
  LAGPHY=.FALSE.
ENDIF
LEDYNT=LAGPHY
IF(LEPCLD) THEN
  LECOND=.FALSE.
ENDIF
IF(LAGPHY.AND.NDPSFI /= 0) THEN
  NDPSFI=0
  WRITE(NULOUT,'('' WARNING - NDPSFI RESET TO 0 '')')
ENDIF

CALL POSNAM(NULNAM,'NAPHLC')
READ(NULNAM,NAPHLC)

CALL POSNAM (NULNAM,'NAMTRAJP')
READ (NULNAM,NAMTRAJP)

CALL POSNAM(NULNAM,'NAMSIMPHL')
READ(NULNAM,NAMSIMPHL)

IF (LTRAJPS) THEN
  CALL POSNAM(NULNAM,'NAMRCOEF')
  READ(NULNAM,NAMRCOEF)
ENDIF

! * Test that adequate physics is activated when at least one of the
!   options LRETC, LWRTC, LRETCFOU, LWRTCFOU, LRCOEF, LIORC is set to .TRUE.
IF( (LWRTC.OR.LWRTCFOU) .AND. ((.NOT.LMPHYS).OR.LEPHYS.OR.LAGPHY) ) THEN
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
   &'LWRTC, LWRTCFOU ',&
   &'require the following options for physics:'
  WRITE(KULOUT,'(1X,A)') '         - LMPHYS=.TRUE. '
  WRITE(KULOUT,'(1X,A)') '         - LEPHYS=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LAGPHY=.FALSE. '
  IF(.NOT.LRAYSP) THEN
    WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
     &'LWRTC, LWRTCFOU ',&
     &'require the following option for simplified physics:'
    WRITE(KULOUT,'(1X,A)') '         - LRAYSP=.TRUE. '
  ENDIF
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SU0PHY: ABOR1 CALLED')
ENDIF
IF( (LRETC.OR.LRETCFOU) .AND.&
 &((.NOT.(LMPHYS.OR.LSIMPH)).OR.LEPHYS.OR.LAGPHY) ) THEN
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
   &'LRETC, LRETCFOU ',&
   &'require the following options for physics:'
  WRITE(KULOUT,'(1X,A)') '         - LMPHYS=.TRUE. or LSIMPH=.TRUE.'
  WRITE(KULOUT,'(1X,A)') '         - LEPHYS=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LAGPHY=.FALSE. '
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SU0PHY: ABOR1 CALLED')
ENDIF
IF( (LRCOEF.OR.LIORC) .AND. ((.NOT.LMPHYS).OR.LEPHYS.OR.LAGPHY) ) THEN
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
   &'LRCOEF, LIORC ',&
   &'require the following options for physics:'
  WRITE(KULOUT,'(1X,A)') '         - LMPHYS=.TRUE. '
  WRITE(KULOUT,'(1X,A)') '         - LEPHYS=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LAGPHY=.FALSE. '
  IF(.NOT.LRAYSP) THEN
    WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
     &'LRCOEF, LIORC ',&
     &'require the following option for simplified physics:'
    WRITE(KULOUT,'(1X,A)') '         - LRAYSP=.TRUE. '
  ENDIF
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SU0PHY: ABOR1 CALLED')
ENDIF

! * Test that options LRETC, LWRTC, LRETCFOU, LWRTCFOU are set to .FALSE.
!   when at least LRCOEF=.TRUE. or LIORC=.TRUE.
IF( (LRCOEF.OR.LIORC) .AND. (LRETC.OR.LWRTC.OR.LRETCFOU.OR.LWRTCFOU) ) THEN
  WRITE(KULOUT,'(1X,A,A,A)') ' SU0PHY: options ',&
   &'LRCOEF, LIORC ',&
   &'require that:'
  WRITE(KULOUT,'(1X,A)') '         - LRETC=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LWRTC=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LRETCFOU=.FALSE. '
  WRITE(KULOUT,'(1X,A)') '         - LWRTCFOU=.FALSE. '
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SU0PHY: ABOR1 CALLED')
ENDIF

!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------


WRITE(UNIT=KULOUT,FMT='('' COMMON YOMPHY '')')
WRITE(UNIT=KULOUT,FMT='('' LMPHYS= '',L5,'' LREASUR = '',L5)')LMPHYS,LREASUR
WRITE(UNIT=KULOUT,FMT='('' LCONDWT='',L5,'' LCVPP = '',L5,&
      &'' LNEIGE = '',L5,'' LRNUMX = '',L5,'' LHUNEG = '',L5,&
      &'' LNECPP = '',L5/'' L2PHYS = '',L5,'' LCVEVAP = '',L5,&
      &'' LCVDD = '',L5,'' LCAPE= '',L5,'' LSRCON = '',L5,&
      &'' LCVLIS = '',L5,'' LCVCAS= '',L5 &
     &)')&
 &LCONDWT,LCVPP,LNEIGE,LRNUMX,LHUNEG,LNECPP,L2PHYS,LCVEVAP,LCVDD,&
 &LCAPE, LSRCON, LCVLIS, LCVCAS
WRITE(UNIT=KULOUT,FMT='('' LANALYS = '',L5,'' LCVRA = '',L5 &
     &,'' LGWD = '',L5,'' LHMTO = '',L5,'' LRAY = '',L5 &
     &,'' LSFHYD = '',L5,'' LSTRA = '',L5,'' LTHERMO = '',L5,/&
     &,'' LVDIF = '',L5,'' LNEBCO = '',L5,'' LNEBT = '',L5,/&
     &,'' LRRMES = '',L5,'' LOZONE = '',L5,'' LNEBR = '',L5,/&
     &,'' LSNV = '',L5,'' LSOLV = '',L5,'' LFGEL = '',L5,/&
     &,'' LFGELS = '',L5,/&
     &,'' LNEBN = '',L5,'' LSTRAS = '',L5,'' LSUCV = '',L5,/&
     &,'' LSUST   = '',L5,'' LGWDC  = '',L5,'' LRAYFM = '',L5 &
     &,'' LRAYFM15= '',L5,'' LRAYLU  = '',L5,'' LRAYPL = '',L5 &
     &)')&
 &LANALYS,LCVRA,LGWD,LHMTO,LRAY,LSFHYD,LSTRA,LTHERMO,LVDIF,LNEBCO,&
 &LNEBT,LRRMES,LOZONE,LNEBR,LSNV,LSOLV,LFGEL,LFGELS,&
 &LNEBN,LSTRAS,LSUCV,LSUST,LGWDC,&
 &LRAYFM,LRAYFM15,LRAYLU,LRAYPL
WRITE(UNIT=KULOUT,FMT='('' LTNEBR = '',L5,'' LTCOEFK = '',L5 &
     &,'' LTCVIMP = '',L5,'' LTDIFUS = '',L5,'' LTDRAG = '',L5 &
     &,'' LTDRO = '',L5,'' LTPLUIS = '',L5,'' LTPLUIE = '',L5,/&
     &,'' LTRANEB = '',L5,'' LTSUP = '',L5,'' LTTQSAT = '',L5,/&
     &,'' LTHMT = '',L5,'' LTSOL = '',L5,'' LTVEG = '',L5,/&
     &,'' LTDRME = '',L5,'' LTOZONE = '',L5,'' LTNEBC = '',L5,/&
     &,'' LTNEBT = '',L5,'' LTDROV = '',L5,'' LTDRAC = '',L5 &
     &,'' LTRADIN = '',L5 &
     &)')&
 &LTNEBR,LTCOEFK,LTCVIMP,LTDIFUS,LTDRAG,LTDRO,LTPLUIS,LTPLUIE,&
 &LTRANEB,LTSUP,LTTQSAT,LTHMT,LTSOL,LTVEG,LTDRME,LTOZONE,LTNEBC,&
 &LTNEBT,LTDROV,LTDRAC,LTRADIN
WRITE(UNIT=KULOUT,FMT='('' NBITER = '',I2,'' NDPSFI = '',I2,'' NPHYREP = '',I2)') &
 &NBITER,NDPSFI,NPHYREP
WRITE(UNIT=KULOUT,FMT='('' NOIR = '',I2)')NOIR

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMSIMPHL '')')
WRITE(UNIT=KULOUT,FMT='('' LSIMPH= '',L5,'' LTRAJPS = '',L5 &
   &,'' LIOTRPS = '',L5,'' LSMOOTHD = '',L5,'' LSMOOTHA = '',L5 &
   &,'' LCLOUDS = '',L5 )')&
   &LSIMPH,LTRAJPS,LIOTRPS,LSMOOTHD,LSMOOTHA,LCLOUDS
WRITE(UNIT=KULOUT,FMT='('' LCVRASP = '',L5,'' LGWDSP = '',L5 &
     &,'' LRAYSP = '',L5,'' LSTRASP = '',L5,'' LVDIFSP = '',L5 &
     &)')&
   &LCVRASP,LGWDSP,LRAYSP,LSTRASP,LVDIFSP
WRITE(UNIT=KULOUT,FMT='('' COMMON YOMRCOEF '')')
WRITE(UNIT=KULOUT,FMT='('' LRCOEF= '',L5,'' LIORC = '',L5 &
   &,'' LTLADDIA = '',L5,'' LGLOBRAD = '',L5)')&
   &LRCOEF,LIORC,LTLADDIA,LGLOBRAD

! TEST OF CONSISTENCY FOR RADIATION SCHEMES

IF(LMPHYS) THEN
  IF((LRAY.AND.LRAYFM).OR.(LRAY.AND.LRAYFM15).OR.(LRAYFM15.AND.LRAYFM)) THEN
    WRITE(NULOUT,'('' WARNING - 2 RADIATION SCHEMES... '')')
    CALL ABOR1('SU0PHY: ABOR1 CALLED')
  ENDIF
ENDIF

!     TESTS OF CONSISTENCY INSIDE YOMPHY

IF(LSTRAS.AND.LRNUMX)THEN
  WRITE(NULOUT,FMT='('' ACPLUIS AND LRNUMX ARE NOT COMPATIBLE''&
   &,''      FOR THE MOMENT'')')
  CALL ABOR1('SU0PHY: ABOR1 CALLED')
ENDIF

!     TESTS OF CONSISTENCY BETWEEN YOMPHY AND INITIALIZATION

IF (.NOT.LMPHYS.AND..NOT.LEPHYS) THEN
! Normal Mode Initialisation
  IF (LNMIRQ.AND.LNMIDB.AND.LTIDCEP) THEN
    WRITE(NULOUT,FMT='('' YOMPHY AND YOMNMIA ARE NOT COMPATIBLE'')')
    CALL ABOR1(' DIABATIC NMI WITHOUT PHYSICS !')
  ENDIF
! Digital Filter Initialisation
  IF ((NEINI == 2.OR.NEINI == 4).AND.NEDFI >= 2) THEN
    IF (NEDFI <= 5) THEN
      WRITE(NULOUT,FMT='('' YOMPHY AND YEMDFI ARE NOT COMPATIBLE'')')
      CALL ABOR1(' DIABATIC DFI WITHOUT PHYSICS !')
    ELSE
      WRITE(NULOUT,FMT='('' CAUTION : FORWARD DFI WITHOUT PHYSICS'')')
    ENDIF
  ENDIF
ENDIF

WRITE(UNIT=KULOUT,FMT='('' COMMON YOEPHY '')')
WRITE(UNIT=KULOUT,FMT='('' LEPHYS = '',L5,'' LEOCON = '',L5 &
     &,'' LEAERO = '',L5,'' LECOND = '',L5,'' LECUMF = '',L5 &
     &)')&
 &LEPHYS,LEOCON,LEAERO,LECOND,LECUMF
WRITE(UNIT=KULOUT,FMT='('' LEDCLD = '',L5,'' LEGWDG = '',L5 &
     &,'' LEOZOC = '',L5,'' LEQNGT = '',L5,'' LERADC = '',L5 &
     &,'' LEO3CH = '',L5)')&
 &LEDCLD,LEGWDG,LEOZOC,LEQNGT,LERADC,LEO3CH
WRITE(UNIT=KULOUT,FMT='('' LERADI = '',L5,'' LESATU = '',L5 &
     &,'' LESHCV = '',L5,'' LESURF = '',L5,'' LEVDIF = '',L5 &
     &)')&
 &LERADI,LESATU,LESHCV,LESURF,LEVDIF
WRITE(UNIT=KULOUT,FMT='('' LEPCLD = '',L5,'' LEMETHOX= '',L5 &
     &)')&
 &LEPCLD,LEMETHOX

IF (LETRAJP) THEN
  WRITE(UNIT=KULOUT,FMT='('' ======================== '')')
  WRITE(UNIT=KULOUT,FMT='('' LINEAR PHYSICS ACTIVATED '')')
  WRITE(UNIT=KULOUT,FMT='('' ======================== '')')
  WRITE(UNIT=KULOUT,FMT='('' LERADI2 = '',L4 &
   &,'' LERADS2 = '',L4 &
   &,'' LEDCLD2 = '',L4 &
   &,'' LEVDIF2 = '',L4 &
   &,'' LEGWDG2 = '',L4 &
   &)')&
   &LERADI2,LERADS2,LEDCLD2,LEVDIF2,LEGWDG2
  WRITE(UNIT=KULOUT,FMT='('' LECUMF2 = '',L4 &
   &,'' LECUBM2 = '',L4 &
   &,'' LECOND2 = '',L4 &
   &,'' LEQNGT2 = '',L4 &
   &,'' LESURF2 = '',L4 &
   &)')&
   &LECUMF2,LECUBM2,LECOND2,LEQNGT2,LESURF2
  WRITE(UNIT=KULOUT,FMT='('' LEKPERT = '',L4)')LEKPERT
  WRITE(UNIT=KULOUT,FMT='('' ======================== '')')
ELSE
  WRITE(UNIT=KULOUT,FMT='('' ============================ '')')
  WRITE(UNIT=KULOUT,FMT='('' LINEAR PHYSICS NOT ACTIVATED '')')
  WRITE(UNIT=KULOUT,FMT='('' ============================ '')')
ENDIF

WRITE(UNIT=KULOUT,FMT='('' LSPHLC = '',L5,'' LVDFLC = '',L5 &
 &,'' LVDFDS = '',L5,'' LSDRLC = '',L5,'' LSDRDS = '',L5)')&
 &LSPHLC,LVDFLC,LVDFDS,LSDRLC,LSDRDS
WRITE(UNIT=KULOUT,FMT='('' LCZDEB = '',L5,'' LZMCON = '',L5 &
 &,'' LKEXP  = '',L5)') LCZDEB,LZMCON,LKEXP
WRITE(UNIT=KULOUT,FMT='('' ALPHA  = '',E16.6)') ALPHA
WRITE(UNIT=KULOUT,FMT='('' AH0    = '',E16.6,''m'')') AH0
WRITE(UNIT=KULOUT,FMT='('' USTARL = '',E16.6,''m s-1'')') USTARL
WRITE(UNIT=KULOUT,FMT='('' USTARS = '',E16.6,''m s-1'')') USTARS
WRITE(UNIT=KULOUT,FMT='('' ALANDZ0= '',E16.6,''m'')') ALANDZ0
WRITE(UNIT=KULOUT,FMT='('' ASEAZ0 = '',E16.6,''m'')') ASEAZ0
WRITE(UNIT=KULOUT,FMT='('' NVDFLC = '',I2)') NVDFLC

LEOCON=LEOCON.AND.LEPHYS
IF (LEOCON) THEN
  WRITE(UNIT=KULOUT,FMT='('' LEOCON = '',L5,'' THE ECMWF PHYSICS &
   &PAC &
   &KAGE IS RUN WITH THE OLD-STYLE UNIVERSAL CONSTANTS ''&
   &)')&
   &LEOCON
ENDIF

IF (LEDYNT) THEN
  WRITE(UNIT=KULOUT,FMT='('' LEDYNT = '',L5,'' THE ECMWF PHYSICS &
   &PAC &
   &KAGE IS RUN WITH THE Q,T,U,V,SP DYNAMICAL TENDENCIES AS &
   &INPUTS ''&
   &)')&
   &LEDYNT
ELSE
  WRITE(UNIT=KULOUT,FMT='('' LEDYNT = '',L5,'' THE ECMWF PHYSICS &
   &PAC &
   &KAGE IS RUN WITH ONLY THE Q DYNAMICAL TENDENCY AS INPUT ''&
   &)')&
   &LEDYNT
ENDIF

IF (LEZERO) THEN
  WRITE(UNIT=KULOUT,FMT='('' LEZERO = '',L5,'' THE ECMWF PHYSICS &
   &PAC &
   &KAGE IS RUN WITHOUT SEQUENTIAL ADJUSTMENT OF INPUTS ''&
   &)')&
   &LEZERO
ELSE
  WRITE(UNIT=KULOUT,FMT='('' LEZERO = '',L5,'' THE ECMWF PHYSICS &
   &PAC &
   &KAGE IS RUN WITH SEQUENTIAL ADJUSTMENT OF INPUTS ''&
   &)')&
   &LEZERO
ENDIF
IF (LAGPHY) THEN
  WRITE(UNIT=KULOUT,FMT='('' LAGPHY = '',L5,'' THE PHYSICS PAC &
   &KAGE IS CALLED AFTER THE DYNAMICS IN LAGGED MODE ''&
   &)')&
   &LAGPHY
ELSE
  WRITE(UNIT=KULOUT,FMT='('' LAGPHY = '',L5,'' THE PHYSICS PAC &
   &KAGE IS CALLED BEFORE THE DYNAMICS ''&
   &)')&
   &LAGPHY
ENDIF
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SU0PHY
