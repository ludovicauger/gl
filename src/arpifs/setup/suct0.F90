#ifdef VPP
!OCL SCALAR
#endif
SUBROUTINE SUCT0(KULOUT)

!**** *SUCT0*   - Routine to initialize level 0 control common

!     Purpose.
!     --------
!           Initialize level 0 control commons
!**   Interface.
!     ----------
!        *CALL* *SUCT0(KULOUT)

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
!        Called by SU0YOMA.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   D.Salmond (15-10-01) FULLIMP mods
!   R. El Khatib  : 01-03-19 N3DINI+LFPART2 for tests
!   Modified 01-07-06 by K. YESSAD: lvercor=.true. for SL3TL.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib 02-01-21 default value for LSLAG
!   Modified 03-01-03 by J. HAGUE: added MASS VF Option (N_VMASS)
!   J. Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 02-09-06 by C. Moussy( via jma): LTENC,LALLTC,RTENC
!   Modified 03-01-21 by D.Giard : no LSLAG for creation of clim files
!   01-Oct-2003 M. Hamrud   CY28 Cleaning
!   Dec-2003 K. YESSAD   remove NOPGMR; move LSIDG to SUDYN/YOMDYN.
!   26-Feb-2004 C. Fischer  some extra default initialization for yemct0
!   09-Jun-2004 J. Masek    NH cleaning (LPC_NOTR, LFULLIMP, LVSLWBC)
!   07-Jul-2004 K. Yessad   LPC_XIDT has moved in YOMDYN/SUDYN.
!   21-Jan-2004 C. Temperton Fix for SWE
!   21-Dec-2004 S. Saarinen Introduced LSCREEN_OPENMP
!   15-Mar-2005 R. El Khatib Setup N_VMASS moved to SUJFH
!   25-Nov-2004 Y. Seity Init. LAROME key
!   G. Desroziers and K. Yessad (sept 2005):
!    - split option LTRAJHR into LTRAJHR_ALTI and LTRAJHR_SURF.
!    - adapt option LTRAJHR to METEO-FRANCE configurations.
!   16-Jan-2006 A. Alias Init. CLIMATE (NFRCORM)
!   06-Jun-2006 M. Ko"hler  Single Column Model option (LSCMEC) 
!   15-May-2006 K. Yessad: ABOR1 when LSPRT with EUL scheme.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   23-Oct-2008 R. El Khatib CFPATH now a directory ending with a '/'
!   K. Yessad (Sep 2008): prune conf 951.
!   K. Yessad (Sep 2008): LREGETA -> LREGETA+LVFE_REGETA.
!   07-Aug-2009 A. Alias NSFXHISTS/NFRSFXHIS replace NSHISTS/NFSRHIS
!                        and LCALLSFX introduced
!   K. Yessad (Aug 2009): prune conf 912, externalise conf 911.
!   K. Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!   K. Yessad (Aug 2009): remove LSITRIC option
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!   A. Alias  (Feb 2011): LSFXLSM added
!   R. El Khatib 10-Aug-2011 LIOLEVG management
!   D. Degrauwe  (Feb 2012): LARPEGEF_WRGP_HIST added
!   K. Yessad (Feb 2012): add LR3D, LR2D, LRSHW, LRVEQ.
!   R. El Khatib : 01-Mar-2012 (LFPOS,LFPSPEC) => NFPOS ; LECFPOS added
!   R. El Khatib : 26-Jul-2012 Do not overwrite NFPOS if (LFPART2)
!   P. Marguinaud: 11-Sep-2012 More namelist parameters
!   P. Marguinaud: 15-May-2013 Remove LARPEGEF_WRGP_HIST
!   P. Marguinaud: 10-Oct-2013 Initialize namelist parameters NHISTSMIN,
!   NSFXHISTSMIN, NPOSTSMIN
! End Modifications
!      ----------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMARG   , ONLY : NUCONF=>NCONF      ,NUSTOP=>NSTOP      ,NUECMWF=>NECMWF, &
 &                    NUSLAG=>NSLAG      ,CUNMEXP=>CNMEXP    ,LUELAM=>LELAM  , &
 &                    UTSTEP=>TSTEP      ,UGEMU              ,NSUPERSEDE
USE YOMCT0   , ONLY : JPNPST   ,NPOSTS   ,NHISTS   ,NPISPS   ,NGDITS   , &
 &                    NSDITS   ,NDHFGTS  ,NDHFZTS  ,NDHFDTS  ,NDHPTS   , &
 &                    NMASSCONS,CNMEXP   ,CFPNCF   ,CFCLASS  ,CTYPE    , &
 &                    CNPPATH  ,CFDIRLST ,CNDISPP  ,NCONF    ,NTASKS   , &
 &                    NCYCLE   ,NSTART   ,NSTOP    ,NQUAD    ,N2DINI   , &
 &                    NSPPR    ,NFRPOS   ,NFRISP   ,NFRHIS   ,N3DINI   , &
 &                    NFRGDI   ,NFRSDI   ,NCNTVAR  ,NFRDHFG  ,NFRDHFZ  , &
 &                    NFRDHFD  ,NFRDHP   ,NFRCO    ,NPRGPEW  ,NPRINTLEV, &
 &                    NFRMASSCON,N6BINS  ,LNF      ,LFDBOP   ,LGRBOP   , &
 &                    LARPEGEF ,LSMSSIG  ,CMETER   ,CEVENT   ,LSLAG    ,LTWOTL   , &
 &                    LARPEGEF_TRAJHR    ,LARPEGEF_TRAJBG,LVFE_REGETA  , &
 &                    NFPOS    ,LFPART2  ,LOPDIS   ,LREGETA  ,LSPRT    , &
 &                    LNHDYN   ,LCANARI  ,LOLDPP   ,LGUESS   ,LOBS     , &
 &                    LOBSC1   ,LOBSREF  ,LSIMOB   ,LELAM    ,LRPLANE  , &
 &                    LFBDAP   ,LBACKG   ,LMINIM   ,LSCREEN  ,LREFOUT  , &
 &                    LMONITORING                                      , &
 &                    L_SCREEN_CALL, L_SPLIT_SCREEN,LINFLAT  ,LINFLP9  , &
 &                    LINFLF1  ,LRFRIC   ,LALLOPR  ,LNOBGON  ,LREFGEN  , &
 &                    LCASIG   ,LRUBC    ,LRETCFOU ,LWRTCFOU ,           &
 &                    LRFOUTCNORM        ,LRGPTCNORM         ,LVERCOR  , &
 &                    NPROC    ,LIFSTRAJ ,LIFSMIN  ,LPC_FULL ,LPC_NESC , &
 &                    LAROME   ,LPC_CHEAP,LPC_NESCT,LECFPOS  , &
 &                    NINTERPTRAJ, NINTERPINCR     ,LSCREEN_OPENMP,&
 &                    NFRCORM  ,LSFORC   ,LSFORCS  ,LSCMEC   ,LSPBSBAL , &
 &                    NSFXHISTS,NFRSFXHIS, &
 &                    LARPEGEF_RDGP_INIT,LARPEGEF_RDGP_TRAJHR,LARPEGEF_RDGP_TRAJBG,&
 &                    LCALLSFX,LSFXLSM,LR3D,LR2D,LRSHW,LRVEQ,LIOLEVG,LECMWF,&
 &                    LWRSPECA_GP,LSUSPECA_GP,LWRSPECA_GP_UV,LSUSPECA_GP_UV,&
 &                    NHISTSMIN, NSFXHISTSMIN, NPOSTSMIN
USE YOMDYN   , ONLY : TSTEP
USE YOMFPC   , ONLY : CFPFMT   ,LFPNHPD  ,LFPNHVD
USE YOMGSTATS, ONLY : LSYNCSTATS         ,LSTATS   ,LSTATS_OMP         , &
 &                    LSTATS_COMMS       ,LTRACE_STATS       ,           &
 &                    LDETAILED_STATS    ,LXML_STATS
USE YOMIOPNH , ONLY : LTRAJNH
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   
USE YOMMP0   , ONLY : MP_TYPE  ,MBX_SIZE
USE YOMOPH   , ONLY : CFPATH
USE YOMPLDSW , ONLY : LOPT_SCALAR,LOPT_RS6K
USE YOMSLPHY , ONLY : LSLPHY
USE YOMSLREP , ONLY : LSLADREP ,LVECADIN

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!      ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: J,ICONF
LOGICAL :: LLVERCOR,LL_CONF_EXISTS,LL_CONF_ONEPROCONLY
REAL(KIND=JPRB) :: ZUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "namct0.nam.h"

!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUCT0',0,ZHOOK_HANDLE)

!      ----------------------------------------------------------------
!*       1.    SET DEFAULT VALUES.
!              -------------------

LMSGINIT=.FALSE.

!     1.1 Set implicit default values

IF (NCONF < 1) NCONF=1
LSLAG=.TRUE.

LPC_FULL=.FALSE.
LPC_CHEAP=.FALSE.
LPC_NESCT=.FALSE.
LPC_NESC=.FALSE.

!     Forcing
LSFORC=.FALSE.
LSFORCS=.FALSE.

!     Model
IF (LFPART2) THEN
  LELAM=(CFPFMT == 'LELAM').OR.(CFPFMT == 'LALON')
  LRPLANE=CFPFMT == 'LELAM'
ELSE
  LELAM=LUELAM
  IF (NSUPERSEDE==1) THEN
    IF (LELAM) THEN
      LRPLANE=UGEMU(2) >= 0.0_JPRB
    ELSE
      LRPLANE=.FALSE.
    ENDIF
  ELSE
    LRPLANE=.FALSE.
  ENDIF
ENDIF
!     Version and name of experiment 
IF (.NOT.LFPART2) THEN
  IF(NUECMWF == 1) THEN
    LECMWF=.TRUE.
  ELSEIF (NUECMWF == 2) THEN
    LECMWF=.FALSE.
  ENDIF
  CNMEXP=CUNMEXP
ENDIF

! AROME key
LAROME=.FALSE.

! SURFEX key
LCALLSFX=.TRUE.
LSFXLSM=.FALSE.

! ECMWF Single Column Model off by default
LSCMEC=.FALSE.

!     Quadrature
NQUAD =1

!     Interpolation methods applied to trajectory and increments
NINTERPTRAJ =1
NINTERPINCR =1

!     Configuration
IF (NUCONF > 0) THEN
  NCONF=NUCONF
!     else NCONF is the namelist value (default is 1)
ENDIF

!     time step
TSTEP=UTSTEP

!     Number of time steps
IF(NUSTOP >= 0) THEN
  NSTOP=NUSTOP
ELSE
  NSTOP=2
ENDIF
!     Advection scheme
IF(NUSLAG >= 0) LSLAG=(NUSLAG==3)

!     Other variables may depend of the previous ones and the command line arg.

LALLOPR  =.FALSE.
NPRINTLEV= 0
NFRGDI=1
NFRHIS=1
NFRISP=1
NFRPOS=1
NFRSDI=1
NFRMASSCON=NSTOP+999999
NMASSCONS(:)=0

LSCREEN =.FALSE.
LSCREEN_OPENMP =.TRUE.
L_SPLIT_SCREEN=.FALSE.
L_SCREEN_CALL=.TRUE.
LMONITORING=.FALSE.
LREFOUT =.FALSE.
LREFGEN =.FALSE.
LSPBSBAL=.FALSE.
LOLDPP  =.FALSE.
LOPDIS=.TRUE.
NTASKS = 1
LINFLAT=.FALSE.
LINFLP9=.FALSE.
LINFLF1=.FALSE.
LIOLEVG=.TRUE.

NHISTSMIN=0
NSFXHISTSMIN=0
NPOSTSMIN=0

IF (LECMWF) THEN
  LOLDPP  =.TRUE.
  LTWOTL=.TRUE.
  LSPRT =.TRUE.
  LRFRIC=.TRUE.
  LNHDYN=.FALSE.
  LTRAJNH=.FALSE.
  LRUBC =.FALSE.
  LOBSC1=.FALSE.
  LOBS  =.FALSE.
  LSLPHY=.TRUE.
  NFRSFXHIS=1
  NSFXHISTS(:)=0
  IF(NUCONF == 2) THEN
    LOBSC1=.TRUE.
    NUCONF=1
    NCONF=1
    LIFSTRAJ=.true.
  ELSE
    LIFSTRAJ=.false.
  ENDIF
  LARPEGEF=.FALSE.
  LARPEGEF_TRAJHR=.FALSE.
  LARPEGEF_TRAJBG=.FALSE.
  LARPEGEF_RDGP_INIT=.FALSE.
  LARPEGEF_RDGP_TRAJHR=.FALSE.
  LARPEGEF_RDGP_TRAJBG=.FALSE.
  LGRBOP  =.TRUE.
  LFDBOP  =.TRUE.
  IF((NCONF == 1.OR.NCONF == 302).AND.LOBSC1) THEN
    LOBS=.TRUE.
    NFRHIS=1000
    NHISTS(0)=1
    NHISTS(1)=1
  ENDIF
  IF(NCONF/100 == 1) THEN
    LOBS=.TRUE.
  ENDIF
  IF(NCONF /= 1 .AND. NCONF /= 302) THEN
    LOPDIS=.FALSE.
  ENDIF
  LSMSSIG =.FALSE.
  CMETER='smsmeter'
  CEVENT='smsevent'
  LFBDAP=.FALSE.
  LNF   =.TRUE.
  CFPATH='./ '
  CFCLASS='rd'
  IF (ABS(NCONF)/100 == 8) THEN
    CTYPE='sg'
  ELSE
    CTYPE='fc'
  ENDIF
  CNPPATH=' '
  CNDISPP=' '
  CFDIRLST=' '
  NSTART=0
  N2DINI=1
  N3DINI=0
  NSPPR =0
  NFRPOS=NSTOP
  NFRISP=1
  NFRHIS=NSTOP
  NFRCO =0
  NFRGDI=1
  NFRSDI=24
  NFRDHFG=4
  NFRDHFZ=4
  NFRDHFD=4
  NFRDHP=48
  N6BINS=6
  DO J=0,JPNPST
    NPOSTS(J)=0
    NPISPS(J)=0
    NHISTS(J)=0
    NGDITS(J)=0
    NSDITS(J)=0
    NDHFGTS(J)=0
    NDHFZTS(J)=0
    NDHFDTS(J)=0
    NDHPTS(J)=0
  ENDDO
  NPISPS(0)=1
  NPISPS(1)=100000
  LCANARI=.FALSE.
  LNOBGON=.FALSE.
  IF (NCONF==131) THEN
    LGUESS=.TRUE.
  ELSE
    LGUESS=.FALSE.
  ENDIF
  IF(NCONF/100 == 1)THEN
    LBACKG=.TRUE.
  ELSE
    LBACKG=.FALSE.
  ENDIF
  IF ((NCONF/100 == 1).OR.(NCONF/100 == 8).OR.(NCONF == 923))THEN
    LMINIM=.TRUE.
  ELSE
    LMINIM=.FALSE.
  ENDIF
  LOBSREF=.FALSE.
  LSIMOB=.FALSE.
  NCNTVAR = 2
  LREGETA=.FALSE.
  LVFE_REGETA=.FALSE.
  CFPNCF='ncf927'
ELSE
  ! ky: set provisional value to avoid unitialised values;
  !     some of them will be modified below according to conf.
  DO J=0,JPNPST
    NPOSTS(J)=0
    NPISPS(J)=0
    NHISTS(J)=0
    NGDITS(J)=0
    NSDITS(J)=0
    NDHFGTS(J)=0
    NDHFZTS(J)=0
    NDHFDTS(J)=0
    NDHPTS(J)=0
    NSFXHISTS(J)=0
  ENDDO

  IF(NUCONF == 2) THEN
    LOBSC1=.TRUE.
    NUCONF=1
    NCONF=1
    LOBS=.TRUE.
    NFRHIS=1000
    NHISTS(0)=1
    NHISTS(1)=1
  ELSE
    LOBSC1=.FALSE.
    LOBS=.FALSE.
  ENDIF
  LSLPHY=.FALSE.
  LTWOTL=.TRUE.
  LSPRT =.FALSE.
  LRFRIC=.FALSE.
  LNHDYN=.FALSE.
  LTRAJNH=.FALSE.
  LRUBC =.FALSE.
  LARPEGEF=.TRUE.
  LARPEGEF_TRAJHR=.TRUE.
  LARPEGEF_TRAJBG=.TRUE.
  LARPEGEF_RDGP_INIT=.FALSE.
  LARPEGEF_RDGP_TRAJHR=.FALSE.
  LARPEGEF_RDGP_TRAJBG=.FALSE.
  LFBDAP=.TRUE.
  NFRSFXHIS=1
  NSFXHISTS(:)=0
  IF (NSUPERSEDE==1.OR.LFPART2) THEN
    IF (NCONF == 1 .OR. NCONF == 302) THEN
      NFRHIS=1
      NHISTS(0)=-10
      NHISTS(1)=-0
      NHISTS(2)=-6
      NHISTS(3)=-12
      NHISTS(4)=-18
      NHISTS(5)=-24
      NHISTS(6)=-30
      NHISTS(7)=-36
      NHISTS(8)=-48
      NHISTS(9)=-60
      NHISTS(10)=-72
      NFRPOS=1
      NPOSTS(0)=-10
      NPOSTS(1)=-0
      NPOSTS(2)=-6
      NPOSTS(3)=-12
      NPOSTS(4)=-18
      NPOSTS(5)=-24
      NPOSTS(6)=-30
      NPOSTS(7)=-36
      NPOSTS(8)=-48
      NPOSTS(9)=-60
      NPOSTS(10)=-72
      NFRSDI=20
      NFRISP=1
      DO J=11,JPNPST
        NPOSTS(J)=0
        NHISTS(J)=0
      ENDDO
      DO J=0,JPNPST
        NGDITS(J)=0
        NSDITS(J)=0
        NDHFGTS(J)=0
        NDHFZTS(J)=0
        NDHFDTS(J)=0
        NDHPTS(J)=0
        NPISPS(J)=0
      ENDDO
      NPISPS(0)=1
      NPISPS(1)=100000
    ELSEIF (NCONF == 701) THEN
      NFRHIS=1
      NFRPOS=4
      NFRISP=1
      NFRSDI=1
      NHISTS(0)=-1
      NHISTS(1)=-0
      DO J=0,JPNPST
        NPOSTS(J)=0
        NPISPS(J)=0
        NGDITS(J)=0
        NSDITS(J)=0
        NDHFGTS(J)=0
        NDHFZTS(J)=0
        NDHFDTS(J)=0
        NDHPTS(J)=0
      ENDDO
      NPISPS(0)=1
      NPISPS(1)=100000
      DO J=2,JPNPST
        NHISTS(J)=0
      ENDDO
    ELSEIF (NCONF == 131) THEN
      NFRHIS=1
      NFRPOS=4
      NFRSDI=1
      NFRISP=1
      DO J=0,JPNPST
        NPOSTS(J)=0
        NHISTS(J)=0
        NGDITS(J)=0
        NPISPS(J)=0
        NSDITS(J)=0
        NDHFGTS(J)=0
        NDHFZTS(J)=0
        NDHFDTS(J)=0
        NDHPTS(J)=0
      ENDDO
    ENDIF
  ELSE
    NFRHIS=1
    NFRPOS=4
    NFRISP=1
    NFRSDI=1
    DO J=0,JPNPST
      NPOSTS(J)=0
      NPISPS(J)=0
      NHISTS(J)=0
      NGDITS(J)=0
      NSDITS(J)=0
      NDHFGTS(J)=0
      NDHFZTS(J)=0
      NDHFDTS(J)=0
      NDHPTS(J)=0
    ENDDO
    NPISPS(0)=1
    NPISPS(1)=100000
  ENDIF
  N6BINS=0
  LREGETA=.FALSE.
  LVFE_REGETA=.FALSE.
  IF (NCONF == 701) THEN
    LCANARI=.TRUE.
    LSIMOB=.FALSE.
    LOBS=.TRUE.
  ELSE
    LCANARI=.FALSE.
    LSIMOB=.TRUE.
    LOBS=.FALSE.
  ENDIF
  LSMSSIG =.FALSE.
  LFDBOP=.FALSE.
  LGRBOP=.FALSE.
  LNF   =.TRUE.
  NCYCLE=0
  CFPATH='./ '
  CFCLASS='rd'
  IF (ABS(NCONF)/100 == 8) THEN
    CTYPE='sg'
  ELSE
    CTYPE='fc'
  ENDIF
  CNPPATH=' '
  CNDISPP=' '
  CFDIRLST=' '
  NSTART=0
  N2DINI=1
  N3DINI=0
  NSPPR =0
  NFRCO =0
  NFRGDI=1
  NFRDHFG=4
  NFRDHFZ=4
  NFRDHFD=4
  NFRDHP=48
  LGUESS=.TRUE.
  IF(NCONF/100 == 1)THEN
    LBACKG=.TRUE.
  ELSE
    LBACKG=.FALSE.
  ENDIF
  IF ((NCONF/100 == 1).OR.(NCONF/100 == 8).OR.(NCONF == 923))THEN
    LMINIM=.TRUE.
  ELSE
    LMINIM=.FALSE.
  ENDIF
  LOBSREF=.FALSE.
  NCNTVAR = 2
  CFPNCF='ncf927'
ENDIF
IF (.NOT.LFPART2) NFPOS=0

LRETCFOU=.FALSE.
LWRTCFOU=.FALSE.
LRFOUTCNORM=.FALSE.
LRGPTCNORM=.FALSE.
LCASIG=.FALSE.
LVERCOR=.FALSE.

LSLADREP=.FALSE.
IF(LOPT_SCALAR) THEN
  LVECADIN=.FALSE.
ELSE
  LVECADIN=.TRUE.
ENDIF  

NFRCORM=0

!      ----------------------------------------------------------------
!*       2.    Modifies default values.
!              -----------------------

!        2.1   Read namelist

CALL POSNAM(NULNAM,'NAMCT0')
READ(NULNAM,NAMCT0)

!        2.2   Reset values and test

IF (.NOT.LECMWF.AND.NFPOS==0) THEN
  CNPPATH=' '
ENDIF

ZUNIT=3600._JPRB
IF ((UTSTEP > 0.0_JPRB).AND.(NFRPOS < 0)) THEN
  NFRPOS=NINT((REAL(-NFRPOS,JPRB)*ZUNIT)/UTSTEP)
ENDIF
IF ((UTSTEP > 0.0_JPRB).AND.(NFRISP < 0)) THEN
  NFRISP=NINT((REAL(-NFRISP,JPRB)*ZUNIT)/UTSTEP)
ENDIF
IF ((UTSTEP > 0.0_JPRB).AND.(NFRHIS < 0)) THEN
  NFRHIS=NINT((REAL(-NFRHIS,JPRB)*ZUNIT)/UTSTEP)
ENDIF
IF ((UTSTEP > 0.0_JPRB).AND.(NFRSFXHIS < 0)) THEN
  NFRSFXHIS=NINT((REAL(-NFRSFXHIS,JPRB)*ZUNIT)/UTSTEP)
ENDIF
IF ((UTSTEP > 0.0_JPRB).AND.(NFRSDI < 0)) THEN
  NFRSDI=NINT((REAL(-NFRSDI,JPRB)*ZUNIT)/UTSTEP)
ENDIF

ICONF=NCONF/100

IF (LFPART2) THEN
  N3DINI=0
  LSLAG=.FALSE.
  CTYPE='an'
  IF (LFPNHPD.AND.LFPNHVD) THEN
    LNHDYN=.TRUE.
  ELSEIF (LFPNHPD.OR.LFPNHVD) THEN
    IF (LFPNHPD) THEN
      WRITE (KULOUT,*) 'VERTICAL DIVERGENCE MISSING IN REQUEST'
    ELSE
      WRITE (KULOUT,*) 'PRESSURE DEPARTURE MISSING IN REQUEST'
    ENDIF
    CALL ABOR1('SUCT0: ABOR1 CALLED')
  ENDIF
ENDIF
IF ( NCONF /= 131 .AND. NCONF /= 701 ) THEN
  LSIMOB=.TRUE.
ENDIF

IF (NCONF /= 1 .AND. NCONF /= 302) LOBSC1=.FALSE.
IF (LOBSC1) LSIMOB=.FALSE.
IF (LSIMOB) NCNTVAR=1
IF (NCONF == 801 .AND. LBACKG) NCNTVAR=2
IF (NPRINTLEV > 0) LOPDIS = .TRUE.
IF (NCONF == 701) LSPRT = .FALSE.

IF (NCONF == 131) THEN
  LOBSREF = .TRUE.
ELSE
  LOBSREF = .FALSE.
ENDIF

LR3D=(NCONF == 1.OR.NCONF == 131.OR.NCONF == 302.OR.NCONF == 401 &
 & .OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)
LR2D=(NCONF/100 == 2 .OR. NCONF/10 == 42 .OR. NCONF/10 == 52)
LRSHW=(NCONF == 201.OR.NCONF == 421.OR.NCONF == 521)
LRVEQ=(NCONF == 202.OR.NCONF == 422.OR.NCONF == 522)

! * Ask for non-existing configuration?
LL_CONF_EXISTS=(NCONF == 1) &
 & .OR.(NCONF == 131) &
 & .OR.(NCONF == 201).OR.(NCONF == 202) &
 & .OR.(NCONF == 302) &
 & .OR.(NCONF == 401).OR.(NCONF == 421).OR.(NCONF == 422) &
 & .OR.(NCONF == 501).OR.(NCONF == 521).OR.(NCONF == 522) &
 & .OR.(NCONF == 601) &
 & .OR.(NCONF == 701) &
 & .OR.(NCONF == 801) &
 & .OR.(NCONF == 901) &
 & .OR.(NCONF == 923) &
 & .OR.(NCONF == 931).OR.(NCONF == 932)
IF (.NOT.LL_CONF_EXISTS) THEN
  WRITE (KULOUT,*) 'SUCT0: NCONF=',NCONF,' does not exist.'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Ask for SL scheme for configurations coded only for Eulerian scheme?
IF(LSLAG .AND. (NCONF == 202 .OR. NCONF == 422 .OR. NCONF == 522)) THEN
  WRITE (KULOUT,*)'SEMI-LAGRANGIAN NOT CODED FOR THIS CONFIGURATION!'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * No LSLAG for creation of clim files
IF (LSLAG .AND. NCONF == 923) LSLAG=.FALSE. 

! * Ask for several processors for configurations coded for one processor only?
!   (quid about conf 931,932 ??)
LL_CONF_ONEPROCONLY=(NCONF == 901).OR.(NCONF == 923)
IF (NPROC /= 1 .AND. (LL_CONF_ONEPROCONLY)) THEN
  WRITE (KULOUT,*)'SUCT0: must run conf number',NCONF,' with one proc!'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Ask for E-W distribution for configurations which do not support it?
IF (LR2D.AND.NPRGPEW > 1) THEN
  WRITE (KULOUT,*) ' SUCT0: NPRGPEW MUST BE 1 FOR 2D-MODEL CONFIGURATIONS!'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

IF (LFDBOP) THEN
  LGRBOP=.TRUE.
ENDIF

IF (.NOT.LSLAG) THEN
  IF (.NOT.LSCMEC) THEN
    LTWOTL=.FALSE.
  ENDIF
  LSLPHY=.FALSE.
  LSLADREP=.FALSE.
  LVECADIN=.TRUE.
ENDIF

IF ( LSLPHY.AND.(NCONF /= 1.AND.NCONF /=302)) THEN
  LSLPHY=.FALSE.
ENDIF
ICONF=NCONF/100
LIFSMIN=ANY(SPREAD(ICONF,1,5) ==(/1,4,5,6,8/))
!LIFSMIN=ANY(SPREAD(ICONF,1,6) ==(/1,3,4,5,6,8/))

IF (.NOT.LECMWF) THEN
  ! remark KY+GD: this seems necessary for use at METEO-FRANCE.
  LIFSTRAJ=(NCONF==1)
  WRITE (KULOUT,*)' SUCT0 : LIFSTRAJ=(NCONF==1) ',LIFSTRAJ
ENDIF

! * Use unavailable LSLPHY=T for leap-frog advection schemes?
IF ( LSLPHY.AND..NOT.LTWOTL ) THEN
  WRITE (KULOUT,*)' LSLPHY ONLY ALLOWED WITH TWO-TIME-LEVEL SCHEME!'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Use both LRETCFOU=T and LWRTCFOU=T?
IF (LRETCFOU.AND.LWRTCFOU) THEN
  CALL ABOR1('SUCT0: LRETCFOU and LWRTCFOU cannot be both to TRUE.')
ENDIF

! * reset "lvercor" to .false. in a 2D model.
IF (LVERCOR.AND.LR2D) THEN
  LLVERCOR=.FALSE.
ELSE
  LLVERCOR=LVERCOR
ENDIF
LVERCOR=LLVERCOR

! * provisionally, reset "lvercor" to .false. if "nconf>1" (not yet coded).
IF (LVERCOR.AND.(NCONF /= 1.AND.NCONF /= 302)) THEN
  LLVERCOR=.FALSE.
ELSE
  LLVERCOR=LVERCOR
ENDIF
LVERCOR=LLVERCOR

! * provisionally, reset "lvercor" to .false. if NH model (not yet coded).
IF (LVERCOR.AND.LNHDYN) THEN
  LLVERCOR=.FALSE.
ELSE
  LLVERCOR=LVERCOR
ENDIF
LVERCOR=LLVERCOR

! * Ask for TL or AD code of NH model?
IF (LNHDYN.AND. (ANY(SPREAD(NCONF,1,4) == (/401,501,601,801/)))) THEN  
  WRITE (KULOUT,*) &
   & 'SUCT0: LNHDYN TL and AD currently not coded'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Use LARPEGEF_TRAJHR=T when LARPEGEF=F?
IF (LARPEGEF_TRAJHR.AND.(.NOT.LARPEGEF)) THEN
  WRITE (KULOUT,*) &
   & 'SUCT0: if LARPEGEF_TRAJHR=.TRUE., LARPEGEF must be set to .TRUE.'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Use LARPEGEF_TRAJBG=T when LARPEGEF=F?
IF (LARPEGEF_TRAJBG.AND.(.NOT.LARPEGEF)) THEN
  WRITE (KULOUT,*) &
   & 'SUCT0: if LARPEGEF_TRAJBG=.TRUE., LARPEGEF must be set to .TRUE.'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Use LARPEGEF_RDGP=T when LARPEGEF=F?
IF (LARPEGEF_RDGP_INIT.AND.(.NOT.LARPEGEF)) THEN
  WRITE (KULOUT,*) &
   & 'SUCT0: if LARPEGEF_RDGP_INIT=.TRUE., LARPEGEF must be set to .TRUE.'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Use LARPEGEF_RDGP_TRAJHR=T when LARPEGEF_TRAJHR=F?
IF (LARPEGEF_RDGP_TRAJHR.AND.(.NOT.LARPEGEF_TRAJHR)) THEN
  WRITE (KULOUT,*) &
   & 'SUCT0: if LARPEGEF_RDGP_TRAJHR=.TRUE., LARPEGEF_TRAJHR must be set to .TRUE.'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Use LARPEGEF_RDGP_TRAJBG=T when LARPEGEF_TRAJBG=F?
IF (LARPEGEF_RDGP_TRAJBG.AND.(.NOT.LARPEGEF_TRAJBG)) THEN
  WRITE (KULOUT,*) &
   & 'SUCT0: if LARPEGEF_RDGP_TRAJBG=.TRUE., LARPEGEF_TRAJBG must be set to .TRUE.'
  CALL ABOR1('SUCT0: ABOR1 CALLED')
ENDIF

! * Save T9 arrays in I/O buffer is mandatory in NHS tl ad models
IF (LNHDYN.AND. (ANY(SPREAD(NCONF,1,4) == (/401,501,601,801/)))) THEN  
  LTRAJNH=.TRUE.
ENDIF

! * Restricted usage of Fullpos by ECMWF :
LECFPOS=LECMWF.AND.(NFPOS /= 0)

!      -----------------------------------------------------------
!*       3.    Print final values.
!              ------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMCT0 '')')
WRITE(UNIT=KULOUT,FMT='('' LECMWF = '',L2,'' LSCMEC = '',L2)') LECMWF,LSCMEC
WRITE(UNIT=KULOUT,FMT='('' LNF    = '',L2,'' LFDBOP = '',L2,'' LGRBOP = '',L2 &
 & ,'' LFBDAP = '',L2)') LNF,LFDBOP,LGRBOP,LFBDAP  
WRITE(UNIT=KULOUT,FMT='('' NCONF  = '',I6,'' NTASKS = '',I6,'' NCYCLE = '',I6 )')&
 & NCONF ,NTASKS,NCYCLE  
WRITE(UNIT=KULOUT,FMT='('' CNMEXP = '',A16)')CNMEXP
WRITE(UNIT=KULOUT,FMT='('' CFPATH  = '',A200)') CFPATH
WRITE(UNIT=KULOUT,FMT='('' LSLAG = '',L2,'' LSLPHY = '',L2)')LSLAG,LSLPHY
WRITE(UNIT=KULOUT,FMT='('' LRUBC = '',L2)') LRUBC
WRITE(UNIT=KULOUT,FMT='('' LSPRT = '',L2,'' LNHDYN = '',L2 &
 & ,'' LTRAJNH = '',L2 &
 & ,'' LTWOTL = '',L2,'' LRFRIC = '',L2)')&
 & LSPRT,LNHDYN,LTRAJNH,LTWOTL,LRFRIC  
WRITE(UNIT=KULOUT,FMT='('' LSLADREP = '',L2)')LSLADREP
WRITE(UNIT=KULOUT,FMT='('' LVECADIN = '',L2)')LVECADIN
WRITE(UNIT=KULOUT,FMT='('' LSFORC = '',L2)')LSFORC
WRITE(UNIT=KULOUT,FMT='('' NQUAD  = '',I6,'' N2DINI = '',I6,'' NSPPR  = '',I6)')&
 & NQUAD,N2DINI,NSPPR  
WRITE(UNIT=KULOUT,FMT='('' NINTERPTRAJ = '',I2, &
 & '' NINTERPINCR = '',I2)') NINTERPTRAJ, NINTERPINCR
WRITE(UNIT=KULOUT,FMT='('' NSTART = '',I6,'' NSTOP  = '',I6 &
 & ,'' NFRPOS = '',I6,'' NFRISP = '',I6, '' NFRSFXHIS = '',I6 &
 & ,'' NFRHIS = '',I6,'' NFRGDI = '',I6,'' NFRSDI = '',I6)')&
 & NSTART,NSTOP ,NFRPOS,NFRISP,NFRSFXHIS,NFRHIS,NFRGDI,NFRSDI  
WRITE(UNIT=KULOUT,FMT='('' NFRDHFG = '',I6,'' NFRDHFZ = '',I6,&
 & '' NFRDHFD = '',I6,'' NFRDHP = '',I6,'' N6BINS = '',I6)')&
 & NFRDHFG,NFRDHFZ,NFRDHFD,NFRDHP,N6BINS  
WRITE(UNIT=KULOUT,FMT='('' NFRCO = '',I6)') NFRCO
WRITE(UNIT=KULOUT,FMT='('' NFRCORM = '',I6)') NFRCORM

WRITE(KULOUT,*) ' NPOSTS =  ',NPOSTS(0),(NPOSTS(J),J=1,ABS(NPOSTS(0)))
WRITE(KULOUT,*) ' NPISPS =  ',NPISPS(0),(NPISPS(J),J=1,ABS(NPISPS(0)))
WRITE(KULOUT,*) ' NHISTS =  ',NHISTS(0),(NHISTS(J),J=1,ABS(NHISTS(0)))
WRITE(KULOUT,*) ' NSFXHISTS = ',NSFXHISTS(0),(NSFXHISTS(J),J=1,ABS(NSFXHISTS(0)))
WRITE(KULOUT,*) ' NGDITS =  ',NGDITS(0),(NGDITS(J),J=1,ABS(NGDITS(0)))
WRITE(KULOUT,*) ' NSDITS =  ',NSDITS(0),(NSDITS(J),J=1,ABS(NSDITS(0)))
WRITE(KULOUT,*) ' NDHPTS =  ',NDHPTS(0),(NDHPTS(J),J=1,ABS(NDHPTS(0)))
WRITE(KULOUT,*) ' NDHFGTS = ',NDHFGTS(0),(NDHFGTS(J),J=1,ABS(NDHFGTS(0)))
WRITE(KULOUT,*) ' NDHFZTS = ',NDHFZTS(0),(NDHFZTS(J),J=1,ABS(NDHFZTS(0)))
WRITE(KULOUT,*) ' NDHFDTS = ',NDHFDTS(0),(NDHFDTS(J),J=1,ABS(NDHFDTS(0)))
WRITE(KULOUT,*) ' NMASSCONS = '&
 & ,NMASSCONS(0),(NMASSCONS(J),J=1,ABS(NMASSCONS(0)))  

WRITE(UNIT=KULOUT,FMT='('' LCANARI= '',L2,'' LCASIG= '',L2 &
 & ,'' LGUESS = '',L2,'' LOBSC1 = '',L2 &
 & ,'' LOBSREF= '',L2,'' LOBS = '',L2 &
 & ,'' LSIMOB = '',L2 )')&
 & LCANARI,LCASIG,LGUESS,LOBSC1,LOBSREF,LOBS,LSIMOB  
WRITE(UNIT=KULOUT,FMT='('' LIOLEVG = '',L2)') LIOLEVG
WRITE(UNIT=KULOUT,FMT='('' LSCREEN = '',L2,'' L_SCREEN_CALL = '',L2, &
 & '' L_SPLIT_SCREEN = '',L2,'' LBACKG = '',L2,'' LMINIM = '',L2)') &
 & LSCREEN,L_SCREEN_CALL,L_SPLIT_SCREEN,LBACKG,LMINIM  
WRITE(UNIT=KULOUT,FMT='('' NPRINTLEV  = '',I2,'' LALLOPR = '',L2)') NPRINTLEV,LALLOPR
WRITE(UNIT=KULOUT &
 & ,FMT='('' LELAM  = '',L2,'' LRPLANE  = '',L2)') LELAM,LRPLANE  
WRITE(UNIT=KULOUT,FMT='('' LREGETA = '',L2)') LREGETA
WRITE(UNIT=KULOUT,FMT='('' LVFE_REGETA = '',L2)') LVFE_REGETA
WRITE(UNIT=KULOUT,FMT='('' LARPEGEF = '',L2)') LARPEGEF
WRITE(UNIT=KULOUT,FMT='('' LARPEGEF_TRAJHR = '',L2)') LARPEGEF_TRAJHR
WRITE(UNIT=KULOUT,FMT='('' LARPEGEF_TRAJBG = '',L2)') LARPEGEF_TRAJBG
WRITE(UNIT=KULOUT,FMT='('' LARPEGEF_RDGP_INIT = '',L2)') LARPEGEF_RDGP_INIT
WRITE(UNIT=KULOUT,FMT='('' LARPEGEF_RDGP_TRAJHR = '',L2)') LARPEGEF_RDGP_TRAJHR
WRITE(UNIT=KULOUT,FMT='('' LARPEGEF_RDGP_TRAJBG = '',L2)') LARPEGEF_RDGP_TRAJBG
WRITE(UNIT=KULOUT,FMT='('' NFPOS = '',I3, '' LECFPOS = '',L2)') NFPOS, LECFPOS
WRITE(UNIT=KULOUT,FMT='('' CFPNCF = '',A6,'' LFPART2 = '',L2)')&
 & CFPNCF, LFPART2  
WRITE(UNIT=KULOUT,FMT='('' LOLDPP ='',L2)')LOLDPP
WRITE(UNIT=KULOUT,FMT='('' LAROME ='',L2)')LAROME
WRITE(UNIT=KULOUT,FMT='('' LCALLSFX ='',L2,'' LSFXLSM ='',L2)')LCALLSFX,LSFXLSM  
WRITE(UNIT=KULOUT,FMT='('' LSFORC ='',L2,'' LSFORCS ='',L2)') LSFORC,LSFORCS

IF (NCONF/100 == 1.OR.NCONF == 801) THEN
  IF (NCNTVAR == 1) THEN
    WRITE(NULOUT,'('' NCNTVAR = 1: CONTROL VARIABLES ARE'',&
     & '' MODEL VARIABLES'')')  
  ELSEIF (NCNTVAR == 2) THEN
    WRITE(NULOUT,'('' NCNTVAR = 2: CONTROL VARIABLES ARE'',&
     & '' DEPARTURES FROM THE FIRST GUESS '',/,&
     & '' NORMALIZED BY FORECAST ERROR '',&
     & '' STANDARD DEVIATIONS'',/,&
     & '' PROJECTED ONTO THE EIGENVALUES OF THE '',&
     & '' VERTICAL PREDICTION ERROR CORRELATION'',&
     & '' MATRICES'')')  
  ELSE
    WRITE(NULOUT,'('' NCNTVAR = '',I5)') NCNTVAR
  ENDIF
ENDIF
WRITE(NULOUT,*)'LIFSTRAJ, LIFSMIN=',LIFSTRAJ,LIFSMIN

WRITE(UNIT=KULOUT,FMT='(A,L2,A,L2)')&
 & ' LRETCFOU = ',LRETCFOU,' ; LWRTCFOU = ',LWRTCFOU  
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LRFOUTCNORM(1) = ',LRFOUTCNORM(1)
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LRFOUTCNORM(2) = ',LRFOUTCNORM(2)
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LRFOUTCNORM(3) = ',LRFOUTCNORM(3)
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LRFOUTCNORM(4) = ',LRFOUTCNORM(4)
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LRGPTCNORM(1) = ',LRGPTCNORM(1)
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LRGPTCNORM(2) = ',LRGPTCNORM(2)
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LRGPTCNORM(3) = ',LRGPTCNORM(3)
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LVERCOR = ',LVERCOR

! PC output

WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LPC_FULL = ',LPC_FULL
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LPC_CHEAP = ',LPC_CHEAP
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LPC_NESCT = ',LPC_NESCT
WRITE(UNIT=KULOUT,FMT='(A,L2)') ' LPC_NESC = ',LPC_NESC
WRITE(UNIT=KULOUT,FMT='(A,L2,A,L2)')&
 & ' LOPT_SCALAR = ',LOPT_SCALAR,' LOPT_RS6K = ',LOPT_RS6K  
WRITE(NULOUT,*)'PRINTOUT of SETUPS DONE BEFORE OUTPUT UNIT DEFINED'
WRITE(NULOUT,'(A,I10,A,I10)')&
 & ' MP_TYPE= ',MP_TYPE,' MBX_SIZE= ',MBX_SIZE  
!     ------------------------------------------------------------------
!  GSTATS  printing
WRITE(NULOUT,'(''LSTATS,LSYNCSTATS,LDETAILED_STATS,LXML_STATS '')')
WRITE(NULOUT,'(4(1X,L4))') LSTATS,LSYNCSTATS,LDETAILED_STATS,LXML_STATS
WRITE(NULOUT,'(''LSTATS_COMMS,LSTATS_OMP,LTRACE_STATS '')')
WRITE(NULOUT,'(3(1X,L4))') LSTATS_COMMS,LSTATS_OMP,LTRACE_STATS
WRITE(NULOUT,'(''LMSGINIT'')')
WRITE(NULOUT,'(1(1X,L4))') LMSGINIT
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUCT0',1,ZHOOK_HANDLE)
END SUBROUTINE SUCT0
