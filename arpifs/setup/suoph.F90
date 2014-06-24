SUBROUTINE SUOPH

!**** *SUOPH* - Routine to prepare input/output handling

!     Purpose.   To set up common block YOMOPH which contains file-
!     --------   handling parameters.

!**   Interface.
!     ----------
!        *CALL* *SUOPH*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals :
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-03-01

!     Modifications.
!     --------------
!      M. Janousek: 01-11-26 : NCADFORM - format of FA file frame
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R.Buizza      23-May-2005 Added CFNVAREPS (input file with VAREPS accum fields)
!      G. Desroziers and K. Yessad (sept 2005):
!       - split option LTRAJHR into LTRAJHR_ALTI and LTRAJHR_SURF.
!       - adapt option LTRAJHR to METEO-FRANCE configurations.
!      JD Gril : 03-feb-2006 : default NCADFORM=1
!      R. El Khatib : 23-Oct-2008 : CFPATH now a directory ending with a '/'
!        and used also for CFNHWF + merge with sueoph + cleanings + CEFNLSH in namelist
!      E.Holm        13-Nov-2008 Added CFNBGHRSH/GG, background 
!                                at outer loop resolution.
!      K. Yessad (Jan 2010): remove useless variables.
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!       R. El Khatib 10-Aug-2011 NIOLEVG management
!      P.Marguinaud : 26-Apr-2012 : Handle new parameter NTIMEFMT
!      P. Bechtold 14/05/2012 replace 86400 by INT(RDAY)
!      R. El Khatib 27-Sep-2013 Boyd window in frame
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCT0   , ONLY : CNMEXP, CFCLASS, CTYPE, NCONF, NSTOP, LFDBOP, LARPEGEF, LELAM, LECMWF
USE YOMCST   , ONLY : RDAY 
USE YOMRIP   , ONLY : NINDAT, NSSSSS
USE YOMOPH   , ONLY : CFNSH, CFNGG, CFNISH, CFNIGG, CFNPL, CFNVAREPS, CNMCA, &
 & CFNRF, CFNAN, CFNGR, CFNINSH, CFNINGG, CFNHWF, CFNGSH, CFNGGG, CFNDDH, &
 & CFPATH, CFNBS, CFNBGV, CFNCGL, CFNFGI, CFNANI, CFNFGIG, CFNANIG, LINC, NTIMEFMT, &
 & NFDBREF, NLPATH, MAXFIELD, CFANS, LTIMEP0, NCADFORM, CEFLS, CEFNLSH, LBCINC, &
 & VALHIO, VBHIO, CFNTRAJHRGRID, CFNTRAJHRSPEC, CFNTRAJHRSURF, CFNTRAJHR, &
 & CFNTRAJBGGRID, CFNTRAJBGSPEC, CFNTRAJBG, CFNBGHRSH, CFNBGHRGG
USE YOMVERT  , ONLY : YRVAB
USE YOMGEM   , ONLY : YRGEM
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMLUN   , ONLY : NULNAM, NULERR, NULOUT
USE YOMGRIB  , ONLY : NENSFNB, NLOCGRB, NWINOFF, NSTREAM, NSYSTEM, NMETHOD, &
 & NREFERENCE, NCONSENSUS, NDWD, NMFR, NNCEP, NUKM, NLEG
USE YOMDYN   , ONLY : YRDYN
USE YOMVAR   , ONLY : LFDBERR
USE YOMMP0   , ONLY : NPROC, NWRTOUT
USE YEMDIM   , ONLY : YREDIM
USE YEMGEO   , ONLY : YREGEO
USE SURFACE_FIELDS_MIX, ONLY : YRSURF
USE IOSTREAM_MIX, ONLY : SETUP_IOSTREAM, Y_IOSTREAM_FDB
USE FDBSUBS_MOD, ONLY : IINITFDBSUBS, ISETVALFDBSUBS
USE YOMVV1   , ONLY : DVALH, DVBH

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1) :: CLEG
CHARACTER(LEN=2) :: CLTIME
CHARACTER(LEN=3) :: CLENSFNB,CLWINOFF
CHARACTER(LEN=4) :: CLFDB
CHARACTER(LEN=5) :: CLSYSTEM, CLMETHOD, CLENSNUM
CHARACTER(LEN=8) :: CLREFERENCE, CLDATE
INTEGER(KIND=JPIM) :: ILMO(12),IOPROCS(NPROC)

INTEGER(KIND=JPIM) :: ID1, IDAYINC, IDD, IDMOPL, IINDAT, &
 & IM1, IMM, INBCSP, INBPDG, INGRIB, IPUILA, IOP,JROC,&
 & ISECRUN, ISSSSS, ISTAT, ISTRON, IYYYY, IYYYY1,ILEN, JLEV 

INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(VALHIO)

LOGICAL :: LLGARD=.TRUE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namoph.nam.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "suarpio.intfb.h"
#include "suframe.intfb.h"
#include "sueframe.intfb.h"
#include "updcal.intfb.h"

#include "fcttim.func.h"

!     ------------------------------------------------------------------
ASSOCIATE( &
 & TSTEP=>YRDYN%TSTEP, &
 & NBZONG=>YREDIM%NBZONG, NBZONL=>YREDIM%NBZONL, NEDOM=>YREDIM%NEDOM, &
 & NBIPINCIX=>YREDIM%NBIPINCIX, NBIPINCIY=>YREDIM%NBIPINCIY, &
 & NIOLEVG=>YRDIMV%NIOLEVG, &
 & NDGLG=>YRDIM%NDGLG, NSMAX=>YRDIM%NSMAX, NDLUXG=>YRDIM%NDLUXG, &
 & NDGUNG=>YRDIM%NDGUNG, NMSMAX=>YRDIM%NMSMAX, NDGUXG=>YRDIM%NDGUXG, &
 & NDLUNG=>YRDIM%NDLUNG, NDLON=>YRDIM%NDLON, &
 & RMUCEN=>YRGEM%RMUCEN, RLOCEN=>YRGEM%RLOCEN, NLOENG=>YRGEM%NLOENG, &
 & NSTTYP=>YRGEM%NSTTYP, RSTRET=>YRGEM%RSTRET, NMENG=>YRGEM%NMENG, &
 & ERPK=>YREGEO%ERPK, ELONC=>YREGEO%ELONC, ELATC=>YREGEO%ELATC, &
 & ELON1=>YREGEO%ELON1, ELAT1=>YREGEO%ELAT1, ELON2=>YREGEO%ELON2, &
 & ELAT2=>YREGEO%ELAT2, ELON0=>YREGEO%ELON0, ELAT0=>YREGEO%ELAT0, &
 & EDELX=>YREGEO%EDELX, EDELY=>YREGEO%EDELY, ELX=>YREGEO%ELX, ELY=>YREGEO%ELY, &
 & EXWN=>YREGEO%EXWN, EYWN=>YREGEO%EYWN, LMAP=>YREGEO%LMAP, LMRT=>YREGEO%LMRT )
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUOPH',0,ZHOOK_HANDLE)

!*       0.    READ NAMELIST
!              -------------

NLPATH=INDEX(CFPATH,' ')-1

!        0.1 Set implicit default values

LINC=.FALSE.
LBCINC=.FALSE.
IF (NLPATH >=1) THEN
  CFNHWF=CFPATH(1:NLPATH)//'hiwif'
ELSE
  CFNHWF='hiwif'
ENDIF
LTIMEP0 = (NCONF == 1.OR.NCONF == 302)
NCADFORM=1
CEFNLSH='ELSCF'//CNMEXP(1:4)//'ALBC'

!        0.2 Modify default values according to LECMWF

IF (LECMWF) THEN
ELSE
ENDIF

CALL POSNAM(NULNAM,'NAMOPH')
READ(NULNAM,NAMOPH)

WRITE(NULOUT,'('' LINC = '',L2,'' CFNHWF = '',A12,'' LTIMEP0 = '',L2,&
 & '' LBCINC = '',L2)') LINC, CFNHWF, LTIMEP0, LBCINC
WRITE(NULOUT,'('' NCADFORM = '',I2)') NCADFORM
ILEN=INDEX(CEFNLSH,' ')-1
WRITE(NULOUT,'('' CEFNLSH = '',A)') CEFNLSH(1:ILEN)

!     ------------------------------------------------------------------

!*       1.    SET FILE NAME FORMATS
!              ---------------------

!*       1.1  WORK FILES AND DIAGNOSTIC OUTPUT

IF (NLPATH >=1) THEN
  CFNSH=CFPATH(1:NLPATH)//'ICMSH'//CNMEXP(1:4)//'0000'//'   '
ELSE
  CFNSH ='ICMSH'//CNMEXP(1:4)//'0000'//'   '
ENDIF
CFNGG  ='ICMGG'//CNMEXP(1:4)//'0000'//'   '
CFNRF  ='ICMRF'//CNMEXP(1:4)//'0000'//'   '

!*       1.2  DIAGNOSTIC OUTPUT FILE NAMES
!*            PX: PRESSURE LEVEL, CONTROL VARIABLE
!*            MX: MODEL LEVEL, CONTROL VARIABLE
!*            MG: MODEL LEVEL, GRADIENT
!*            MD: MODEL LEVEL, DEPARTURES (for 151)
!*            MB: MODEL LEVEL, RANDOM BACKGROUND VECTOR
!*            ME: MODEL LEVEL, (SCALED) EIGENVECTOR OF THE HESSIAN
CFNPL ='PX'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNAN ='MX'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNGR ='MG'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNINSH ='MISH'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNINGG ='MIGG'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNBGV='MB'//CNMEXP(1:4)//'000'
CFNCGL='ME'//CNMEXP(1:4)//'000'

!*       1.4 HIGH RESOLUTION TRAJECTORY FILE NAME

IF (LECMWF) THEN
  CFNTRAJHRGRID='TRAJHR00/trajgrid'
  CFNTRAJHRSPEC='TRAJHR00/trajspec'
  CFNTRAJHRSURF='TRAJHR00/trajsurf000'
ELSE
  CFNTRAJHRGRID='TRAJHR00_trajgrid'
  CFNTRAJHRSPEC='TRAJHR00_trajspec'
  CFNTRAJHRSURF='TRAJHR00_trajsurf000'
ENDIF
CFNTRAJHR='TRAJ'//CNMEXP(1:4)//'0000    '

!*       1.5 BACKGROUND FILE NAME

IF (LECMWF) THEN
  CFNTRAJBGGRID='TRAJBG00/bckggrid'
  CFNTRAJBGSPEC='TRAJBG00/bckgspec'
ELSE
  CFNTRAJBGGRID='TRAJBG00_bckggrid'
  CFNTRAJBGSPEC='TRAJBG00_bckgspec'
ENDIF

! ky: I am not yet sure of the name of this file, to be validated
!     and maybe fixed later according to the validations we expect to
!     do with a 4DVAR-LTRAJHR OLIVE script.
CFNTRAJBG=CFNRF

!*       1.6 BACKGROUND AT OUTER LOOP RESOLUTION
!            The high resolution background is needed at all times
!            where the increments are added.

CFNBGHRSH='ICMSH'//CNMEXP(1:4)//'BGHR'//'   '
CFNBGHRGG='ICMGG'//CNMEXP(1:4)//'BGHR'//'   '



!     ------------------------------------------------------------------

!*       2.    PREPARE INITIAL DATA UNITS.
!              ----------------------------

CFNISH='ICMSH'//CNMEXP(1:4)//'INIT'//'   '
CFNIGG='ICMGG'//CNMEXP(1:4)//'INIT'//'   '
CFNGSH='ICMSH'//CNMEXP(1:4)//'IMIN'//'   '
CFNGGG='ICMGG'//CNMEXP(1:4)//'IMIN'//'   '
CFNDDH='DHFTT'//CNMEXP(1:4)//'IMIN'//'   '
CFNBS ='ICMSH'//CNMEXP(1:4)//'BIAS'//'   '
CFANS ='ICMSH'//CNMEXP(1:4)//'SURF'//'   '

! Initial condition file with accum fields for VAREPS
CFNVAREPS ='ICVEP'//CNMEXP(1:4)//'INIT'//'   '

CFNFGI ='ICMSH'//CNMEXP(1:4)//'FGIN'//'   '
CFNANI ='ICMSH'//CNMEXP(1:4)//'ANIN'//'   '
CFNFGIG='ICMGG'//CNMEXP(1:4)//'FGIN'//'   '
CFNANIG='ICMGG'//CNMEXP(1:4)//'ANIN'//'   '

! Lateral Boundary coupling data units

CEFLS='ELSCF'//CNMEXP(1:4)//'COMP'//'    '

!     ------------------------------------------------------------------

!*       3.    INITIALISE STANDARD FRAME OF *FA*
!              ---------------------------------

IF(LARPEGEF) THEN

  ALLOCATE(VALHIO(0:NIOLEVG))
  ALLOCATE(VBHIO(0:NIOLEVG)) 
  WRITE(NULOUT,*) 'SHAPE VALHIO/VBHIO : ', SHAPE(VALHIO)

  DO JLEV=0,NIOLEVG
    VALHIO(JLEV)=REAL(DVALH(JLEV),JPKS)/YRVAB%VP00
    VBHIO(JLEV)=REAL(DVBH(JLEV),JPKS)
  ENDDO

! Old-style distibuted I/O setup still partly used
  MAXFIELD=MAX(YRSURF%NSURFL,1)
  CALL SUARPIO(1)

  IF (LELAM) THEN

    CNMCA='CADRE.STANDARD.E'
    ISTRON=MAX(0,MIN(11,NMSMAX,NSMAX)-1)

    CALL SUEFRAME(CNMCA,LMAP,NMSMAX,NSMAX,NDGLG,NDLON,LLGARD,LMRT,ELON0,ELAT0,&
     & ELONC,ELATC,EDELX,EDELY,ELON1,ELAT1,ELON2,ELAT2,ERPK,ELX,ELY,EXWN,EYWN,&
     & NDLUNG,NDLUXG,NDGUNG,NDGUXG,NBZONL,NBZONG,NIOLEVG,YRVAB%VP00,VALHIO,VBHIO, &
     & NEDOM,ISTRON,NBIPINCIX,NBIPINCIY)

  ELSE

!*         3.1  MODIFICATION OF IMPLICITS OPTIONS

    IF (NSMAX <= 11) THEN
      INGRIB=2
      INBPDG=24
      INBCSP=24
      ISTRON=NSMAX-1
      IPUILA=0
      IDMOPL=10
      CALL FAGIOT(INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
    ENDIF

!*       3.2  DEFINE STANDARD FRAME

    CNMCA = 'CADRE.STANDARD  '
    CALL SUFRAME(CNMCA,RMUCEN,RLOCEN,RSTRET,NSTTYP,NSMAX,NDGLG,NDLON,&
     & NLOENG(1:),NMENG(1:),YRCSGLEG%RMU(1:),LLGARD,NIOLEVG,YRVAB%VP00,VALHIO,VBHIO)  

  ENDIF

ENDIF

! -------------------------------------------------------------------

!*       5.    PREPARE FOR USE OF FIELDS DATA BASE.
!              ------------------------------------

IF (LFDBOP .OR. LFDBERR) THEN

!*       5.1   SET UP FDB
  IF (IABS(NCONF)/100 == 8) THEN
    ISECRUN = NSTOP * TSTEP
    ISSSSS  = ISECRUN+NSSSSS
    IDAYINC = ISSSSS/INT(RDAY)
    IDD     = NDD(NINDAT)
    IMM     = NMM(NINDAT)
    IYYYY   = NCCAA(NINDAT)
    CALL UPDCAL(IDD,IMM,IYYYY,IDAYINC,ID1,IM1,IYYYY1,ILMO,-1)
    IINDAT  = ID1+100*IM1+10000*IYYYY1
    ISSSSS  = MOD(ISSSSS,INT(RDAY))
  ELSE
    IINDAT  = NINDAT
    ISSSSS  = NSSSSS
  ENDIF

  ISTAT = IINITFDBSUBS()
  CLFDB='fdb '
  IF(NSTREAM == 1090 .OR. NSTREAM == 1220 .OR. &
   & NSTREAM == 1200 .OR. NSTREAM == 1201 ) THEN
    CLFDB='seas'
  ENDIF
  IOP=0
  DO JROC=1,NPROC,NWRTOUT
    IOP = IOP+1
    IOPROCS(IOP) = JROC
  ENDDO
  CALL SETUP_IOSTREAM(Y_IOSTREAM_FDB,CDTYPE='FDB',CDREF=CLFDB,CDMODE='w',&
   & KIOPROCS=IOPROCS(1:IOP))
  NFDBREF = Y_IOSTREAM_FDB%IFILE_HANDLE

  IF(ISTAT /= 0) THEN
    WRITE(NULERR,'(A,I4)') 'ERROR OPENING FDB,ISTAT = ',ISTAT
    CALL ABOR1('SUOPH-ERROR OPENING FDB')
  ENDIF

  WRITE(CLDATE,'(I8.8)') IINDAT
  WRITE(CLTIME,'(I2.2)') NCTH(ISSSSS)
  ISTAT = ISETVALFDBSUBS(NFDBREF,'class',  CFCLASS(1:2))
  IF(NSTREAM == 1026) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','scda')
  ELSEIF(NSTREAM == 1027) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','scwv')
  ELSEIF(NSTREAM == 1028) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','dcda')
  ELSEIF(NSTREAM == 1029) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','dcwv')
  ELSEIF(NSTREAM == 1030) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','enda')
  ELSEIF(NSTREAM == 1247) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','lwda')
  ELSEIF(NSTREAM == 1248) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','lwwv')
  ELSEIF(NSTREAM == 1249) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','elda')
  ELSE
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream', 'oper')
  ENDIF
  ISTAT = ISETVALFDBSUBS(NFDBREF,'domain', 'g')
  ISTAT = ISETVALFDBSUBS(NFDBREF,'expver', CNMEXP(1:4))
  ISTAT = ISETVALFDBSUBS(NFDBREF,'date',   CLDATE)
  ISTAT = ISETVALFDBSUBS(NFDBREF,'time',   CLTIME)
  ISTAT = ISETVALFDBSUBS(NFDBREF,'type',   CTYPE(1:2))
  SELECT CASE (NSTREAM)
  CASE(0) ! Atmospheric model
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream', 'oper')
  CASE(1024) ! Daily archive hindcast
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','dahc')
    WRITE(CLREFERENCE,'(I8.8)') NREFERENCE
    ISTAT = ISETVALFDBSUBS(NFDBREF,'refdate',CLREFERENCE)
  CASE(1025) ! Atmospheric model
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','oper')
  CASE(1026) ! Atmospheric model (short cutoff)
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','scda')
  CASE(1028) ! Atmospheric model (delayed cutoff)
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','dcda')
  CASE(1030) ! Ensemble Data Assimilation
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','enda')
  CASE(1247) ! Atmospheric model (delayed cutoff)
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','lwda')
    WRITE(CLWINOFF,'(I3.3)') NWINOFF
    ISTAT = ISETVALFDBSUBS(NFDBREF,'anoffset',CLWINOFF)
  CASE(1249) ! Ensemble Data Assimilation
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','elda')
    WRITE(CLWINOFF,'(I3.3)') NWINOFF
    ISTAT = ISETVALFDBSUBS(NFDBREF,'anoffset',CLWINOFF) 
  CASE(1035) ! Ensemble prediction system
    WRITE( CLEG, '(i1.1)' ) NLEG
    ISTAT = ISETVALFDBSUBS(NFDBREF,'leg',CLEG)
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','enfo')
    IF( NLOCGRB == 27 .OR. NLOCGRB == 30 ) THEN
      IF(NREFERENCE > 0 ) THEN
        WRITE(CLREFERENCE,'(I8.8)') NREFERENCE
        ISTAT = ISETVALFDBSUBS(NFDBREF,'hdate',CLDATE)
      ENDIF
    ENDIF
  CASE(1036) ! Sensitivity forecast
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','sens')
  CASE(1037) ! Multianalysis ensemble data
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','maed')
    IF(NCONSENSUS == 0) THEN
      IF(NDWD == 1) THEN
        ISTAT = ISETVALFDBSUBS(NFDBREF,'origin','edzw')
      ELSEIF(NMFR == 1) THEN
        ISTAT = ISETVALFDBSUBS(NFDBREF,'origin','lfpw')
      ELSEIF(NNCEP == 1) THEN
        ISTAT = ISETVALFDBSUBS(NFDBREF,'origin','kwbc')
      ELSEIF(NUKM == 1) THEN
        ISTAT = ISETVALFDBSUBS(NFDBREF,'origin','egrr')
      ENDIF
    ELSE
      ISTAT = ISETVALFDBSUBS(NFDBREF,'origin','consensus')
    ENDIF
  CASE(1033) ! Ensemble forecast hindcasts
    WRITE( CLEG, '(i1.1)' ) NLEG
    ISTAT = ISETVALFDBSUBS(NFDBREF,'leg',CLEG)
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','enfh')
    IF( NLOCGRB == 26 .OR. NLOCGRB == 30 ) THEN
      WRITE(CLREFERENCE,'(I8.8)') NREFERENCE
      ISTAT = ISETVALFDBSUBS(NFDBREF,'date',CLREFERENCE)
      ISTAT = ISETVALFDBSUBS(NFDBREF,'hdate',CLDATE)
    ENDIF
  CASE(1039) ! Ensemble forecast hindcasts
    WRITE( CLEG, '(i1.1)' ) NLEG
    ISTAT = ISETVALFDBSUBS(NFDBREF,'leg',CLEG)
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','efhc')
    IF( NLOCGRB == 26 .OR. NLOCGRB == 30 ) THEN
      WRITE(CLREFERENCE,'(I8.8)') NREFERENCE
      ISTAT = ISETVALFDBSUBS(NFDBREF,'refdate',CLREFERENCE)
    ENDIF
  CASE(1090) ! Seasonal forecast
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','seas')
    WRITE(CLSYSTEM,'(I5.5)') NSYSTEM
    IF(CFCLASS /= 'OD' .AND. CFCLASS /= 'od') CLSYSTEM='off'
    ISTAT = ISETVALFDBSUBS(NFDBREF,'system',CLSYSTEM)
    WRITE(CLMETHOD,'(I5.5)') NMETHOD
    ISTAT = ISETVALFDBSUBS(NFDBREF,'method',CLMETHOD)
    WRITE(CLENSNUM,'(I5.5)') NENSFNB
    ISTAT = ISETVALFDBSUBS(NFDBREF,'number',CLENSNUM)
  CASE(1200) ! Real-time Monthly forecast
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','mnfc')
    ISTAT = ISETVALFDBSUBS(NFDBREF,'origin','ecmf')
    WRITE(CLSYSTEM,'(I5.5)') NSYSTEM
    IF(CFCLASS /= 'OD' .AND. CFCLASS /= 'od') CLSYSTEM='off'
    ISTAT = ISETVALFDBSUBS(NFDBREF,'system',CLSYSTEM)
    WRITE(CLMETHOD,'(I5.5)') NMETHOD
    ISTAT = ISETVALFDBSUBS(NFDBREF,'method',CLMETHOD)
  CASE(1201) ! Hindcasts Monthly forecast
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','mnfh')
    ISTAT = ISETVALFDBSUBS(NFDBREF,'origin','ecmf')
    WRITE(CLSYSTEM,'(I5.5)') NSYSTEM
    IF(CFCLASS /= 'OD' .AND. CFCLASS /= 'od') CLSYSTEM='off'
    ISTAT = ISETVALFDBSUBS(NFDBREF,'system',CLSYSTEM)
    WRITE(CLMETHOD,'(I5.5)') NMETHOD
    ISTAT = ISETVALFDBSUBS(NFDBREF,'method',CLMETHOD)
    WRITE(CLREFERENCE,'(I8.8)') NREFERENCE
    ISTAT = ISETVALFDBSUBS(NFDBREF,'refdate',CLREFERENCE)
  CASE(1220) ! Multi-model seasonal forecast
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','mmsf')
    ISTAT = ISETVALFDBSUBS(NFDBREF,'origin','ecmf')
    WRITE(CLSYSTEM,'(I5.5)') NSYSTEM
    IF(CFCLASS /= 'OD' .AND. CFCLASS /= 'od') CLSYSTEM='off'
    ISTAT = ISETVALFDBSUBS(NFDBREF,'system',CLSYSTEM)
    WRITE(CLMETHOD,'(I5.5)') NMETHOD
    ISTAT = ISETVALFDBSUBS(NFDBREF,'method',CLMETHOD)
    WRITE(CLENSNUM,'(I5.5)') NENSFNB
    ISTAT = ISETVALFDBSUBS(NFDBREF,'number',CLENSNUM)
  CASE DEFAULT
    CALL ABOR1('SUOPH - UNKNOWN STREAM')
  END SELECT
  IF( NENSFNB > 0 .OR. NSTREAM == 1030 .OR. NSTREAM == 1249 ) THEN
    WRITE(CLENSFNB,'(I3.3)') NENSFNB
    ISTAT = ISETVALFDBSUBS(NFDBREF,'number',CLENSFNB)
  ENDIF

ENDIF

! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUOPH',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUOPH
