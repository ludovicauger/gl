SUBROUTINE SUOPH(YDSURF)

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
!      K. Yessad (July 2014): Move some variables.
!      M.Hamrud  (Jan 2015) ! Remove FDB stuff from here
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCT0   , ONLY : CNMEXP, NCONF, LARPEGEF, LELAM, LECMWF
USE YOMOPH   , ONLY : YROPH
USE YOMVERT  , ONLY : YRVAB
USE YOMGEM   , ONLY : YRGEM
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YEMDIM   , ONLY : YREDIM
USE YEMGEO   , ONLY : YREGEO
USE YOMVV1   , ONLY : DVALH, DVBH

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM) :: IDMOPL, INBCSP, INBPDG, INGRIB, IPUILA, &
 & ILEN, JLEV ,ISTRON

INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(YROPH%VALHIO)

LOGICAL :: LLGARD=.TRUE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

LOGICAL, POINTER :: LINC,LBCINC
INTEGER(KIND=JPIM), POINTER :: NCADFORM, NTIMEFMT
CHARACTER(LEN=256) :: CFNHWF
CHARACTER(LEN=200) :: CEFNLSH, CFPATH

#include "namoph.nam.h"

#include "posnam.intfb.h"
#include "suarpio.intfb.h"
#include "suframe.intfb.h"
#include "sueframe.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUOPH',0,ZHOOK_HANDLE)
ASSOCIATE(NBZONG=>YREDIM%NBZONG, NEDOM=>YREDIM%NEDOM, NBZONL=>YREDIM%NBZONL, &
 & NBIPINCIY=>YREDIM%NBIPINCIY, NBIPINCIX=>YREDIM%NBIPINCIX, &
 & NDGLG=>YRDIM%NDGLG, NSMAX=>YRDIM%NSMAX, NDLUXG=>YRDIM%NDLUXG, &
 & NDGUNG=>YRDIM%NDGUNG, NMSMAX=>YRDIM%NMSMAX, NDGUXG=>YRDIM%NDGUXG, &
 & NDLUNG=>YRDIM%NDLUNG, NDLON=>YRDIM%NDLON, &
 & RMUCEN=>YRGEM%RMUCEN, RLOCEN=>YRGEM%RLOCEN, NLOENG=>YRGEM%NLOENG, &
 & NSTTYP=>YRGEM%NSTTYP, RSTRET=>YRGEM%RSTRET, NMENG=>YRGEM%NMENG, &
 & ELON1=>YREGEO%ELON1, ELON0=>YREGEO%ELON0, ELATC=>YREGEO%ELATC, &
 & ELON2=>YREGEO%ELON2, EDELY=>YREGEO%EDELY, LMRT=>YREGEO%LMRT, &
 & ELONC=>YREGEO%ELONC, EDELX=>YREGEO%EDELX, ELAT1=>YREGEO%ELAT1, &
 & ELAT0=>YREGEO%ELAT0, ELX=>YREGEO%ELX, ELAT2=>YREGEO%ELAT2, EYWN=>YREGEO%EYWN, &
 & LMAP=>YREGEO%LMAP, EXWN=>YREGEO%EXWN, ERPK=>YREGEO%ERPK, ELY=>YREGEO%ELY, &
 & NIOLEVG=>YRDIMV%NIOLEVG, &
 & CFNTRAJHR=>YROPH%CFNTRAJHR, CFNINSH=>YROPH%CFNINSH, CFNGSH=>YROPH%CFNGSH, &
 & CFNDDH=>YROPH%CFNDDH, CFNTRAJHRGRID=>YROPH%CFNTRAJHRGRID, &
 & CFNISH=>YROPH%CFNISH, CFNGG=>YROPH%CFNGG, CFNFGIG=>YROPH%CFNFGIG, &
 & CFNCGL=>YROPH%CFNCGL, NLPATH=>YROPH%NLPATH, CFNRF=>YROPH%CFNRF, &
 & CFNAN=>YROPH%CFNAN, MAXFIELD=>YROPH%MAXFIELD, CFNANIG=>YROPH%CFNANIG, &
 & CFNTRAJHRSURF=>YROPH%CFNTRAJHRSURF, CFANS=>YROPH%CFANS, CFNGR=>YROPH%CFNGR, &
 & CFNSH=>YROPH%CFNSH, CNMCA=>YROPH%CNMCA, CFNGGG=>YROPH%CFNGGG, &
 & CFNINGG=>YROPH%CFNINGG, CFNANI=>YROPH%CFNANI, CFNIGG=>YROPH%CFNIGG, &
 & CFNTRAJBG=>YROPH%CFNTRAJBG, CFNHWF => YROPH%CFNHWF, &
 & CFNBS=>YROPH%CFNBS, CFNTRAJBGSPEC=>YROPH%CFNTRAJBGSPEC, &
 & CFNPL=>YROPH%CFNPL, CEFLS=>YROPH%CEFLS, NFDBREF=>YROPH%NFDBREF, &
 & LTIMEP0=>YROPH%LTIMEP0, CFNBGV=>YROPH%CFNBGV, CFNVAREPS=>YROPH%CFNVAREPS, &
 & CFNFGI=>YROPH%CFNFGI, CFNBGHRSH=>YROPH%CFNBGHRSH, &
 & CFNTRAJHRSPEC=>YROPH%CFNTRAJHRSPEC, CFNTRAJBGGRID=>YROPH%CFNTRAJBGGRID, &
 & CFNBGHRGG=>YROPH%CFNBGHRGG)

! Associate pointers for variables in namelist
LINC     => YROPH%LINC
LBCINC   => YROPH%LBCINC
NCADFORM => YROPH%NCADFORM
NTIMEFMT => YROPH%NTIMEFMT

!     ------------------------------------------------------------------

!*       0.    READ NAMELIST
!              -------------


!        0.1 Set implicit default values

CFPATH='./ '
LINC=.FALSE.
LBCINC=.FALSE.
LTIMEP0 = (NCONF == 1.OR.NCONF == 302)
NCADFORM=1
CEFNLSH='ELSCF'//CNMEXP(1:4)//'ALBC'

CALL POSNAM(NULNAM,'NAMOPH')
READ(NULNAM,NAMOPH)

! These are not a pointers into YROPH to workaround a PGI compiler bug,
! so we have to update YROPH components after reading the namelist
YROPH%CFPATH  = CFPATH 
YROPH%CEFNLSH = CEFNLSH 

NLPATH=INDEX(CFPATH,' ')-1
IF (NLPATH >=1) THEN
  CFNHWF=CFPATH(1:NLPATH)//'hiwif'
ELSE
  CFNHWF='hiwif'
ENDIF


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

  ALLOCATE(YROPH%VALHIO(0:NIOLEVG))
  ALLOCATE(YROPH%VBHIO(0:NIOLEVG)) 
  WRITE(NULOUT,*) 'SHAPE VALHIO/VBHIO : ', SHAPE(YROPH%VALHIO)

  DO JLEV=0,NIOLEVG
    YROPH%VALHIO(JLEV)=REAL(DVALH(JLEV),JPKS)/YRVAB%VP00
    YROPH%VBHIO(JLEV)=REAL(DVBH(JLEV),JPKS)
  ENDDO

! Old-style distibuted I/O setup still partly used
  MAXFIELD=MAX(YDSURF%NSURFL,1)
  CALL SUARPIO(1)

  IF (LELAM) THEN

    CNMCA='CADRE.STANDARD.E'
    ISTRON=MAX(0,MIN(11,NMSMAX,NSMAX)-1)

    CALL SUEFRAME(CNMCA,LMAP,NMSMAX,NSMAX,NDGLG,NDLON,LLGARD,LMRT,ELON0,ELAT0,&
     & ELONC,ELATC,EDELX,EDELY,ELON1,ELAT1,ELON2,ELAT2,ERPK,ELX,ELY,EXWN,EYWN,&
     & NDLUNG,NDLUXG,NDGUNG,NDGUXG,NBZONL,NBZONG,NIOLEVG,YRVAB%VP00,YROPH%VALHIO,YROPH%VBHIO, &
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
     & NLOENG(1:),NMENG(1:),YRCSGLEG%RMU(1:),LLGARD,NIOLEVG,YRVAB%VP00,YROPH%VALHIO,YROPH%VBHIO)  

  ENDIF

ENDIF

! -------------------------------------------------------------------


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUOPH',1,ZHOOK_HANDLE)
END SUBROUTINE SUOPH
