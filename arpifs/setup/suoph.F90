SUBROUTINE SUOPH(YDGEOMETRY,YDSURF)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : CNMEXP, NCONF, LARPEGEF, LELAM, LECMWF
USE YOMOPH0  , ONLY : CNMCA
USE YOMOPH   , ONLY : MAXFIELD, VALHIO, VBHIO
USE YOMVERT  , ONLY : YRVAB
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YEMDIM   , ONLY : YREDIM
USE YEMGEO   , ONLY : YREGEO
USE YOMVV1   , ONLY : DVALH, DVBH

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM) :: IDMOPL, INBCSP, INBPDG, INGRIB, IPUILA,&
 & ILEN, JLEV ,ISTRON

INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(VALHIO)

LOGICAL :: LLGARD=.TRUE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suarpio.intfb.h"
#include "suframe.intfb.h"
#include "sueframe.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUOPH',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NBZONG=>YREDIM%NBZONG, NEDOM=>YREDIM%NEDOM, NBZONL=>YREDIM%NBZONL, &
 & NBIPINCIY=>YREDIM%NBIPINCIY, NBIPINCIX=>YREDIM%NBIPINCIX, &
 & NDGLG=>YDDIM%NDGLG, NSMAX=>YDDIM%NSMAX, NDLUXG=>YDDIM%NDLUXG, &
 & NDGUNG=>YDDIM%NDGUNG, NMSMAX=>YDDIM%NMSMAX, NDGUXG=>YDDIM%NDGUXG, &
 & NDLUNG=>YDDIM%NDLUNG, NDLON=>YDDIM%NDLON, &
 & RMUCEN=>YDGEM%RMUCEN, RLOCEN=>YDGEM%RLOCEN, NLOENG=>YDGEM%NLOENG, &
 & NSTTYP=>YDGEM%NSTTYP, RSTRET=>YDGEM%RSTRET, NMENG=>YDGEM%NMENG, &
 & ELON1=>YREGEO%ELON1, ELON0=>YREGEO%ELON0, ELATC=>YREGEO%ELATC, &
 & ELON2=>YREGEO%ELON2, EDELY=>YREGEO%EDELY, LMRT=>YREGEO%LMRT, &
 & ELONC=>YREGEO%ELONC, EDELX=>YREGEO%EDELX, ELAT1=>YREGEO%ELAT1, &
 & ELAT0=>YREGEO%ELAT0, ELX=>YREGEO%ELX, ELAT2=>YREGEO%ELAT2, EYWN=>YREGEO%EYWN, &
 & LMAP=>YREGEO%LMAP, EXWN=>YREGEO%EXWN, ERPK=>YREGEO%ERPK, ELY=>YREGEO%ELY, &
 & NIOLEVG=>YDDIMV%NIOLEVG, &
 & VP00=>YRVAB%VP00)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    INITIALISE STANDARD FRAME OF *FA*
!              ---------------------------------

IF(LARPEGEF) THEN

  ALLOCATE(VALHIO(0:NIOLEVG))
  ALLOCATE(VBHIO(0:NIOLEVG)) 
  WRITE(NULOUT,*) 'SHAPE VALHIO/VBHIO : ', SHAPE(VALHIO)

  DO JLEV=0,NIOLEVG
    VALHIO(JLEV)=REAL(DVALH(JLEV),JPKS)/VP00
    VBHIO(JLEV)=REAL(DVBH(JLEV),JPKS)
  ENDDO

! Old-style distibuted I/O setup still partly used
  MAXFIELD=MAX(YDSURF%NSURFL,1)
  CALL SUARPIO(1)

  IF (LELAM) THEN

    CNMCA='CADRE.STANDARD.E'
    ISTRON=MAX(0,MIN(11,NMSMAX,NSMAX)-1)

    CALL SUEFRAME(CNMCA,LMAP,NMSMAX,NSMAX,NDGLG,NDLON,LLGARD,LMRT,ELON0,ELAT0,&
     & ELONC,ELATC,EDELX,EDELY,ELON1,ELAT1,ELON2,ELAT2,ERPK,ELX,ELY,EXWN,EYWN,&
     & NDLUNG,NDLUXG,NDGUNG,NDGUXG,NBZONL,NBZONG,NIOLEVG,VP00,VALHIO,VBHIO, &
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
     & NLOENG(1:),NMENG(1:),YRCSGLEG%RMU(1:),LLGARD,NIOLEVG,VP00,VALHIO,VBHIO)  

  ENDIF

ENDIF

! -------------------------------------------------------------------


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUOPH',1,ZHOOK_HANDLE)
END SUBROUTINE SUOPH
