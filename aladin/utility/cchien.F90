SUBROUTINE CCHIEN(YDGEOMETRY,CDNOMA,KFILE,KINF)

! Purpose :
! -------
!   *CCHIEN* Another interface to ECHIEN

! Interface :
! ---------
!   CDNOCA : File frame name
!   KFILE  : File logical unit number 
!   KINF   : ECHIEN control key : 
!            -2 ==> Reduced checking for climate orography
!            -1 ==> Minimum checking for climate file
!             0 ==> Check and call abort;
!             1 ==> Return information from teh file frame

! Externals :
! ---------
!   FACIES
!   EXHIEN
!   FALIMU

! Method :
! ------

! Reference :
! ---------

! Author :
! ------
!   27-Jun-1995 S Issara & R ajjaji *MAROC-METEO*

! Modifications :
! -------------
!       M. Janousek : 01-04-11 Port of new domain definition parameters
!       M.Hamrud      01-Oct-2003 CY28 Cleaning
!       JD. GRIL    : 05-05-12 add Mercator Rotated/Tilted case
!       R. El Khatib 13-Sept-2006 Debug, cleanings
!       K. Yessad (Jan 2010): externalisation of group EGGX in XRD/IFSAUX
!       R. El Khatib 10-Aug-2011 NIOLEVG management
! End Modifications
!       A. Bogatchev 12-04-2013 phasing cy40, YRVAB=>YOMVERT
!       R. El Khatib 27-Sep-2013 Boyd window in frame
!       B. Bochenek (Apr 2015): Phasing: move some variables.
!       O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMOPH   , ONLY : YROPH
USE YOMVERT  , ONLY : YRVAB
USE YEMDIM   , ONLY : YREDIM
USE YEMGEO   , ONLY : YREGEO

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM), PARAMETER :: JPXGEO=18
INTEGER(KIND=JPIM), PARAMETER :: JPXPAH=8

!-----------------------------------------------------------------------------

CHARACTER(LEN=*),   INTENT(IN)    :: CDNOMA
INTEGER(KIND=JPIM), INTENT(IN)    :: KFILE
INTEGER(KIND=JPIM), INTENT(INOUT) :: KINF 

!-----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IINF, INIVER, INLATI, INXLON, ITRONC, ITYPTR
INTEGER(KIND=JPIM) :: IMAXLEV, IMAXTRUNC, IMAXGL, IMAXLON
INTEGER(KIND=JPIM) :: I2NLOP(JPXPAH)
REAL(KIND=JPRB) :: ZCLOPO, ZCODIL, ZEPS, ZREF, ZSLAPO, ZSLOPO
REAL(KIND=JPRB) :: Z2SINLA(JPXGEO)
CHARACTER(LEN=16) :: CLNOMA
INTEGER(KIND=JPIM), ALLOCATABLE :: INLOPA(:), INOZPA(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSINLA(:), ZVALH(:), ZVBH(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL :: LLFACIES

!-----------------------------------------------------------------------------

#include "echien.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CCHIEN',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NBZONG=>YREDIM%NBZONG, NBZONL=>YREDIM%NBZONL, NEDOM=>YREDIM%NEDOM, &
 & NBIPINCIX=>YREDIM%NBIPINCIX, NBIPINCIY=>YREDIM%NBIPINCIY, &
 & NIOLEVG=>YDGEOMETRY%YRDIMV%NIOLEVG, &
 & NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NDLON=>YDGEOMETRY%YRDIM%NDLON, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NDGUNG=>YDGEOMETRY%YRDIM%NDGUNG, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, &
 & NDLUNG=>YDGEOMETRY%YRDIM%NDLUNG, NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, &
 & ERPK=>YREGEO%ERPK, ELONC=>YREGEO%ELONC, ELATC=>YREGEO%ELATC, &
 & ELON1=>YREGEO%ELON1, ELAT1=>YREGEO%ELAT1, ELON2=>YREGEO%ELON2, &
 & ELAT2=>YREGEO%ELAT2, ELON0=>YREGEO%ELON0, ELAT0=>YREGEO%ELAT0, &
 & EDELX=>YREGEO%EDELX, EDELY=>YREGEO%EDELY, ELX=>YREGEO%ELX, ELY=>YREGEO%ELY, &
 & EXWN=>YREGEO%EXWN, EYWN=>YREGEO%EYWN, LMAP=>YREGEO%LMAP, LMRT=>YREGEO%LMRT, &
 & VALHIO=>YROPH%VALHIO, VBHIO=>YROPH%VBHIO )
!-----------------------------------------------------------------------------

!        1. Get software limits
!           -------------------

CALL FALIMU(IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON)

CLNOMA=CDNOMA(1:MIN(16,LEN(CDNOMA)))

!        2. Read file geometry from cadre (case KINF=-2)
!           --------------------------------------------

IF (KINF == -2) THEN
  ALLOCATE(ZSINLA(IMAXGL))
  ALLOCATE(INOZPA(IMAXGL))
  ALLOCATE(INLOPA(IMAXGL))
  ALLOCATE(ZVALH(0:IMAXLEV),ZVBH(0:IMAXLEV))
  LLFACIES=.FALSE.
  CALL FACIES(CLNOMA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,INLATI,INXLON,&
 & INLOPA,INOZPA,ZSINLA,INIVER,ZREF,ZVALH,ZVBH,LLFACIES)
  IF (INLOPA(2) == 0) THEN
    KINF=-3
  ENDIF
  I2NLOP(2)=INLOPA(2)
  DEALLOCATE(ZVALH,ZVBH)
  DEALLOCATE(INLOPA)
  DEALLOCATE(INOZPA)
  DEALLOCATE(ZSINLA)
ENDIF

!        3. Read model geometry
!           -------------------

Z2SINLA(1)  = -1.0_JPRB
IF (LMRT) Z2SINLA(1) = Z2SINLA(1) - 1.0_JPRB ! Mercator Rotated/Tilted
Z2SINLA(2)  = ERPK
Z2SINLA(3)  = ELON0
Z2SINLA(4)  = ELAT0
Z2SINLA(5)  = ELONC
Z2SINLA(6)  = ELATC
Z2SINLA(7)  = EDELX
Z2SINLA(8)  = EDELY
Z2SINLA(9)  = ELX
Z2SINLA(10) = ELY
Z2SINLA(11) = EXWN
Z2SINLA(12) = EYWN
Z2SINLA(13) = ELON1
Z2SINLA(14) = ELAT1
Z2SINLA(15) = ELON2
Z2SINLA(16) = ELAT2
Z2SINLA(17) = REAL(NBIPINCIX,KIND=JPRB)
Z2SINLA(18) = REAL(NBIPINCIY,KIND=JPRB)

! No subtrucation packing for 2D plane model
IF ((NDLON <= 4.AND.NMSMAX <= 1).OR.(NDGLG <= 4.AND.NSMAX <= 1))THEN
  I2NLOP(1) = 0
ELSE
  I2NLOP(1) = 10
ENDIF
I2NLOP(3) = NDLUNG
I2NLOP(4) = NDLUXG
I2NLOP(5) = NDGUNG
I2NLOP(6) = NDGUXG
! Some fields are not checked if KINF=-2 (e.g. C/I/E partition)
IF (KINF > -2) THEN
  I2NLOP(2) = NEDOM
  I2NLOP(7) = NBZONL
  I2NLOP(8) = NBZONG
ENDIF

!        4. Check
!           -----

ZEPS=1.E-6_JPRB
IINF = MAX(KINF,-1)
CALL ECHIEN(CLNOMA,NMSMAX,LMAP,NSMAX,NDGLG,NDLON,I2NLOP,Z2SINLA,&
 & NIOLEVG,YRVAB%VP00,VALHIO,VBHIO,IINF,ZEPS,NULOUT)  

!-----------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CCHIEN',1,ZHOOK_HANDLE)
END SUBROUTINE CCHIEN
