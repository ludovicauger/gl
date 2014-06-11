SUBROUTINE SUFPEZO(KLUX,KGUX,KLON,KLAT,PLONC,PLATC,PLON0,PLAT0,PDELX,PDELY,PGELAM,PGELAT,PGM,PGNORX,PGNORY)

!**** *SUFPEZO*  - Setup of variables related to postprocessing on EZONE ;
!                  * coordinates
!                  * map factor & compass 

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPEZO*

!        EXPLICIT ARGUMENTS
!        ------------------
!        KLUX : number of longitude in C+I
!        KGUX : number of latitude in C+I
!        KLON : number of longitude in C+I+E
!        KLAT : number of latitude in C+I+E
!        PLONC: longitude of the center of target domain (rad)
!        PLATC: latitude of the center of target domain (rad)
!        PLON0: longitude of the reference of target domain
!        PLAT0: latitude of the reference of target domain
!        PDELX: mesh size along x
!        PDELY: mesh size along y
!        PGELAM : longitude
!        PGELAT : latitude
!        PGM  : map factor
!        PGNORX,
!        PGNORY: compass
!        Arrays are dimensionned for C+I+E

!        IMPLICIT ARGUMENTS
!        --------------------
! See above USE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls FPBIPERE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      G. Radnoti
!      980909 ORIGINAL

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A. Stanesic   18-Apr-2008 Externalise biperiodicisation
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 29-Apr-2013 RCO_EZO in namelist
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed namelists and functions
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCST   , ONLY : RPI      ,RA
USE YEMGEO   , ONLY : YREGEO
USE YOMFPC   , ONLY : NFPBOYD
USE YOMFPG   , ONLY : LFPEZO   ,FPRPK   ,LFPMRT
USE YOMFPEZO , ONLY : NSTREFP  ,RCO_EZO

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)    :: KLUX
INTEGER(KIND=JPIM), INTENT(IN)    :: KGUX
INTEGER(KIND=JPIM), INTENT(IN)    :: KLON
INTEGER(KIND=JPIM), INTENT(IN)    :: KLAT
REAL(KIND=JPRB),    INTENT(IN)    :: PLONC
REAL(KIND=JPRB),    INTENT(IN)    :: PLATC
REAL(KIND=JPRB),    INTENT(IN)    :: PLON0
REAL(KIND=JPRB),    INTENT(IN)    :: PLAT0
REAL(KIND=JPRB),    INTENT(IN)    :: PDELX
REAL(KIND=JPRB),    INTENT(IN)    :: PDELY
REAL(KIND=JPRB),    INTENT(INOUT) :: PGELAM(:) 
REAL(KIND=JPRB),    INTENT(INOUT) :: PGELAT(:) 
REAL(KIND=JPRB),    INTENT(INOUT) :: PGM(:) 
REAL(KIND=JPRB),    INTENT(INOUT) :: PGNORX(:) 
REAL(KIND=JPRB),    INTENT(INOUT) :: PGNORY(:) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IGP,IND, ISTART, JLAT, JLON, IST1
INTEGER(KIND=JPIM) :: IGIVO, ISOTRP, IMRT

REAL(KIND=JPRB) :: ZLONE, ZLATE, Z180SPI, ZRPK, ZLONC, ZLATC, ZDELX, ZDELY, ZPIS180
REAL(KIND=JPRB) :: ZLONR, ZLATR, ZLATS, ZLATN, ZLONW, ZBETA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpbipere.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "nemfpezo.nam.h"

!     ------------------------------------------------------------------

ASSOCIATE( &
 & ELON1=>YREGEO%ELON1, ELON2=>YREGEO%ELON2, ELAT1=>YREGEO%ELAT1, &
 & ELAT2=>YREGEO%ELAT2, EDELX=>YREGEO%EDELX, EDELY=>YREGEO%EDELY, &
 & ELONC=>YREGEO%ELONC, ELATC=>YREGEO%ELATC )

IF (LHOOK) CALL DR_HOOK('SUFPEZO',0,ZHOOK_HANDLE)
!     1. READ NAMELIST
!        -------------

!*    Set defaults

NSTREFP=1
RCO_EZO=80.0_JPRB

!*    Read namelist

! Useless if there is no extension zone to compute
IF (LFPEZO) THEN
  CALL POSNAM(NULNAM,'NEMFPEZO')
  READ(NULNAM,NEMFPEZO)
ENDIF

!*    Controls

NSTREFP=MAX(1,MIN(NSTREFP,NPROC))

WRITE(NULOUT,'('' MODULE YOMFPEZO : '')')
WRITE(UNIT=NULOUT,FMT='('' NSTREFP = '',I5,'' RCO_EZO = '',E13.6)') NSTREFP, RCO_EZO

!     2. COMPUTE E-ZONE
!        --------------

! Since the E-zone is included in the 'real data' flow, its initialization must
! take place even if there is no extension zone to compute

IGP=KLON*KLAT
IF (IGP /= SIZE(PGM,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGM)')
IF (IGP /= SIZE(PGNORX,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGNORX)')
IF (IGP /= SIZE(PGNORY,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGNORY)')
IF (IGP /= SIZE(PGELAM,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGELAM)')
IF (IGP /= SIZE(PGELAT,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGELAT)')

IF (NFPBOYD == -1) THEN
! Recall eggx to compute geometry over the whole domain of computation
  ZPIS180= RPI/180._JPRB
  ZLONR=0._JPRB
  ZLATR=0._JPRB
  ZLATS=0._JPRB
  ZLATN=0._JPRB
  ZLONW=0._JPRB
  ZLONE=0._JPRB
  ZBETA=0._JPRB
  IGIVO=0
  ISOTRP=0
  IST1=1
  ZRPK=FPRPK
  ZLONC = PLONC
  ZLATC = PLATC
  ZDELX = PDELX
  ZDELY = PDELY
  IMRT=-1
  IF (LFPMRT) IMRT=IMRT-1
  CALL EGGX_N(RPI,RA,IMRT,ZLONR,ZLATR,ZBETA,ZLONW,ZLATS,ZLONE,ZLATN,PLON0, &
   & PLAT0,FPRPK,NULOUT,ISOTRP,IGIVO,PGELAM,PGELAT,PGM,PGNORX,PGNORY, &
   & IST1,KLUX,IST1,KGUX,IST1,KLUX,IST1,KGUX,ZDELX,ZDELY,ZLONC,ZLATC)
ELSEIF (NFPBOYD /= 1) THEN
! Fill the extension zone with appropriate values
! if the "Boyd window" is empty (<= ifp == nfprgpg)
! Set the coordinates to be as far as possible from the target C+I domain
  Z180SPI = 180.0_JPRB/RPI
  IF (LELAM) THEN
    IF (PLATC > ELATC) THEN
      ZLATE=ELAT1+RCO_EZO*EDELY/RA
    ELSE
      ZLATE=ELAT2-RCO_EZO*EDELY/RA
    ENDIF
    IF (PLONC > ELONC) THEN
      ZLONE=ELON1+RCO_EZO*EDELX/RA
    ELSE
      ZLONE=ELON2-RCO_EZO*EDELX/RA
    ENDIF
  ELSE
    ZLONE=MOD(PLONC+RPI,2._JPRB*RPI)
    ZLATE=-PLATC
  ENDIF
  WRITE(NULOUT,*) ' LOCATION OF E-ZONE IN DEGREES : LONGITUDE = ', &
   & ZLONE*Z180SPI,'LATITUDE = ',ZLATE*Z180SPI
  CALL FPBIPERE(KLUX,KGUX,KLON,KLAT,1,IGP,PGM,0,LDZON=.TRUE.)
  DO JLAT=1,KLAT
    ISTART=1+KLUX*MIN(1,KGUX/JLAT)
    DO JLON=ISTART,KLON
      IND=(JLAT-1)*KLON + JLON
      PGELAM(IND)=ZLONE
      PGELAT(IND)=ZLATE 
      PGNORX(IND)=0._JPRB
      PGNORY(IND)=1._JPRB
    ENDDO
  ENDDO
ENDIF


IF (LHOOK) CALL DR_HOOK('SUFPEZO',1,ZHOOK_HANDLE)
END ASSOCIATE

END SUBROUTINE SUFPEZO
