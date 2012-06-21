SUBROUTINE SUFA

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NSCRTCH  ,NINISH   ,NPPPSH
USE YOMCT0   , ONLY : LARPEGEF ,NCONF    ,LAROME
USE YOMCT0B  , ONLY : LECMWF
USE YOMFA    , ONLY : NVGRIB,   NBITPG   ,NBITCS   ,NSTRON   ,NPULAP   , &
 & YFAOROG  ,YFASP    ,YFAPSI   ,YFAKHI   ,YFAUGEO  ,YFAVGEO  , &
 & YFAT     ,YFAPD    ,YFAVD    ,YFAQ     ,YFAL     ,YFAI     , &
 & YFAO3    ,YFACLF   ,YFAS     ,YFAR     ,YFAG     ,YFATKE   , &
 & YFACPF   ,YFASPF   ,YFAFSP1  ,YFAFSP2  ,YFAFSP3  ,YFAFSP4  , &
 & YFAFSP5  ,YFASRC  
USE YOMARG   , ONLY : NARGS    ,CUNMEXP
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMOP    , ONLY : CFNPL
USE TYPE_FADS, ONLY : YSUFAD

#ifdef DOC

!**** *SUFA*  - Initialize characteristics for GRIB packing
!               in FA files (to do before FA files opening)
!               Sous-programme de definition de quelques caracteristiques
!               du compactage GRIB dans les fichiers FA (a appeler avant
!               l'ouverture des fichiers FA)

!     PURPOSE.
!     --------
!        Read namelist NAMFA / Lit et verifie la namelist NAMFA.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        MODULE YOMLUN
!        MODULE YOMCT0B
!        MODULE YOMFA
!        NAMELIST NAMFA

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!        calls FAVORI and FAGIOT
!        Is called by SU0YOMA.

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        D. Paradis  *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-07-27
!        Modified by D. Paradis 00-08-03: NVGRIB variable introduction
!       R. El Khatib 01-01-25 Cleanings
!       R. El Khatib 03-08-19
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!           M. Tudor 03-10-17 add YFACPF and YFASPF
!       Y. Seity 04-11-16 define AROME fields name
!       P. Termonia 04-09-01 add YFAFSPi, i=1,2,3,4,5
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!      Y. Bouteloup 05-01-20 add YFAR (atmospheric rain)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IDMOPL, IUNTIN, INBARI, IREP

CHARACTER(LEN=50) :: CLFNISH
CHARACTER(LEN=16) :: CLLEC
CHARACTER(LEN=12) :: CLSCRTCH

LOGICAL :: LLEXIST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "posnam.intfb.h"

!     ------------------------------------------------------------------

#include "namfa.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           -------------------

IF (LARPEGEF) THEN

! FAVORI gives implicit options of GRIB packing for *FA* files
  CALL FAVORI (NVGRIB, NBITPG, NBITCS, NSTRON, NPULAP, IDMOPL)

ELSE

  NBITPG=24
  NBITCS=24
  NVGRIB=2
  NSTRON=10
  NPULAP=1

ENDIF

YFAOROG =YSUFAD('SPECSURFGEOPOTEN',.FALSE.)
YFASP   =YSUFAD('SURFPRESSION    ',.TRUE.)
YFAPSI  =YSUFAD('POT.VITESSE     ',.TRUE.)
YFAKHI  =YSUFAD('FONC.COURANT    ',.TRUE.)
YFAUGEO =YSUFAD('WIND.U.PHYS     ',.TRUE.)
YFAVGEO =YSUFAD('WIND.V.PHYS     ',.TRUE.)
YFAT    =YSUFAD('TEMPERATURE     ',.TRUE.)
YFAPD   =YSUFAD('PRESS.DEPART    ',.TRUE.)
YFAVD   =YSUFAD('VERTIC.DIVER    ',.TRUE.)
YFAFSP1 =YSUFAD('CUF1PRESSURE    ',.TRUE.)
YFAFSP2 =YSUFAD('CUF2PRESSURE    ',.TRUE.)
YFAFSP3 =YSUFAD('CUF3PRESSURE    ',.TRUE.)
YFAFSP4 =YSUFAD('CUF4PRESSURE    ',.TRUE.)
YFAFSP5 =YSUFAD('CUF5PRESSURE    ',.TRUE.)
SELECT CASE(LECMWF)
CASE (.TRUE.)
  YFAQ    =YSUFAD(' HUMIDITY       ',.TRUE.)
  YFAL    =YSUFAD(' LIQUID WATER   ',.TRUE.)
  YFAI    =YSUFAD(' ICE WATER      ',.TRUE.)
  YFAO3   =YSUFAD(' OZONE          ',.TRUE.)
  YFACLF  =YSUFAD(' CLOUD FRACTION ',.TRUE.)
  YFACPF  =YSUFAD('CV_PREC_FLUX    ',.TRUE.)
  YFASPF  =YSUFAD('ST_PREC_FLUX    ',.TRUE.)
  YFAS    =YSUFAD('SNOW            ',.TRUE.)
  YFAR    =YSUFAD('RAIN            ',.TRUE.)
  YFAG    =YSUFAD('GRAUPEL         ',.TRUE.)
  YFATKE  =YSUFAD('TKE             ',.TRUE.)
  YFASRC  =YSUFAD('SRC             ',.TRUE.)
CASE DEFAULT
  YFAQ    =YSUFAD('HUMI.SPECIFI    ',.TRUE.)
  YFAL    =YSUFAD('LIQUID_WATER    ',.TRUE.)
  YFAI    =YSUFAD('SOLID_WATER     ',.TRUE.)
  YFAO3   =YSUFAD('OZONE           ',.TRUE.)
  YFACLF  =YSUFAD('CLOUD_FRACTI    ',.TRUE.)
  YFACPF  =YSUFAD('CV_PREC_FLUX    ',.TRUE.)
  YFASPF  =YSUFAD('ST_PREC_FLUX    ',.TRUE.)
  YFAS    =YSUFAD('SNOW            ',.TRUE.)
  YFAR    =YSUFAD('RAIN            ',.TRUE.)
  YFAG    =YSUFAD('GRAUPEL         ',.TRUE.)
  YFATKE  =YSUFAD('TKE             ',.TRUE.)
  YFASRC  =YSUFAD('SRC             ',.TRUE.)
END SELECT
IF (LAROME) THEN
  YFAQ    =YSUFAD('HUMI.SPECIFI    ',.TRUE.)
  YFAL    =YSUFAD('CLOUD_WATER     ',.TRUE.)
  YFAI    =YSUFAD('ICE_CRYSTAL     ',.TRUE.)
  YFAS    =YSUFAD('SNOW            ',.TRUE.)
  YFAR    =YSUFAD('RAIN            ',.TRUE.)
  YFAG    =YSUFAD('GRAUPEL         ',.TRUE.)
  YFATKE  =YSUFAD('TKE             ',.TRUE.)
  YFACLF  =YSUFAD(' CLOUD FRACTION ',.TRUE.)
  YFASRC  =YSUFAD('SRC             ',.TRUE.)
ENDIF
!     ------------------------------------------------------------------

!*       2. READ NAMELIST
!           -------------

CALL POSNAM(NULNAM,'NAMFA')
READ(NULNAM,NAMFA)
WRITE(UNIT=NULOUT,FMT='(/,'' NAMELIST NAMFA'')')
WRITE(UNIT=NULOUT,FMT=&
 & '(''   NVGRIB ='',I2,''   NBITPG ='',I3,''   NBITCS ='',I3,&
 & ''   NSTRON ='',I4,''   NPULAP ='',I2,/)')&
 & NVGRIB,NBITPG, NBITCS, NSTRON, NPULAP  

!     ------------------------------------------------------------------

!*       3. Control and set up of GRIB packing parameters for files ARPEGE/ALADIN
!           ---------------------------------------------------------------------

IF (LARPEGEF) THEN
  CALL FAGIOT ( NVGRIB, NBITPG, NBITCS, NSTRON, NPULAP, IDMOPL )
! Try to find out which values are used  : to achieve this : one should 
! create a new file environement
  IF (NCONF /= 901 .AND. (NARGS > 0.OR.NFPCT0==0)) THEN
    IF (NFPCT0 /= 0) THEN
      CLFNISH='ICMSH'//CUNMEXP//'INIT'
      IUNTIN=NINISH
    ELSE
      CLFNISH=CFNPL
      IUNTIN=NPPPSH
    ENDIF
    INQUIRE(FILE=CLFNISH,EXIST=LLEXIST)
    IF (LLEXIST) THEN
      CLLEC='CADRE LECTURE   '
      INBARI=0
      CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,.TRUE.,1,1,INBARI,CLLEC)
      CALL LFIMST(IREP,IUNTIN,.FALSE.)
      CALL FANOUV(IREP,NSCRTCH,.FALSE.,CLSCRTCH,'NEW',.TRUE.,.TRUE.,1,1,&
       & INBARI,CLLEC)  
      CALL FAVEUR(IREP,NSCRTCH,NVGRIB,NBITPG,NBITCS,NSTRON,NPULAP,IDMOPL)
      CALL FAIRNO(IREP,NSCRTCH,'DELETE')
      CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
    ENDIF
  ENDIF
  IF (NVGRIB == 3) THEN
    WRITE(NULOUT,*) &
     & 'WARNING : GRIBEX TABLES ARE STILL HARD-CODED FOR FA FIELDS'
  ENDIF
ENDIF

WRITE(UNIT=NULOUT,FMT='(/,'' MODULE YOMFA'')')
WRITE(UNIT=NULOUT,FMT=&
 & '(''   NVGRIB ='',I2,''   NBITPG ='',I3,''   NBITCS ='',I3,&
 & ''   NSTRON ='',I4,''   NPULAP ='',I2,/)')&
 & NVGRIB,NBITPG, NBITCS, NSTRON, NPULAP  
WRITE(UNIT=NULOUT,FMT='(3(''( '',A16,1X,L2,'') ''))') &
 & YFAOROG  ,YFASP    ,YFAPSI   ,YFAKHI   ,YFAUGEO  ,YFAVGEO  , &
 & YFAT     ,YFAPD    ,YFAVD    ,YFAQ     ,YFAL     ,YFAI     , &
 & YFAR     ,YFAS     ,YFAG     ,YFATKE   ,YFASRC   , & 
 & YFAO3    ,YFACLF   ,YFACPF   ,YFASPF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFA',1,ZHOOK_HANDLE)
END SUBROUTINE SUFA
