SUBROUTINE SUFPGRIB

!**** *SUFPGRIB* - Routine to intitialize parameters for GRIB coding
!                - used for full-pos output file

!     Purpose.
!     --------
!         Set up parameters for GRIB coding including GRIB codes
!     for all parameters.

!**   Interface.
!     ----------
!        *CALL* *SUFPGRIB*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :  COMMON YOMGRB.
!        --------------------

!     Method.  
!     -------  

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-03-01
!        Modified : 93-04-15 L.Labbe - NCONF=821 : 2D model
!        Modified : 93-12-02 M.Hamrud - ECMWF extended GRIB
!        Modified : 94-04-26 M.Hamrud - NSTEPLPP
!        Modified : 95-10-01 N. Wedi - full-pos use 
!        Modified : MARCH 1997 by K. YESSAD: parallelisation of FULL-POS.
!          - RFPLA(1) becomes RFPLA1.
!          - RFPLA(NLAT(1)) becomes RFPLANLAT1.
!        Modified : 98-10-31 D.Dent - MSTEPLPP changed to NSTEPLPP l-p
!        Modified : 98-10-06 R. El Khatib - replace RFPLA1, RFPLANLAT1 by
!                   ArcSin (RFPMU(1)), ArcSin(RFPMU(NLAT(1)))
!        Modified : 00-02-16  T. Stockdale - seasonal stream
!        Modified : 01-05-31  D. Richardson - multi-analysis stream
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : CNMEXP   ,CFCLASS  ,NCONF    ,NCYCLE   ,&
 & LOBSC1   ,CTYPE    ,NSTEPINI  
USE YOMGRB   , ONLY : JPN3SP   ,JPN2SP   ,MSEC1    ,MSEC2SPP ,&
 & MSEC2SPM ,MSEC3    ,MSEC4    ,MGRBS3   ,MGRBS2   ,&
 & NSTEPLPP ,SSEC3    ,MSEC2GG  ,SSEC2    ,NLOCGRB  ,&
 & NTOTENS  ,NENSFNB  ,NSTREAM  ,MSMAXNP  ,NJDIAG   ,NJDOMAI  ,NJITER   ,&
 & NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,NGRBLNSP ,&
 & NGRBD    ,NSYSTEM  ,NMETHOD  , NREFERENCE, NCONSENSUS  ,&
 & NDWD     ,NMFR     ,NNCEP    ,NUKM     ,NLEG

USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMCST   , ONLY : RPI      ,RDAY     
USE YOMFPD   , ONLY : NLAT     ,NLON
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,&
 & NFPLEV   ,NFPHTYP  ,NFPTTYP  ,FPMUCEN  ,FPLOCEN  ,&
 & FPSTRET  ,RFPMU  

IMPLICIT NONE

INTEGER(KIND=JPIM) :: CLASS_GRIB

#include "namgrib.h"

CHARACTER (LEN = 8) ::  CLWORD
INTEGER(KIND=JPIM) :: ILMO(12)

INTEGER(KIND=JPIM) :: ICLASS, IDGNH, ILAT, J, ICENTRE
LOGICAL      :: LLFIRST=.TRUE.
INTEGER(KIND=JPIM) :: ID1, IDD, IHOUR, IHOUR1, IINDAT,&
 & IM1, IMM, ISHOUR, ISSSSS, IYYYY, IYYYY1  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
#include "updcal.intfb.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

!*       0.    READ NAMELIST
!              -------------

IF (LHOOK) CALL DR_HOOK('SUFPGRIB',0,ZHOOK_HANDLE)
IF(NFPMAX(1) >= 213) THEN
  MSMAXNP=20
ELSE
  MSMAXNP=MIN(10,NFPMAX(1))
ENDIF
CALL POSNAM(NULNAM,'NAMGRIB')
READ(NULNAM,NAMGRIB)
CALL POSNAM(NULNAM,'NAMGRIB')

MSMAXNP=MIN(MSMAXNP,NFPMAX(1))

!     ------------------------------------------------------------------

!*       1.    SET DEFAULTS FOR INPUT TO GRIBEX.
!              ---------------------------------

!*       1.0  CHANGE GRIB HEADERS TO WRITE FC IF FIRST 4D-VAR TRAJECTORY

ISHOUR=3600
IF(CTYPE == 'fc'.AND.LOBSC1) THEN
  IDD    = NDD(NINDAT)
  IMM    = NMM(NINDAT)
  IYYYY  = NCCAA(NINDAT)
  IHOUR=NSSSSS/ISHOUR
  IHOUR1=IHOUR-NSTEPINI
  IF(IHOUR1 < 0) THEN
    IHOUR1=IHOUR1+24
    CALL UPDCAL(IDD,IMM,IYYYY,-1,ID1,IM1,IYYYY1,ILMO,NULOUT)
  ELSE
    IYYYY1=IYYYY
    IM1=IMM
    ID1=IDD
  ENDIF
  WRITE(NULOUT,FMT='(''SUGRIB DATE:'',I6,2I3)') IYYYY1,IM1,ID1
  WRITE(NULOUT,FMT='(''SUGRIB HOUR:'',I3)') IHOUR1
  IINDAT=IYYYY1*10000+IM1*100+ID1
  ISSSSS=IHOUR1*ISHOUR
ELSE
  IINDAT=NINDAT
  ISSSSS=NSSSSS
ENDIF

!*       1.1   INTEGER BLOCK 1.
MSEC1(2)= 98
MSEC1(3)=NCYCLE
MSEC1(4)=255
MSEC1(5)=128
MSEC1(22)=0
MSEC1(23)=0
ICLASS=CLASS_GRIB(CFCLASS)
IF(NLOCGRB == 0) THEN
  MSEC1(1)=128
  MSEC1(10)=NYEARC(IINDAT)
  MSEC1(11)=NMM(IINDAT)
  MSEC1(12)=NDD(IINDAT)
  MSEC1(13)=NCTH(ISSSSS)
  MSEC1(14)=0
  MSEC1(21)=NCENT(IINDAT)

  DO J=24,43
    MSEC1(J)=0
  ENDDO
ELSEIF (NLOCGRB == 7) THEN
  MSEC1(1) = 129
  MSEC1(10)=NYEARC(IINDAT)
  MSEC1(11)=NMM(IINDAT)
  MSEC1(12)=NDD(IINDAT)
  MSEC1(13)=NCTH(ISSSSS)
  MSEC1(14)=0
  MSEC1(21)=NCENT(IINDAT)
  MSEC1(24)=1
  DO J=25,36
    MSEC1(J)=0
  ENDDO
  MSEC1(37)=NLOCGRB
  MSEC1(38)=ICLASS
  IF (IABS(NCONF)/100 == 8) THEN
    MSEC1(39)=50
  ELSE
    MSEC1(39)=52
  ENDIF
  MSEC1(40)=1036
  CLWORD='    '//CNMEXP(1:4)
  READ(CLWORD,'(A8)') MSEC1(41)
  MSEC1(42)=NJITER
  MSEC1(43)=0
  MSEC1(44)=NJDOMAI
  MSEC1(45)=NJDIAG
ELSEIF (NLOCGRB == 9) THEN

!     singular vectors (conf=601)

  MSEC1(1) = 128
  MSEC1(10)=NYEARC(IINDAT)
  MSEC1(11)=NMM(IINDAT)
  MSEC1(12)=NDD(IINDAT)
  MSEC1(13)=NCTH(ISSSSS)
  MSEC1(14)=0
  MSEC1(21)=NCENT(IINDAT)
  MSEC1(24)=1
  DO J=25,36
    MSEC1(J)=0
  ENDDO
  MSEC1(37)=NLOCGRB
  MSEC1(38)=ICLASS
  MSEC1(39)=62
  MSEC1(40)=1035
  CLWORD='    '//CNMEXP(1:4)
  READ(CLWORD,'(A8)') MSEC1(41)

!        Sectors 42:54 will be set in SULCZ or NALAN1:
!        MSEC1(42) = singular vector number (set in NALAN1)
!        MSEC1(43) = number of iterations (NITERL from NAMLCZ,
!                    set in SULCZ)
!        MSEC1(44) = number of SVs computed (set in NALAN1)
!        MSEC1(45) = norm used at initial time (NEWNORMT0 from YOMLCZ,
!                    set in SULCZ)
!        MSEC1(46) = norm used at final time (NLANNORM from YOMLCZ,
!                    set in SULCZ)
!        MSEC1(47) = mutiplication factor to convert lat-lon and xkapa
!                    from real to integer (set in SULCZ)  
!        MSEC1(48) = lat in deg of NW corner of LPO area multiplied by MSEC1(47)
!                    (MSEC1(47)*ALAT1 from YOMLCZ, set in SULCZ)
!        MSEC1(49) = lon in deg of NW corner of LPO area multiplied by MSEC1(47)
!                    (MSEC1(47)*ALAT1 from YOMLCZ, set in SULCZ)
!        MSEC1(50) = lat in deg of SE corner of LPO area multiplied by MSEC1(47)
!                    (MSEC1(47)*ALAT1 from YOMLCZ, set in SULCZ)
!        MSEC1(51) = lon in deg of SE corner of LPO area multiplied by MSEC1(47)
!                    (MSEC1(47)*ALAT1 from YOMLCZ, set in SULCZ)
!        MSEC1(52) = accuracy  multiplied by MSEC1(47)
!                    (MSEC1(47)*XKAPA from YOMLCZ, set in SULCZ)
!        MSEC1(53) = number of SVs evolved (NEIGEVO from YOMLCZ,
!                    set in SULCZ)
!        MSEC1(54-55) = they are used to store the ritz numbers (set in
!                       NALAN1). Given RITZ, then:
!                       MSEC1(54)=NINT( LOG10(RITZ)-5 )
!                       MSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*MSEC1(54) )
!                       Thus: RITZ=MSEC1(55)*EXP( LOG(10.)*MSEC1(54) )
ELSE
  MSEC1(1)=128
  MSEC1(10)=NYEARC(IINDAT)
  MSEC1(11)=NMM(IINDAT)
  MSEC1(12)=NDD(IINDAT)
  MSEC1(13)=NCTH(ISSSSS)
  MSEC1(14)=0
  MSEC1(21)=NCENT(IINDAT)
  MSEC1(24)=1
  DO J=25,36
    MSEC1(J)=0
  ENDDO
  MSEC1(37)=NLOCGRB
  MSEC1(38)=ICLASS
  IF(NTOTENS == 0) THEN
    MSEC1(39)=9
  ELSE
    IF(NENSFNB == 0) THEN
      MSEC1(39)=10
    ELSE
      IF(NLOCGRB == 23) THEN
         MSEC1(39)=9
      ELSE
         MSEC1(39)=11
      ENDIF
    ENDIF
  ENDIF
  IF(NSTREAM == 0) THEN
    IF(NTOTENS == 0) THEN
      MSEC1(40)=1025
    ELSE
      MSEC1(40)=1035
    ENDIF
  ELSE
    MSEC1(40)=NSTREAM
  ENDIF
  CLWORD='    '//CNMEXP(1:4)
  READ(CLWORD,'(A8)') MSEC1(41)
  MSEC1(42)=NENSFNB
  MSEC1(43)=NTOTENS
ENDIF
IF (NLOCGRB == 15) THEN
  MSEC1(43)=0
  MSEC1(44)=NSYSTEM
  MSEC1(45)=NMETHOD
!   Default stream = 1090 for local use 15
  IF(NSTREAM == 0) THEN
    MSEC1(40)=1090
  ENDIF
ENDIF
IF (NLOCGRB == 23) THEN
  MSEC1(43)=NTOTENS
  MSEC1(44)=NSYSTEM
  MSEC1(45)=NMETHOD
  MSEC1(49)=NREFERENCE
!   Default stream = 1090 for local use 15
  IF(NSTREAM == 0) THEN
    MSEC1(40)=1200
  ENDIF
ENDIF
IF (NLOCGRB == 26) THEN
  IF(NSTREAM == 0) THEN
    IF(NTOTENS == 0) THEN
      MSEC1(40)=1024
    ELSE
      MSEC1(40)=1039
    ENDIF
  ENDIF
  MSEC1(44)=NREFERENCE
ENDIF
IF (NLOCGRB == 18) THEN
  CLWORD='    ECMF'
  READ(CLWORD,'(A8)') MSEC1(45)
  IF(NCONSENSUS == 0) THEN
!   Data from one centre
    MSEC1(46)=0
    IF(NDWD == 1) THEN
      MSEC1(44)=78
    ELSEIF(NMFR == 1) THEN
      MSEC1(44)=85
    ELSEIF(NNCEP == 1) THEN
      MSEC1(44)=7
    ELSEIF(NUKM == 1) THEN
      MSEC1(44)=74
    ENDIF
  ELSE
! Consensus analysis (always includes EC)
    MSEC1(44)=255
    ICENTRE=1
    CLWORD='    ECMF'
    READ(CLWORD,'(A8)') MSEC1(46+ICENTRE)
    IF(NDWD == 1) THEN
      ICENTRE=ICENTRE+1
      CLWORD='    EDZW'
      READ(CLWORD,'(A8)') MSEC1(46+ICENTRE)
    ENDIF
    IF(NMFR == 1) THEN  
      ICENTRE=ICENTRE+1
      CLWORD='    LFPW'
      READ(CLWORD,'(A8)') MSEC1(46+ICENTRE)
    ENDIF
    IF(NNCEP == 1) THEN 
      ICENTRE=ICENTRE+1
      CLWORD='    KWBC'
      READ(CLWORD,'(A8)') MSEC1(46+ICENTRE)
    ENDIF     
    IF(NUKM == 1) THEN
      ICENTRE=ICENTRE+1
      CLWORD='    EGRR'
      READ(CLWORD,'(A8)') MSEC1(46+ICENTRE)
    ENDIF
    MSEC1(46)=ICENTRE
  ENDIF
!   Default stream = 1037 for local use 18
  IF(NSTREAM == 0) THEN
    MSEC1(40)=1037
  ENDIF
ENDIF

!*       1.2   INTEGER BLOCK 2, SPECTRAL REPRESENTATION
!*             PRESSURE/POT. TEMPERATURE/POT.VORTICITY LEVELS
IF(NFPTTYP >= 2) THEN
  MSEC2SPP(1)=80
ELSEIF(ABS(FPSTRET-1.0_JPRB) >= 1.E-14_JPRB) THEN
  MSEC2SPP(1)=70
ELSE
  MSEC2SPP(1)=50
ENDIF
MSEC2SPP(2)=NFPMAX(1)
MSEC2SPP(3)=NFPMAX(1)
MSEC2SPP(4)=NFPMAX(1)
MSEC2SPP(5)=1
MSEC2SPP(6)=2
DO J=7,11
  MSEC2SPP(J)=0
ENDDO
MSEC2SPP(12)=0
MSEC2SPP(13)=0
MSEC2SPP(14)=0
IF(NFPTTYP >= 2) THEN
  MSEC2SPP(15)=180._JPRB/RPI*1000._JPRB*ASIN(FPMUCEN)
  MSEC2SPP(16)=180._JPRB/RPI*1000._JPRB*FPLOCEN
ELSE
  MSEC2SPP(15)=0
  MSEC2SPP(16)=0
ENDIF
DO J=17,22
  MSEC2SPP(J)=0
ENDDO

!*       1.3   INTEGER BLOCK 2, SPECTRAL REPRESENTATION,MODEL LEVELS.
IF(NFPTTYP >= 2) THEN
  MSEC2SPM(1)=80
ELSEIF(ABS(FPSTRET-1.0_JPRB) >= 1.E-14_JPRB) THEN
  MSEC2SPM(1)=70
ELSE
  MSEC2SPM(1)=50
ENDIF
MSEC2SPM(2)=NFPMAX(1)
MSEC2SPM(3)=NFPMAX(1)
MSEC2SPM(4)=NFPMAX(1)
MSEC2SPM(5)=1
MSEC2SPM(6)=2
DO J=7,11
  MSEC2SPM(J)=0
ENDDO
MSEC2SPM(12)=2*(NFPLEV+1)
MSEC2SPM(13)=0
MSEC2SPM(14)=0
IF(NFPTTYP >= 2) THEN
  MSEC2SPM(15)=180._JPRB/RPI*1000._JPRB*ASIN(FPMUCEN)
  MSEC2SPM(16)=180._JPRB/RPI*1000._JPRB*FPLOCEN
ELSE
  MSEC2SPM(15)=0
  MSEC2SPM(16)=0
ENDIF
DO J=17,22
  MSEC2SPM(J)=0
ENDDO

!*       1.4   INTEGER BLOCK 2, GAUSSIAN GRID REPRESENTATION.
IF(NFPTTYP >= 2) THEN
  MSEC2GG(1)=34
ELSEIF(ABS(FPSTRET-1.0_JPRB) >= 1.E-14_JPRB) THEN
  MSEC2GG(1)=24
ELSE
  MSEC2GG(1)=4
ENDIF
MSEC2GG(1)=4
MSEC2GG(2)=NLON(1)
ILAT=NLAT(1)
MSEC2GG(3)=ILAT
MSEC2GG(4)=180._JPRB/RPI*1000._JPRB*ASIN(RFPMU(1))
MSEC2GG(5)=0
MSEC2GG(6)=0
MSEC2GG(7)=180._JPRB/RPI*1000._JPRB*ASIN(RFPMU(NLAT(1)))
MSEC2GG(8)=(360*1000*(NLON(1)-1))/NLON(1)
MSEC2GG(9)=360*1000/NLON(1)
IDGNH =(ILAT+1)/2
MSEC2GG(10)=IDGNH
MSEC2GG(11)=0
MSEC2GG(12)=0
MSEC2GG(13)=0
MSEC2GG(14)=0
IF(NFPTTYP >= 2) THEN
  MSEC2GG(15)=180._JPRB/RPI*1000._JPRB*ASIN(FPMUCEN)
  MSEC2GG(16)=180._JPRB/RPI*1000._JPRB*FPLOCEN
ELSE
  MSEC2GG(15)=0
  MSEC2GG(16)=0
ENDIF
MSEC2GG(17)=MIN(NFPHTYP,1)
MSEC2GG(18)=0
!     MSEC2GG(19)=????
MSEC2GG(19)=0
MSEC2GG(20)=0
MSEC2GG(21)=0
MSEC2GG(22)=0

! Poles not added in reduced grid table 
! use NFPRGRI(1) for NPole and SPole  

DO J=1,NLAT(1)
  MSEC2GG(22+J)=NFPRGRI(J)
ENDDO

!*       1.5   INTEGER BLOCK 3
MSEC3(1)=0
MSEC3(2)=0

!*       1.6   INTEGER BLOCK 4
DO J=1,42
  MSEC4(J)=0
ENDDO

!*       1.7   REAL BLOCK 2

IF(.NOT.ALLOCATED(SSEC2)) THEN
  ALLOCATE(SSEC2  (10+2*(NFPLEV+1)))
  WRITE(NULOUT,9990) 'SSEC2    ',SIZE(SSEC2),SHAPE(SSEC2)
  9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
ENDIF

SSEC2(1)=0._JPRB
SSEC2(2)=FPSTRET
DO J=3,10
  SSEC2(J)=0.0_JPRB
ENDDO

DO J=0,NFPLEV
  SSEC2(J+11)=FPVALH(J)
  SSEC2(J+11+NFPLEV+1)=FPVBH(J)
ENDDO

!*       1.8   REAL BLOCK 3
SSEC3(1)=0._JPRB
SSEC3(2)=0._JPRB

!     ------------------------------------------------------------------

!*       2.    SET UP GRIB FIELD CODES.
!              ------------------------

!*       2.1   SPECTRAL FIELDS.
DO J=0,JPN3SP
  MGRBS3(J)=0
ENDDO
MGRBS3(1)=NGRBVO
MGRBS3(2)=NGRBD
MGRBS3(3)=NGRBT
MGRBS3(4)=NGRBQ
DO J=0,JPN2SP
  MGRBS2(J)=0
ENDDO
IF(NCONF == 201.OR.NCONF == 421.OR.NCONF == 521) THEN
  MGRBS2(1)=NGRBZ
ELSE
  MGRBS2(1)=NGRBLNSP
ENDIF

!     ------------------------------------------------------------------

!*       3.    SET TIME OF PREVIOUS P.P. TO 0 FOR ALL GRIB CODES.
!              --------------------------------------------------

IF(LLFIRST) THEN
  DO J=128,255
    NSTEPLPP(J)=0
  ENDDO
  LLFIRST=.FALSE.
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPGRIB',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPGRIB
