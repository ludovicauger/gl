SUBROUTINE OPENFPFA(KD,KULFP,CDFPFN,KFILE,KDATE,KNLATI,KNXLON,LDFICP,LDFILAF)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE PARFPOS  , ONLY : JPOSGL
USE YOMFPC   , ONLY : CFPFMT
USE YOMCT0   , ONLY : LELAM
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,&
            &RLONW   ,RLONE    ,NFPLUX   ,NFPGUX
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,LFPOSBUF ,LFPMAP   ,&
            &RFPMU   ,RFPDX    ,RFPDY    ,NFPMEN   ,NFPLEV   ,&
            &NFPHTYP ,NFPTTYP  ,NMFPMAX  ,NFPROTEQ ,&
            &FPMUCEN  ,FPLOCEN  ,FPSTRET  ,&
            &FPBETA  ,FPLX     ,FPLY     ,FPLONR   ,&
            &FPLATR  ,FPLON0   ,FPLAT0   ,FPRPK    ,FPVALH   ,&
            &FPVBH
USE YOMCST   , ONLY : RPI
USE YOMGEM   , ONLY : VP00
USE YOMFPCT0 , ONLY : NFPCT0

#ifdef DOC

!**** *OPENFPFA*  - OPEN AN EXISTING POST-PROCESSING FILE

!     PURPOSE.
!     --------
!        To open an existing file of post-processing format, and 
!        control the framework (namelist vs file frame).

!**   INTERFACE.
!     ----------
!       *CALL* *OPENFPFA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KD     : subdomain index
!        KULFP  : logical unit number of file
!        CDFPFN : file name
!        KFILE  : kind of file :
!                 0 => ordinary file
!                 1 => constant climatology values
!                 2 or 3 => monthly climatology values
!        KDATE  : expected date in file
!        KNLATI : number of latitudes in file
!        KNXLON : number of longitudes in file
!        LDFICP : .TRUE. if file contains poles
!        LDFILAF: .TRUE. to list the content of file

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-07-19 from RDCLIMO
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M,     INTENT(IN)  :: KD, KULFP, KFILE, KDATE(11)
CHARACTER*(*), INTENT(IN)  :: CDFPFN
LOGICAL,       INTENT(IN)  :: LDFILAF
INTEGER_M,     INTENT(OUT) :: KNLATI, KNXLON
LOGICAL,       INTENT(OUT) :: LDFICP

! ITEST : level of test for framework
! CLLEC : file frame name

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPXGEO, JPXIND, JPXPAH, JPXLAT, JPXLEV

PARAMETER(JPXGEO=18, JPXPAH=8,JPXIND=1, JPXLEV=100, JPXLAT=322)

INTEGER_M :: INLOPA(JPXLAT),INOZPA(JPXLAT)
INTEGER_M :: INLOP(JPXPAH), INOZP(JPXIND)
INTEGER_M :: IDATEF(11)

REAL_B    :: ZVALH(0:JPXLEV), ZVBH(0:JPXLEV)
REAL_B    :: ZSINLA(JPXLAT), ZSIN(JPXGEO)
REAL_B    :: ZFPVAH(0:NFPLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INBARI, INIVER, IREP, JLEV,&
            &IFPMAX, ITRUN, ITYPTR, JI, ITEST, INFPMAX

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLMAP

!     LOCAL REAL SCALARS
REAL_B :: ZBETA, ZCLOPO, ZCODIL, ZEPS, ZREF, ZSLAPO, ZSLOPO

CHARACTER*16 CLLEC


!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

INLOP(:)=0
INOZP(:)=0
ZSIN (:)=_ZERO_
ZEPS=EPSILON(_ONE_)*10000._JPRB
DO JLEV=0,NFPLEV
  ZFPVAH(JLEV)=FPVALH(JLEV)/VP00
ENDDO


!*       2. OPEN AND CHECK FILE
!           -------------------

!*         2.1 OPEN FILE

IREP=0
INBARI=0
IF (CFPFMT == 'GAUSS'.OR.(.NOT.LELAM.AND.CFPFMT == 'MODEL')) THEN
  WRITE(UNIT=CLLEC,FMT='(''FULPOS.ARP.'',I1.1,I2.2,I2.2)') KFILE, KD, KULFP
ELSE
  WRITE(UNIT=CLLEC,FMT='(''FULPOS.ALD.'',I1.1,I2.2,I2.2)') KFILE, KD, KULFP
ENDIF
CALL FAITOU(IREP,KULFP,.TRUE.,CDFPFN,'OLD',.TRUE.,.TRUE.,0,1,INBARI,CLLEC)
CALL LFIMST(IREP,KULFP,.FALSE.)
IF (LDFILAF) THEN
  CALL LFILAF(IREP,KULFP,.FALSE.)
ENDIF


!*         2.2 CHECK DATE

IF (KFILE == 1) THEN
  WRITE(NULOUT,*) ' YOU READ TARGET CLIMATOLOGY CONSTANT FIELDS'
ELSE
  CALL FADIES(IREP,KULFP,IDATEF)
  IF (KFILE >= 2) THEN
    WRITE(NULOUT,*)&
     &' YOU READ TARGET CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
      IF (IDATEF(2) /= KDATE(2)) THEN
        WRITE(NULOUT,*) ' EXPECTED MONTH : ',KDATE(2)
        WRITE(NULOUT,*) &
         &'TARGET CLIM. AND INITIAL FILE OR MODEL DISAGREE ON MONTH'
        CALL ABOR1('OPENFPFA : ABOR1 CALLED')
      ENDIF
  ELSEIF(KFILE == 0) THEN
!   Full date check : 
    DO JI=1,11
      IF (IDATEF(JI) /= KDATE(JI)) THEN
        WRITE(NULOUT,*) 'DATES ARE DIFFERENT !!'
        WRITE(NULOUT,*) 'DATE IN FILE  : ',IDATEF
        WRITE(NULOUT,*) 'DATE COMPUTED : ',KDATE
        CALL ABOR1(' OPENFPFA : ERROR IN DATE')
      ENDIF
    ENDDO
  ELSE
    WRITE(NULOUT,*) ' INTERNAL ERROR KFILE : ', KFILE
    CALL ABOR1('OPENFPFA : ABOR1 CALLED')
  ENDIF
ENDIF


!*         2.3 CHECK FRAMEWORK

IF (CFPFMT == 'GAUSS'.OR.(.NOT.LELAM.AND.CFPFMT == 'MODEL')) THEN
  IF (KFILE == 0) THEN
!   Test everything
    ITEST=0
  ELSE
!   Do not test vertical coordinate
    ITEST=-1
  ENDIF
  CALL CHIEN(CLLEC,NFPTTYP,FPMUCEN,FPLOCEN,FPSTRET,NFPMAX(KD),NLAT(KD),&
   &NLON(KD),NFPRGRI,NFPMEN,RFPMU,NFPHTYP,NFPLEV,VP00,ZFPVAH,FPVBH,1,&
   &ITEST,1,NLAT(KD),ZEPS,LDFICP,NULOUT)
  IF (LDFICP) THEN
    KNLATI=NLAT(1)+2
  ELSE
    KNLATI=NLAT(1)
  ENDIF
  KNXLON=NLON(1)
ELSE
  IF (KFILE == 0) THEN
!   Test everything
    ITEST=0
  ELSE
!   Do not test vertical coordinate ; allow extension zone or not
    ITEST=-3
  ENDIF
  ZSIN (1)  = REAL(NFPROTEQ,JPRB)
  ZSIN (2)  = FPLONR*RPI/180._JPRB
  ZSIN (3)  = FPLATR*RPI/180._JPRB
  ZSIN (4)  = RLONW(KD)*RPI/180._JPRB
  ZSIN (5)  = RLATS(KD)*RPI/180._JPRB
  ZSIN (6)  = RLONE(KD)*RPI/180._JPRB
  ZSIN (7)  = RLATN(KD)*RPI/180._JPRB
  ZSIN (8)  = FPLON0*RPI/180._JPRB
  ZSIN (9)  = FPLAT0*RPI/180._JPRB
  ZSIN (10) = FPRPK
  ZSIN (11) = _ONE_
  ZSIN (12) = _ZERO_
  ZSIN (13) = FPLX
  ZSIN (14) = FPLY
  ZSIN (15) = RFPDX(KD)
  ZSIN (16) = RFPDY(KD)
  IF (CFPFMT == 'MODEL') THEN
    INLOP(2) = 1
  ELSEIF (CFPFMT == 'LELAM' .AND. &
   &.NOT.(NLON(KD) == NFPLUX .AND. NLAT(KD) == NFPGUX)) THEN
    INLOP(2) = -1
  ELSE
    INLOP(2) = 0
  ENDIF
  INLOP(3)  = 1
  INLOP(5)  = 1
  INLOP(7)  = 8
  INLOP(8)  = 8
  ZBETA=FPBETA*RPI/180._JPRB
  IF (CFPFMT == 'LELAM'.OR.(LELAM.AND.CFPFMT == 'MODEL')) THEN
    ZSIN (17) = _TWO_*RPI/FPLX
    ZSIN (18) = _TWO_*RPI/FPLY
    INLOP(1)  = MAX(0,MIN(11,NMFPMAX,NFPMAX(KD))-1)
    INLOP(4)  = NFPLUX
    INLOP(6)  = NFPGUX
    IFPMAX=NFPMAX(KD)
    INFPMAX=NMFPMAX
    LLMAP=LFPMAP
  ELSEIF (CFPFMT == 'LALON') THEN
    ZSIN (17) = _ZERO_
    ZSIN (18) = _ZERO_
    INLOP(1)  = 10 ! arbitrary value
    INLOP(4)  = NLON(KD)
    INLOP(6)  = NLAT(KD)
    IFPMAX=2
    INFPMAX=NFPMAX(KD)
    LLMAP=.TRUE.
  ELSE
    CALL ABOR1('INTERNAL ERROR CFPFMT')
  ENDIF
  CALL ECHIEN(CLLEC,KULFP,INFPMAX,LLMAP,IFPMAX,NLAT(KD),NLON(KD),INLOP,INOZP,&
   &ZSIN,ZBETA,NFPLEV,VP00,ZFPVAH,FPVBH,ITEST,ZEPS,NULOUT)
  CALL FACIES(CLLEC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRUN,KNLATI,KNXLON,&
   &INLOPA,INOZPA,ZSINLA,INIVER,ZREF,ZVALH,ZVBH,.FALSE.)
ENDIF


RETURN
END SUBROUTINE OPENFPFA
