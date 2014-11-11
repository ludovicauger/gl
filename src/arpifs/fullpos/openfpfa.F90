SUBROUTINE OPENFPFA(KD,KULFP,CDFPFN,KFILE,KDATE,LDFILAF,KNLATI,&
                   &KNXLON,LDFICP,CDFPCACREATE)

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
!                 4 => SURFEX PGD
!        KDATE  : expected date in file
!        KNLATI : number of latitudes in file
!        KNXLON : number of longitudes in file
!        LDFICP : .TRUE. if file contains poles
!        LDFILAF: .TRUE. to list the content of file
!        CDFPCACREATE: cadre FA is file should be created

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
!        MODIFIED :
!            01-11-27  Martin Janousek: new definition of LAM geometry
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        JD. Gril : 10-02-2005 Mercator Rotated/Tilted
!        K. Yessad (Jan 2010): externalisation of group EGGX in XRD/IFSAUX
!        D. Degrauwe Feb 2012: boyd periodization
!        O. Vignes (Feb 2012): remove hardcoded max grid dimensions
!        R. El Khatib 05-Sep-2012 New E-zone management
!      R. El Khatib 27-Sep-2013 Boyd window in frame
!     ------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMFPC   , ONLY : CFPFMT, NFPCHKDAT, NFPBOYD, CFPIDEN
USE YOMCT0   , ONLY : LELAM, LFPART2   ,NFPOS
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATC    ,RLONC    ,RDELX   , &
 & RDELY   ,NFPLUX  ,NFPGUX    ,NFPBWX   ,NFPBWY   ,NFPBLX   ,NFPBLY   ,&
 & NFPBUX  ,NFPBUY  ,NFPBEX    ,NFPBEY  
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,LFPMAP   ,&
 & NFPLEV   ,FPNLGINC,&
 & NFPHTYP ,NFPTTYP  ,NMFPMAX  ,&
 & FPMUCEN ,FPLOCEN  ,FPSTRET  ,&
 & FPLX    ,FPLY     ,&
 & FPLON0  ,FPLAT0   ,LFPMRT   ,FPRPK    ,FPVALH   ,&
 & FPVBH  
USE YOMCST   , ONLY : RPI
USE YOMVERT  , ONLY : YRVAB
USE YOMGEM   , ONLY : NMENG
USE YOMFPTRANS,ONLY : NFPRESOL

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KD
INTEGER(KIND=JPIM),INTENT(IN)    :: KULFP
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDFPFN
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE
INTEGER(KIND=JPIM),INTENT(IN),  OPTIONAL :: KDATE(:)
LOGICAL           ,INTENT(IN),  OPTIONAL :: LDFILAF
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: KNLATI
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: KNXLON
LOGICAL           ,INTENT(OUT), OPTIONAL :: LDFICP
CHARACTER(LEN=*)  ,INTENT(IN),  OPTIONAL :: CDFPCACREATE

!     ------------------------------------------------------------------

! ITEST : level of test for framework
! CLLEC : file frame name

INTEGER(KIND=JPIM), PARAMETER :: JPXGEO=18, JPXIND=1, JPXPAH=8

INTEGER(KIND=JPIM), ALLOCATABLE :: INLOPA(:),INOZPA(:)
INTEGER(KIND=JPIM) :: INLOP(JPXPAH), INOZP(JPXIND)
INTEGER(KIND=JPIM) :: IDATEF(11), INLATI, INXLON, ILON, ILAT
INTEGER(KIND=JPIM) :: IFPMEN(NLAT(1))
LOGICAL :: LLFICP

REAL(KIND=JPRB), ALLOCATABLE :: ZVALH(:), ZVBH(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSINLA(:)
REAL(KIND=JPRB)    :: ZSIN(JPXGEO)
REAL(KIND=JPRB)    :: ZFPVAH(0:NFPLEV)
REAL(KIND=JPRB)    :: ZFPMU(NLAT(1)), ZSQM2(NLAT(1))

INTEGER(KIND=JPIM) :: IFILE
INTEGER(KIND=JPIM) :: INBARI, INIVER, IREP, JLEV,&
 & IFPMAX, ITRUN, ITYPTR, JI, ITEST, INFPMAX, IQUAD, &
 & IMAXLEV, IMAXGL, IMAXLON, IMAXTRUNC, JGL, INBARP

LOGICAL :: LLMAP, LLGARD, LLDATEOK, LLETRANS, LLCREATED, LLEXIST

REAL(KIND=JPRB) :: ZCLOPO, ZCODIL, ZEPS, ZREF, ZSLAPO, ZSLOPO

CHARACTER (LEN = 16) ::  CLLEC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "sunmen.intfb.h"
#include "updtrans.intfb.h"
#include "newfa.intfb.h"

#include "chien.h"
#include "echien.h"
#include "trans_inq.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OPENFPFA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLCREATED = .FALSE.

IFILE = KFILE

IF (PRESENT (CDFPCACREATE)) THEN

  INQUIRE (FILE=CDFPFN, EXIST=LLEXIST)

  IF (.NOT. LLEXIST) THEN

    INBARP=0
    CALL NEWFA (INBARP, CDFPCACREATE, KULFP, CDFPFN, .TRUE., &
              & 0_JPIM, CFPIDEN, KDATE)
    LLCREATED = .TRUE.

    CLLEC = CDFPCACREATE
    
    IF (LHOOK) CALL DR_HOOK('OPENFPFA',1,ZHOOK_HANDLE)
    RETURN
  
  ELSE

    IFILE = 0

  ENDIF

ENDIF

!*       0. Get software limits
!           -------------------

CALL FALIMU(IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON)

ALLOCATE(INLOPA(IMAXGL))
ALLOCATE(INOZPA(IMAXGL))
ALLOCATE(ZSINLA(IMAXGL))
ALLOCATE(ZVALH(0:IMAXLEV))
ALLOCATE(ZVBH(0:IMAXLEV))

!*       1. PREPARATIONS
!           ------------

INLOP(:)=0
INOZP(:)=0
ZSIN (:)=0.0_JPRB
ZEPS=2._JPRB*EPSILON(1.0_JPRB)*10000._JPRB
DO JLEV=0,NFPLEV
  ZFPVAH(JLEV)=FPVALH(JLEV)/YRVAB%VP00
ENDDO
LLDATEOK=.TRUE.
IF(CFPFMT == 'LALON' .OR. CFPFMT == 'LELAM') THEN
  LLETRANS=.TRUE.
ELSE
  CALL UPDTRANS(NFPRESOL(KD),LLETRANS)
ENDIF

!*       2. OPEN AND CHECK FILE
!           -------------------

!*         2.1 OPEN FILE

IF (.NOT. LLCREATED) THEN

  IREP=0
  INBARI=0
  IF (LLETRANS) THEN
    WRITE(UNIT=CLLEC,FMT='(''FULPOS.ALD.'',I1.1,I2.2,I2.2)') IFILE, KD, KULFP
  ELSE
    WRITE(UNIT=CLLEC,FMT='(''FULPOS.ARP.'',I1.1,I2.2,I2.2)') IFILE, KD, KULFP
  ENDIF
  CALL FAITOU(IREP,KULFP,.TRUE.,CDFPFN,'OLD',.TRUE.,.TRUE.,0,1,INBARI,CLLEC)
  CALL LFIMST(IREP,KULFP,.FALSE.)
  
  IF (PRESENT (LDFILAF)) THEN
    IF (LDFILAF) THEN
      CALL LFILAF(IREP,KULFP,.FALSE.)
    ENDIF
  ENDIF
  
!*         2.2 CHECK DATE
  
  IF (IFILE == 1) THEN
    WRITE(NULOUT,*) ' YOU READ TARGET CLIMATOLOGY CONSTANT FIELDS'
  ELSEIF (PRESENT (KDATE)) THEN
    CALL FADIES(IREP,KULFP,IDATEF)
    IF (IFILE >= 2) THEN
      WRITE(NULOUT,*)&
       & ' YOU READ TARGET CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)  
      IF (IDATEF(2) /= KDATE(2)) THEN
        WRITE(NULOUT,*) ' EXPECTED MONTH : ',KDATE(2)
        WRITE(NULOUT,*) &
         & 'TARGET CLIM. AND INITIAL FILE OR MODEL DISAGREE ON MONTH'  
        CALL ABOR1('OPENFPFA : ABOR1 CALLED')
      ENDIF
    ELSEIF(IFILE == 0) THEN
!   Full date check : 
      DO JI=1,11
        IF (IDATEF(JI) /= KDATE(JI)) THEN
          LLDATEOK=.FALSE.
        ENDIF
      ENDDO
      IF (.NOT.LLDATEOK) THEN
        WRITE(NULOUT,*) 'DATES ARE DIFFERENT !'
        WRITE(NULOUT,*) 'DATE IN FILE  : ',IDATEF
        WRITE(NULOUT,*) 'DATE COMPUTED : ',KDATE
        IF (NFPCHKDAT == 0) THEN
          WRITE(NULOUT,*) 'WARNING : DATES ARE DIFFERENT'
        ELSE  
          CALL ABOR1(' OPENFPFA : ERROR IN DATE')
        ENDIF
      ENDIF
    ELSE
      WRITE(NULOUT,*) ' INTERNAL ERROR IFILE : ', IFILE
      CALL ABOR1('OPENFPFA : ABOR1 CALLED')
    ENDIF
  ENDIF

ENDIF

!*         2.3 CHECK FRAMEWORK

LLFICP = .FALSE.

IF (.NOT.LLETRANS) THEN
  CALL TRANS_INQ(KRESOL=NFPRESOL(1),PMU=ZFPMU)
  IF (CFPFMT == 'GAUSS') THEN
    DO JGL = 1, NLAT(1)
      ZSQM2(JGL) = SQRT(1.0_JPRB-ZFPMU(JGL)*ZFPMU(JGL))
    ENDDO
    CALL SUNMEN(NFPMAX(1),NFPHTYP,NLAT(1),NFPRGRI,ZSQM2,1,NLAT(1),IFPMEN,FPNLGINC)
  ELSE
    DO JGL = 1,NLAT(1)
      IFPMEN(JGL) = NMENG(JGL)
    ENDDO
  ENDIF
  IF (IFILE == 0) THEN
!   Test everything
    ITEST=0
  ELSE
!   Do not test vertical coordinate
    ITEST=-1
  ENDIF
  IQUAD=1
  CALL CHIEN(CLLEC,NFPTTYP,FPMUCEN,FPLOCEN,FPSTRET,NFPMAX(KD),NLAT(KD),&
   & NLON(KD),NFPRGRI,IFPMEN,ZFPMU,NFPHTYP,NFPLEV,YRVAB%VP00,ZFPVAH,FPVBH,IQUAD,&
   & ITEST,1,NLAT(KD),ZEPS,LLFICP,NULOUT)  
  IF (LLFICP) THEN
    INLATI=NLAT(1)+2
  ELSE
    INLATI=NLAT(1)
  ENDIF
  INXLON=NLON(1)
ELSE
  IF (IFILE == 0) THEN
!   Test everything
    ITEST=0
  ELSE
!   Do not test vertical coordinate ; allow extension zone or not
    ITEST=-3
  ENDIF
  IF (LFPMRT) THEN
    ZSIN (1)  = -2._JPRB  ! Mercator Rotated/Tilted
  ELSE
    ZSIN (1)  = -1._JPRB
  ENDIF
  ZSIN (3)  = FPLON0*RPI/180._JPRB
  ZSIN (4)  = FPLAT0*RPI/180._JPRB
  ZSIN (5)  = RLONC(KD)*RPI/180._JPRB
  ZSIN (6)  = RLATC(KD)*RPI/180._JPRB
  IF(CFPFMT == 'LALON') THEN
    ZSIN (2)  = -1._JPRB
    ZSIN (7)  = RDELX(KD)*RPI/180._JPRB
    ZSIN (8)  = RDELY(KD)*RPI/180._JPRB
  ELSE
    ZSIN (2)  = FPRPK
    ZSIN (7)  = RDELX(KD)
    ZSIN (8)  = RDELY(KD)
  ENDIF
  ZSIN ( 9) = FPLX
  ZSIN (10) = FPLY
  IF (NFPOS==2 .OR. LFPART2) THEN
    INLOP(2) = 1
  ELSEIF (CFPFMT == 'LELAM' .AND. &
     & .NOT.(NLON(KD) == NFPLUX .AND. NLAT(KD) == NFPGUX)) THEN  
    INLOP(2) = -1
  ELSE
    INLOP(2) = 0
  ENDIF
  INLOP(3)  = 1
  INLOP(5)  = 1
  INLOP(7)  = 8
  INLOP(8)  = 8
  IF (CFPFMT /= 'LALON') THEN
    ZSIN (11) = 2.0_JPRB*RPI/FPLX
    ZSIN (12) = 2.0_JPRB*RPI/FPLY
    INLOP(1)  = MAX(0,MIN(11,NMFPMAX,NFPMAX(KD))-1)
    IF (NFPBOYD == -1) THEN
      ILON      = NFPBUX-NFPBLX+NFPBWX+1
      ILAT      = NFPBUY-NFPBLY+NFPBWY+1
      INLOP(4)  = ILON-NFPBEX
      INLOP(6)  = ILAT-NFPBEY
    ELSE
      ILON      = NLON(KD)
      ILAT      = NLAT(KD)
      INLOP(4)  = NFPLUX
      INLOP(6)  = NFPGUX
    ENDIF
    IFPMAX=NFPMAX(KD)
    INFPMAX=NMFPMAX
    LLMAP=LFPMAP
  ELSE
    ZSIN (11) = 0.0_JPRB
    ZSIN (12) = 0.0_JPRB
    INLOP(1)  = 10 ! arbitrary value
    INLOP(4)  = NLON(KD)
    INLOP(6)  = NLAT(KD)
    ILON      = NLON(KD)
    ILAT      = NLAT(KD)
    IFPMAX=2
    INFPMAX=NFPMAX(KD)
    LLMAP=.TRUE.
  ENDIF
  IF (NFPBOYD == -1) THEN
    ZSIN(17)=(NFPBWX-NFPBEX)/2
    ZSIN(18)=(NFPBWY-NFPBEY)/2
  ELSE
    ZSIN(17)=NFPBWX
    ZSIN(18)=NFPBWY
  ENDIF
  CALL ECHIEN(CLLEC,INFPMAX,LLMAP,IFPMAX,ILAT,ILON,INLOP,&
   & ZSIN,NFPLEV,YRVAB%VP00,ZFPVAH,FPVBH,ITEST,ZEPS,NULOUT)  
  LLGARD=.FALSE.
  CALL FACIES(CLLEC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRUN,INLATI,INXLON,&
   & INLOPA,INOZPA,ZSINLA,INIVER,ZREF,ZVALH,ZVBH,LLGARD)  
ENDIF

IF (PRESENT (KNLATI)) KNLATI = INLATI
IF (PRESENT (KNXLON)) KNXLON = INXLON
IF (PRESENT (LDFICP)) LDFICP = LLFICP ! SS: ifort -check uninit was spotted on LLFICP 

DEALLOCATE(INLOPA)
DEALLOCATE(INOZPA)
DEALLOCATE(ZSINLA)
DEALLOCATE(ZVALH)
DEALLOCATE(ZVBH)

DEALLOCATE(ZVBH)
DEALLOCATE(ZVALH)
DEALLOCATE(ZSINLA)
DEALLOCATE(INOZPA)
DEALLOCATE(INLOPA)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OPENFPFA',1,ZHOOK_HANDLE)
END SUBROUTINE OPENFPFA
