SUBROUTINE SUWFPDS

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMFPC   , ONLY : NFP2DF   ,NFPPHY   ,NFPCFU   ,NFPXFU   ,NFP3H    ,&
 & NFP3S    ,NFPINDYN ,NFPINPHY ,NFPLAKE  ,LTRACEFP  
USE YOMFPG   , ONLY : LFPOSHOR, LFPOSBUF
USE YOEPHY   , ONLY : LEPHYS
USE YOMPHY   , ONLY : LMPHYS
USE YOMSC2   , ONLY : NFPWIDE
USE YOMWFPDS , ONLY : NWFPOS   ,MBOX     ,MILA     ,MILON    ,MILOS    ,&
 & MILONN   ,MILOSS   ,MWSTD    ,MWLSM    ,MWSTD4   ,MWLSM4   ,&
 & MWIC  

#ifdef DOC

!**** *SUWFPDS*  - INITIALIZE FULL-POS WORKING FIELDS DESCRIPTORS

!     PURPOSE.
!     --------
!        INITIALIZE THE DESCRIPTORS OF THE WORKING FIELDS NEEDED FOR HORIZONTAL
!        POST-PROCESSING

!**   INTERFACE.
!     ----------
!       *CALL* *SUWFPDS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMWFPDS

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 96-08-13 R. El Khatib (cleanups)
!        Modified : 98-08-28 R. El Khatib (no LSM if adiabatic pp)
!        Modified : 98-08-28 R. El Khatib  LFPOSHOR, LFPOSBUF
!        Modified : 99-07-26 D. Giard add MWSTD4,MWLSM4 for bilinear interp.
!        Modified : 2000-03-01 J.Boutahar :
!             - new treatment of the Lakes in Fullpos
!             - Search of the nearst point, instead of the interpolation.
!        R. El Khatib 01-06-14 LFPLAKE => NFPLAKE
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IPTR, IW, IW4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!*       1. START UP
!           --------

IF (LHOOK) CALL DR_HOOK('SUWFPDS',0,ZHOOK_HANDLE)
IW=12
IW4=4

IPTR=0
MBOX=-999
MILA=-999
MILON=-999
MILOS=-999
MILONN=-999
MILOSS=-999
MWSTD=-999
MWLSM=-999
MWSTD4=-999
MWLSM4=-999
MWIC=-999

!*       2. SUBDOMAIN POINTER
!           -----------------

IF (LFPOSHOR) THEN
  IPTR=IPTR+1
  MBOX=IPTR
ENDIF

!*       3. INDEXES
!           -------

IF (LFPOSBUF) THEN
  IPTR=IPTR+1
  MILA=IPTR
  IPTR=IPTR+1
  MILON=IPTR
  IPTR=IPTR+1
  MILOS=IPTR
  IPTR=IPTR+1
  MILONN=IPTR
  IPTR=IPTR+1
  MILOSS=IPTR
ENDIF

!*       4. WEIGHTS
!           -------

IF (LFPOSBUF) THEN
  IF ((LMPHYS.OR.LEPHYS).AND.LFPOSHOR) THEN
    IF (NFP3H+NFP3S+NFP2DF+NFPPHY+NFPCFU+NFPXFU > 0) THEN
      IPTR=IPTR+1
      IF (NFPINPHY == 4 .OR. NFPINPHY == 0) THEN
        MWLSM4=IPTR
        IPTR=IPTR+IW4-1
      ELSE
        MWLSM=IPTR
        IPTR=IPTR+IW-1
      ENDIF
    ENDIF
  ENDIF
  IF (NFPINPHY == 4 .OR. NFPINPHY == 0 .OR. NFPINDYN == 4&
     & .OR. NFPINDYN == 0) THEN  
    IPTR=IPTR+1
    MWSTD4=IPTR
    IPTR=IPTR+IW4-1
  ENDIF
  IF ((NFPINPHY /= 4 .AND. NFPINPHY /= 0) .OR. &
     & (NFPINDYN /= 4 .AND. NFPINDYN /= 0)) THEN  
    IPTR=IPTR+1
    MWSTD=IPTR
    IPTR=IPTR+IW-1
  ENDIF
ENDIF

IF ((MWSTD > 0 .OR. MWLSM > 0) .AND. NFPWIDE < 3)&
 & CALL ABOR1(' QUADRATIC INTERPOLATIONS REQUIRE NFPWIDE >= 3 !')  
IF ((MWSTD4 > 0 .OR. MWLSM4 > 0) .AND. NFPWIDE < 1)&
 & CALL ABOR1(' BILINEAR INTERPOLATIONS REQUIRE NFPWIDE >= 1 !')  

!*       5. INDICATOR FOR LAKES/ISLANDS
!           ---------------------------

IF (LFPOSBUF.AND.NFPLAKE /= 0) THEN
  IPTR=IPTR+1
  MWIC=IPTR
ENDIF
!*       6. TOTAL NUMBER OF FIELDS
!           ----------------------

NWFPOS=IPTR

!*       7. PRINT FINAL VALUES
!           ------------------

IF(LTRACEFP) THEN

  WRITE(UNIT=NULOUT,FMT='('' COMMON YOMWFPDS'')')
  WRITE(UNIT=NULOUT,FMT='('' NWFPOS = '',I2,'' MBOX = '',I4,&
   & '' MILA = '',I4,'' MILON = '',I4,'' MILOS  = '',I4,&
   & '' MILONN = '',I4,'' MILOSS = '',I4)')&
   & NWFPOS,MBOX,MILA,MILON,MILOS,MILONN,MILOSS  
  WRITE(UNIT=NULOUT,FMT='('' MWSTD = '',I4,'' MWSTD4= '',I4)')MWSTD,MWSTD4
  WRITE(UNIT=NULOUT,FMT='('' MWLSM = '',I4,'' MWLSM4= '',I4)')MWLSM,MWLSM4
ENDIF
WRITE(UNIT=NULOUT,FMT='('' MWIC = '',I4)')MWIC

IF (LHOOK) CALL DR_HOOK('SUWFPDS',1,ZHOOK_HANDLE)
END SUBROUTINE SUWFPDS
