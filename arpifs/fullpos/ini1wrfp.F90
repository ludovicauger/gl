SUBROUTINE INI1WRFP(CDCONF,LDCOSP,KFIELDS,KPTR,KREC,LDYN,KSIZEG,KSIZPK)

!**** *INI1WRFP*  - PREPARE TO READ/WRITE ARPEGE/ALADIN FILES IN THE TARGET GEOMETRY

!     PURPOSE.
!     --------
!           To compute variables which do not depend of the fields themselves, 
!           prior to writing out to post-processed files or to read 
!           target-formatted climatology files

!**   INTERFACE.
!     ----------
!       *CALL* *INI1WRFP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF  : configuration of work : 
!                  '0' <=> setup pointers while reading climatology
!                  'I' <=> physical fields
!                  else dynamical fields
!        LDCOSP  : .TRUE. if spectral data ; else gridpoint data
!        KFIELDS : total number of fields to be extracted
!        KPTR    : pointer of each subdomain in the general output array
!        KREC    : number of fields to be written out on file
!        LDYN    : .TRUE. if dynamic fields conf. ; else physical fields
!        KSIZPK  : global size reserved for each subdomain (including extension 
!                  zone + 2 words for packing
!        KSIZEG  : global size reserved for each subdomain (including extension 
!                  zone

!        IMPLICIT ARGUMENTS
!        --------------------
!         See modules above.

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
!        ORIGINAL : 98-12-17 from wrhfpsm/dm & wrsfpsm/dm
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    R. El Khatib : 10-Aug-2012 Replace model dimensionning by transforms dimensionning
!    P.Marguinaud : 11-09-2012 Make all output arguments optional
!      R. El Khatib 31-Aug-2012 new E-zone management
!    P.Marguinaud : 10-Oct-2013 Use JPFAOVSZ_
!    P.Marguinaud : 04-Oct-2016 Port to single precision
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPDOM
USE YOMFPOP  , ONLY : CFPCA
USE YOMFPG   , ONLY : NFPSIZEG
USE PTRFP4   , ONLY : YRQGFP
USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMFP4L  , ONLY : NDOMFPL  ,NINDFPL  ,NDYNFPL  ,NFPSPBG
USE YOMFPTRANS, ONLY : NFPRESOL
USE FA_MOD,    ONLY : JPPRCM

IMPLICIT NONE

CHARACTER         ,INTENT(IN),  OPTIONAL :: CDCONF*1 
LOGICAL           ,INTENT(IN),  OPTIONAL :: LDCOSP 
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: KPTR(NFPDOM) 
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: KREC(NFPDOM) 
LOGICAL           ,INTENT(OUT), OPTIONAL :: LDYN 
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: KSIZEG(NFPDOM) 
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: KSIZPK(NFPDOM) 
INTEGER(KIND=JPIM) :: ISIZEG(NFPDOM), ISIZPK(NFPDOM), IPFAOVSZ
INTEGER(KIND=JPIM) :: JD, JF, JL, IREP
LOGICAL :: LLETRANS
LOGICAL :: LLCOSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "trans_inq.h"
#include "etrans_inq.h"

#include "updtrans.intfb.h"
!     ------------------------------------------------------------------

!*       1. COMPUTE GLOBAL SIZE RESERVED FOR EACH SUBDOMAIN AND POINTERS
!           ------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INI1WRFP',0,ZHOOK_HANDLE)

LLCOSP = .FALSE.
IF (PRESENT (LDCOSP)) LLCOSP = LDCOSP

IF (LLCOSP) THEN
  DO JD=1,SIZE(NFPRESOL)
    CALL UPDTRANS(NFPRESOL(JD),LLETRANS)
    IF (LLETRANS) THEN
      CALL ETRANS_INQ(KRESOL=NFPRESOL(JD),KSPEC2G=ISIZEG(JD))
    ELSE
      CALL TRANS_INQ(KRESOL=NFPRESOL(JD),KSPEC2G=ISIZEG(JD))
    ENDIF
  ENDDO
  DO JD = 1, SIZE(NFPRESOL)
    CALL FASGRA (IREP, CFPCA (JD), IPFAOVSZ)
    ISIZPK (JD) = ISIZEG (JD) + JPPRCM * IPFAOVSZ ! See FACOND for justification
  ENDDO
ELSE
  DO JD=1,SIZE(NFPSIZEG)
    ISIZEG(JD)=NFPSIZEG(JD)
    CALL FASGRA (IREP, CFPCA (JD), IPFAOVSZ)
    ISIZPK(JD) = NFPSIZEG(JD) + JPPRCM * IPFAOVSZ ! See FACOND for justification
  ENDDO
ENDIF

IF (PRESENT (KSIZEG)) KSIZEG = ISIZEG
IF (PRESENT (KSIZPK)) KSIZPK = ISIZPK

IF (PRESENT (KPTR)) THEN
  KPTR(1)=1
  DO JD=2,NFPDOM
    KPTR(JD)=KPTR(JD-1)+ISIZEG(JD-1)
  ENDDO
ENDIF

!*       2. COMPUTE NUMBER OF FIELDS IN BUFFER AND OUTPUT FILES
!           ---------------------------------------------------

IF (PRESENT (LDYN)) LDYN=.FALSE.

IF (PRESENT (CDCONF)) THEN

  IF (CDCONF /= '0') THEN
    IF (CDCONF == 'I') THEN
      IF (PRESENT (KFIELDS)) KFIELDS=NFPBFOUT
      IF (PRESENT (KREC)) THEN
        KREC(:)=0
        DO JF=1, NFPBFOUT
          DO JL=1, YRQGFP%ILEV(JF)
            DO JD=1,YRQGFP%IDOM(JL,JF)
              KREC(YRQGFP%IDMP(JD,JL,JF))=KREC(YRQGFP%IDMP(JD,JL,JF))+1
            ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF (PRESENT (LDYN)) LDYN=.FALSE.
    ELSEIF (LLCOSP) THEN
      IF (PRESENT (KFIELDS)) KFIELDS=NFPSPBG
      IF (PRESENT (KREC)) KREC(:)=NFPSPBG
      IF (PRESENT (LDYN)) LDYN=.TRUE.
    ELSE
      IF (PRESENT (KFIELDS)) KFIELDS=NDYNFPL
      IF (PRESENT (KREC)) THEN
        KREC(:)=0
        DO JF=1, NDYNFPL
          DO JD=1,NDOMFPL(JF)
            KREC(NINDFPL(JD,JF))=KREC(NINDFPL(JD,JF))+1
          ENDDO
        ENDDO
      ENDIF
      IF (PRESENT (LDYN)) LDYN=.TRUE.
    ENDIF
  ENDIF

ELSE

  IF (PRESENT (KFIELDS) &
&.OR. PRESENT (KREC)    &
&.OR. PRESENT (LDYN))   &
& CALL ABOR1 ('INI1WRFP: MISSING CDCONF')

ENDIF

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INI1WRFP',1,ZHOOK_HANDLE)
END SUBROUTINE INI1WRFP

