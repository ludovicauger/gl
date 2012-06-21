SUBROUTINE INI1WRFP(CDCONF,LDCOSP,KFIELDS,KPTR,KREC,LDYN,KSIZEG,KSIZPK,KPTR0)


#include "tsmbkind.h"

USE YOMFPC   , ONLY : NFPDOM   ,CFPFMT
USE YOMFPD   , ONLY : NFPSIZEG ,NFPSIZEL
USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE YOMFP4L  , ONLY : NDOMFPL  ,NINDFPL  ,NDYNFPL  ,NAUXFPL,NSPAFPL  ,NSPDFPL
USE PTRFP4   , ONLY : NDOMFPP  ,NINDFPP
USE YOMDIM   , ONLY : NSEFRE

#ifdef DOC

!**** *INI1WRFP*  - PREPARE TO WRITE OUT THE HORIZONTALLY POST-PROCESSED 
!                   FIELDS TO ARPEGE/ALADIN FILES

!     PURPOSE.
!     --------
!           To compute variables which do not depend of the fields themselves, 
!           prior to writing out to post-processed files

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
!        KPTR0   : pointer of each subdomain in the general output array BEFORE PACKING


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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


CHARACTER, INTENT(IN)   :: CDCONF*1
LOGICAL,   INTENT(IN)   :: LDCOSP
INTEGER_M,   INTENT(OUT)  :: KFIELDS
INTEGER_M,   INTENT(OUT)  :: KPTR(NFPDOM), KREC(NFPDOM)
INTEGER_M,   INTENT(OUT)  :: KPTR0(NFPDOM)
INTEGER_M,   INTENT(OUT)  :: KSIZEG(NFPDOM), KSIZPK(NFPDOM)
LOGICAL,   INTENT(OUT)  :: LDYN

!     LOCAL INTEGER SCALARS
INTEGER_M :: JD, JFLD


!     ------------------------------------------------------------------

!*       1. COMPUTE KIND OF POST-PROCESSING
!           -------------------------------

LDYN=.NOT.(CDCONF == 'I')

!*       2. COMPUTE GLOBAL SIZE RESERVED FOR EACH SUBDOMAIN
!           -----------------------------------------------

IF (LDCOSP) THEN
  KSIZEG(:)=NSEFRE
  KSIZPK(:)=NSEFRE+2 ! See FACOND for justification
ELSE
  DO JD=1,NFPDOM
    KSIZEG(JD)=NFPSIZEG(JD)+NFPSIZEL(JD)
    KSIZPK(JD)=NFPSIZEG(JD)+NFPSIZEL(JD)+2 ! See FACOND for justification
  ENDDO
ENDIF

!*       3. COMPUTE START POINTER FOR EACH SUBDOMAIN
!           ----------------------------------------

KPTR(1)=1
KPTR0(1)=1
DO JD=2,NFPDOM
  KPTR(JD)=KPTR(JD-1)+KSIZPK(JD-1)
  KPTR0(JD)=KPTR0(JD-1)+KSIZEG(JD-1)
ENDDO

!*       4. COMPUTE NUMBER OF FIELDS IN BUFFER
!           ----------------------------------

IF (CDCONF /= '0') THEN
  IF (LDYN) THEN
    IF (LDCOSP) THEN
      KFIELDS=NSPAFPL+NSPDFPL
    ELSE
      IF (CFPFMT == 'MODEL') THEN
        KFIELDS=NAUXFPL
      ELSE
        KFIELDS=NDYNFPL
      ENDIF
    ENDIF
  ELSE
    KFIELDS=NPHYFPB+NCFUFPB+NXFUFPB
  ENDIF
ENDIF

!*       5. COMPUTE NUMBER OF FIELDS TO BE WRITTEN OUT ON EACH FILE
!           -------------------------------------------------------

IF (CDCONF /= '0') THEN
  IF (CFPFMT == 'MODEL'.OR.LDCOSP) THEN
!         Write out all fields
    KREC(:)=KFIELDS
  ELSE
!         Count the selected domains for each fields
    KREC(:)=0
    DO JFLD=1, KFIELDS
      IF (LDYN) THEN
        DO JD=1,NDOMFPL(JFLD)
          KREC(NINDFPL(JD,JFLD))=KREC(NINDFPL(JD,JFLD))+1
        ENDDO
      ELSE
        DO JD=1,NDOMFPP(JFLD)
          KREC(NINDFPP(JD,JFLD))=KREC(NINDFPP(JD,JFLD))+1
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ENDIF

!-----------------------------------------------------------------------

RETURN
END SUBROUTINE INI1WRFP
