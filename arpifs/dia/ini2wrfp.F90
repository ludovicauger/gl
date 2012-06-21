SUBROUTINE INI2WRFP(CDCONF,LDYN,LDCOSP,KFIELDS,KFPDOM,KOFF,CDPREF,&
                    &CDSUFF,KLEV,KBITS,KMASK)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
USE YOMAFN   , ONLY : TFP_DYNDS  ,CNAMPDS  ,CNAMCDS  ,CNAMXDS
USE YOMFPC   , ONLY : CFPFMT   ,NFPPHY   ,NFPCFU   ,NFPXFU
USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE YOMFP4L  , ONLY : NFLDFPL  ,NBITFPL  ,NDOMFPL  ,NINDFPL  ,&
            &RLEVFPL  ,NDYNFPL  ,NAUX3FPL ,NGT0FPL  ,NGT03FPL ,&
            &NSPAFPL  ,NSPDFPL  ,NFLDFPXL ,RLEVFPXL ,NBITFPXL ,&
            &NFLDAFPL ,NFLDDFPL ,RLEVAFPL ,RLEVDFPL
USE PTRFP4   , ONLY : NBITFPP  ,NFLDFPP  ,NDOMFPP  ,NINDFPP

#ifdef DOC

!**** *INI2WRFP*  - PREPARE TO WRITE OUT THE HORIZONTALLY POST-PROCESSED 
!                   FIELDS TO ARPEGE/ALADIN FILES -FIELD-DEPENDANT VARIABLES

!     PURPOSE.
!     --------
!           To compute variables which depend of the fields themselves, 
!           prior to writing out to post-processed files

!**   INTERFACE.
!     ----------
!       *CALL* *INI2WRFP(CDCONF,LDYN,LDCOSP,KFIELDS,KFPDOM,KOFF,CDPREF,
!                        CDSUFF,KLEV,KBITS,KMASK)*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF  : configuration of work
!        LDYN    : .TRUE. if dynamic fields ; else physical fields
!        LDCOSP  : .TRUE. if spectral fields ; else gridpoint fields
!        KFIELDS : number of fields
!        KFPDOM  : number of subdomains
!        KOFF    : Field offset to get absolute field pointer
!        CDPREF  : prefix of field names
!        CDSUFF  : suffix of field names
!        KLEV    : field level to be written out on file
!        KBITS   : number of bits for coding
!        KMASK   : binary mask ; =0 to skip the field (no write out) ; else =1

!        IMPLICIT ARGUMENTS
!        ------------------
!         See modules above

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
!        ORIGINAL : 98-12-17 from wrhfpsm/dm and wrsfpsm/dm
!        R. El Khatib : 00-08-18 derived types
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KOFF



CHARACTER,INTENT(IN)  :: CDCONF*1
LOGICAL  ,INTENT(IN)  :: LDYN, LDCOSP
INTEGER_M  ,INTENT(IN)  :: KFIELDS, KFPDOM
CHARACTER(LEN=*),INTENT(OUT) :: CDPREF(KFIELDS), CDSUFF(KFIELDS)
INTEGER_M  ,INTENT(OUT) :: KLEV(KFIELDS), KBITS(KFIELDS)
INTEGER_M  ,INTENT(OUT) :: KMASK(KFIELDS,KFPDOM)

!     ZUNIT   : unit for level value that will be written out on files

!     IFLDR  : relative field pointer 
!     IFLDA  : absolute field pointer 
!     JFL    : local field pointer

!     IFLDSPDS : field pointers for concatenated spectral arrays
!     ZLEVSPDS : level pointers for concatenated spectral arrays

REAL_B :: ZUNIT
INTEGER_M :: IFLDSPDS(NSPAFPL+NSPDFPL)
REAL_B :: ZLEVSPDS (NSPAFPL+NSPDFPL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAUX3, ID, IFLDA, IFLDR, ISPA2, ISPA3, JD, JFL, JFLD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCFU, LLPAR, LLUPPER, LLXFU


!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

IF (LDYN) THEN
  IF (CDCONF == 'E') THEN
    CDPREF(:)='P'
    ZUNIT=_ONE_
  ELSEIF (CDCONF == 'U') THEN
    CDPREF(:)='H'
    ZUNIT=_ONE_
  ELSEIF (CDCONF == 'Y') THEN
    CDPREF(:)='V'
!         Potential vorticity levels are written in deci-PVU :
    ZUNIT=10000000._JPRB
  ELSEIF (CDCONF == 'M') THEN
    CDPREF(:)='T'
    ZUNIT=_ONE_
  ELSEIF (CDCONF == 'Z') THEN
    CDPREF(:)='S'
    ZUNIT=_ONE_
  ELSE
    CALL ABOR1(' INI2WRFP : UNKNOWN CONFIGURATION')
  ENDIF
ENDIF

ISPA2=NGT0FPL-NGT03FPL
ISPA3=NSPAFPL-ISPA2
IAUX3=NAUX3FPL

IF (LDCOSP.OR.CFPFMT == 'MODEL') THEN
  KMASK(:,:)=1
ELSE
  KMASK(:,:)=0
ENDIF

IF (LDCOSP) THEN
  DO JFLD=1,NSPAFPL
    IFLDSPDS(JFLD)=NFLDAFPL(JFLD)
    ZLEVSPDS(JFLD)=RLEVAFPL(JFLD)
  ENDDO
  DO JFLD=1,NSPDFPL
    IFLDSPDS(JFLD+NSPAFPL)=NFLDDFPL(JFLD)
    ZLEVSPDS(JFLD+NSPAFPL)=RLEVDFPL(JFLD)
  ENDDO
ENDIF

!*       2. SETUP PARAMETERS FOR PACKING AND FIELD NAME CONSTRUCTION
!           --------------------------------------------------------

DO JFL=1,KFIELDS
  IFLDR=KOFF+JFL
  IF (LDYN) THEN
    IF (LDCOSP) THEN
      LLUPPER=IFLDR <= ISPA3.OR.IFLDR > NSPAFPL
      IFLDA=IFLDSPDS(IFLDR)
      KBITS(JFL)=TFP_DYNDS(IFLDA)%IBITS
      IF (LLUPPER) THEN
        KLEV(JFL)=NINT(ZLEVSPDS(IFLDR)*ZUNIT)
        CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:12)
      ELSE
        CDPREF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:4)
        KLEV(JFL)=0
        CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(5:16)
      ENDIF
    ELSE
      IF (CFPFMT == 'MODEL') THEN
        LLUPPER=IFLDR <= IAUX3
        IFLDA=NFLDFPXL(IFLDR)
        KBITS(JFL)=TFP_DYNDS(IFLDA)%IBITS
        IF (LLUPPER) THEN
          KLEV(JFL)=NINT(RLEVFPXL(IFLDR)*ZUNIT)
          CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:12)
        ELSE
          CDPREF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:4)
          KLEV(JFL)=0
          CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(5:16)
        ENDIF
      ELSE
        DO JD=1,NDOMFPL(IFLDR)
          ID=NINDFPL(JD,IFLDR)
          KMASK(JFL,ID)=1
        ENDDO
        LLUPPER=( (IFLDR <= ISPA3+NSPDFPL)&
         &.OR.     (IFLDR > ISPA3+NSPDFPL+ISPA2.AND.&
         &IFLDR <= ISPA3+NSPDFPL+ISPA2+IAUX3) )
        IFLDA=NFLDFPL(IFLDR)
        KBITS(JFL)=TFP_DYNDS(IFLDA)%IBITS
        IF (LLUPPER) THEN
          KLEV(JFL)=NINT(RLEVFPL(IFLDR)*ZUNIT)
          CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:12)
        ELSE
          CDPREF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:4)
          KLEV(JFL)=0
          CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(5:16)
        ENDIF
      ENDIF
    ENDIF
  ELSE
    KBITS(JFL)=NBITFPP(IFLDR)
    DO JD=1,NDOMFPP(IFLDR)
      ID=NINDFPP(JD,IFLDR)
      KMASK(JFL,ID)=1
    ENDDO
    IFLDA=NFLDFPP(IFLDR)
    KLEV(JFL)=0
    LLPAR=NPHYFPB > 0.AND.IFLDR > 0.AND.IFLDR <= NPHYFPB
    LLCFU=NCFUFPB > 0.AND.IFLDR > NPHYFPB.AND.IFLDR <= NPHYFPB+NCFUFPB
    LLXFU=NXFUFPB > 0.AND.&
     &IFLDR > NPHYFPB+NCFUFPB.AND.&
     &IFLDR <= NPHYFPB+NCFUFPB+NXFUFPB
    IF (LLPAR) THEN
      CDPREF(JFL)=CNAMPDS(IFLDA)(1:4)
      CDSUFF(JFL)=CNAMPDS(IFLDA)(5:)
    ELSEIF (LLCFU) THEN
      CDPREF(JFL)=CNAMCDS(IFLDA)(1:4)
      CDSUFF(JFL)=CNAMCDS(IFLDA)(5:)
    ELSEIF (LLXFU) THEN
      CDPREF(JFL)=CNAMXDS(IFLDA)(1:4)
      CDSUFF(JFL)=CNAMXDS(IFLDA)(5:)
    ELSE
      CALL ABOR1(' INI2WRFP : INTERNAL ERROR IN PHYSICS')
    ENDIF
  ENDIF
ENDDO

!-----------------------------------------------------------------------

RETURN
END SUBROUTINE INI2WRFP
