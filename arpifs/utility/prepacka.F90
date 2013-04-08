SUBROUTINE PREPACKA(KDOM,KHDRS,CDPREF,KLEV,CDSUFF,KFLDS,KDIMG,KMASK,LDCOSP, &
 & KGRIB,KBITS,CDLEC,KNOMA,KLONGA,CDNOMA,KSTART,KLEN,KLENPACK,PREAL,KDATEF, &
 & KRESOL,PSPECG,PVALCO)

!**** *PREPACKA*  - preliminar packing of gridpoint or spectral data 
!                   before writing out to file

!     Purpose.
!     --------
!        To pack a chunk of global fields (either spectral or gridpoint) 
!        prior to writing out to a file Arpege/Aladin
!        WARNING : spectral data is expected to be ordered like in FA file

!**   Interface.
!     ----------
!        *CALL* *PREPACKA*

!        Explicit arguments :
!        --------------------

!            KDOM    : number of subdomains
!            KHDRS   : PVALCO header size
!            PREAL   : global fields packed (input/output)
!            CDPREF  : prefix of field names
!            KLEV    : level  of field names
!            CDSUFF  : suffix of field names
!            KFLDS   : number of fields to pack
!            KDIMG   : Size of fields in PREAL
!            KMASK   : binary mask ; =0 to skip the field (no write out) ;
!                      else =1
!            LDCOSP  : .TRUE. for spectral data ; else gridpoint data
!            KGRIB   : level of GRIB encoding
!            KBITS   : number of bits to code with        
!            CDLEC   : file framework for encoding        
!            KNOMA   : length of field name to write afterward
!            KLONGA  : length of field to write afterward
!            CDNOMA  : field name to write afterward
!            KSTART  : start adress of fields in PREAL
!            KLEN    : actual size of fields in PREAL
!            KLENPACK: OVERDIMENSIONED size of fields for packing in PREAL 
!            KRESOL  : spectral transforms resolution indicator
!            PVALCO  : If present, then this array will hold compressed data,
!�                     and PREAL will not be overwritten
!            PSPECG  : global spectral fields to pack (input)
!                      with reverse dimensions compared to PREAL

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           FA routines

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 98-12-18 from wrpxfa

!     Modifications.
!     --------------
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!      R. El Ouaraini : 03-Oct-06 GRIBEX: INGRIG is computed from KGRIB(NFPGRIB) instead of INGRIB(NVGRIB)
!      P.Marguinaud   : 26-Apr-2012 : Adapt for IO server (compression now performed
!                                     in PREPACKA1)
!      P.Marguinaud   : 06-Jun-2012 Set date in FA units used for compression
!      R. El Khatib : 20-Aug-2012 PSPECG + KRESOL and replace model dimensionning
!      P.Marguinaud   : 11-Sep-2012 Add extra argument PVALCO
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NSCRTCH
USE YOMFPD   , ONLY : NLAT, NLON, LWRITECOMPACT


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDOM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHDRS
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMG 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPREF(KFLDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KFLDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDSUFF(KFLDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMASK(KFLDS,KDOM) 
LOGICAL           ,INTENT(IN)    :: LDCOSP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBITS(KFLDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDLEC(KDOM) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNOMA(KFLDS,KDOM) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLONGA(KFLDS,KDOM) 
CHARACTER(LEN=*)  ,INTENT(OUT)   :: CDNOMA(KFLDS,KDOM) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSTART(KDOM) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN(KDOM) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENPACK(KDOM) 
REAL(KIND=JPRB)   ,INTENT(INOUT),           TARGET :: PREAL(KDIMG,KFLDS) 
INTEGER(KIND=JPIM),INTENT(IN),    OPTIONAL         :: KDATEF (11)
INTEGER(KIND=JPIM),INTENT(IN),    OPTIONAL         :: KRESOL
REAL(KIND=JPRB)   ,INTENT(IN),    OPTIONAL         :: PSPECG(:,:) 
REAL (KIND=JPRB),  INTENT(INOUT), OPTIONAL, TARGET :: PVALCO (KHDRS*KDOM+KDIMG,KFLDS)

INTERFACE
#include "get_current.h"
#include "trans_inq.h"
#include "etrans_inq.h"
#include "compact.h"
END INTERFACE

#include "abor1.intfb.h"
#include "updtrans.intfb.h"
#include "prepacka1.intfb.h"
#include "facond_compact.intfb.h"

INTEGER (KIND=JPIM), PARAMETER :: JPFAOVRSZ = 2

CHARACTER (LEN=6) ::  CLNAME
REAL(KIND=JPRB) :: ZWORK(KDIMG)
REAL(KIND=JPRB), POINTER     :: ZVALCO (:), ZFIELD(:)

LOGICAL :: LLETRANS
LOGICAL :: LLVALCO
LOGICAL :: LLFIELD

INTEGER(KIND=JPIM) :: INBARI, INBARP, JM, ISEFRE, ISMAX, IMSMAX
INTEGER(KIND=JPIM) :: IREP, IUNTIN, JFLD, JD, IGPTOTG
INTEGER(KIND=JPIM) :: JI
INTEGER(KIND=JPIM), ALLOCATABLE :: IISNAX(:),IISMAX(:), ICPL4M(:)
INTEGER(KIND=JPRB), ALLOCATABLE :: IVALPACK(:)
REAL(KIND=JPRB),    ALLOCATABLE :: ZGP_PACK(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREPACKA',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------

LLVALCO = .NOT. PRESENT (PVALCO)
LLFIELD = PRESENT (PSPECG)

! Default values for output variables

KNOMA  = 0
KLONGA = 0
CDNOMA = ''

!

IF (LDCOSP .AND. KDOM > 1) CALL ABOR1('PREPACKA : NOT SUITABLE FOR MULTI-SPECTRAL PACKING')

IF (PRESENT(PSPECG)) THEN
  IF (.NOT.LDCOSP) CALL ABOR1('PREPACKA:PSPECG NEEDS LDCOSP=T')
  IF (SIZE(PSPECG,1) < KFLDS)  CALL ABOR1('PREPACKA: FIRST DIMENSION OF PSPECG IS TOO SMALL')
  IF (SIZE(PSPECG,2) < KLEN(1))  CALL ABOR1('PREPACKA: SECOND DIMENSION OF PSPECG IS TOO SMALL')
ENDIF

IF (LDCOSP) THEN
  IF (PRESENT(KRESOL)) THEN
    CALL UPDTRANS(KRESOL,LLETRANS)
    IF (LLETRANS) THEN
      CALL ETRANS_INQ(KRESOL=KRESOL,KSMAX=ISMAX,KMSMAX=IMSMAX)
    ELSE
      CALL TRANS_INQ(KRESOL=KRESOL,KSMAX=ISMAX)
      IMSMAX=ISMAX
    ENDIF
  ELSE
    CALL GET_CURRENT(LDLAM=LLETRANS)
    IF (LLETRANS) THEN
      CALL ETRANS_INQ(KSMAX=ISMAX,KMSMAX=IMSMAX)
    ELSE
      CALL TRANS_INQ(KSMAX=ISMAX)
      IMSMAX=ISMAX
    ENDIF
  ENDIF
  ALLOCATE(IISMAX(0:ISMAX),IISNAX(0:IMSMAX),ICPL4M(0:IMSMAX))
  IF (LLETRANS) THEN
    CALL ELLIPS(ISMAX,IMSMAX,IISNAX,IISMAX)
    DO JM=0,IMSMAX
      ICPL4M(JM) = 4*(IISNAX(JM)+1)
    ENDDO
    ISEFRE=SUM(ICPL4M(:))
  ELSE
    IISMAX(:)=HUGE(1_JPIM)
    ICPL4M(:)=HUGE(1_JPIM)
    ISEFRE=(ISMAX+1)*(ISMAX+1)
  ENDIF
ENDIF


!*    1.    SETUP PACKING ENVIRONMENT WITHOUT OPENING FILE
!           ----------------------------------------------

IGPTOTG=NLAT(1)*NLON(1)
IF (.NOT. ALLOCATED(ZGP_PACK)) ALLOCATE(ZGP_PACK(IGPTOTG))
IF (.NOT. ALLOCATED(IVALPACK)) ALLOCATE(IVALPACK(IGPTOTG))


INBARI=0
INBARP=KFLDS
IUNTIN=NSCRTCH

IF (LLFIELD) ALLOCATE(ZFIELD(MAXVAL(KLEN)))
IF (LLVALCO) ALLOCATE(ZVALCO(MAXVAL(KLENPACK)))

! Space data before packing
IF (KDOM > 1) THEN
  DO JFLD=1,KFLDS
    DO JD=2,KDOM
      DO JI=KSTART(JD),KSTART(JD)-1+KLEN(JD) 
        ZWORK(JI)=PREAL(JI,JFLD)
      ENDDO 
    ENDDO
    DO JD=2,KDOM
      DO JI=KSTART(JD),KSTART(JD)-1+KLEN(JD)
        PREAL(JI+JPFAOVRSZ,JFLD)=ZWORK(JI)
      ENDDO
    ENDDO
  ENDDO
  DO JD=2,KDOM
    KSTART(JD)=KSTART(JD)+JPFAOVRSZ
  ENDDO
ENDIF

DO JD=1,KDOM

  CALL FANOUV(IREP,IUNTIN,.FALSE.,CLNAME,'NEW',.TRUE.,.TRUE.,1_JPIM,&
   & INBARP,INBARI,CDLEC(JD))  

! Set date used for compression
  IF (PRESENT (KDATEF)) CALL FANDAT (IREP, IUNTIN, KDATEF)

!*    2.    PACK FIELDS
!           -----------

  DO JFLD=1,KFLDS

    IF (KMASK(JFLD,JD) /= 1) CYCLE

    IF (.NOT. LLVALCO) ZVALCO => PVALCO (KHDRS*KDOM+KSTART(JD):KHDRS*KDOM+KSTART(JD)+KLONGA(JFLD,JD)-1,JFLD)

!*      2.1 Extract a global field from global array

    IF (PRESENT(PSPECG)) THEN
      DO JI=1,KLEN(JD)
        ZFIELD(JI)=PSPECG(JFLD,KSTART(JD)-1+JI)
      ENDDO 
    ELSE
      ZFIELD => PREAL (KSTART(JD):KSTART(JD)+KLEN(JD)-1,JFLD)
    ENDIF
    
    IF ((LDCOSP .AND. KGRIB/=-1 .AND. KGRIB /=3) .OR. (.NOT. LWRITECOMPACT)) THEN
      CALL PREPACKA1 (KBITS (JFLD), IUNTIN, KGRIB, LDCOSP, KLEN (JD), KLENPACK (JD), CDPREF (JFLD), &
                    & KLEV (JFLD), CDSUFF (JFLD), ZFIELD, ISEFRE, LLETRANS, ISMAX, IMSMAX, ICPL4M,  &
                    & IISMAX, KLONGA (JFLD,JD), KNOMA (JFLD,JD) , CDNOMA (JFLD,JD), ZVALCO)
    ELSE
      CALL FACOND_COMPACT (IREP, IUNTIN, CDPREF (JFLD), KLEV (JFLD), CDSUFF (JFLD),    &
                         & ZFIELD, .FALSE., CDNOMA (JFLD,JD), KNOMA (JFLD,JD), ZVALCO, &
                         & KLONGA (JFLD,JD), NLON (1), NLAT (1))
    ENDIF


    IF (LLVALCO) THEN

!*      2.4 Re-inject the global field in global array. ZVALCO may carry 
!*          non representable floats, therefore make a memcopy

      CALL ECMWF_TRANSFER(PREAL(KSTART(JD):KSTART(JD)+KLONGA(JFLD,JD)-1,JFLD), &
       & JPRB*KLONGA(JFLD,JD),ZVALCO(1:KLONGA(JFLD,JD)),JPRB*KLONGA(JFLD,JD))

    ENDIF

  ENDDO

!*    3.    FLUSH OUT PACKING ENVIRONMENT
!           -----------------------------

  CALL FAIRNO(IREP,IUNTIN,'DELETE')

ENDDO

IF (LDCOSP)  DEALLOCATE(IISMAX,IISNAX,ICPL4M)
IF (LLFIELD) DEALLOCATE(ZFIELD)
IF (LLVALCO) DEALLOCATE(ZVALCO)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PREPACKA',1,ZHOOK_HANDLE)
END SUBROUTINE PREPACKA
