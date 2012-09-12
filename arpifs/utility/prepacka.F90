SUBROUTINE PREPACKA(KDOM,PREAL,CDPREF,KLEV,CDSUFF,KFLDS,KDIMG,KMASK,LDCOSP, &
 & KGRIB,KBITS,CDLEC,KNOMA,KLONGA,CDNOMA,KSTART,KLEN,KLENPACK,KRESOL,PSPECG)  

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
!      R. El Khatib : 20-Aug-2012 PSPECG + KRESOL and replace model dimensionning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NSCRTCH
USE YOMFPD   , ONLY : NLAT, NLON, NCPLSIZE, NBITEXP, NBITMANT, &
                    & LWRITECOMPACT


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDOM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMG 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PREAL(KDIMG,KFLDS) 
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
INTEGER(KIND=JPIM),INTENT(IN),OPTIONAL :: KRESOL
REAL(KIND=JPRB)   ,INTENT(IN),OPTIONAL :: PSPECG(:,:) 

INTEGER(KIND=JPIM) :: JPMAXBIT
INTEGER(KIND=JPIM) :: JPFAOVRSZ

PARAMETER(JPMAXBIT=31)
PARAMETER(JPFAOVRSZ=2)

CHARACTER(LEN=16) :: CLTMP
CHARACTER (LEN=6) ::  CLSTTU, CLNAME
REAL(KIND=JPRB) :: ZWORK(KDIMG)
REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:,:), ZVALCO(:), ZORDER(:,:)
LOGICAL :: LLNOM, LLERFA, LLIMST, LLFILE_TO_MODEL
LOGICAL :: LLETRANS

INTEGER(KIND=JPIM) :: INBARI, INBARP, II, IJ, JM, ISEFRE, ISMAX, IMSMAX
INTEGER(KIND=JPIM) :: INIMES, IREP, IUNTIN, JFLD, JD, IGPTOTG,IPACK
INTEGER(KIND=JPIM) :: JI, INGRIG
INTEGER(KIND=JPIM),ALLOCATABLE :: IISNAX(:),IISMAX(:), ICPL4M(:)

INTEGER(KIND=JPRB),ALLOCATABLE :: IVALPACK(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGP_PACK(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "get_current.h"
#include "trans_inq.h"
#include "etrans_inq.h"
#include "compact.h"
END INTERFACE

#include "abor1.intfb.h"

#include "updtrans.intfb.h"
#include "prepacka1.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREPACKA',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------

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


INIMES=1
INBARI=0
INBARP=KFLDS
IUNTIN=NSCRTCH
LLNOM=.FALSE.
LLERFA=.TRUE.
LLIMST=.TRUE.
CLSTTU='NEW'
LLFILE_TO_MODEL=.FALSE.
ALLOCATE(ZFIELD(1,MAXVAL(KLEN)))
ALLOCATE(ZVALCO(MAXVAL(KLENPACK)))
IF (LDCOSP) ALLOCATE(ZORDER(1,ISEFRE))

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

  CALL FANOUV(IREP,IUNTIN,LLNOM,CLNAME,CLSTTU,LLERFA,LLIMST,INIMES,&
   & INBARP,INBARI,CDLEC(JD))  

!*    2.    PACK FIELDS
!           -----------

  DO JFLD=1,KFLDS

    IF (KMASK(JFLD,JD) == 1) THEN

!*        2.1 Extract a global field from global array

      IF (PRESENT(PSPECG)) THEN
        DO JI=1,KLEN(JD)
          ZFIELD(1,JI)=PSPECG(JFLD,KSTART(JD)-1+JI)
        ENDDO 
      ELSE
        DO JI=1,KLEN(JD)
          ZFIELD(1,JI)=PREAL(KSTART(JD)-1+JI,JFLD)
        ENDDO 
      ENDIF
      
      CALL PREPACKA1 (KBITS (JFLD), IUNTIN, KGRIB, LDCOSP, KLEN (JD), KLENPACK (JD), CDPREF (JFLD), &
                    & KLEV (JFLD), CDSUFF (JFLD), ZFIELD, ISEFRE, LLETRANS, ISMAX, IMSMAX, ICPL4M, &
                    & IISMAX, KLONGA (JFLD,JD), KNOMA (JFLD,JD) , CDNOMA (JFLD,JD), ZVALCO)

      IF (.NOT. (LDCOSP .AND. INGRIG==0)) THEN
         IF (LWRITECOMPACT) THEN
          IPACK=0
          ZGP_PACK(:)=0.
          CLTMP=CDSUFF(JFLD)
            DO IJ=1,NLAT(1)
               DO II=1,NLON(1)
                  IF ((IJ<=NCPLSIZE).OR.(IJ>=NLAT(1)-NCPLSIZE).OR.(II<=NCPLSIZE).OR.&
                       &(II>=NLON(1)-NCPLSIZE)) THEN
                     IPACK=IPACK+1
                     ZGP_PACK(IPACK)=ZFIELD(1,(IJ-1)*NLON(1)+II)
                   ENDIF
               ENDDO
            ENDDO
            CALL COMPACT(ZGP_PACK,IPACK,NBITEXP,NBITMANT,ZVALCO(2:MAXVAL(KLENPACK)))
            KLONGA(JFLD,JD)=IPACK+1
         ENDIF
      ENDIF

!*        2.4 Re-inject the global field in global array. ZVALCO may carry 
!*            non representable floats, therefore make a memcopy

      CALL ECMWF_TRANSFER(PREAL(KSTART(JD):KSTART(JD)+KLONGA(JFLD,JD)-1,JFLD), &
       & JPRB*KLONGA(JFLD,JD),ZVALCO(1:KLONGA(JFLD,JD)),JPRB*KLONGA(JFLD,JD))

    ENDIF

  ENDDO

!*    3.    FLUSH OUT PACKING ENVIRONMENT
!           -----------------------------

  CLSTTU='DELETE'
  CALL FAIRNO(IREP,IUNTIN,CLSTTU)

ENDDO
IF (LDCOSP) DEALLOCATE(ZORDER)
IF (LDCOSP) DEALLOCATE(IISMAX,IISNAX,ICPL4M)
DEALLOCATE(ZFIELD)
DEALLOCATE(ZVALCO)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PREPACKA',1,ZHOOK_HANDLE)
END SUBROUTINE PREPACKA
