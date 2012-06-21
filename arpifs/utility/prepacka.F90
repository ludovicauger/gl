SUBROUTINE PREPACKA(KDOM,PREAL,CDPREF,KLEV,CDSUFF,KFLDS,KDIMG,&
                    &KMASK,LDCOSP,KGRIB,KBITS,CDLEC,KNOMA,KLONGA,&
                    &CDNOMA,KSTART,KLEN,KLENPACK)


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
!            PREAL   : global fields to pack
!            CDPREF  : prefix of field names
!            KLEV    : level  of field names
!            CDSUFF  : suffix of field names
!            KFLDS   : number of fields to pack
!            KDIMG   : Size of fields in PREAL
!            KMASK   : binary mask ; =0 to skip the field (no write out) ; else =1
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
!         RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 98-12-18 from wrpxfa
!      R. El Khatib 99-12-23 Fix : no possible shift in start pointers
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NSCRTCH


IMPLICIT NONE

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPMAXBIT
INTEGER_M :: JPFAOVRSZ

PARAMETER(JPMAXBIT=31)
PARAMETER(JPFAOVRSZ=2)

INTEGER_M,     INTENT(IN)    :: KDIMG, KGRIB, KDOM, KFLDS
INTEGER_M,     INTENT(IN)    :: KLEN(KDOM), KLENPACK(KDOM)
INTEGER_M,     INTENT(IN)    :: KBITS(KFLDS), KLEV(KFLDS), KMASK(KFLDS,KDOM)
LOGICAL,       INTENT(IN)    :: LDCOSP
CHARACTER*(*), INTENT(IN)    :: CDPREF(KFLDS), CDSUFF(KFLDS), CDLEC(KDOM)
INTEGER_M,     INTENT(INOUT) :: KSTART(KDOM)
REAL_B,        INTENT(INOUT) :: PREAL(KDIMG,KFLDS)
INTEGER_M,     INTENT(OUT)   :: KNOMA(KFLDS,KDOM), KLONGA(KFLDS,KDOM)
CHARACTER*(*), INTENT(OUT)   :: CDNOMA(KFLDS,KDOM)

CHARACTER*6 CLSTTU, CLNAME
REAL_B :: ZWORK(KDIMG)
REAL_B, ALLOCATABLE :: ZFIELD(:), ZVALCO(:)
LOGICAL LLNOM, LLERFA, LLIMST

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBIT, ICOD, IDMOPL, INBARI, INBARP, INBCSP, INBPDG, INGRIB,&
             &INIMES, IPUILA, IREP, ISTRON, IUNTIN, JFLD, JD


!      -----------------------------------------------------------


!*    1.    SETUP PACKING ENVIRONMENT WITHOUT OPENING FILE
!           ----------------------------------------------

INIMES=1
INBARI=0
INBARP=KFLDS
IUNTIN=NSCRTCH
LLNOM=.FALSE.
LLERFA=.TRUE.
LLIMST=.TRUE.
CLSTTU='NEW'

ALLOCATE(ZFIELD(MAXVAL(KLEN)))
ALLOCATE(ZVALCO(MAXVAL(KLENPACK)))

! Space data before packing
IF (KDOM > 1) THEN
  DO JFLD=1,KFLDS
    DO JD=2,KDOM
      ZWORK(KSTART(JD):KSTART(JD)-1+KLEN(JD))=&
      &PREAL(KSTART(JD):KSTART(JD)-1+KLEN(JD),JFLD)
    ENDDO
    DO JD=2,KDOM
      PREAL(KSTART(JD)+JPFAOVRSZ:KSTART(JD)+JPFAOVRSZ-1+KLEN(JD),JFLD)=&
       &ZWORK(KSTART(JD):KSTART(JD)-1+KLEN(JD))
    ENDDO
  ENDDO
  KSTART(2:)=KSTART(2:)+JPFAOVRSZ
ENDIF

DO JD=1,KDOM

  CALL FANOUV(IREP,IUNTIN,LLNOM,CLNAME,CLSTTU,LLERFA,LLIMST,INIMES,&
   &INBARP,INBARI,CDLEC(JD))
  CALL FAVEUR(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)


!*    2.    PACK FIELDS
!           -----------


  DO JFLD=1,KFLDS

    IF (KMASK(JFLD,JD) == 1) THEN

!*        2.1 Extract a global field from global array

      ZFIELD(1:KLEN(JD))=PREAL(KSTART(JD):KSTART(JD)+KLEN(JD)-1,JFLD)

!*        2.2 Prepare for packing

      IF (KBITS(JFLD) > JPMAXBIT) THEN
        ICOD=0
      ELSE
        ICOD=KGRIB
      ENDIF
      IF (ICOD /= 0) THEN
        IBIT=KBITS(JFLD)
      ELSE
!       prevent abort in FAGOTE
        IF (LDCOSP) THEN
          IBIT=INBPDG
        ELSE
          IBIT=INBCSP
        ENDIF
      ENDIF
      CALL FAGOTE(IREP,IUNTIN,ICOD,IBIT,INBCSP,ISTRON,IPUILA,IDMOPL)

!*        2.3 Pack

      CALL FACOND(IREP,IUNTIN,CDPREF(JFLD),KLEV(JFLD),CDSUFF(JFLD),&
       &ZFIELD,LDCOSP,CDNOMA(JFLD,JD),KNOMA(JFLD,JD),ZVALCO,&
       &KLONGA(JFLD,JD))

!*        2.4 Re-inject the global field in global array

      PREAL(KSTART(JD):KSTART(JD)+KLONGA(JFLD,JD)-1,JFLD)=&
       &ZVALCO(1:KLONGA(JFLD,JD))

    ENDIF

  ENDDO


!*    3.    FLUSH OUT PACKING ENVIRONMENT
!           -----------------------------

  CLSTTU='DELETE'
  CALL FAIRNO(IREP,IUNTIN,CLSTTU)

ENDDO

DEALLOCATE(ZFIELD)
DEALLOCATE(ZVALCO)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PREPACKA
