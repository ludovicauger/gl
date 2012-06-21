SUBROUTINE PREPACKA(PREAL,CDPREF,KLEV,CDSUFF,KFLDS,KDIMG,&
                    &KMASK,LDCOSP,KGRIB,KBITS,CDLEC,KNOMA,KLONGA,&
                    &CDNOMA,KSTART0,KSTART,KLEN,KLENPACK)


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
!            KSTART0 : start adress of fields in PREAL before packing
!            KSTART  : start adress of fields in PREAL after packing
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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NSCRTCH


IMPLICIT NONE

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPMAXBIT

PARAMETER(JPMAXBIT=31)

INTEGER_M,       INTENT(IN)    :: KFLDS, KSTART, KLEN, KLENPACK
INTEGER_M,       INTENT(IN)    :: KDIMG, KGRIB, KSTART0
INTEGER_M,       INTENT(IN)    :: KBITS(KFLDS), KLEV(KFLDS)
INTEGER_M,       INTENT(IN)    :: KMASK(KFLDS)
LOGICAL,       INTENT(IN)    :: LDCOSP
CHARACTER*(*), INTENT(IN)    :: CDPREF(KFLDS), CDSUFF(KFLDS)
CHARACTER*(*), INTENT(IN)    :: CDLEC
REAL_B,          INTENT(INOUT) :: PREAL(KDIMG,KFLDS)
INTEGER_M,       INTENT(OUT)   :: KNOMA(KFLDS), KLONGA(KFLDS)
CHARACTER*(*), INTENT(OUT)   :: CDNOMA(KFLDS)

CHARACTER*6 CLSTTU, CLNAME
REAL_B :: ZFIELD(KLEN), ZVALCO(KLENPACK)
LOGICAL LLNOM, LLERFA, LLIMST

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBIT, ICOD, IDMOPL, INBARI, INBARP, INBCSP,&
             &INBPDG, INGRIB, INIMES, IPUILA, IREP, ISTRON, &
             &IUNTIN, JFLD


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
CALL FANOUV(IREP,IUNTIN,LLNOM,CLNAME,CLSTTU,LLERFA,LLIMST,INIMES,&
 &INBARP,INBARI,CDLEC)

CALL FAVEUR(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)


!*    2.    PACK FIELDS
!           -----------


DO JFLD=1,KFLDS

  IF (KMASK(JFLD) == 1) THEN

!*        2.1 Extract a global field from global array

    ZFIELD(1:KLEN)=PREAL(KSTART0:KSTART0+KLEN-1,JFLD)

!*        2.2 Prepare for packing

    IF (KBITS(JFLD) > JPMAXBIT) THEN
      ICOD=0
    ELSE
      ICOD=KGRIB
    ENDIF
    IF (ICOD /= 0) THEN
      IBIT=KBITS(JFLD)
    ELSE
!           prevent abort in FAGOTE
      IF (LDCOSP) THEN
        IBIT=INBPDG
      ELSE
        IBIT=INBCSP
      ENDIF
    ENDIF
    CALL FAGOTE(IREP,IUNTIN,ICOD,IBIT,INBCSP,ISTRON,IPUILA,IDMOPL)

!*        2.3 Pack

    ZVALCO(:)=_ZERO_
    CALL FACOND(IREP,IUNTIN,CDPREF(JFLD),KLEV(JFLD),CDSUFF(JFLD),&
     &ZFIELD,LDCOSP,CDNOMA(JFLD),KNOMA(JFLD),ZVALCO,&
     &KLONGA(JFLD))

!*        2.4 Re-inject the global field in global array

    PREAL(KSTART:KSTART+KLENPACK-1,JFLD)=ZVALCO(1:KLENPACK)

  ELSE

!*        2.5 Set 1 word for skipped fields

    CDNOMA(JFLD)=' '
    KNOMA (JFLD)=1
    KLONGA(JFLD)=1

  ENDIF

ENDDO


!*    3.    FLUSH OUT PACKING ENVIRONMENT
!           -----------------------------

CLSTTU='DELETE'
CALL FAIRNO(IREP,IUNTIN,CLSTTU)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PREPACKA
