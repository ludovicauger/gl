SUBROUTINE EXARP(PREAL,CDPREF,KLEV,CDSUFF,KFLDS,KDIMG,KLENPACK,LDOPEN,LDCLOSE,KHDRS)

!**** *EXARP*  - extraction of arpege background data to which post-processed
!                data are to be added/substracted

!     Purpose.
!     --------
!        To read arpege background data while post-processing from aladin to 
!        arpege. The post-processed data is added to, or substracted from 
!        arpege background data.

!**   Interface.
!     ----------
!        *CALL* *EXARP*

!        Explicit arguments :
!        --------------------

!            PREAL   : global fields to complete modify :
!                      input => increment
!                      output => background data +/- increment
!            CDPREF  : prefix of field names
!            KLEV    : level  of field names
!            CDSUFF  : suffix of field names
!            KFLDS   : number of fields to treat in this chunk
!            KDIMG   : global size of fields in PREAL for each subdomain
!            KLENPACK: OVERDIMENSIONED global size of fields for packing 
!                      in PREAL
!            LDOPEN  : files to be opened
!            LDCLOSE : files to be closed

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
!      ORIGINAL : 99-01-15

!     Modifications.
!     --------------
!      R. El Khatib : 01-03-16 IDATEF(10)=time of previous event
!      R. El Khatib : 03-05-16 merge with cy26 => use Ln(Ps), no more Ps.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R.Zaaboul     12-Dec-2003 CY28 phasing call to SUPPDATE
!      R. El Khatib : 05-02-22 Change interface to SUPPDATE
!      G. Kerdraon: 10-09-02 IDTIME: read date from model if L_READ_MODEL_DATE=.TRUE
!      P.Marguinaud:12-04-26 Add extra argument KHDRS (IO server header size)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
USE YOMLUN   , ONLY : NULOUT
USE YOMFPC   , ONLY : NFPDOM   ,L_READ_MODEL_DATE
USE YOMCT1   , ONLY : LRFILAF
USE YOMFPCT0 , ONLY : FPINCR
USE YEMFPG   , ONLY : NFPLOC
USE YOMFPG   , ONLY : NFPRGPG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENPACK 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PREAL(KHDRS+KLENPACK,KFLDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPREF(KFLDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KFLDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDSUFF(KFLDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMG(NFPDOM) 
LOGICAL           ,INTENT(IN)    :: LDOPEN 
LOGICAL           ,INTENT(IN)    :: LDCLOSE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHDRS

!     ------------------------------------------------------------------

! CLFPFN : complete filename
CHARACTER (LEN = (JPOSDIR+4+JPOSLEN+5)) :: CLFPFN(NFPDOM)

CHARACTER (LEN = 7)  :: CLSTTU
CHARACTER (LEN = 16) :: CLLEC(NFPDOM)

! IULFP  : logical unit number of files
! IFPCT0 : Kind of file to setup : "Background" file <=> Abs(IFPCT0)=2
! IDTIME : time indicator to build the date
! IFILE  : kind of file to open
INTEGER(KIND=JPIM) :: IULFP(NFPDOM), IDATEF(11), IFILE, IFPCT0

REAL(KIND=JPRB) :: ZFIELD(KLENPACK,KFLDS)

LOGICAL :: LLCOSP, LLFICP

INTEGER(KIND=JPIM) :: ILEN, INBARP, INDEX, IREP, ILENZ, JD, JFLD, JFP, IDTIME

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ini3wrfp.intfb.h"
#include "openfpfa.intfb.h"
#include "suppdate.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EXARP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------

IFPCT0=2
CALL INI3WRFP(CLFPFN,CLLEC,IULFP,INBARP,IFPCT0)
IF (L_READ_MODEL_DATE) THEN
   IDTIME=0
ELSE
   IDTIME=1
ENDIF
CALL SUPPDATE(KDTIME=IDTIME,KDIME=1,KPPDATE=IDATEF)
LLCOSP=.FALSE.
IFILE=0

!*    2.    OPEN "BACKGROUND" FILES AND CONTROL THEM
!           ----------------------------------------

IF (LDOPEN) THEN
  DO JD=1,NFPDOM
    CALL OPENFPFA(JD,IULFP(JD),CLFPFN(JD),IFILE,IDATEF,.TRUE.,ILENZ,&
     & ILENZ,LLFICP)
    IF (LLFICP) THEN
      WRITE(NULOUT,*)'BACKGROUND FILE MUST NOT CONTAIN POLES !'
      CALL ABOR1('EXARP : ABOR1 CALLED')
    ENDIF
    IF (LRFILAF) THEN
      CALL LFILAF(IREP,IULFP(JD),.FALSE.)
    ENDIF
  ENDDO
ENDIF

!*    3.    READ ARPEGE "BACKGROUND" FIELDS
!           -------------------------------

INDEX=1
DO JD=1,NFPDOM
  DO JFLD=1,KFLDS
    CALL FACILE(IREP,IULFP(JD),CDPREF(JFLD),KLEV(JFLD),&
     & CDSUFF(JFLD),ZFIELD(INDEX,JFLD),LLCOSP)  
  ENDDO
  INDEX=INDEX+KDIMG(JD)
ENDDO
ILEN=INDEX-1

!*    4.    ADD INCREMENTS
!           --------------

DO JFLD=1,KFLDS
  DO JFP=1,NFPRGPG
    ZFIELD(NFPLOC(JFP),JFLD)=ZFIELD(NFPLOC(JFP),JFLD)+FPINCR*PREAL(KHDRS+JFP,JFLD)
  ENDDO
  PREAL(KHDRS+1:KHDRS+ILEN,JFLD)=ZFIELD(1:ILEN,JFLD)
ENDDO

!*    5.    CLOSE "BACKGROUND" ARPEGE FILES
!           -------------------------------

IF (LDCLOSE) THEN
  CLSTTU='KEEP'
  DO JD=1,NFPDOM
    CALL FAIRME(IREP,IULFP(JD),CLSTTU)
  ENDDO
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EXARP',1,ZHOOK_HANDLE)
END SUBROUTINE EXARP
