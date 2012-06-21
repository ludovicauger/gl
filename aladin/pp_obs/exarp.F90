SUBROUTINE EXARP(PREAL,CDPREF,KLEV,CDSUFF,KFLDS,KDIMG,KLENPACK,LDOPEN,LDCLOSE)

#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
USE YOMLUN   , ONLY : NULOUT
USE YOMFPC   , ONLY : NFPDOM
USE YOMCT1   , ONLY : LRFILAF
USE YOMFPCT0 , ONLY : FPINCR   ,NFPCT0
USE YEMFPG   , ONLY : NFPLOC
USE YOMFPG   , ONLY : NFPRGPG
USE YOMAFN   , ONLY : TFP_SP
USE YOMCT0   , ONLY : NPOSTS   ,NFRPOS

!**** *EXARP*  - extraction of arpege background data to which post-processed
!                data are to be added/substracted

!     Purpose.
!     --------
!        To read arpege background data while post-processing from aladin to arpege.
!        the post-processed data is added to, or substracted from arpege background
!        data.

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
!            KLENPACK: OVERDIMENSIONED global size of fields for packing in PREAL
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
!         RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 99-01-15
!    R. El Khatib : 00-08-18 derived type
!    R. El Khatib : 01-03-16 IDATEF(10)=time of previous event
!     ------------------------------------------------------------------


IMPLICIT NONE

!     EXTERNAL REAL FUNCTIONS
REAL_B, EXTERNAL :: RSUM

INTEGER_M,     INTENT(IN)    :: KFLDS, KLENPACK
INTEGER_M,     INTENT(IN)    :: KDIMG(NFPDOM)
CHARACTER*(*), INTENT(IN)    :: CDPREF(KFLDS), CDSUFF(KFLDS)
INTEGER_M,     INTENT(IN)    :: KLEV(KFLDS)
LOGICAL,       INTENT(IN)    :: LDOPEN, LDCLOSE
REAL_B,        INTENT(INOUT) :: PREAL(KLENPACK,KFLDS)

! CLFPFN : complete filename
! IULFP  : logical unit number of files
! IFPCT0 : Kind of file to setup : "Background" file <=> Abs(IFPCT0)=2
! IDTIME : time indicator to build the date
! IFILE  : kind of file to open


!     LOCAL REAL PARAMETERS
REAL_B :: PPLNP

PARAMETER(PPLNP=12._JPRB)

CHARACTER*(JPOSDIR+4+JPOSLEN+5) CLFPFN(NFPDOM), CLSTTU*7
CHARACTER*16 CLLEC(NFPDOM)

INTEGER_M :: IULFP(NFPDOM), IDATEF(11)
INTEGER_M :: IFILE

REAL_B :: ZFIELD(KLENPACK,KFLDS)

LOGICAL :: LLCOSP, LLFICP

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, INBARP, INDEX, IREP, ILENZ, JD, JFLD, JFP, IDTIME, IFPCT0

!     LOCAL REAL SCALARS
REAL_B :: ZMEAN


!      -----------------------------------------------------------


!*    1.    PREPARATIONS
!           ------------

IFPCT0=2
CALL INI3WRFP(CLFPFN,CLLEC,IULFP,INBARP,IFPCT0)
IDTIME=1
CALL SUPPDATE(IDTIME,NPOSTS,NFRPOS,IDATEF)
LLCOSP=.FALSE.
IFILE=0


!*    2.    OPEN "BACKGROUND" FILES AND CONTROL THEM
!           ----------------------------------------

IF (LDOPEN) THEN
  DO JD=1,NFPDOM
    CALL OPENFPFA(JD,IULFP(JD),CLFPFN(JD),IFILE,IDATEF,ILENZ,ILENZ,&
     &LLFICP,.TRUE.)
    IF (LLFICP) THEN
      WRITE(NULOUT,*)'BACKGROUND FILE MUST NOT CONTAIN POLES !!'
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
     &CDSUFF(JFLD),ZFIELD(INDEX,JFLD),LLCOSP)
    IF (ABS(NFPCT0) == 2) THEN
      IF (CDPREF(JFLD)(1:4)//CDSUFF(JFLD)(1:12) == TFP_SP%CLNAME) THEN
!             Background file is expected to contain true surface pressure !
        ZMEAN=RSUM(KDIMG(JD),ZFIELD(INDEX,JFLD)/REAL(KDIMG(JD),JPRB))
        IF (ZMEAN <= PPLNP) THEN
          WRITE(NULOUT,*) ' BACKGROUND FILES FOR BOGUSSING ',&
           &'SHOULD CONTAIN SURFACE PRESSURE, ',&
           &'NOT LOG (SURFACE PRESSURE) !'
          CALL ABOR1('EXARP : ABOR1 CALLED')
        ENDIF
      ENDIF
    ENDIF
  ENDDO
  INDEX=INDEX+KDIMG(JD)
ENDDO
ILEN=INDEX-1


!*    4.    ADD INCREMENTS
!           --------------

DO JFLD=1,KFLDS
  DO JFP=1,NFPRGPG
    ZFIELD(NFPLOC(JFP),JFLD)=ZFIELD(NFPLOC(JFP),JFLD)+FPINCR*PREAL(JFP,JFLD)
  ENDDO
  PREAL(1:ILEN,JFLD)=ZFIELD(1:ILEN,JFLD)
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

RETURN
END SUBROUTINE EXARP
