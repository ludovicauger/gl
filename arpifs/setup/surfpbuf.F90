SUBROUTINE SURFPBUF

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMAFN   , ONLY : CNGFIS
USE YOMFPC   , ONLY : NFPCLI
USE YOMDIM   , ONLY : NDGSAL
USE YOMFPG   , ONLY : RFPGM    ,RFPNORX  ,RFPNORY  ,NFPRGPG  ,&
            &NFPRGPL  ,NFPRGPLX ,LFPEZO
USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
USE YOMFPSC2B, ONLY : NFPINT   ,NFPSORT  ,NFPSTAP
USE YOMRFPDS , ONLY : CFPVSO   ,NFPVSO   ,NRFPOS   ,MFPGMO   ,&
            &MFPGNXO  ,MFPGNYO
USE YOMRFPB  , ONLY : NLENRFPBL,RFPBUF   ,NSTARFPB
USE YOMCT0   , ONLY : NPROC    ,LARPEGEF ,LALLOPR
USE YOMMP    , ONLY : MYPROC   ,NSTRIN
USE YOMFPEZO , ONLY : NFPEL    ,NFPROMEL ,EFPBUF   ,NSTREFP  ,&
            &NFPEG    ,EFPGM    ,EFPNORX  ,EFPNORY  ,NFPEX    ,&
            &NFPEBLKS ,NLENEFPBL,NSTAEFPB
#ifdef DOC

!**** *SURFPBUF*  - INITIALIZE BUFFER RFPBUF, WHICH CONTAINS THE THE OUTPUT
!                   CLIMATOLOGY AND GEOMETRY

!     PURPOSE.
!     --------
!       READ OUTPUT CLIMATOLOGY, COPY GEOMETRY THEN FILL BUFFER

!**   INTERFACE.
!     ----------
!       *CALL* *SURFPBUF*

!        EXPLICIT ARGUMENTS
!        --------------------
!          None

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls:
!       - RDCLIMO,RDECCLIMO,SC2WRG
!       - the DM processor communication routines
!         ISNDGPFFP,IRCVGPFFP
!       - MIOBUFR,MIOSREC

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD and Ryad EL KHATIB (MARCH 1997): 
!          - optimisations.
!          - parallelisation of FULL-POS.
!          - RFPCORR is replaced by RFPMXZ. 
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.
!        Modified by V. SARAVANE and Ryad EL KHATIB (OCT 1997):
!          - make tests on ZDIFMAX DM-local and not DM-global, removal of
!            useless communications between processors.
!        R. El Khatib : 98-03-18 Interpolated orography not pre-computed
!        R. El Khatib : 98-03-18 No pre-interpolations
!        G. Radnoti   : 98-09-26 Reading ezone
!        R. El Khatib : 98-10-07 Simplified scanning ; no interpolated fields
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


REAL_B :: ZFIELD(NFPRGPLX,NRFPOS)
REAL_B :: ZFIELDE(NFPEX,NRFPOS)
REAL_B :: ZFIELDG(NFPRGPG,NRFPOS)
REAL_B :: ZFIELDEG(NFPEG,NRFPOS)
REAL_B :: ZFP(NFPROMAL,NRFPOS)
REAL_B :: ZFPE(NFPROMEL,NRFPOS)
INTEGER_M :: IAFPIO(NFPVSO)
LOGICAL LLMASK(NFPVSO)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IFPCT, ILAST, IOFF, IPARAM, &
             &IST, ISTRIN, JBSR, JEPCT, JFIELD, JFLD, JFP, &
             &JSLBR

INTERFACE
#include "sc2wrgfp.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1. READ OR COMPUTE OUTPUT CLIMATOLOGY
!           ----------------------------------

IF (NFPCLI <= 1) THEN
!       so few fields
  ISTRIN=1
ELSE
!       it is worth distributing       
  ISTRIN=NSTRIN
  IF (LFPEZO) THEN
!         bug in communications 
    ISTRIN=1
  ENDIF
ENDIF

IF (NFPVSO > 0) THEN

  IAFPIO(:) = -999
  LLMASK(:) = .FALSE.
  DO JFIELD=1,NFPVSO
    IAFPIO(JFIELD) = MOD(JFIELD-1,ISTRIN)+1
    LLMASK(JFIELD) = MYPROC /= IAFPIO(JFIELD)
  ENDDO

  IF (MYPROC <= ISTRIN) THEN
!         "input" processors read the global fields
    IF (.NOT.LARPEGEF) THEN
      CALL RDECCLIMO(ZFIELDG,NFPRGPG,NFPVSO,CFPVSO,NFPCLI,LLMASK)
    ELSE
      CALL RDCLIMO(LFPEZO,ZFIELDEG,NFPEG,ZFIELDG,NFPRGPG,NFPVSO,&
       &CFPVSO,NFPCLI,LLMASK)
    ENDIF
  ENDIF

  IF (NPROC == 1) THEN
!         Data transfers
    DO JFLD=1,NFPVSO
      ZFIELD(1:NFPRGPL,JFLD)=ZFIELDG(1:NFPRGPL,JFLD)
      IF (LFPEZO) THEN
        ZFIELDE(1:NFPEL,JFLD)=ZFIELDEG(1:NFPEL,JFLD)
      ENDIF
    ENDDO
  ELSE
!         Distributions from (fields) to (gridpoints) ; to be optimised
!         Loop to send : 
    DO JFIELD=1,NFPVSO
      IPARAM=JFIELD+250
      IF (IAFPIO(JFIELD) == MYPROC) THEN
!             Send my fields to all processors
        CALL ISNDGPFFP(ZFIELDG(1,JFIELD),ZFIELD(1,JFIELD),IPARAM,0)
      ENDIF
    ENDDO
!         Loop to recieve : 
    DO JFIELD=1,NFPVSO
      IPARAM=JFIELD+250
!           Recieve fields from "input" processors :  
      CALL IRCVGPFFP(ZFIELD(1,JFIELD),ZFIELDG(1,JFIELD),&
       &IPARAM,0,IAFPIO(JFIELD))
    ENDDO

!   The two loops above will be replaced soon by the use of disgridfp : 
    IF (.FALSE.) THEN
!      CALL DISGRIDFP
    ENDIF

    IF (LFPEZO) THEN
      DO JFIELD=1,NFPVSO
        IPARAM=JFIELD+250
        IF (IAFPIO(JFIELD) == MYPROC) THEN
!               Send my fields to  processors #1 to #NSTREFP
          CALL ISNDEZON(ZFIELDEG(1,JFIELD),ZFIELDE(1,JFIELD),IPARAM,0)
        ENDIF
      ENDDO
!           Loop to recieve :
      DO JFIELD=1,NFPVSO
        IPARAM=JFIELD+250
!             Processors #1 to #NSTREFP recieve fields from "input" processors :
        CALL IRCVEZON(ZFIELDE(1,JFIELD),ZFIELDEG(1,JFIELD),&
         &IPARAM,0,IAFPIO(JFIELD))
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2. COPY OUTPUT GEOMETRY
!           --------------------

IF (MFPGMO > 0) THEN
  IF (NFPRGPL > 0) THEN
    ZFIELD(1:NFPRGPL,MFPGMO)=RFPGM(1:NFPRGPL)
  ENDIF
  IF (LFPEZO) THEN
    IF (NFPEL > 0) THEN
      ZFIELDE(1:NFPEL,MFPGMO)=EFPGM(1:NFPEL)
    ENDIF
  ENDIF
ENDIF
IF (MFPGNXO > 0) THEN
  IF (NFPRGPL > 0) THEN
    ZFIELD(1:NFPRGPL,MFPGNXO)=RFPNORX(1:NFPRGPL)
  ENDIF
  IF (LFPEZO) THEN
    IF (NFPEL > 0) THEN
      ZFIELDE(1:NFPEL,MFPGNXO)=EFPNORX(1:NFPEL)
    ENDIF
  ENDIF
ENDIF
IF (MFPGNYO > 0) THEN
  IF (NFPRGPL > 0) THEN
    ZFIELD(1:NFPRGPL,MFPGNYO)=RFPNORY(1:NFPRGPL)
  ENDIF
  IF (LFPEZO) THEN
    IF (NFPEL > 0) THEN
      ZFIELDE(1:NFPEL,MFPGNYO)=EFPNORY(1:NFPEL)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3. INITIALIZE BUFFER/WORKFILE
!           --------------------------


!*       3.2 ALLOCATE BUFFER

ALLOCATE(NSTARFPB(NFPTBSRL))
CALL SUFPSC2B(NRFPOS,NSTARFPB,NLENRFPBL,NFPROMAL,NFPTBSRL)
ALLOCATE(RFPBUF(NLENRFPBL))
IF (LALLOPR) THEN
  WRITE(NULOUT,9990) 'NSTARFPB  ',SIZE(NSTARFPB),SHAPE(NSTARFPB)
  WRITE(NULOUT,9990) 'RFPBUF    ',SIZE(RFPBUF  ),SHAPE(RFPBUF  )
ENDIF
IF (LFPEZO) THEN
  ALLOCATE(NSTAEFPB(NFPEBLKS))
  CALL SUFPSC2B(NRFPOS,NSTAEFPB,NLENEFPBL,NFPROMEL,NFPEBLKS)
  ALLOCATE(EFPBUF(NLENEFPBL))
  IF (LALLOPR) THEN
    WRITE(NULOUT,9990) 'NSTAEFPB  ',SIZE(NSTAEFPB),SHAPE(NSTAEFPB)
    WRITE(NULOUT,9990) 'EFPBUF    ',SIZE(EFPBUF  ),SHAPE(EFPBUF  )
  ENDIF
ENDIF

!*       3.3 FILL BUFFER AND WRITE RECORD

DO JSLBR=1,1
  DO JBSR=1,NFPBSR(JSLBR)

    IFPCT=NFPSTAP(JSLBR)+JBSR
    IST =NFPINT(IFPCT,1)
    IEND=NFPINT(IFPCT,2)

    DO JFLD=1,NRFPOS
      DO JFP=IST,IEND
        ZFP(JFP,JFLD)=ZFIELD(NFPSORT(JFP,IFPCT),JFLD)
      ENDDO
      DO JFP=IEND+1,NFPROMAL
        ZFP(JFP,JFLD)=_ZERO_
      ENDDO
    ENDDO

    CALL SC2WRGFP(NFPROMAL,NRFPOS,RFPBUF,NSTARFPB(IFPCT),IST,IEND,ZFP)

  ENDDO
ENDDO

IF (LFPEZO) THEN
  IF (MYPROC <= NSTREFP) THEN
    ILAST=MOD(NFPEL,NFPROMEL)
    IF (ILAST == 0) THEN
      ILAST=NFPROMEL
    ENDIF
    DO JEPCT=1,NFPEBLKS
      IST=1
      IEND=(1-JEPCT/NFPEBLKS)*NFPROMEL + (JEPCT/NFPEBLKS) * ILAST
      IOFF=(JEPCT-1)*NFPROMEL
      DO JFLD=1,NRFPOS
        DO JFP=IST,IEND
          ZFPE(JFP,JFLD)=ZFIELDE(IOFF+JFP,JFLD)
        ENDDO
        DO JFP=IEND+1,NFPROMEL
          ZFPE(JFP,JFLD)=_ZERO_
        ENDDO
      ENDDO
      CALL SC2WRGFP(NFPROMEL,NRFPOS,EFPBUF,NSTAEFPB(JEPCT),IST,IEND,ZFPE)
    ENDDO
  ENDIF
ENDIF

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SURFPBUF
