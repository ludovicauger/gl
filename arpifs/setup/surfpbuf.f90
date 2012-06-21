      SUBROUTINE SURFPBUF

      USE YOMLUN   , ONLY : NULOUT
      USE YOMAFN   , ONLY : CNGFIS
      USE YOMFPC   , ONLY : NFPCLI   ,NDOMFP
      USE YOMDIM   , ONLY : NDGSAL
      USE YOMSC2   , ONLY : NSLBR
      USE YOMFPG   , ONLY : RFPGM    ,RFPNORX  ,RFPNORY  ,NFPRGPG  ,
     &            NFPRGPL  ,NFPRGPLX ,LFPEZO
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
      USE YOMFPSC2B, ONLY : NFPINT   ,NFPSORT  ,NFPSTAP
      USE YOMFPIOS , ONLY : NIOFPR   ,NBLIOFPR ,NIOBFFPR ,NPCKFFPR ,
     &            NEXPBFPR ,LIOFPR
      USE YOMFPIOE , ONLY : LIOFPEZO, NIOFPE, NIOBFFPE,
     &                      NBLIOFPE, NPCKFFPE, NEXPBFPE     
      USE YOMRFPDS , ONLY : CFPVSO   ,NFPVSO   ,NRFPOS   ,MFPGMO   ,
     &            MFPGNXO  ,MFPGNYO
      USE YOMRFPB  , ONLY : NLENRFPBL,RFPBUF   ,NSTARFPB
      USE YOMCT0   , ONLY : NPROC    ,LMESSP   ,LARPEGEF
      USE YOMMP    , ONLY : MYPROC   ,NSTRIN
      USE YOMFPEZO , ONLY : NFPEL    ,NFPROMEL ,EFPBUF   ,NSTREFP  ,
     &            NFPEG    ,EFPGM    ,EFPNORX  ,EFPNORY  ,NFPEX    ,
     &            NFPROMEL ,NFPEBLKS ,NLENEFPBL,NSTAEFPB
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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      REAL ZFIELD(NFPRGPLX,NRFPOS)
      REAL ZFIELDE(NFPEX,NRFPOS)      
      REAL ZFIELDG(NFPRGPG,NRFPOS)
      REAL ZFIELDEG(NFPEG,NRFPOS)      
      REAL ZFP(NFPROMAL,NRFPOS)
      REAL ZFPE(NFPROMEL,NRFPOS)
      INTEGER IAFPIO(NFPVSO)
      LOGICAL LLMASK(NFPVSO)

      INTERFACE
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1. READ OR COMPUTE OUTPUT CLIMATOLOGY
!           ----------------------------------

      IF (NFPCLI.LE.1) THEN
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

      IF (NFPVSO.GT.0) THEN

        IAFPIO(:) = -999
        LLMASK(:) = .FALSE.
        DO JFIELD=1,NFPVSO
          IAFPIO(JFIELD) = MOD(JFIELD-1,ISTRIN)+1
          LLMASK(JFIELD) = MYPROC.NE.IAFPIO(JFIELD)
        ENDDO

        IF (MYPROC.LE.ISTRIN) THEN
!         "input" processors read the global fields
          IF (.NOT.LARPEGEF) THEN
            CALL RDECCLIMO(ZFIELDG,NFPRGPG,NFPVSO,CFPVSO,NFPCLI,LLMASK)
          ELSE
            CALL RDCLIMO(LFPEZO,ZFIELDEG,NFPEG,ZFIELDG,NFPRGPG,NFPVSO,
     &       CFPVSO,NFPCLI,LLMASK)
          ENDIF
        ENDIF

        IF (NPROC.EQ.1) THEN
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
            IF (IAFPIO(JFIELD).EQ.MYPROC) THEN
!             Send my fields to all processors
              CALL ISNDGPFFP(ZFIELDG(1,JFIELD),ZFIELD(1,JFIELD),
     &         IPARAM,0)
            ENDIF
          ENDDO
!         Loop to recieve : 
          DO JFIELD=1,NFPVSO
            IPARAM=JFIELD+250
!           Recieve fields from "input" processors :  
            CALL IRCVGPFFP(ZFIELD(1,JFIELD),ZFIELDG(1,JFIELD),
     &       IPARAM,0,IAFPIO(JFIELD))
          ENDDO
          IF (LFPEZO) THEN
            DO JFIELD=1,NFPVSO
              IPARAM=JFIELD+250
              IF (IAFPIO(JFIELD).EQ.MYPROC) THEN
!               Send my fields to  processors #1 to #NSTREFP
                CALL ISNDEZON(ZFIELDEG(1,JFIELD),ZFIELDE(1,JFIELD),
     &           IPARAM,0)
              ENDIF              
            ENDDO
!           Loop to recieve :
            DO JFIELD=1,NFPVSO
              IPARAM=JFIELD+250
!             Processors #1 to #NSTREFP recieve fields from "input" processors :
              CALL IRCVEZON(ZFIELDE(1,JFIELD),ZFIELDEG(1,JFIELD),
     &        IPARAM,0,IAFPIO(JFIELD))
            ENDDO
          ENDIF 
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       2. COPY OUTPUT GEOMETRY
!           --------------------

      IF (MFPGMO.GT.0) THEN
        IF (NFPRGPL.GT.0) THEN
          ZFIELD(1:NFPRGPL,MFPGMO)=RFPGM(1:NFPRGPL)
        ENDIF
        IF (LFPEZO) THEN
          IF (NFPEL.GT.0) THEN
            ZFIELDE(1:NFPEL,MFPGMO)=EFPGM(1:NFPEL)
          ENDIF
        ENDIF 
      ENDIF
      IF (MFPGNXO.GT.0) THEN
        IF (NFPRGPL.GT.0) THEN
          ZFIELD(1:NFPRGPL,MFPGNXO)=RFPNORX(1:NFPRGPL)
        ENDIF
        IF (LFPEZO) THEN
          IF (NFPEL.GT.0) THEN
            ZFIELDE(1:NFPEL,MFPGNXO)=EFPNORX(1:NFPEL)
          ENDIF
        ENDIF
      ENDIF
      IF (MFPGNYO.GT.0) THEN
        IF (NFPRGPL.GT.0) THEN
          ZFIELD(1:NFPRGPL,MFPGNYO)=RFPNORY(1:NFPRGPL)
        ENDIF
        IF (LFPEZO) THEN
          IF (NFPEL.GT.0) THEN
            ZFIELDE(1:NFPEL,MFPGNYO)=EFPNORY(1:NFPEL)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3. INITIALIZE BUFFER/WORKFILE
!           --------------------------

!*       3.1 INFORMATION ON WORKFILE

      IF (LIOFPR) THEN
        IREADS=0
        CALL MIOBUFR(NIOFPR,NIOBFFPR,ZDUM,ZDUM,NBLIOFPR)
        CALL MIOSREC(NIOFPR,IREADS,0,NFPTBSRL,0,0)
      ENDIF
      IF (LFPEZO) THEN
        IF (LIOFPEZO) THEN
          IREADS=0
          CALL MIOBUFR(NIOFPE,NIOBFFPE,ZDUM,ZDUM,NBLIOFPE)
          CALL MIOSREC(NIOFPE,IREADS,0,NFPEBLKS,0,0) 
        ENDIF
      ENDIF

!*       3.2 ALLOCATE BUFFER

      ALLOCATE(RFPBUF(NLENRFPBL))
      WRITE(NULOUT,9990) 'RFPBUF   ',SIZE(RFPBUF   ),SHAPE(RFPBUF   )
      IF (LFPEZO) THEN
        ALLOCATE(EFPBUF(NLENEFPBL))
        WRITE(NULOUT,9990) 'EFPBUF   ',SIZE(EFPBUF   ),SHAPE(EFPBUF   )
      ENDIF

!*       3.3 FILL BUFFER AND WRITE RECORD

      DO JSLBR=NDGSAL,NSLBR
        DO JBSR=1,NFPBSR(JSLBR)

          IFPCT=NFPSTAP(JSLBR)+JBSR
          IST =NFPINT(IFPCT,1)
          IEND=NFPINT(IFPCT,2)

          DO JFLD=1,NRFPOS
            DO JFP=IST,IEND
              ZFP(JFP,JFLD)=ZFIELD(NFPSORT(JFP,IFPCT),JFLD)
            ENDDO
            DO JFP=IEND+1,NFPROMAL
              ZFP(JFP,JFLD)=0.
            ENDDO
          ENDDO

          CALL SC2WRG(NFPROMAL,IFPCT,NRFPOS,NIOFPR,1,RFPBUF,NLENRFPBL,
     &     NSTARFPB(IFPCT),1,LIOFPR,IST,IEND,NPCKFFPR,NEXPBFPR,ZFP)

        ENDDO
      ENDDO

      IF (LFPEZO) THEN 
        IF (MYPROC.LE.NSTREFP) THEN
          ILAST=MOD(NFPEL,NFPROMEL)
          IF (ILAST.EQ.0) THEN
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
                ZFPE(JFP,JFLD)=0.
              ENDDO
            ENDDO
            CALL SC2WRG(NFPROMEL,JEPCT,NRFPOS,NIOFPE,1,EFPBUF,NLENEFPBL,
     &       NSTAEFPB(JEPCT),1,LIOFPEZO,IST,IEND,NPCKFFPE,NEXPBFPE,ZFPE)
          ENDDO
        ENDIF  
      ENDIF  

! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SURFPBUF
