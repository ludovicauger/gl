      SUBROUTINE UPECMA

!**** *UPECMA* - UPDATES THE EXTENDED CMA FILE FOR COMPRESSION

!          HEIKKI JARVINEN      ECMWF       15/SEP/1995

!*    PURPOSE
!     -------

!       AFTER ALL THE SCREENING DECISIONS THE EXTENDED CMA (ECMA)
!     IS UPDATED FOR THE COMPRESSION.
!     1) REPORT:
!        - ACTIVATE IF NOT REJECTED/BLACKLISTED
!        - REJECT IF ALL DATA REJECTED
!        - FOR SCATTEROMETER REPORTS TAKE INTO ACCOUNT THE THINNING
!          FLAG THAT HAS BEEN SET IN COH (WHEN CMA-FILE IS CREATED)
!     2) DATUM
!        - ACTIVATE IF NOT REJECTED/BLACKLISTED
!        - REJECT IF THE REPORT IS NOT ACTIVE
!        - REJECT TOVS THICKNESSES IF "NOT PREDEFINED LAYER"

!*    INTERFACE
!     ---------

!*      CALL UPECMA

!       UPECMA IS CALLED FROM SCREEN

!*    METHOD
!     ------

!        LOOP OVER THE CMA AND CHECK THE REPORT/DATUM STATUS. HIT PROPER
!     EVENT FLAG.

!     EXTERNALS
!     ---------

!        GERSTA - GET REPORT STATUS
!        CHRSTA - CHANGE THE REPORT STATUS
!        CHREVE - CHANGE (ADD) A REPORT EVENT
!        GEDSTA - GET DATUM STATUS
!        CHDSTA - CHANGE DATUM STATUS
!        CHDEVE - CHANGE (ADD) A DATUM EVENT

!     MODIFICATIONS
!     -------------

!*   ------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXRE2  ,JPMXDE2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIMO  , ONLY : NOBTOT   ,NOBFNUM
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCOCTP , ONLY : NSATEM   ,NSCATT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMNLV
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMDSTA
      USE YOMNMEV  , ONLY : NR1EVENT ,ND1EVENT
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMOBS   , ONLY : LMFSCREEN

      IMPLICIT LOGICAL (L)


      INTEGER IRSTA(4),IDSTA(4)
      INTEGER IREPEV2(JPMXRE2),IDATEV2(JPMXDE2)
      INTEGER IDSTAB(4),ICDUV(4000)

#include "fcobs.h"
!*
!     ----------------------------------------------------------------

!        0.       INITIALIZE
!                 ----------
!*
!           1.0   INITIALIZE OBSERVATION ARRAY POINTERS

      WRITE(NULOUT,'('' *** UPDATING ECMA FOR COMPRESSION '')')
      ICURPO = 0
      INEWPO = ICURPO
!*
!           1.1   CHECK NUMBER OF OBSERVATION FILES

      IF(NOBFNUM.NE.1) THEN
        WRITE(NULOUT,'('' ERROR IN UPECMA '')')
        WRITE(NULOUT,'('' - NUMBER OF OBSERVATION FILES '',I4)') NOBFNUM
        CALL ABOR1('UPECMA: ERROR 1')
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER THE OBSERVATION ARRAY (ECMA)
!                 --------------------------------------
!*
!           2.0   START LOOP

      OBS_LOOP: DO JOBS = 1,NOBTOT
!*
!           2.1   COLLECT ALL RELEVANT HEADER INFORMATION

        ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
        ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
        ICMNLV = INTREA(ROBSAR(ICURPO+NCMNLV))
!*
!           2.2   GET REPORT STATUS

        CALL GERSTA(ROBSAR(ICURPO+1),ICMRLN,INSTA,IRSTA)
!*
!           2.3   IF REPORT REJECTED/BLACKLISTED, REJECT ACTIVE THE DATA

        IF(IRSTA(3).EQ.1 .OR. IRSTA(4).EQ.1) THEN
          DO JNLV = 1, ICMNLV
            CALL GEDSTA(ROBSAR(ICURPO+1),ICMRLN,JNLV,INSTA,IDSTA)
            IF(IDSTA(3).NE.1 .AND. IDSTA(4).NE.1) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),ICMRLN,JNLV,  '  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),ICMRLN,JNLV,ND1EVENT(26))
            ENDIF
          ENDDO
          ICURPO = ICURPO + ICMRLN
          CYCLE OBS_LOOP
        ENDIF
!*
!           2.4   REJECT SCATTEROMETER REPORTS FLAGGED IN COH

        IOBTYP = INTREA(ROBSAR(ICURPO+NCMOTP))
        IF(IOBTYP.EQ.NSCATT) THEN
          CALL GEREVE2(ROBSAR(ICURPO+1),ICMRLN,IREPEV2)
          IF(IREPEV2(1).EQ.1) THEN
            CALL CHRSTA(ROBSAR(ICURPO+1),ICMRLN,'  REJECT')
            IF(LSCDPR) THEN
              WRITE(NULOUT,'('' SCATT REP.EV2: '',32(I1,1X))') IREPEV2
            ENDIF
            DO JNLV = 1, ICMNLV
              CALL CHDSTA(ROBSAR(ICURPO+1),ICMRLN,JNLV,  '  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),ICMRLN,JNLV,ND1EVENT(26))
            ENDDO
            ICURPO = ICURPO + ICMRLN
            CYCLE OBS_LOOP
          ENDIF
        ENDIF
!*
!           2.5   LOOP OVER THE BODY ENTRIES; INITIALIZE COUNTER

        INRJLV = 0
        ICDUV  = 0
        DAT_LOOP: DO JNLV = 1, ICMNLV
          ILEV = ICURPO+ICMHLN+(JNLV-1)*ICMBLN
          IVAR = INTREA(ROBSAR(ILEV+NCMVNM))

!  check u/v consistency rejection under LMFSCREEN

          IF ( LMFSCREEN ) THEN
            IF ( IVAR.NE.NVNUMB(1) .AND. IVAR.NE.NVNUMB(57) .AND.
     &           IVAR.NE.NVNUMB(2) .AND. IVAR.NE.NVNUMB(57)       )
     &        ICDUV(JNLV) = 1 
            IF ( ( IVAR.EQ.NVNUMB(1) .OR. IVAR.EQ.NVNUMB(56) .OR.
     &             IVAR.EQ.NVNUMB(2) .OR. IVAR.EQ.NVNUMB(57)      ) 
     &           .AND. ICDUV(JNLV).EQ.0 ) THEN
              IPW1        = ILEV
              INW1        = JNLV
              ICDUV(INW1) = 1
              ZPPP1       = ROBSAR(ILEV+NCMPPP)
              IVAR2       = INTREA(ROBSAR(ILEV+ICMBLN+NCMVNM))
              IUVOK       = 0
              IF ( IVAR2.EQ.NVNUMB(1) .OR. IVAR2.EQ.NVNUMB(58) .OR.
     &             IVAR2.EQ.NVNUMB(2) .OR. IVAR2.EQ.NVNUMB(57)    ) THEN
                ZPPP2 = ROBSAR(ILEV+ICMBLN+NCMPPP)
                IF ( ABS(ZPPP1-ZPPP2).LE.5 ) THEN
                  IPW2        = ILEV+ICMBLN
                  INW2        = JNLV+1
                  ICDUV(INW2) = 1                  
                  IUVOK       = 1
                ENDIF
              ENDIF
              IF ( IUVOK.EQ.0 .AND. JNLV.LT.ICMNLV ) THEN
                DO JNLVB=JNLV+1,ICMNLV
                  IF ( ICDUV(JNLVB).EQ.1 ) CYCLE
                  ILEVB = ICURPO+ICMHLN+(JNLVB-1)*ICMBLN
                  IVARB = INTREA(ROBSAR(ILEVB+NCMVNM))
                  IF ( IVARB.EQ.NVNUMB(1) .OR. IVARB.EQ.NVNUMB(58) .OR.
     &                 IVARB.EQ.NVNUMB(2) .OR. IVARB.EQ.NVNUMB(57) )THEN
                    ZPPP2 = ROBSAR(ILEVB+NCMPPP)
                    IF ( ABS(ZPPP1-ZPPP2).LE.5 ) THEN
                      IPW2        = ILEVB
                      INW2        = JNLVB
                      ICDUV(INW2) = 1                  
                      IUVOK       = 1
                    ENDIF
                  ENDIF
                ENDDO
              ENDIF
              IF ( IUVOK.EQ.1 ) THEN
                CALL GEDSTA(ROBSAR(ICURPO+1),ICMRLN,INW1,INSTA,IDSTA)
                CALL GEDSTA(ROBSAR(ICURPO+1),ICMRLN,INW2,INSTA,IDSTAB)
                IF ( IDSTA(1).EQ.1 .AND. IDSTAB(1).NE.1 ) THEN
                  ROBSAR(IPW1+NCMDSTA) = ROBSAR(IPW2+NCMDSTA)
                ELSE IF ( IDSTAB(1).EQ.1 .AND. IDSTA(1).NE.1 ) THEN
                  ROBSAR(IPW2+NCMDSTA) = ROBSAR(IPW1+NCMDSTA)
                ENDIF
              ENDIF
            ENDIF
          ENDIF 
!*
!           2.6   INCREASE COUNTER IF DATUM STATUS REJECTED/BLACKLISTED

          CALL GEDSTA(ROBSAR(ICURPO+1),ICMRLN,JNLV,INSTA,IDSTA)
          IF(IDSTA(3).EQ.1 .OR. IDSTA(4).EQ.1) THEN
            INRJLV = INRJLV + 1
            CYCLE DAT_LOOP
          ENDIF
!*
!           2.7   REJECT TOVS THICKNESSES IF "NOT PREDEFINED LAYER"

          IF ( .NOT.LMFSCREEN ) THEN
            IF(IOBTYP.EQ.NSATEM .AND. IVAR.EQ.NVNUMB( 4)) THEN
              CALL GEDEVE2(ROBSAR(ICURPO+1),ICMRLN,JNLV,IDATEV2)
              IF(IDATEV2(1).EQ.1) THEN
                CALL CHDSTA(ROBSAR(ICURPO+1),ICMRLN,JNLV,'  REJECT')
                INRJLV = INRJLV + 1
                IF(LSCDPR) THEN
                 WRITE(NULOUT,'('' TOVS DAT.EV2: '',32(I1,1X))') IDATEV2
                ENDIF
                CYCLE DAT_LOOP
              ENDIF
            ENDIF
          ENDIF
!*
!           2.8   DATUM APPARENTLY AN ACTIVE ONE

          CALL CHDSTA(ROBSAR(ICURPO+1),ICMRLN,JNLV,'  ACTIVE')

        ENDDO DAT_LOOP
!*
!           2.9   IF ALL DATA REJECTED, REJECT THE REPORT AS WELL
!                 AND HIT A PROPER EVENT

        IF(INRJLV.EQ.ICMNLV) THEN
          CALL CHRSTA(ROBSAR(ICURPO+1),ICMRLN,  '  REJECT')
          CALL CHREVE(ROBSAR(ICURPO+1),ICMRLN,NR1EVENT( 2))
!*
!           2.10  REPORT APPARENTLY AN ACTIVE ONE

        ELSE
          CALL CHRSTA(ROBSAR(ICURPO+1),ICMRLN,'  ACTIVE')
        ENDIF
!*
!           2.11  UPDATE THE REPORT POINTER

        ICURPO = ICURPO + ICMRLN
!*
!           2.12  CLOSE THE LOOP

      ENDDO OBS_LOOP
!*
!     -----------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE UPECMA
