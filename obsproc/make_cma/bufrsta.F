      SUBROUTINE BUFRSTA(CDRUN,KBUSTA1,KBUSTA2,KBUSTA3)

!**** SUBROUTINE BUFRSTA - BUFR PROCESSING STATISTICS

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        BUFR PROCESSING STATISTICS

!**   INTERFACE
!     ---------

!        CALL BUFRSTA(CDRUN,KBUSTA1,KBUSTA2,KBUSTA3)
!     WHERE:
!           CDRUN    = RUN TYPE/SUBTYPE
!           KBUSTA1  = BUFR STAT ARRAY 1
!           KBUSTA2  = BUFR STAT ARRAY 2
!           KBUSTA3  = BUFR STAT ARRAY 3

!        BUFRSTA IS CALLED BY

!     METHOD
!     ------

!        VARIOUS STATISTICS IS WORKED OUT AND PRESENTED IN A
!     PRINTED FORM.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        BUOCTMAP - MAP BUFR OBS./CODE TYPE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMRUN   , ONLY : LMPP     ,LCOLLECT
      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSST   ,NBOTSSUR ,NBSSST   ,
     &            NBOTUPAS ,NBUAST   ,NBOTSATS ,NBSMST   ,NBOTAIRE ,
     &            NBAIST   ,NBOTSATO ,NBSAST   ,NBOTERS1 ,NBERST   ,
     &            NBOTPAOB ,NBPAST
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      INTEGER
     & KBUSTA1(NMXBST,NMXBOT)   ,   KBUSTA2(NMXBST,NMXBOT)
     & ,KBUSTA3(NMXBST,NMXBOT)
#ifdef PARAL
!-----------------------------------------------------------------------
!-- Automatic array
      integer i_tmp(NMXBST * NMXBOT * 3)

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE
#endif

!-----------------------------------------------------------------------


!        0.             CHECK ACTION AND PREPARE
!                       ------------------------

      IF(CDRUN.EQ.'TOOLS/RE'  .OR.
     &   CDRUN.EQ.'TOOLS/DE'  .OR.
     &   CDRUN.EQ.'BUFDBACK'  .OR.
     &   CDRUN.EQ.'MAKE CMA'    )             GO TO 1
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUFRSTA'')')
      WRITE(NOUT,'('' RUN TYPE/SUBTYPE NOT KNOWN '',A)') CDRUN
      CALL ENDRUN  
#ifdef PARAL

!*          0.1         Sum up the KBUSTA*-tables if LMPP & LCOLLECT

      if (LMPP .and. LCOLLECT) then
        j = 0
        do jbot=1,NMXBOT
          do jsum=1,NMXBST
            j = j + 1
            i_tmp(j) = KBUSTA1(jsum,jbot)
          enddo
        enddo
        do jbot=1,NMXBOT
          do jsum=1,NMXBST
            j = j + 1
            i_tmp(j) = KBUSTA2(jsum,jbot)
          enddo
        enddo
        do jbot=1,NMXBOT
          do jsum=1,NMXBST
            j = j + 1
            i_tmp(j) = KBUSTA3(jsum,jbot)
          enddo
        enddo

        call GLOBAL('SUM',NOUT, i_tmp, size(i_tmp), -1)

        j = 0
        do jbot=1,NMXBOT
          do jsum=1,NMXBST
            j = j + 1
            KBUSTA1(jsum,jbot) = i_tmp(j)
          enddo
        enddo
        do jbot=1,NMXBOT
          do jsum=1,NMXBST
            j = j + 1
            KBUSTA2(jsum,jbot) = i_tmp(j)
          enddo
        enddo
        do jbot=1,NMXBOT
          do jsum=1,NMXBST
            j = j + 1
            KBUSTA3(jsum,jbot) = i_tmp(j)
          enddo
        enddo
      endif
#endif
!*
!-----------------------------------------------------------------------

!        1.             PRINT STATISTICS OF BUFR PROCESSING
!                       -----------------------------------

 1    CONTINUE
      WRITE(NOUT,'('' '')')
      WRITE(NOUT,'('' ***** BUFR PROCESSING INFORMATION *****'')')
      WRITE(NOUT,'('' '')')

!*          1.1         LOOP OVER BUFR OBS. TYPES SQ. NO.

      ISUMT1 = 0
      ISUMT2 = 0
      ISUMT3 = 0
      DO JBOT = 1 , NMXBOT

!*          1.1.1       RECONVERT TEMPORARILY SQ. NO. TO CODES

        IOBTYP = 0
        ICDTYP = 0
        CALL BUOCTMAP(NOUT,
     &   'SQTOCODE',IOBTYP,ICDTYP,JBOT,1)

!*          1.1.2       SUM UP FOR THIS OBS. TYPE

        ISUM1  = 0
        ISUM2  = 0
        ISUM3  = 0
        DO JSUM = 1  , NMXBST
          ISUM1 = ISUM1 + KBUSTA1(JSUM,JBOT)
          ISUM2 = ISUM2 + KBUSTA2(JSUM,JBOT)
          ISUM3 = ISUM3 + KBUSTA3(JSUM,JBOT)
        ENDDO

!*          1.1.3       UPDATE TOTAL COUNTERS

        ISUMT1 = ISUMT1 + ISUM1
        ISUMT2 = ISUMT2 + ISUM2
        ISUMT3 = ISUMT3 + ISUM3

!*          1.1.4       PRINT TITLE FOR THIS OBS. TYPE

        WRITE(NOUT,'('' *** BUFR OBS. TYPE: '',I3)') IOBTYP
        IF(CDRUN.EQ.'TOOLS/RE')             THEN  
          WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I6)') ISUM1
          WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I6)') ISUM3
        ELSEIF(CDRUN.EQ.'TOOLS/DE')             THEN  
          WRITE(NOUT,'(''     NO. OF COMPRESSED OBS.: '',I6)') ISUM1
          WRITE(NOUT,'(''     NO. OF SINGLE     OBS.: '',I6)') ISUM2
        ELSEIF(CDRUN.EQ.'MAKE CMA'.OR.
     &   CDRUN.EQ.'BUFDBACK'    )         THEN  
          WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I6)') ISUM1
          WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I6)') ISUM2
          WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I6)') ISUM3
        ENDIF

!*          1.2         LOOP OVER BUFR SUBTYPES SQ. NO.

        DO JBST = 1 , NMXBST

!*          1.2.1       CHECK IF OUT OF NO. OF DEFINED SUBTYPES

          IF((IOBTYP.EQ.NBOTLSUR.AND.JBST.GT.NBLSST).OR.
     &     (IOBTYP.EQ.NBOTSSUR.AND.JBST.GT.NBSSST).OR.
     &     (IOBTYP.EQ.NBOTUPAS.AND.JBST.GT.NBUAST).OR.
     &     (IOBTYP.EQ.NBOTSATS.AND.JBST.GT.NBSMST).OR.
     &     (IOBTYP.EQ.NBOTAIRE.AND.JBST.GT.NBAIST).OR.
     &     (IOBTYP.EQ.NBOTSATO.AND.JBST.GT.NBSAST).OR.
     &     (IOBTYP.EQ.NBOTERS1.AND.JBST.GT.NBERST).OR.
     &     (IOBTYP.EQ.NBOTPAOB.AND.JBST.GT.NBPAST)    )  GO TO 160

!*          1.3         MAP SQ. NO. TO CODES

          IOBTYP = 0
          ICDTYP = 0
          CALL BUOCTMAP(NOUT,
     &     'SQTOCODE',IOBTYP,ICDTYP,JBOT,JBST)

!*          1.4         PRINT STATS.

          ISTA1   = KBUSTA1(JBST,JBOT)
          ISTA2   = KBUSTA2(JBST,JBOT)
          ISTA3   = KBUSTA3(JBST,JBOT)
          WRITE(NOUT,'(''     BUFR SUBTYPE: '',I3)') ICDTYP
          IF(CDRUN.EQ.'TOOLS/RE')             THEN  
            WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I6)') ISTA1
            WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I6)') ISTA3
          ELSEIF(CDRUN.EQ.'TOOLS/DE')             THEN  
            WRITE(NOUT,'(''     NO. OF COMPRESSED OBS.: '',I6)') ISTA1
            WRITE(NOUT,'(''     NO. OF SINGLE     OBS.: '',I6)') ISTA2
          ELSEIF(CDRUN.EQ.'MAKE CMA'.OR.
     &     CDRUN.EQ.'BUFDBACK'    )         THEN  
            WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I6)') ISTA1
            WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I6)') ISTA2
            WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I6)') ISTA3
          ENDIF

!*          1.5         CLOSE SUBTYPES LOOP

        ENDDO

!*          1.6         CLOSE TYPES LOOP

  160   continue
      ENDDO

!*          1.7         PRINT TOTALS

      WRITE(NOUT,'('' *** BUFR PROCESSING TOTALS'')')
      IF(CDRUN.EQ.'TOOLS/RE')             THEN  
        WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I6)') ISUMT1
        WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I6)') ISUMT3
      ELSEIF(CDRUN.EQ.'TOOLS/DE')             THEN  
        WRITE(NOUT,'(''     NO. OF COMPRESSED OBS.: '',I6)') ISUMT1
        WRITE(NOUT,'(''     NO. OF SINGLE     OBS.: '',I6)') ISUMT2
      ELSEIF(CDRUN.EQ.'MAKE CMA'.OR.
     &        CDRUN.EQ.'BUFDBACK'    )         THEN  
        WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I6)') ISUMT1
        WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I6)') ISUMT2
        WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I6)') ISUMT3
      ENDIF

!*          1.8         END

      WRITE(NOUT,'('' '')')
      WRITE(NOUT,'('' ***************************************'')')
      WRITE(NOUT,'('' '')')
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE BUFRSTA
