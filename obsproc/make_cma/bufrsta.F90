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


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMRUN   , ONLY : LMPP     ,LCOLLECT
USE COMBUFR  , ONLY : NMXBOT   ,NMXBST
USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSST   ,NBOTSSUR ,NBSSST   ,&
            &NBOTUPAS ,NBUAST   ,NBOTSATS ,NBSMST   ,NBOTAIRE ,&
            &NBAIST   ,NBOTSATO ,NBSAST   ,NBOTERS1 ,NBERST   ,&
            &NBOTPAOB ,NBPAST
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE
CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::&
 &KBUSTA1(NMXBST,NMXBOT)   ,   KBUSTA2(NMXBST,NMXBOT)&
 &,KBUSTA3(NMXBST,NMXBOT)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ICDTYP, IOBTYP, ISTA1, ISTA2, ISTA3, ISUM1,&
             &ISUM2, ISUM3, ISUMT1, ISUMT2, ISUMT3, JBOT, &
             &JBST, JSUM


!-----------------------------------------------------------------------


!        0.             CHECK ACTION AND PREPARE
!                       ------------------------

IF(CDRUN == 'TOOLS/RE'  .OR.&
   &CDRUN == 'TOOLS/DE'  .OR.&
   &CDRUN == 'BUFDBACK'  .OR.&
   &CDRUN == 'MAKE CMA'    )             GO TO 1
WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUFRSTA'')')
WRITE(NOUT,'('' RUN TYPE/SUBTYPE NOT KNOWN '',A)') CDRUN
CALL ABOR1('SUBROUTINE BUFRSTA')

!*
!-----------------------------------------------------------------------

!        1.             PRINT STATISTICS OF BUFR PROCESSING
!                       -----------------------------------

1 CONTINUE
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
  CALL BUOCTMAP(NOUT,'SQTOCODE',IOBTYP,ICDTYP,JBOT,1)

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
  IF(CDRUN == 'TOOLS/RE')             THEN
    WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUM1
    WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I10)') ISUM3
  ELSEIF(CDRUN == 'TOOLS/DE')             THEN
    WRITE(NOUT,'(''     NO. OF COMPRESSED OBS.: '',I10)') ISUM1
    WRITE(NOUT,'(''     NO. OF SINGLE     OBS.: '',I10)') ISUM2
  ELSEIF(CDRUN == 'MAKE CMA'.OR.CDRUN == 'BUFDBACK'    )         THEN
    WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUM1
    WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISUM2
    WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I10)') ISUM3
  ENDIF

!*          1.2         LOOP OVER BUFR SUBTYPES SQ. NO.

  DO JBST = 1 , NMXBST

!*          1.2.1       CHECK IF OUT OF NO. OF DEFINED SUBTYPES

    IF((IOBTYP == NBOTLSUR.AND.JBST > NBLSST).OR.&
     &(IOBTYP == NBOTSSUR.AND.JBST > NBSSST).OR.&
     &(IOBTYP == NBOTUPAS.AND.JBST > NBUAST).OR.&
     &(IOBTYP == NBOTSATS.AND.JBST > NBSMST).OR.&
     &(IOBTYP == NBOTAIRE.AND.JBST > NBAIST).OR.&
     &(IOBTYP == NBOTSATO.AND.JBST > NBSAST).OR.&
     &(IOBTYP == NBOTERS1.AND.JBST > NBERST).OR.&
     &(IOBTYP == NBOTPAOB.AND.JBST > NBPAST)    )  GO TO 160

!*          1.3         MAP SQ. NO. TO CODES

    IOBTYP = 0
    ICDTYP = 0
    CALL BUOCTMAP(NOUT,'SQTOCODE',IOBTYP,ICDTYP,JBOT,JBST)

!*          1.4         PRINT STATS.

    ISTA1   = KBUSTA1(JBST,JBOT)
    ISTA2   = KBUSTA2(JBST,JBOT)
    ISTA3   = KBUSTA3(JBST,JBOT)
    WRITE(NOUT,'(''     BUFR SUBTYPE: '',I3)') ICDTYP
    IF(CDRUN == 'TOOLS/RE')             THEN
      WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISTA1
      WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I10)') ISTA3
    ELSEIF(CDRUN == 'TOOLS/DE')             THEN
      WRITE(NOUT,'(''     NO. OF COMPRESSED OBS.: '',I10)') ISTA1
      WRITE(NOUT,'(''     NO. OF SINGLE     OBS.: '',I10)') ISTA2
    ELSEIF(CDRUN == 'MAKE CMA'.OR.CDRUN == 'BUFDBACK'    )         THEN
      WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISTA1
      WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISTA2
      WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I10)') ISTA3
    ENDIF

!*          1.5         CLOSE SUBTYPES LOOP

  ENDDO

!*          1.6         CLOSE TYPES LOOP

  160 continue
ENDDO

!*          1.7         PRINT TOTALS

WRITE(NOUT,'('' *** BUFR PROCESSING TOTALS'')')
IF(CDRUN == 'TOOLS/RE')             THEN
  WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUMT1
  WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I10)') ISUMT3
ELSEIF(CDRUN == 'TOOLS/DE')             THEN
  WRITE(NOUT,'(''     NO. OF COMPRESSED OBS.: '',I10)') ISUMT1
  WRITE(NOUT,'(''     NO. OF SINGLE     OBS.: '',I10)') ISUMT2
ELSEIF(CDRUN == 'MAKE CMA'.OR.CDRUN == 'BUFDBACK'    )         THEN
  WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUMT1
  WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISUMT2
  WRITE(NOUT,'(''     NO. OF RETRIEVED OBS.: '',I10)') ISUMT3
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
