      SUBROUTINE CMASTA(CDRUN,KCMSTA1,KCMSTA2,KCMSTA3,KCMSTA4)

!**** SUBROUTINE CMASTA - CMA STATISTICS PRINT OUT

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        CMA STATISTICS

!**   INTERFACE
!     ---------

!        CALL CMASTA(CDRUN,KCMSTA1,KCMSTA2,KCMSTA3,KCMSTA4)
!     WHERE:
!           CDRUN    = RUN TYPE/SUBTYPE
!           KCMSTA1  = CMA STATISTICS ARRAY 1 (NO. OF PROCESSED REP.)
!           KCMSTA2  = CMA STATISTICS ARRAY 2 (NO. OF EXTRACTED REP.)
!           KCMSTA3  = CMA STATISTICS ARRAY 3 (NO. OF RETREIVED REP.) 
!           KCMSTA4  = CMA STATISTICS ARRAY 4 (CMA LENGTHS)

!        CMASTA IS CALLED BY: SCANBUFR AND TOOLS

!     METHOD
!     ------

!        STATISTICS ARRAYS ARE PRESENTED IN A PRINT OUT FORM.

!     EXTERNALS
!     ---------

!        CMOCTMAP - OBS./CODE TYPE MAPPING
!        ENDRUN   - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT
      USE YOMCOCTP , ONLY : NSYNOP   ,NSYNCT   ,NAIREP   ,NAIRCT   ,
     &            NSATOB   ,NSABCT   ,NDRIBU   ,NDRICT   ,NTEMP    ,
     &            NTEMCT   ,NPILOT   ,NPILCT   ,NSATEM   ,NSAMCT   ,
     &            NPAOB    ,NPAOCT   ,NSCATT   ,NSCACT   ,NRARAD   ,
     &            NRARCT
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      INTEGER
     & KCMSTA1(NMXOCT,NMXOTP)   ,   KCMSTA2(NMXOCT,NMXOTP)
     & ,KCMSTA3(NMXOCT,NMXOTP)   ,   KCMSTA4(NMXOCT,NMXOTP)

!-----------------------------------------------------------------------


!        0.             CHECK ACTION  
!                       ------------ 

      IF(CDRUN.EQ.'TOOLS/RE' .OR.
     &   CDRUN.EQ.'MAKE CMA' .OR.
     &   CDRUN.EQ.'BUFDBACK' .OR.
     &   CDRUN.EQ.'CMFDBACK'     )             GO TO 1
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMASTA'')')
      WRITE(NOUT,'('' RUN TYPE/SUBTYPE NOT KNOWN '',A)') CDRUN
      CALL ENDRUN  
!*
!-----------------------------------------------------------------------

!        1.             PRINT STATISTICS OF CMA PROCESSING
!                       ----------------------------------

 1    CONTINUE
      WRITE(NOUT,'('' '')')
      WRITE(NOUT,'('' ***** CMA PROCESSING INFORMATION *****'')')
      WRITE(NOUT,'('' '')')

!*          1.1         LOOP OVER CMA OBS. TYPES SQ. NO.

      ISUMT1 = 0
      ISUMT2 = 0
      ISUMT3 = 0
      ISUMT4 = 0
      DO JCOT = 1 , NMXOTP

!*          1.1.1       RECONVERT TEMPORARELY SQ. NO. TO CODES

        IOBTYP = 0
        ICDTYP = 0
        CALL CMOCTMAP('SQTOCODE',NOUT,IOBTYP,ICDTYP,JCOT,1)

!*          1.1.2       SUM UP FOR THIS OBS. TYPE

        ISUM1  = 0
        ISUM2  = 0
        ISUM3  = 0
        ISUM4  = 0
        DO JSUM = 1  , NMXOCT
          ISUM1 = ISUM1 + KCMSTA1(JSUM,JCOT)
          ISUM2 = ISUM2 + KCMSTA2(JSUM,JCOT)
          ISUM3 = ISUM3 + KCMSTA3(JSUM,JCOT)
          ISUM4 = ISUM4 + KCMSTA4(JSUM,JCOT)
        ENDDO

!*          1.1.3       UPDATE TOTOAL COUNTERS

        ISUMT1 = ISUMT1 + ISUM1
        ISUMT2 = ISUMT2 + ISUM2
        ISUMT3 = ISUMT3 + ISUM3
        ISUMT4 = ISUMT4 + ISUM4

!*          1.1.4       PRINT TITLE FOR THIS OBS. TYPE

        WRITE(NOUT,'('' *** CMA OBS. TYPE: '',I3)') IOBTYP
        IF(CDRUN.EQ.'TOOLS/RE')             THEN  
          WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUM1
          WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISUM3
        ELSEIF(CDRUN.EQ.'MAKE CMA')        THEN  
          WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUM1
          WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISUM2
          WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISUM3
          WRITE(NOUT,'(''     CMA LENGTH           : '',I10)') ISUM4
        ELSEIF(CDRUN.EQ.'BUFDBACK'.OR.
     &   CDRUN.EQ.'CMFDBACK'    )    THEN  
          WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUM1
          WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISUM2
          WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISUM3
        ENDIF

!*          1.2         LOOP OVER CMA CODE TYPES SQ. NO.

        DO JCCT = 1 , NMXOCT

!*          1.2.1       CHECK IF OUT OF NO. OF DEFINED SUBTYPES

          IF((IOBTYP.EQ.NSYNOP.AND.JCCT.GT.NSYNCT).OR.
     &     (IOBTYP.EQ.NAIREP.AND.JCCT.GT.NAIRCT).OR.
     &     (IOBTYP.EQ.NSATOB.AND.JCCT.GT.NSABCT).OR.
     &     (IOBTYP.EQ.NDRIBU.AND.JCCT.GT.NDRICT).OR.
     &     (IOBTYP.EQ.NTEMP .AND.JCCT.GT.NTEMCT).OR.
     &     (IOBTYP.EQ.NPILOT.AND.JCCT.GT.NPILCT).OR.
     &     (IOBTYP.EQ.NSATEM.AND.JCCT.GT.NSAMCT).OR.
     &     (IOBTYP.EQ.NPAOB .AND.JCCT.GT.NPAOCT).OR.
     &     (IOBTYP.EQ.NSCATT.AND.JCCT.GT.NSCACT).OR.
     &     (IOBTYP.EQ.NRARAD.AND.JCCT.GT.NRARCT)    )  GO TO 160

!*          1.3         MAP SQ. NO. TO CODES

          IOBTYP = 0
          ICDTYP = 0
          CALL CMOCTMAP('SQTOCODE',NOUT,IOBTYP,ICDTYP,JCOT,JCCT)

!*          1.4         PRINT STATS.

          ISTA1   = KCMSTA1(JCCT,JCOT)
          ISTA2   = KCMSTA2(JCCT,JCOT)
          ISTA3   = KCMSTA3(JCCT,JCOT)
          ISTA4   = KCMSTA4(JCCT,JCOT)
          WRITE(NOUT,'(''     CMA CODE TYPE: '',I3)') ICDTYP
          IF(CDRUN.EQ.'TOOLS/RE')             THEN  
            WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISTA1
            WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISTA3
          ELSEIF(CDRUN.EQ.'MAKE CMA')        THEN  
            WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISTA1
            WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISTA2
            WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISTA3
            WRITE(NOUT,'(''     CMA LENGTH           : '',I10)') ISTA4
          ELSEIF(CDRUN.EQ.'BUFDBACK'.OR.
     &     CDRUN.EQ.'CMFDBACK'    )    THEN  
            WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISTA1
            WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISTA2
            WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISTA3
          ENDIF

!*          1.5         CLOSE CODE TYPES LOOP

        ENDDO

!*          1.6         CLOSE TYPES LOOP

  160   continue
      ENDDO

!*          1.7         PRINT TOTALS

      WRITE(NOUT,'('' *** CMA PROCESSING TOTALS'')')
      IF(CDRUN.EQ.'TOOLS/RE')             THEN  
        WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUMT1
        WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISUMT3
      ELSEIF(CDRUN.EQ.'MAKE CMA')            THEN  
        WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUMT1
        WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISUMT2
        WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISUMT3
        WRITE(NOUT,'(''     CMA LENGTH           : '',I10)') ISUMT4
      ELSEIF(CDRUN.EQ.'BUFDBACK'.OR.
     &        CDRUN.EQ.'CMFDBACK'    )    THEN  
        WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUMT1
        WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISUMT2
        WRITE(NOUT,'(''     NO. OF RETREIVED OBS.: '',I10)') ISUMT3
      ENDIF

!*          1.8         END

      WRITE(NOUT,'('' '')')
      WRITE(NOUT,'('' **************************************'')')
      WRITE(NOUT,'('' '')')
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CMASTA
