SUBROUTINE SIMSTA(CDRUN,KCMSTA1,KCMSTA2)

!**** SUBROUTINE SIMSTA - SIM. OBS. STATISTICS PRINT OUT

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        SIM. OBS. STATISTICS

!**   INTERFACE
!     ---------

!        CALL SIMSTA(CDRUN,KCMSTA1,KCMSTA2)
!     WHERE:
!           CDRUN    = RUN TYPE/SUBTYPE
!           KCMSTA1  = SIM STATISTICS ARRAY 1 (NO. OF PROCESSED REP.)
!           KCMSTA2  = SIM STATISTICS ARRAY 2 (NO. OF EXTRACTED REP.)

!        SIMSTA IS CALLED BY: MKCMASIN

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


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT
USE YOMCOCTP , ONLY : NSYNOP   ,NSYNCT   ,NAIREP   ,NAIRCT   ,&
            &NSATOB   ,NSABCT   ,NDRIBU   ,NDRICT   ,NTEMP    ,&
            &NTEMCT   ,NPILOT   ,NPILCT   ,NSATEM   ,NSAMCT   ,&
            &NPAOB    ,NPAOCT   ,NSCATT   ,NSCACT   ,NLIMB    ,&
            &NLIMBCT
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE
CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KCMSTA1(NMXOCT,NMXOTP)   ,   KCMSTA2(NMXOCT,NMXOTP)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ICDTYP, IOBTYP, ISTA1, ISTA2, ISUM1, ISUM2,&
             &ISUMT1, ISUMT2, JCCT, JCOT, JSUM


!-----------------------------------------------------------------------


!        0.             CHECK ACTION  
!                       ------------ 

IF(CDRUN == 'MAKE CMA'.OR.CDRUN == 'TOOLS'       )             GO TO 1
WRITE(NOUT,'(''0ERROR IN SUBROUTINE SIMSTA'')')
WRITE(NOUT,'('' RUN TYPE/SUBTYPE NOT KNOWN '',A)') CDRUN
CALL ABOR1('SUBROUTINE SIMSTA')
!*
!-----------------------------------------------------------------------

!        1.             PRINT STATISTICS OF SIM. OBS. PROCESSING
!                       ----------------------------------------

1 CONTINUE
WRITE(NOUT,'('' '')')
WRITE(NOUT,'('' ***** SIM. OBS. PROCESSING INFORMATION *****'')')
WRITE(NOUT,'('' '')')

!*          1.1         LOOP OVER SIM. OBS. TYPES SQ. NO.

ISUMT1 = 0
ISUMT2 = 0
DO JCOT = 1 , NMXOTP

!*          1.1.1       RECONVERT TEMPORARELY SQ. NO. TO CODES

  IOBTYP = 0
  ICDTYP = 0
  CALL CMOCTMAP('SQTOCODE',NOUT,IOBTYP,ICDTYP,JCOT,1)

!*          1.1.2       SUM UP FOR THIS OBS. TYPE

  ISUM1  = 0
  ISUM2  = 0
  DO JSUM = 1  , NMXOCT
    ISUM1 = ISUM1 + KCMSTA1(JSUM,JCOT)
    ISUM2 = ISUM2 + KCMSTA2(JSUM,JCOT)
  ENDDO

!*          1.1.3       UPDATE TOTOAL COUNTERS

  ISUMT1 = ISUMT1 + ISUM1
  ISUMT2 = ISUMT2 + ISUM2

!*          1.1.4       PRINT TITLE FOR THIS OBS. TYPE

  WRITE(NOUT,'('' *** SIM. OBS. TYPE: '',I3)') IOBTYP
  IF(CDRUN == 'MAKE CMA'.OR.CDRUN == 'TOOLS'       )    THEN
    WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUM1
    WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISUM2
  ENDIF

!*          1.2         LOOP OVER SIM. OBS. CODE TYPES SQ. NO.

  DO JCCT = 1 , NMXOCT

!*          1.2.1       CHECK IF OUT OF NO. OF DEFINED SUBTYPES

    IF((IOBTYP == NSYNOP.AND.JCCT > NSYNCT).OR.&
     &(IOBTYP == NAIREP.AND.JCCT > NAIRCT).OR.&
     &(IOBTYP == NSATOB.AND.JCCT > NSABCT).OR.&
     &(IOBTYP == NDRIBU.AND.JCCT > NDRICT).OR.&
     &(IOBTYP == NTEMP .AND.JCCT > NTEMCT).OR.&
     &(IOBTYP == NPILOT.AND.JCCT > NPILCT).OR.&
     &(IOBTYP == NSATEM.AND.JCCT > NSAMCT).OR.&
     &(IOBTYP == NPAOB .AND.JCCT > NPAOCT).OR.&
     &(IOBTYP == NSCATT.AND.JCCT > NSCACT).OR.&
     &(IOBTYP == NLIMB .AND.JCCT > NLIMBCT)    )  GO TO 160

!*          1.3         MAP SQ. NO. TO CODES

    IOBTYP = 0
    ICDTYP = 0
    CALL CMOCTMAP('SQTOCODE',NOUT,IOBTYP,ICDTYP,JCOT,JCCT)

!*          1.4         PRINT STATS.

    ISTA1   = KCMSTA1(JCCT,JCOT)
    ISTA2   = KCMSTA2(JCCT,JCOT)
    WRITE(NOUT,'(''     SIM. OBS. CODE TYPE: '',I3)') ICDTYP
    IF(CDRUN == 'MAKE CMA'.OR.CDRUN == 'TOOLS'       )    THEN
      WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISTA1
      WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISTA2
    ENDIF

!*          1.5         CLOSE CODE TYPES LOOP

  ENDDO

!*          1.6         CLOSE TYPES LOOP

  160 continue
ENDDO

!*          1.7         PRINT TOTALS

WRITE(NOUT,'('' *** SIM. OBS. PROCESSING TOTALS'')')
IF(CDRUN == 'MAKE CMA'.OR.CDRUN == 'TOOLS'       )    THEN
  WRITE(NOUT,'(''     NO. OF PROCESSED OBS.: '',I10)') ISUMT1
  WRITE(NOUT,'(''     NO. OF EXTRACTED OBS.: '',I10)') ISUMT2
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
END SUBROUTINE SIMSTA
