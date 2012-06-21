#ifdef RS6K
! compiler bug on RS6000
@PROCESS NOOPTIMIZE
#endif
SUBROUTINE RSTBIASC(KN,LDDONEBC,CDSTID,KMONTH,KDAY,KHOUR,PLAT,PLON,KTYPESOND,&
                    &KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                    &KFLPOS,KSBPOS,&
                    &PVALUES,KDIM1,KDIM2,&
                    &KBENTRYP,PBIASC,LDBIASD)

!**** SUBROUTINE RSTBIASC - R/S TEMPERATURE BIAS CORRECTION (MASTER)

!        D. VASILJEVIC     ECMWF     26/04/99

!     PURPOSE
!     -------

!        TEMPERATUE BIAS CORRECTION OF TEMP

!**   INTERFACE
!     ---------

!        CALL RSTBIASC(KN,
!                      KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                      KFLPOS,KSBPOS,
!                      PVALUES,KDIM1,KDIM2)
!     WHERE:
!            KN      = BUFR REPORT NO.
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR SUB-TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO= BUFR SUB-TYPE SQ. NO.
!            KCOTSQNO= CMA OBS. TYPE SQ. NO.
!            KFLPOS  = BUFR FLAG POSITIONS
!            KSBPOS  = BUFR SUBSTITUTION VALUES POSITIONS
!            PVALUES = EXPANDED VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2

!        RSTBIASC IS CALLED BY SUBROUTINE LANTEIN

!     METHOD
!     ------

!        THE CMA LAND TEMP RECORD IS BUILT UP FROM THE EXPANDED
!     BUFR ARRAYS.

!     EXTERNALS
!     ---------

!        GETPRES  - GET OBSERVED PRESSURE
!        GETTEMP  - GET OBSERVED TEMPERATURE
!        HATBIASC - BIAS CORRECTION HAT ROUTINE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBUFRLN  ,NBDRFPOS ,NBPREPOS,NBTEMPOS
USE YOMCMA   , ONLY : NMXNVO
USE YOMNUMC  , ONLY : NMDI     ,RMDI     ,RDWMLIM ,RUPMLIM
USE YOMIOD   , ONLY : NOUT


!-----------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBCDSQNO
INTEGER(KIND=JPIM) :: KBCDTYP
INTEGER(KIND=JPIM) :: KBOBTYP
INTEGER(KIND=JPIM) :: KBOTSQNO
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KMONTH
INTEGER(KIND=JPIM) :: KDAY
INTEGER(KIND=JPIM) :: KHOUR
INTEGER(KIND=JPIM) :: KTYPESOND
INTEGER(KIND=JPIM) :: KN

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PLAT
REAL(KIND=JPRB) :: PLON

CHARACTER*(*) CDSTID

!-----------------------------------------------------------------------

LOGICAL LDDONEBC, LDBIASD(NMXNVO)

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::&
 &PVALUES  (KDIM1,KDIM2)&

 &,ZBIASCP (NMXNVO     ) , ZBIASCTO(NMXNVO     ) , ZBIASCTB(NMXNVO)&
 &,PBIASC  (NMXNVO     )

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: KFLPOS  (KDIM1,KDIM2) , KSBPOS (KDIM1,KDIM2) , KBENTRYP(NMXNVO)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IBODP, IDAY, IDELRPF, IGAUXFLG, IHOUR, ILEVELS, ILIM, &
             &ILVLNI, IMONTH, INOLEVS, IOFFSET, IPFLG, IPRES, &
             &IPRESCD, IPRESS, ITEMFLG, ITYPESOND, &
             &JBODR, JLEV, JSLEV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLBIAS, LLBIASCPT, LLBIASCTT, LLQC

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLSTID

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: ZDUMMY, ZGEOPAUX, ZLAT, ZLON, ZPRES, ZTEMP

!-----------------------------------------------------------------------

!*

!        0.             PRESET
!                       ------

INOLEVS = 0

!*          6.1.0       PREPARE

DO JSLEV = 1 , NMXNVO
  LDBIASD (JSLEV) = .FALSE.
  KBENTRYP(JSLEV) = NMDI
  ZBIASCP (JSLEV) = RMDI
  ZBIASCTO(JSLEV) = RMDI
  ZBIASCTB(JSLEV) = RMDI
  PBIASC  (JSLEV) = RMDI
ENDDO
!*
!-----------------------------------------------------------------------

!        1.             GENERAL OBSERVATION INFO.
!                       -------------------------
!                       EXTRACTION FROM BUFR REPORT
!                       ---------------------------


!*          1.1         GET OBS. PARAMETERS FROM BUFR "HEADER"

ZLAT      = PLAT
ZLON      = PLON
IMONTH    = KMONTH
IDAY      = KDAY
IHOUR     = KHOUR
CLSTID    = CDSTID
ITYPESOND = KTYPESOND
!*
!-----------------------------------------------------------------------

!        2.             TEMPERATURE EXTRACTION FORM BUFR REPORT
!                       ---------------------------------------


!*          2.0         LOOP OVER LEVELS


!*          2.0.1       FIND OUT:
!                       1. DELAYED REPLICTION FACTOR
!                       2. HOW MANY LEVELS
!                       3. NO. OF ELEMENTS PER LEVEL

IDELRPF = NBDRFPOS(KBCDSQNO,KBOTSQNO)

ILEVELS = 0
IF(.NOT.(PVALUES(IDELRPF,KN) >= RDWMLIM.AND.&
         &PVALUES(IDELRPF,KN) <= RUPMLIM     ))  THEN
  ILEVELS = NINT(PVALUES(IDELRPF,KN))
ENDIF

ILIM    = NBUFRLN (KBCDSQNO,KBOTSQNO)
ILVLNI  = ILIM - IDELRPF
IPRESS  = NBPREPOS(KBCDSQNO,KBOTSQNO)

!*          2.0.2       START THE LOOP OVER LEVELS

DO JLEV = 1 , ILEVELS
  IOFFSET = (JLEV-1)*ILVLNI
  IPRES   = IPRESS + IOFFSET

!*          2.1         PRESSURE AND ITS FLAG

  ZPRES     = RMDI
  IPFLG     = 0
  IPRESCD   = NMDI
  ZGEOPAUX  = RMDI
  IGAUXFLG  = 0
  LLBIASCPT = .FALSE.
  CALL GETPRES(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LLQC,LLBIAS,IOFFSET,&
   &ZPRES,IPFLG,IPRESCD,ZGEOPAUX,IGAUXFLG,LLBIASCPT)

!*          2.2         AIR TEMPERATURE AND ITS FLAG

  ZTEMP     = RMDI
  ITEMFLG   = 0
  LLBIASCTT = .FALSE.
  CALL GETTEMP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LLQC,LLBIAS,IOFFSET,ZTEMP,ITEMFLG,LLBIASCTT)
!*
!-----------------------------------------------------------------------

!        3.             PREPARE FOR BIAS CORRECTION
!                       ---------------------------


!*          3.0         CHECK NO. OF LEVELS

  IF(INOLEVS+1 > NMXNVO)       THEN
    WRITE(NOUT,'(''0WARNING IN SUBROUTINE RSTBIASC'')')
    WRITE(NOUT,'('' NO. OF LEVELS TOO HIGH'')')
    WRITE(NOUT,'('' EXTRACTION STOPPED'')')
    WRITE(NOUT,'('' BUFR LATIT.:'',F10.2)') ZLAT
    WRITE(NOUT,'('' BUFR LONGI.:'',F10.2)') ZLON
    GO TO 5
  ELSE
    INOLEVS = INOLEVS + 1
  ENDIF

!*          3.1         CHECK IF PRESSURE/TEMPERATURE PRESENT

  IF(ZPRES == RMDI.OR.ZTEMP == RMDI)               THEN
    GO TO 320
  ELSE
    KBENTRYP(INOLEVS) = NBTEMPOS(KBCDSQNO,KBOTSQNO) + IOFFSET
    ZBIASCP (INOLEVS) = ZPRES
    ZBIASCTO(INOLEVS) = ZTEMP
  ENDIF
    
!*          3.2         CLOSE THE LOOP

  320 CONTINUE
ENDDO
!*
!-----------------------------------------------------------------------

!        4.             BIAS CORRECTION
!                       ---------------


!*          4.1         TEMPERATURE (VIA MET. OPS. INTERFACE)

LDDONEBC = .FALSE.
CALL HATBIASC('TEMPR',&
 &LDDONEBC,INOLEVS,ZBIASCP,ZBIASCTO,ZBIASCTB,PBIASC,&
 &CLSTID,IMONTH,IDAY,IHOUR,ZLAT,ZLON,ITYPESOND,&
 &ZDUMMY,ZDUMMY,&
 &NMDI,RMDI)

!*          4.2         SPREAD BIAS CORRECTED VALUES BACK

IF(LDDONEBC) THEN
  DO JBODR = 1 , INOLEVS
    IBODP = KBENTRYP(JBODR)
    IF(ZBIASCTB(JBODR) /= RMDI .AND. PBIASC(JBODR) /= RMDI)     THEN
      LDBIASD(JBODR   ) = .TRUE.
      PVALUES(IBODP,KN) = ZBIASCTB(JBODR)
    ENDIF
  ENDDO
ENDIF
!*
!-----------------------------------------------------------------------

!        5.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

5 CONTINUE
!*
!-----------------------------------------------------------------------

!        6.             RETURN
!                       ------

RETURN
END SUBROUTINE RSTBIASC
