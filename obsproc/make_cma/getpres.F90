SUBROUTINE GETPRES(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KFLPOS,KSBPOS,&
                   &KN,PVALUES,KDIM1,KDIM2,&
                   &LDQC,LDBIAS,KOFFSET,&
                   &PPRES,KPFLG,KPRESCD,PGEORLP,KGRPFLG,&
                   &LDBIASCVT)

!**** SUBROUTINE GETPRES - GET PRESSURE(S) AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET PRESSURE AND ITS FLAG FROM BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETPRES(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PPRES,KPFLG,KPRESCD,PGEORLP,KRPGFLG,
!                     LDBIASCVT)
!     WHERE:
!            KBOBTYP  = BUFR OBS. TYPE
!            KBCDTYP  = BUFR CODE TYPE
!            KBOTSQNO = BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO = BUFR SUBTYPE SQ. NO.
!            KFLPOS   = FLAG POSITION ARRAY  
!            KSBPOS   = SUB. VALUES POSITION ARRAY  
!            KN       = BUFR REPORT SQ. NO.  
!            KBCDSQNO = BUFR CODE TYPE SQ. NO.
!            PVALUES  = EXPANDED VALUES
!            KDIM1    = DIMENSION 1
!            KDIM2    = DIMENSION 2
!            LDQC     = QC PRESENT
!            LDBIAS   = BIAS CORRECTION PRESENT
!            KOFFSET  = LOOKUP TABLE OFFSET
!            PPRES    = PRESSURE
!            KPFLG    = PRESSURE FLAG
!            KPRESCD  = PRESSURE CODE 
!            PGEORLP  = GEOPOTENTIAL/REFERENCE LEVEL PRESSURE
!            KGRPFLG  = GEOPOTENTIAL FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN

!        GETPRES IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE OBSERVED PRESSURE AND ITS FLAG ARE FOUND FROM BUFR REPORT.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        Z2PICAO  - CALCULATE PRESSURE FROM ICAO HEIGHT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBLATPOS ,NBLONPOS ,NBALTPOS ,NBMSLPOS ,&
            &NBREPPOS ,NBPREPOS ,NBRLPPOS ,NBHAIPOS
USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTSA ,NBLSSTAS ,&
            &NBOTSSUR ,NBSSSTD1 ,NBSSSTD2 ,NBSSSTD3 ,NBOTUPAS ,&
            &NBUSSTWP ,NBOTSATS ,NBOTAIRE ,NBOTSATO ,NBOTERS1 ,&
            &NBOTPAOB ,NBUSSTWPE
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RG       ,RTT      ,&
            &R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,&
            &RTWAT    ,RTICE    ,RMDI     ,EPSMAC
USE YOMNMCOD , ONLY : NPRESCD
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBCDSQNO
INTEGER(KIND=JPIM) :: KBCDTYP
INTEGER(KIND=JPIM) :: KBOBTYP
INTEGER(KIND=JPIM) :: KBOTSQNO
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KGRPFLG
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KOFFSET
INTEGER(KIND=JPIM) :: KPFLG
INTEGER(KIND=JPIM) :: KPRESCD

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDBIASCVT
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PGEORLP
REAL(KIND=JPRB) :: PPRES

REAL(KIND=JPRB) ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KFLPOS (KDIM1,KDIM2)    ,    KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IALT, IGEOP, IGFLG, IHT, IHTFLG, ILATP, ILONP,&
             &IPFLG, IPRES, IPRESCD, IPRMSL, IPRREP, IRPFLG, &
             &IRPRES, KBP, KVAL, KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLHIGHSY

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG, ZGEOP, ZHT, ZLAT, ZLON, ZPRES, ZRPRES






!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

IPRES   = NBPREPOS(KBCDSQNO,KBOTSQNO)
IF(IPRES /= NMDI)       THEN
  IPRES   = IPRES + KOFFSET
ELSE
  IF(KBOBTYP == NBOTAIRE)                              GO TO 99999
  IF(KBOBTYP == NBOTUPAS.AND.&
    &(KBCDTYP == NBUSSTWP  .OR.&
    & KBCDTYP == NBUSSTWPE      ))                     GO TO 99999
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPRES'')')
  WRITE(NOUT,'('' PRESSURE POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETPRES')
ENDIF

99999 CONTINUE
ZPRES   = RMDI
IPFLG   =   0
IPRESCD = NMDI

ZGEOP   = RMDI
IGFLG   =   0

ZRPRES  = RMDI
IRPFLG  =   0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

IF(KBOBTYP == NBOTLSUR)                THEN

!*          1.0          PRESET

  LLHIGHSY = .FALSE.
  IPRMSL = NBMSLPOS(KBCDSQNO,KBOTSQNO)
  IPRREP = NBREPPOS(KBCDSQNO         )
  IGEOP  = NBHAIPOS(KBCDSQNO,KBOTSQNO)
  IALT   = NBALTPOS(KBCDSQNO,KBOTSQNO)
  IF(KBCDTYP == NBLSSTSY.OR.&
   &KBCDTYP == NBLSSTSA.OR.&
   &KBCDTYP == NBLSSTAS    )            THEN
    IF(IPRMSL == NMDI)                     THEN
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPRES'')')
      WRITE(NOUT,'('' MSL PRESSURE POS. NOT DEFINED'')')
      WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
      WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
      CALL ABOR1('SUBROUTINE GETPRES')
    ENDIF
  ELSE
    LLHIGHSY = .TRUE.
    IF(IPRMSL == NMDI.AND.IGEOP  == NMDI     )                THEN
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPRES'')')
      WRITE(NOUT,'('' MSL PRESSURE/GEOPOTENTIAL POS.'','' NOT DEFINED'')')
      WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
      WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
      CALL ABOR1('SUBROUTINE GETPRES')
    ENDIF
  ENDIF

!*          1.1          LOW LEVEL SYNOP PRESSURE

  IF(.NOT.LLHIGHSY)          THEN
    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IPRES ,&
     &ZPRES ,IPFLG,LDBIASCVT)

!*          1.1.1        PRESSURE

    IF(ZPRES /= RMDI)           THEN
      IPRESCD = NPRESCD( 2)

!*          1.1.1.1      GET GEOPOTENTIAL

      CALL GETVLFL(KFLPOS,KSBPOS,&
       &KN,PVALUES,KDIM1,KDIM2,&
       &LDQC,LDBIAS,&
       &IALT  ,&
       &ZGEOP ,IGFLG,LDBIASCVT)
      IF(ZGEOP /= RMDI)           THEN
        ZGEOP   = ZGEOP * RG
      ENDIF

!*          1.1.2        MEAN SEA LEVEL PRESSURE

    ELSE
      IPRESCD = NPRESCD( 1)
      CALL GETVLFL(KFLPOS,KSBPOS,&
       &KN,PVALUES,KDIM1,KDIM2,&
       &LDQC,LDBIAS,&
       &IPRMSL,&
       &ZPRES ,IPFLG,LDBIASCVT)
      IF(ZPRES /= RMDI)           THEN
        ZGEOP   = 0.0_JPRB
        IGFLG   = 0
      ENDIF
    ENDIF

!*          1.2          HIGH LEVEL SYNOP PRESSURE

  ELSE
    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IPRES ,&
     &ZPRES ,IPFLG,LDBIASCVT)

!*          1.2.1        PRESSURE

    IF(ZPRES /= RMDI)           THEN
      IPRESCD = NPRESCD( 2)

!*          1.2.1.1      GET GEOPOTENTIAL

      CALL GETVLFL(KFLPOS,KSBPOS,&
       &KN,PVALUES,KDIM1,KDIM2,&
       &LDQC,LDBIAS,&
       &IALT  ,&
       &ZGEOP ,IGFLG,LDBIASCVT)
      IF(ZGEOP /= RMDI)           THEN
        ZGEOP   = ZGEOP * RG
      ENDIF

!*          1.2.2        REPORTED PRESSURE

    ELSE
      CALL GETVLFL(KFLPOS,KSBPOS,&
       &KN,PVALUES,KDIM1,KDIM2,&
       &LDQC,LDBIAS,&
       &IPRREP,&
       &ZPRES ,IPFLG,LDBIASCVT)
      IF(ZPRES /= RMDI)                    THEN

!*          1.2.2.0      GET GEOPOTENTIAL

        CALL GETVLFL(KFLPOS,KSBPOS,&
         &KN,PVALUES,KDIM1,KDIM2,&
         &LDQC,LDBIAS,&
         &IGEOP ,&
         &ZGEOP ,IGFLG,LDBIASCVT)

!*          1.2.2.1      100000

        IF(NINT(ZPRES) == 100000)             THEN
          IPRESCD = NPRESCD(11)

!*          1.2.2.2      90000

        ELSEIF(NINT(ZPRES) ==  90000)        THEN
          IPRESCD = NPRESCD(10)

!*          1.2.2.3      85000

        ELSEIF(NINT(ZPRES) ==  85000)        THEN
          IPRESCD = NPRESCD( 3)

!*          1.2.2.4      70000

        ELSEIF(NINT(ZPRES) ==  70000)        THEN
          IPRESCD = NPRESCD( 4)

!*          1.2.2.5      50000

        ELSEIF(NINT(ZPRES) ==  50000)        THEN
          IPRESCD = NPRESCD(12)

!*          1.2.2.6      92500

        ELSEIF(NINT(ZPRES) ==  92500)        THEN
          IPRESCD = NPRESCD(13)

!*          1.2.2.7      UNKNOWN PRESSURE

        ELSE
          WRITE(NOUT,'(''0GETPRES; WARNING '')')
          WRITE(NOUT,'('' UNKNOWN PRESSURE:'',F10.2)')ZPRES
          ILATP = NBLATPOS(KBCDSQNO,KBOTSQNO)
          ILONP = NBLONPOS(KBCDSQNO,KBOTSQNO)
          ZLAT  = PVALUES(ILATP,KN)
          ZLON  = PVALUES(ILONP,KN)
          WRITE(NOUT,'('' BUFR LAT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LON.:'',F10.2)') ZLON
        ENDIF

!*          1.2.3        REPORTED GEOPOTENTIAL

      ELSE

!*          1.2.3.0      GET GEOPOTENTIAL

        CALL GETVLFL(KFLPOS,KSBPOS,&
         &KN,PVALUES,KDIM1,KDIM2,&
         &LDQC,LDBIAS,&
         &IGEOP ,&
         &ZGEOP ,IGFLG,LDBIASCVT)
        IF(ZGEOP /= RMDI)                     THEN

!*          1.2.3.1      500

          IF(    NINT(ZGEOP) ==   NINT(500._JPRB*RG)) THEN
            IPRESCD = NPRESCD( 5)

!*          1.2.3.2      1000

          ELSEIF(NINT(ZGEOP) ==  NINT(1000._JPRB*RG)) THEN
            IPRESCD = NPRESCD( 6)

!*          1.2.3.3      2000

          ELSEIF(NINT(ZGEOP) ==  NINT(2000._JPRB*RG)) THEN
            IPRESCD = NPRESCD( 7)

!*          1.2.3.4      3000

          ELSEIF(NINT(ZGEOP) ==  NINT(3000._JPRB*RG)) THEN
            IPRESCD = NPRESCD( 8)

!*          1.2.3.5      4000

          ELSEIF(NINT(ZGEOP) ==  NINT(4000._JPRB*RG)) THEN
            IPRESCD = NPRESCD( 9)

!*          1.2.3.6      UNKNOWN GEOPOTENTIAL

          ELSE
            WRITE(NOUT,'(''0GETPRES; WARNING '')')
            WRITE(NOUT,'('' UNKNOWN GEOPOTENTIAL:'',F10.2)') ZGEOP
            ILATP = NBLATPOS(KBCDSQNO,KBOTSQNO)
            ILONP = NBLONPOS(KBCDSQNO,KBOTSQNO)
            ZLAT  = PVALUES(ILATP,KN)
            ZLON  = PVALUES(ILONP,KN)
            WRITE(NOUT,'('' BUFR LAT.:'',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LON.:'',F10.2)') ZLON
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDIF

!*          1.3         ASSIGN PRESSURE ETC.

  PPRES  = ZPRES
  KPFLG  = IPFLG
  KPRESCD= IPRESCD
  PGEORLP= ZGEOP
  KGRPFLG= IGFLG
!*
!-----------------------------------------------------------------------

!        2.             AIREPS
!                       ------

ELSEIF(KBOBTYP == NBOTAIRE)           THEN

!*          2.0          PRESET

  IHT     = NBHAIPOS(KBCDSQNO,KBOTSQNO)
  IF(IPRES == NMDI.AND.IHT == NMDI)           THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPRES'')')
    WRITE(NOUT,'('' PRESSURE/HEIGHT POS. NOT DEFINED'')')
    WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
    WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
    CALL ABOR1('SUBROUTINE GETPRES')
  ELSE
    IF(IHT /= NMDI)           THEN
      IHT     = IHT + KOFFSET
    ENDIF
  ENDIF

  ZHT    = RMDI
  IHTFLG =    0

!*          2.1          PRESSURE OR HEIGHT


!*          2.1.1        PRESSURE

  IF(IPRES /= NMDI)      THEN
    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IPRES ,&
     &ZPRES ,IPFLG,LDBIASCVT)

!*          2.1.2        OTHERWISE GET IT FROM H FIELD

  ELSE
    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IHT   ,&
     &ZHT   ,IHTFLG,LDBIASCVT)
    IF(ZHT /= RMDI)             THEN
      CALL Z2PICAO(ZHT,ZPRES)
      ZPRES = ZPRES*100._JPRB
      IPFLG = IHTFLG
    ENDIF
  ENDIF

!*          2.2         ASSIGN PRESSURE ETC.

  PPRES  = ZPRES
  KPFLG  = IPFLG
  KPRESCD= IPRESCD
  PGEORLP= ZGEOP
  KGRPFLG= IGFLG
!*
!-----------------------------------------------------------------------

!        3.             SATOBS
!                       ------

ELSEIF(KBOBTYP == NBOTSATO)               THEN

!*          3.1          PRESSURE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IPRES ,&
   &ZPRES ,IPFLG,LDBIASCVT)

!*          3.2         ASSIGN PRESSURE ETC.

  PPRES  = ZPRES
  KPFLG  = IPFLG
  KPRESCD= IPRESCD
  PGEORLP= ZGEOP
  KGRPFLG= IGFLG
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND.
!                       ---------------

ELSEIF(KBOBTYP == NBOTUPAS)               THEN
  IF(KBCDTYP == NBUSSTWP  .OR.&
    &KBCDTYP == NBUSSTWPE       ) GO TO 420

!*          4.1          TAKE PRESSURE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IPRES ,&
   &ZPRES ,IPFLG,LDBIASCVT)

!*          4.2         ASSIGN PRESSURE ETC.

  420 CONTINUE
  PPRES  = ZPRES
  KPFLG  = IPFLG
  KPRESCD= IPRESCD
  PGEORLP= ZGEOP
  KGRPFLG= IGFLG
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND.
!                       ----------------

ELSEIF(KBOBTYP == NBOTSATS)               THEN

!*          5.0          PRESET

  IRPRES  = NBRLPPOS(KBCDSQNO,KBOTSQNO)
  IF(IRPRES == NMDI)           THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPRES'')')
    WRITE(NOUT,'('' REF. LEVEL PRESSURE POS. NOT DEFINED'')')
    WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
    WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
    CALL ABOR1('SUBROUTINE GETPRES')
  ELSE
    IRPRES  = IRPRES + KOFFSET
  ENDIF

!*          5.1          TOP PRESSURE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IPRES ,&
   &ZPRES ,IPFLG,LDBIASCVT)

!*          5.2          REFERENCE LEVEL PRESSURE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IRPRES,&
   &ZRPRES,IRPFLG,LDBIASCVT)

!*          5.3          ASSIGN PRESSURE ETC.

  PPRES   = ZPRES
  KPFLG   = IPFLG
  PGEORLP = ZRPRES
  KGRPFLG = IRPFLG
  KPRESCD = IPRESCD
!*
!-----------------------------------------------------------------------

!        6.             SEA SURFACE
!                       -----------

ELSEIF(KBOBTYP == NBOTSSUR)               THEN

!*          6.0          ASSIGN PRESSURE CODE (IF NOT DRIBU)

  IF(KBCDTYP /= NBSSSTD1.OR.&
   &KBCDTYP /= NBSSSTD2.OR.&
   &KBCDTYP /= NBSSSTD3    )     THEN
    IPRESCD = NPRESCD( 1)
  ENDIF

!*          6.1          PRESSURE


!*          6.1.1        DRIBU CASE (LOOK FIRST FOR MSL AND
!                        IF MISSING THEN FOR PRESSURE)

  IF(KBCDTYP == NBSSSTD1.OR.&
   &KBCDTYP == NBSSSTD2.OR.&
   &KBCDTYP == NBSSSTD3    )     THEN
    IPRMSL = NBMSLPOS(KBCDSQNO,KBOTSQNO)
    IF(IPRMSL == NMDI)              THEN
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPRES'')')
      WRITE(NOUT,'('' MSL PRESSURE POS. NOT DEFINED'')')
      WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
      WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
      CALL ABOR1('SUBROUTINE GETPRES')
    ENDIF
    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IPRMSL,&
     &ZPRES ,IPFLG,LDBIASCVT)
    IF(ZPRES == RMDI)               THEN
      CALL GETVLFL(KFLPOS,KSBPOS,&
       &KN,PVALUES,KDIM1,KDIM2,&
       &LDQC,LDBIAS,&
       &IPRES ,&
       &ZPRES ,IPFLG,LDBIASCVT)
    ENDIF

!*          6.1.2        NON-DRIBU CASE

  ELSE
    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IPRES ,&
     &ZPRES ,IPFLG,LDBIASCVT)
  ENDIF

!*          6.2          ASSIGN PRESSURE ETC.

  PPRES   = ZPRES
  KPFLG   = IPFLG
  KPRESCD = IPRESCD
  PGEORLP = ZGEOP
  KGRPFLG = IGFLG
!*
!-----------------------------------------------------------------------

!        7.             PAOB
!                       ----

ELSEIF(KBOBTYP == NBOTPAOB)               THEN

!*          7.1         PRESSURE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IPRES ,&
   &ZPRES ,IPFLG,LDBIASCVT)

!*          7.2         ASSIGN PRESSURE ETC.

  PPRES  = ZPRES
  KPFLG  = IPFLG
  KPRESCD= IPRESCD
  PGEORLP  = ZGEOP
  KGRPFLG  = IGFLG
!*
!-----------------------------------------------------------------------

!        8.             SCATTEROMETAR
!                       -------------

ELSEIF(KBOBTYP == NBOTERS1)               THEN
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETPRES'')')
  WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
  CALL ABOR1('SUBROUTINE GETPRES')
ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

RETURN
END SUBROUTINE GETPRES
