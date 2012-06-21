SUBROUTINE GEOSRIN (KN,&
                    &KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                    &KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,&
                    &KFLPOS,KSBPOS,KLIM,&
                    &PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,&
                    &LDMESAGE,LDTAKEN,&
                    &PREPORT,KREPORT,KREPLEN,KREPSQN,&
                    &PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,&
                    &PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,&
                                                     &KBODYETL )

!**** SUBROUTINE GEOSRIN  - PROCESS INPUT GEOS RADIANCES

!        D. VASILJEVIC     ECMWF     19/03/99
!        R. Munro - copied from RAD1CIN 06/05/99

!     PURPOSE
!     -------

!        PROCESS INPUT GEOS RADIANCES   

!**   INTERFACE
!     ---------

!        CALL GEOSRIN (KN,
!                      KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                      KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
!                      KFLPOS,KSBPOS,KLIM,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
!                      LDMESAGE,LDTAKEN,
!                      PREPORT,KREPORT,KREPLEN,KREPSQN,
!                      PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
!                      PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
!                                                        KBODYETL )
!     WHERE:
!            KN      = BUFR REPORT NO.
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR SUB-TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO= BUFR SUB-TYPE SQ. NO.
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            KCOTSQNO= CMA OBS. TYPE SQ. NO.
!            KCCDSQNO= CMA CODE TYPE SQ. NO.
!            KFLPOS  = BUFR FLAG POSITIONS
!            KSBPOS  = BUFR SUBSTITUTION VALUES POSITIONS
!            KLIM    = REPORT'S LENGTH
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  = EXPANDED CHARACTER VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            LDMESAGE= OUTPUT MESSAGE SWITCH
!            LDTAKEN = BUFR REPORT TAKEN (CMA REPORT CREATED) SWITCH
!            PREPORT = CMA REPORT
!            KREPORT = CMA REPORT
!            KREPLEN = CMA REPORT LENGTH
!            KREPSQN = CMA REPORT SEQUENCE NO.
!            PHEADER = CMA REPORT HEADER
!            KHEADER = CMA REPORT HEADER
!            KHEADERL= CMA HEADER LENGTH
!            KHEADFL = CMA HEADER FIXED PART LENGTH
!            KHEADOL = CMA HEADER OPTIONAL PART LENGTH
!            PBODYE  = CMA REPORT BODY ENTRY
!            KBODYE  = CMA REPORT BODY ENTRY
!            KBODYEL = CMA BODY ENTRY LENGTH
!            KBODYEFL= CMA BODY ENTRY FIXED PART LENGTH
!            KBODYERL= CMA BODY ENTRY RUN DEPAENDENT PART LENGTH
!            KBODYETL= CMA BODY ENTRY TYPE DEPAENDENT PART LENGTH

!        GEOSRIN IS CALLED BY SUBROUTINE OBSCREEN

!     METHOD
!     ------

!        THE CMA GEOS RADIANCES RECORD IS BUILT UP FROM THE
!     EXPANDED BUFR ARRAYS.


!     EXTERNALS
!     ---------

!        REPSEL   - REPORT SELECTION
!        CHAR2INT - STORE CHARACTER INTO INTEGER
!        RDBRFLG  - GET/CONVERT RDB BUFR REPORT FLAGS TO CMA ONES
!        GETREPP  - GET/CONVERT RDB BUFR REPORT PARAMETERS
!        GETPRES  - GET OBSERVED PRESSURE
!        GETTEMP  - GET OBSERVED TEMPERATURE
!        GETPWC   - GET OBSERVED PWC
!        GETGRADI - GET OBSERVED RADIANCE
!        GETHEAD  - GET CMA OBS. HEADER OPENED-UP
!        OBSCHAR  - CREATE CMA OBS. CHARACTERISTICS WORD
!        OBINSSP  - CREATE CMA OBS. INSTRUMENT SPEC. WORD
!        OBSDTTM  - FORM CMA OBS. SYNOPTIC DATE/TIME AND EXACT TIME
!        OBSFLG   - FORM CMA OBS. (REPORT) FLAG WORD
!        FILFHDR  - FILL FIXED PART OF THE CMA HEADER
!        RAD1COHD - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        GEOSBE   - CREATE A CMA GEOS RADIANCES BODY ENTRY

!     MODIFICATIONS
!     -------------
!     28/8/2001 Christina Kopken, stc : input of percent of clear pixels
!                  within CSR quadrant. 
!    31/10/2001 Christina Kopken, stc : introduction of sensor=21 for
!                  goes CSR data 
!    20/05/2001 Christina Kopken, stc : goes CSR reset sensor=22 
!                  corresponding to RTTOV7 setting
!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NPELEM   ,NBPREPOS ,NBCHUPOS ,NBDPTPOS ,&
            &NBTOVTSP ,NBTONOVS ,NBTOVTSL ,NBTPTPOS ,NBRPTPOS ,&
            &NBVTEPOS ,NBTOPWSP ,NBTONOWS ,NBTOPWSL ,NBTPWPOS ,&
            &NBRPWPOS ,NBPWPOS  ,NBTORASP ,NBTONORS ,NBTORASL,&
            &NBEBTPOS
USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RG       ,RTT      ,&
            &R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,&
            &RTWAT    ,RTICE    ,RRD      ,RMDI     ,RUPMLIM  ,&
            &RDWMLIM  ,EPSMAC   ,RNLATLIM ,RSLATLIM ,RWLONLIM ,&
            &RELONLIM
USE YOMNMCOD , ONLY : NPRESVC  ,NTOVCVC
USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,&
            &NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,&
            &NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,&
            &NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,&
            &NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,&
            &NCMRST   ,NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,&
            &NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,&
            &NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,&
            &NCMTLA   ,NCMTLO   ,NCMREV2
USE YOMMKCMA , ONLY : NMKCMVSE ,NBUFRVSE
USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
USE YOMLVLY  , ONLY : LOBTHLAY ,LOBPWLAY ,NOTHLAY  ,NOPWLAY  ,&
            &TTHLAY   ,BTHLAY   ,TPWLAY   ,BPWLAY
USE YOMSTRE  , ONLY : RCLEAR   ,RPCLOU   ,RCLOUD   ,NCLEAR   ,&
            &NPCLOU   ,NCLOUD
USE YOMIOD   , ONLY : NOUT

!-----------------------------------------------------------------------

IMPLICIT NONE

!-----------------------------------------------------------------------
! Positions for clear information hardcoded here for ease (instead of 
! in common COMBUFR, defined in setbsato.F90), since modifications in 
! make_cma are outdated by end of year 2001 anyway.
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER ::   &
  NBCLSPOS=24     , &! start of percent clear/cloudy section in BUFR
  NBTOCLSL=5      , &! number of lines per radiance/channel
  NBCLPOS =4         ! position of percent clear info within those lines

!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBCDSQNO
INTEGER(KIND=JPIM) :: KBCDTYP
INTEGER(KIND=JPIM) :: KBOBTYP
INTEGER(KIND=JPIM) :: KBODYEFL
INTEGER(KIND=JPIM) :: KBODYEL
INTEGER(KIND=JPIM) :: KBODYERL
INTEGER(KIND=JPIM) :: KBODYETL
INTEGER(KIND=JPIM) :: KBOTSQNO
INTEGER(KIND=JPIM) :: KCCDSQNO
INTEGER(KIND=JPIM) :: KCCDTYP
INTEGER(KIND=JPIM) :: KCOBSQNO
INTEGER(KIND=JPIM) :: KCOBTYP
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KHEADERL
INTEGER(KIND=JPIM) :: KHEADFL
INTEGER(KIND=JPIM) :: KHEADOL
INTEGER(KIND=JPIM) :: KLIM
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KREPLEN
INTEGER(KIND=JPIM) :: KREPSQN

!     DUMMY LOGICAL SCALARS
LOGICAL LDMESAGE
LOGICAL LDTAKEN

CHARACTER*(*)CDNAMES(NPELEM)

!-----------------------------------------------------------------------

CHARACTER*(*)CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: PVALUES(KDIM1,KDIM2) , PREPORT(NMXCRL) ,&
         &PHEADER(NMXHEL)      , PBODYE(NMXBEL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: KREPORT(NMXCRL),KHEADER(NMXHEL),KBODYE(NMXBEL),&
            &KFLPOS (KDIM1,KDIM2),&
            &KSBPOS(KDIM1,KDIM2),ISTIDST(8)

! LOCAL INTEGER ARRAYS
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:,:) :: KSDPOS

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IAIRFP, IALFLG, IDATEV2, IDAY, IDTFLG, IEV2WR,&
             &IFOV, IHOUR, ILNFLG, ILTFLG, IMIN, IMONTH, &
             &INOBDYE, INSSPEC, INSTYP, IOBCHAR, &
             &IOBDATE, IOBSFL, IOBTIME, IOFFSET, IRADFLG, &
             &ICLEAR , &
             &IREPEV2, IREPILE, IREPLEN, IRETTYP, ISAB, &
             &ISAZ, ISCHAN, ISCL, ISDPT, ISEC, ISINS, ISOB, &
             &ISOZ, ISSI, ISTH, ISTID, ITMFLG, ITMO100, &
             &IVERFL, IVFLG, IVNM, IYEAR, JRADS, KBP, KVAL, &
             &KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLBIAS, LLBIASCRT, LLQC, LLSD, LLREMOVE

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLSTID

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: ZALT, ZFOV, ZLAT, ZLATCM, ZLEFTTM, ZLON, ZLONCM, &
          &ZRAD, ZSD, ZRADFERR, ZRADOERR, ZRADRERR, ZRADPERR, &
          &ZCLEAR, ZPRESSRL ,&
          &ZRIGHTM, ZSAB, ZSAZ, ZSCL, ZSOB, ZSOZ, ZSSI, ZSTH, &
          &ZTIMDIF, ZVERCO, ZWEIGHT, PCONF, PDD, PFF, PTARG  

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

!*
!-----------------------------------------------------------------------

!        1.             GENERAL OBSERVATION INFO.
!                       -------------------------
!                       EXTRACTION FROM BUFR REPORT
!                       ---------------------------

ALLOCATE(KSDPOS(KDIM1,KDIM2))

!*          1.1         GET OBS. PARAMETERS FROM BUFR "HEADER"

ZLAT   = RMDI
ZLON   = RMDI
IYEAR  = NMDI
IMONTH = NMDI
IDAY   = NMDI
IHOUR  = NMDI
IMIN   = NMDI
ISEC   = NMDI
CLSTID = '        '
ISTID  = 0
CALL GETREPP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
             &KN,&
             &PVALUES,CDVALS,KDIM1,KDIM2,&
             &IYEAR,IMONTH,IDAY,IHOUR,IMIN,ISEC,CLSTID,ISTID,&
             &ZLAT,ZLON,ZALT)

!*          1.1.1       CHECK IF POSITION PRESENT/WITHIN LIMITS

IF(ZLAT   == RMDI.OR.ZLON   == RMDI    )                 THEN
  WRITE(NOUT,'(''0GEOSRIN ; LAT. OR LON. MISSING,'',&
   &'' HENCE REPORT NOT CREATED'')')

  LDMESAGE = .TRUE.
  GO TO 8
ENDIF

IF(ZLAT > RNLATLIM.OR.ZLAT < RSLATLIM    )               THEN
  WRITE(NOUT,'(''0GEOSRIN ; LAT. VALUE OUT OF RANGE;'',&
   &'' HENCE REPORT NOT CREATED'')')
  WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
  WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
  LDMESAGE = .TRUE.
  GO TO 8
ENDIF

IF(ZLON < RWLONLIM.OR.ZLON > RELONLIM    )               THEN
  WRITE(NOUT,'(''0GEOSRIN ; LON. VALUE OUT OF RANGE:'',&
   &'' HENCE REPORT NOT CREATED'')')
  WRITE(NOUT,'('' W. LON. LIM.: '',F10.2)') RWLONLIM
  WRITE(NOUT,'('' E. LON. LIM.: '',F10.2)') RELONLIM
  LDMESAGE = .TRUE.
  GO TO 8
ENDIF

!*          1.1.2       CHECK IF DATE/TIME PRESENT AND WITHIN LIMITS

IF(IYEAR  == NMDI.OR.&
   &IMONTH == NMDI.OR.&
   &IDAY   == NMDI.OR.&
   &IHOUR  == NMDI.OR.&
   &IMIN   == NMDI    )                 THEN
  WRITE(NOUT,'(''0GEOSRIN ; DATE OR TIME MISSING,'',&
   &'' HENCE REPORT NOT CREATED'')')
  WRITE(NOUT,'('' BUFR YEAR   : '',I10)')   IYEAR
  WRITE(NOUT,'('' BUFR MONTH  : '',I10)')   IMONTH
  WRITE(NOUT,'('' BUFR DAY    : '',I10)')   IDAY
  WRITE(NOUT,'('' BUFR HOUR   : '',I10)')   IHOUR
  WRITE(NOUT,'('' BUFR MINUTE : '',I10)')   IMIN
  WRITE(NOUT,'('' BUFR SECONDE: '',I10)')   ISEC
  LDMESAGE = .TRUE.
  GO TO 8
ENDIF

!*          1.1.3       CHECK IF OBS. WANTED

LLREMOVE = .FALSE.
CALL REPSEL(LLREMOVE,KCOBTYP,KCCDTYP,ZLAT,ZLON)
IF(LLREMOVE)                                     GO TO 8

!*          1.1.4       SYNOPTIC DATE/TIME AND EXACT TIME

IOBDATE = 0
IOBTIME = 0
CALL OBSDTTM(IYEAR,IMONTH,IDAY,IHOUR,IMIN,ISEC,IOBDATE,IOBTIME)

!*          1.1.5       TIME DIFFERENCE; IF 3D VAR CHECK IF TIME
!                       DIFFERENCE WITHIN DATA TIME WINDOW

ITMO100 = IOBTIME / 100
ZTIMDIF = 0.0_JPRB
CALL TIMDIF(IOBDATE,ITMO100,ZTIMDIF)

ZLEFTTM = REAL(NTBMAR,JPRB)
ZRIGHTM = REAL(NTFMAR,JPRB)
IF(ZTIMDIF < ZLEFTTM.OR.ZTIMDIF > ZRIGHTM    )      THEN
  WRITE(NOUT,'(''0GEOSRIN ; TIME OUT OF RANGE;'',&
   &'' HENCE REPORT NOT CREATED'')')
  WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
  LDMESAGE = .TRUE.
  GO TO 8
ENDIF

!*          1.1.6       CONVERT STATION ID.

CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          GET PARAMETERS TO PASS INTO CMA

!*          1.1.7       SATELLITE SENSOR INDICATOR
! if other series should be added, test on CLSTID(7:7) as well
! goes-8 : CLSTID='     252' -> CLSTID(6:6)=2 => goes
! meto-7 : CLSTID='     054' -> CLSTID(6:6)=0 => meteosat
IF ( CLSTID(6:6) == "0" ) THEN
   ZSSI   = 20.0      ! sensor meteosat MVIRI
ELSEIF ( CLSTID(6:6) == "2" ) THEN
   ZSSI   = 22.0      ! sensor goes imager
ELSE
  WRITE(NOUT,'(''0GEOSRIN ; unknown sat-id, REPORT NOT CREATED'',a8,a2)') &
               CLSTID,CLSTID(6:6) 
  LDMESAGE = .TRUE.
  GO TO 8
ENDIF

!*          1.1.8       SCAN LINE NUMBER             

ZSCL   = RMDI

!*          1.1.9.1     FIELD OF VIEW NUMBER

ZFOV    = RMDI

!*          1.1.9.2     STATION HEIGHT                

ISTH    = 15
ZSTH    = RMDI
IF(.NOT.(PVALUES(ISTH              ,KN) >= RDWMLIM.AND.&
         &PVALUES(ISTH              ,KN) <= RUPMLIM     )) THEN
  ZSTH  =   PVALUES(ISTH              ,KN)
ENDIF

!*          1.1.9.3     SATELLITE ZENITH ANGLE 

ISAZ    = 14
ZSAZ    = RMDI
IF(.NOT.(PVALUES(ISAZ              ,KN) >= RDWMLIM.AND.&
         &PVALUES(ISAZ              ,KN) <= RUPMLIM     )) THEN
  ZSAZ  =   PVALUES(ISAZ              ,KN)
ENDIF

!*          1.1.9.4     SATELLITE BEARING

ZSAB    = RMDI

!*          1.1.9.5     SOLAR ZENITH         

ZSOZ    = RMDI

!*          1.1.9.6     SOLAR BEARING        

ZSOB    = RMDI


!*          1.2         SEE IF QC AND MAP FLAG POSITIONS

LLQC   = .FALSE.
LLSD   = .TRUE.
LLBIAS = .FALSE.
CALL GEOSAMAP(LLQC,LLSD,LLBIAS,KFLPOS,KSDPOS,&
             &KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,&
             &KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.1       QC IS EXPECTED FOR GEOS RADIANCES

IF(.NOT.LLQC)        THEN
  WRITE(NOUT,'(''0GEOSRIN ; QC NOT PRESENT, BUT EXPECTED;'',&
   &'' HENCE REPORT NOT CREATED'')')
  LDMESAGE = .TRUE.
  GO TO 8
ENDIF

!*          1.2.2       BIAS CORRECTION (SUB. VALUES) MAY BE PRESENT

IF(LLBIAS)           THEN
  WRITE(NOUT,'(''0GEOSRIN ; BIAS CORR. (SUB. VAL.) PRESENT,'',&
   &'' BUT NOT EXPECTED;'',&
   &'' HENCE REPORT NOT CREATED'')')
  LDMESAGE = .TRUE.
  GO TO 8
ENDIF

!*          1.3         REPORT FLAGS (ON LAT/LONG/DATE/TIME/ALT)

IDTFLG = 0
ITMFLG = 0
ILTFLG = 0
ILNFLG = 0
IALFLG = 0
CALL RDBRFLG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,&
             &KN,PVALUES,KDIM1,KDIM2,&
             &LLQC,LLBIAS,IDTFLG,ITMFLG,ILTFLG,ILNFLG,IALFLG  )
!*
!-----------------------------------------------------------------------

!        2.             CMA OBSERVATION HEADER
!                       ----------------------


!*          2.0         STATISTICS

!     KREPSQN = KREPSQN + 1

!*          2.1         GET THE REPORT'S HEADER WITH DEFAULT VALUES

CALL GETHEAD(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,&
             &KHEADER,PHEADER,KHEADFL,KHEADOL,KHEADERL)

!*          2.2         DEFINE FIXED HEADER PART PARAMETERS
!                       (AS FAR AS POSSIBLE)


!*          2.2.1       SET OBSERVATION CHARACTERISTICS
!                       (OBSERVATION CODE TYPE)

IOBCHAR = 0
CALL OBSCHAR('CODE TYP',KCOBTYP,KCCDTYP,ZLAT,ZLON,IOBCHAR,KCCDTYP)

!*          2.2.2       SET OBSERVATION CHARACTERISTICS
!                       (INSTRUMENT TYPE)


!*          2.2.2.1     SET INSTRUMENT SPECIFICATION AND FIND OUT
!                       INSTRUMENT TYPE

INSSPEC = 0
INSTYP  = 0
IAIRFP  = NMDI
ISINS   = NMDI
CALL OBINSSP(ZLAT,ZLON,&
             &KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,&
             &KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
             &ISTID,IAIRFP,ISCHAN,ISINS,ISDPT,&
             &INSSPEC,INSTYP)

!*          2.2.2.2     SET INSTRUMENT TYPE IN OBSERVATION
!                       CHARACTERISTICS 

CALL OBSCHAR('INST TYP',KCOBTYP,KCCDTYP,ZLAT,ZLON,IOBCHAR,INSTYP)

!*          2.2.2.3     FIND/SET RETRIVEL TYPE
!                       (IT SHOULD BE DATA PROCESING TECHNIQUE)

IRETTYP  = 0
CALL OBSCHAR('RETR TYP',KCOBTYP,KCCDTYP,ZLAT,ZLON,IOBCHAR,IRETTYP)

!*          2.2.3       SET REPORT'S (RDB) FLAGS

IOBSFL = 0
CALL OBSFLG(ILTFLG,ILNFLG,IDTFLG,ITMFLG,IALFLG,&
            &IOBSFL                             )

!*          2.2.4       LAT/LON CONVERTION TO RADIANCE

ZLATCM = ZLAT * RADIANS
ZLONCM = ZLON * RADIANS

!*          2.3         FILL UP FIXED HEADER PART WITH AVAILABLE
!                       INFORMATIONS

CALL FILFHDR(KHEADER          ,PHEADER          ,KHEADERL        ,&
             &KHEADER(NCMRLN  ),KHEADER(NCMIRLN ),&
             &KHEADER(NCMHLN  ),KHEADER(NCMIHLN ),&
             &KHEADER(NCMHFLN ),KHEADER(NCMFHILN),&
             &KHEADER(NCMFHCLN),KHEADER(NCMOHILN),&
             &KHEADER(NCMBLN  ),KHEADER(NCMBILN ),&
             &KHEADER(NCMBFL  ),KHEADER(NCMBFIL ),&
             &KHEADER(NCMBRL  ),KHEADER(NCMBRIL ),&
             &KHEADER(NCMBTL  ),KHEADER(NCMBTIL ),&
             &KREPSQN          ,KCOBTYP          ,IOBCHAR         ,&
             &ZLATCM           ,ZLONCM           ,ZALT            ,&
             &IOBDATE          ,IOBTIME          ,&
             &ISTIDST(       1),ISTIDST(       2),ISTIDST(      3),&
             &ISTIDST(       4),ISTIDST(       5),ISTIDST(      6),&
             &ISTIDST(       7),ISTIDST(       8),&
             &KHEADER(NCMNLV  ),&
             &IOBSFL           ,KHEADER(NCMRST  ),KHEADER(NCMREV1),&
             &PHEADER(NCMMOR  ),&
             &KHEADER(NCMBOX  ),&
             &PHEADER(NCMTLA  ),PHEADER(NCMTLO  )                 )

!*          2.4         DEFINE OPTIONAL PART HEADER PARAMETERS
!                       (AS FAR AS POSSIBLE)


!*          2.4.1       OPTIONAL INFO. IS INSTRUMENT SPECIFICATION
!                       (ALREADY FOUND)


!*          2.5         FILL UP OPTIONAL HEADER PART

IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
IREPEV2 = KHEADER(IEV2WR )
CALL RAD1COHD(KCOBTYP ,KCCDTYP,KCOBSQNO,KCCDSQNO,&
              &KHEADER ,PHEADER,KHEADERL,&
              &INSSPEC ,IREPEV2,&
              &ZSSI    ,ZSCL   ,ZFOV    ,ZSTH    ,ZSAZ   ,&
              &ZSAB    ,ZSOZ   ,ZSOB  )

!*          2.6         STORE HEADER INTO THE REPORT'S ARRAY

IREPLEN = KHEADERL
CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          2.7         PRE SET BODY PARAMETERS

INOBDYE = 0
!*
!-----------------------------------------------------------------------

!        5.             RADIANCES AND THEIR FLAGS EXTRACTION FROM BUFR
!                       ----------------------------------------------
!                       REPORT AND CMA BODY CREATION
!                       ----------------------------

ZWEIGHT = 1.0_JPRB

!*          5.0         CHECK IF BUFR RADIANCES SECTION DEFINED

IF(NBTORASP(KBCDSQNO,KBOTSQNO) == NMDI.OR.&
   &NBTONORS(KBCDSQNO,KBOTSQNO) == NMDI.OR.&
   &NBTORASL(KBCDSQNO,KBOTSQNO) == NMDI) THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GEOSRIN '')')
  WRITE(NOUT,'('' RADIANCES SECTION NOT DEFINED:'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
  WRITE(NOUT,'('' NBTORASP      :'',I10)')NBTORASP(KBCDSQNO,KBOTSQNO)
  WRITE(NOUT,'('' NBTONORS      :'',I10)')NBTONORS(KBCDSQNO,KBOTSQNO)
  WRITE(NOUT,'('' NBTORASL      :'',I10)')NBTORASL(KBCDSQNO,KBOTSQNO)
  WRITE(NOUT,'('' NBVTEPOS      :'',I10)')NBVTEPOS(KBCDSQNO         )
  CALL ABOR1('SUBROUTINE GEOSRIN')
ENDIF

!*          5.1         LOOP OVER RADIANCES

! write(nout,'('' Lat long '',2f10.2)') zlat,zlon
! write(nout,'('' NBUFRVSE '',3i8)') &
!        &NBUFRVSE( 50,KBCDSQNO,KBOTSQNO),KBCDSQNO,KBOTSQNO
! write(nout,'('' NMKCMVSE '',3i8)') &
!        &NMKCMVSE( 50,KCCDSQNO,KCOBSQNO),KCCDSQNO,KCOBSQNO

DO JRADS = 1 , NBTONORS(KBCDSQNO,KBOTSQNO)

!*          5.1.1       VERTICAL COORDINATE REFERENCE

  ZVERCO = JRADS
  IVERFL = 0

!*          5.2         BUFR EXTRACTION


!*          5.2.1       POSITION AT THE NEXT RADIANCE

  IOFFSET = (JRADS-1)*NBTORASL(KBCDSQNO,KBOTSQNO)&
   &+NBEBTPOS(KBCDSQNO,KBOTSQNO)-1

!*          5.2.2       GET POSITION FOR PERCENT CLEAR INFO FOR RADIANCE
  ICLEAR = NBCLSPOS + (JRADS-1)*NBTOCLSL + NBCLPOS - 1
! write(nout,'('' geosrin '',i5)') iclear

!*          5.2.3       GET RADIANCE

  ZRAD      = RMDI
  ZCLEAR    = RMDI
  IRADFLG   = 0
  ZSD       = RMDI
  LLBIASCRT = .FALSE.
  IF(NBUFRVSE( 50,KBCDSQNO,KBOTSQNO) == 0)             GO TO 530
  CALL GETGRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
   &KFLPOS,KSDPOS,KSBPOS,KN,PVALUES,KDIM1,KDIM2,&
   &LLQC,LLSD,LLBIAS,IOFFSET,ZRAD,ICLEAR,ZCLEAR,IRADFLG,ZSD,LLBIASCRT)

! write(nout,'('' zrad, zsd,IRADFLG '',3f10.2,i5)') zrad,zclear,zsd,IRADFLG

!*          5.3         RADIANCE CMA BODY CREATION

  530 CONTINUE

  ZRADPERR = RMDI
  ZRADOERR = RMDI
  ZRADFERR = RMDI

  IF(ZRAD   /= RMDI)           THEN
    IVFLG  = IRADFLG
    ZRADRERR = ZSD     ! standard deviation of TB is stored in respres. error
    ZPRESSRL = ZCLEAR  ! percent clear of TB is stored in 2nd pressure ref level
    IVNM   = NVNUMB( 50)


!*          5.3.2.4     CREATE BODY ENTRY

    IF(NMKCMVSE( 50,KCCDSQNO,KCOBSQNO) == 0)        GO TO 540
    IDATEV2 = 0
    CALL GEOSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,&
      &PREPORT ,KREPORT ,IREPLEN ,KHEADERL,&
      &PBODYE  ,KBODYE  ,KBODYEL ,KBODYEFL,KBODYERL,KBODYETL,&
      &IVNM    ,NTOVCVC ,ZVERCO  ,ZPRESSRL,ZRAD    ,&
      &ZRADOERR,ZRADRERR,ZRADPERR,ZRADFERR,IVERFL  ,&
      &IVFLG   ,IDATEV2)
! write(nout,'('' Done GEOSBE '')')

  ENDIF

!*          5.4         CLOSE THE LOOP

  540 continue
ENDDO
!*
!-----------------------------------------------------------------------

!        6.             FINISH OFF CMA REPORT CREATION
!                       -------------------------------


!*          6.1         UPDATE A FEW HEADER PARAMETERS (FIXED PART)


!*          6.1.1       LEN. OF REPORT'S INTEGER PART

IREPILE = KHEADER(NCMIRLN ) + INOBDYE*KHEADER(NCMBILN)

!*          6.1.2       UPDATE A FEW HEADER PARAMETERS (FIXED PART)

CALL FILFHDR(KHEADER          ,PHEADER          ,KHEADERL        ,&
             &IREPLEN          ,IREPILE          ,&
             &KHEADER(NCMHLN  ),KHEADER(NCMIHLN ),&
             &KHEADER(NCMHFLN ),KHEADER(NCMFHILN),&
             &KHEADER(NCMFHCLN),KHEADER(NCMOHILN),&
             &KHEADER(NCMBLN  ),KHEADER(NCMBILN ),&
             &KHEADER(NCMBFL  ),KHEADER(NCMBFIL ),&
             &KHEADER(NCMBRL  ),KHEADER(NCMBRIL ),&
             &KHEADER(NCMBTL  ),KHEADER(NCMBTIL ),&
             &KHEADER(NCMONM  ),KHEADER(NCMOTP  ),KHEADER(NCMOCH ),&
             &PHEADER(NCMLAT  ),PHEADER(NCMLON  ),PHEADER(NCMALT ),&
             &KHEADER(NCMDAT  ),KHEADER(NCMETM  ),&
             &KHEADER(NCMSID  ),KHEADER(NCMSID2 ),KHEADER(NCMSID3),&
             &KHEADER(NCMSID4 ),KHEADER(NCMSID5 ),KHEADER(NCMSID6),&
             &KHEADER(NCMSID7 ),KHEADER(NCMSID8 ),&
             &INOBDYE          ,&
             &KHEADER(NCMRFL  ),KHEADER(NCMRST  ),KHEADER(NCMREV1),&
             &PHEADER(NCMMOR  ),&
             &KHEADER(NCMBOX  ),&
             &PHEADER(NCMTLA  ),PHEADER(NCMTLO  )                 )

!*          6.2         RE-STORE HEADER INTO THE REPORT'S ARRAY

CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          6.3         OUTPUT CMA REPORT LENGTH

KREPLEN = IREPLEN

!*          6.4         CMA REPORT CREATED SWITCH

LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!        8.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

8 CONTINUE
IF(LDMESAGE)           THEN
  WRITE(NOUT,'('' BUFR LAT.     :'',F10.2)') ZLAT
  WRITE(NOUT,'('' BUFR LON.     :'',F10.2)') ZLON
ENDIF
!*
!-----------------------------------------------------------------------

DEALLOCATE(KSDPOS)

!        9.             RETURN
!                       ------

RETURN
END SUBROUTINE GEOSRIN















