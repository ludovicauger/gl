SUBROUTINE FILFHDR(KHEADER ,PHEADER ,KHEADERL,&
                   &KREPLEN ,KREPILE ,&
                   &KRHEDLE ,KRHEDIL ,&
                   &KRHEDFL ,KRHEDFIL,&
                   &KRHEDFCL,KRHEDOIL,&
                   &KRBODLE ,KRBODIL ,&
                   &KRBODFL ,KRBODFIL,&
                   &KRBODRL ,KRBODRIL,&
                   &KRBODTL ,KRBODTIL,&
                   &KRSQNO  ,KOBTYP  ,KOBCHAR ,&
                   &PLAT    ,PLON    ,PALT    ,&
                   &KDATE   ,KTIME   ,&
                   &KSTID1  ,KSTID2  ,KSTID3  ,&
                   &KSTID4  ,KSTID5  ,KSTID6  ,&
                   &KSTID7  ,KSTID8  ,&
                   &KNOBDE  ,&
                   &KREPFL  ,KREPST  ,KREPEV1 ,&
                   &PMDOROG ,&
                   &KSORBOX ,&
                   &PTRALAT ,PTRALON           )

!**** SUBROUTINE FILFHDR - FILL UP CMA'S REPORT HEADER (FIXED PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL FILFHDR(KHEADER ,PHEADER ,KHEADERL,
!                     KREPLEN ,KREPILE ,
!                     KRHEDLE ,KRHEDIL ,
!                     KRHEDFL ,KRHEDFIL,
!                     KRHEDCIL,KRHEDOIL,
!                     KRBODLE ,KRBODIL ,
!                     KRBODFL ,KRBODFIL,
!                     KRBODRL ,KRBODRIL,
!                     KRBODTL ,KRBODTIL,
!                     KRSQNO  ,KOBTYP  ,KOBCHAR ,
!                     PLAT    ,PLON    ,PALT    ,
!                     KDATE   ,KTIME   ,
!                     KSTID1  ,KSTID2  ,KSTID3  ,
!                     KSTID4  ,KSTID5  ,KSTID6  ,
!                     KSTID7  ,KSTID8  ,
!                     KNOBDE  ,
!                     KREPFL  ,KREPST  ,KREPEV1 ,
!                     PMDOROG ,
!                     KSORBOX ,
!                     PTRALAT ,PTRALON           )
!     WHERE:
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KREPLEN = REPORT'S LENGTH
!           KRHEDLE = REPORT'S HEADER LENGTH
!           KRBODLE = REPORT'S BODY ENTRY LENGTH
!           KRSQNO  = REPORT'S SEQUENCE NO.
!           KOBTYP  = OBSERVATION TYPE
!           KOBCHAR = OBSERVATION CHARACTERISTICS
!           PLAT    = OBSERVATION LATITUDE
!           PLON    = OBSERVATION LONGITUDE
!           KDATE   = OBSERVATION DATE
!           KTIME   = OBSERVATION EXACT TIME
!           KSTID1  = STATION ID
!           KSTID2  = STATION ID
!           KSTID3  = STATION ID
!           KSTID4  = STATION ID
!           KSTID5  = STATION ID
!           KSTID6  = STATION ID
!           KSTID7  = STATION ID
!           KSTID8  = STATION ID
!           PALT    = OBSERVATION ALTITUDE
!           KNOBDE  = NO. OF BODY ENTRIES
!           KREPFL  = REPORTS FLAGS
!           KREPST  = REPORT'S STATUS
!           KREPEV1 = REPORT'S EVENTS (PART 1)
!           PMDOROG = MODEL'S OROGRAPHY AT OBS. POINT
!           KSORBOX = SORTING BOX
!           PTRALAT = TRANSFORMED LAT.
!           PTRALON = TRANSFORMED LON.

!        FILFHDR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A HEADER ARE FILLED UP.


!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMCMHDR , ONLY : NCMRLN   ,NCMIRLN  ,NCMHLN   ,NCMIHLN  ,&
            &NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,NCMBLN   ,&
            &NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,NCMBRIL  ,&
            &NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,NCMOCH   ,&
            &NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,NCMRST   ,&
            &NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,NCMSID3  ,&
            &NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,NCMSID8  ,&
            &NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,NCMTLA   ,&
            &NCMTLO


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDATE
INTEGER_M :: KHEADERL
INTEGER_M :: KNOBDE
INTEGER_M :: KOBCHAR
INTEGER_M :: KOBTYP
INTEGER_M :: KRBODFIL
INTEGER_M :: KRBODFL
INTEGER_M :: KRBODIL
INTEGER_M :: KRBODLE
INTEGER_M :: KRBODRIL
INTEGER_M :: KRBODRL
INTEGER_M :: KRBODTIL
INTEGER_M :: KRBODTL
INTEGER_M :: KREPEV1
INTEGER_M :: KREPFL
INTEGER_M :: KREPILE
INTEGER_M :: KREPLEN
INTEGER_M :: KREPST
INTEGER_M :: KRHEDFCL
INTEGER_M :: KRHEDFIL
INTEGER_M :: KRHEDFL
INTEGER_M :: KRHEDIL
INTEGER_M :: KRHEDLE
INTEGER_M :: KRHEDOIL
INTEGER_M :: KRSQNO
INTEGER_M :: KSORBOX
INTEGER_M :: KSTID1
INTEGER_M :: KSTID2
INTEGER_M :: KSTID3
INTEGER_M :: KSTID4
INTEGER_M :: KSTID5
INTEGER_M :: KSTID6
INTEGER_M :: KSTID7
INTEGER_M :: KSTID8
INTEGER_M :: KTIME

!     DUMMY REAL SCALARS
REAL_B :: PALT
REAL_B :: PLAT
REAL_B :: PLON
REAL_B :: PMDOROG
REAL_B :: PTRALAT
REAL_B :: PTRALON

REAL_B ::PHEADER(KHEADERL)

!-----------------------------------------------------------------------

INTEGER_M ::KHEADER(KHEADERL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             CMA OBSERVATION HEADER
!                       ----------------------


!*          1.1         REPORT LENGTH


!*          1.1.1       TOTAL REPORT LENGTH

KHEADER(NCMRLN  )=KREPLEN

!*          1.1.2       TOTAL INTEGER SECTION REPORT'S LENGTH

KHEADER(NCMIRLN )=KREPILE

!*          1.2         REPORT's HEADER LENGTH


!*          1.2.1       TOTAL REPORT's HEADER LENGTH

KHEADER(NCMHLN  )=KRHEDLE

!*          1.2.2       TOTAL INTEGER SECTION LENGTH OF REPORT'S HEADER

KHEADER(NCMIHLN )=KRHEDIL

!*          1.2.3       FIXED HEADER PART (INTEGER+CHAR.+REAL) LENGTH

KHEADER(NCMHFLN )=KRHEDFL

!*          1.2.4       FIXED PART INTEGERS SECTION LENGTH

KHEADER(NCMFHILN)=KRHEDFIL

!*          1.2.5       FIXED PART INTEGERS SECTION LENGTH

KHEADER(NCMFHCLN)=KRHEDFCL

!*          1.2.6       OPTIONAL PART INTEGERS SECTION LENGTH

KHEADER(NCMOHILN)=KRHEDOIL

!*          1.3         REPORT's BODY ENTRY LENGTH


!*          1.3.1       TOTAL REPORT's BODY ENTRY LENGTH

KHEADER(NCMBLN  )=KRBODLE

!*          1.3.2       TOTAL INTEGER SECTION LENGTH OF REPORT'S
!                       BODY ENTRY

KHEADER(NCMBILN )=KRBODIL

!*          1.3.3       FIXED PART (INTEGERS+CHARACTERS+REALS) LENGTH

KHEADER(NCMBFL  )=KRBODFL

!*          1.3.4       FIXED PART (INTEGERS) LENGTH

KHEADER(NCMBFIL )=KRBODFIL

!*          1.3.5       RUN DEPENDENT (INTEGERS+REALS) LENGTH

KHEADER(NCMBRL  )=KRBODRL

!*          1.3.6       RUN DEPENDENT (INTEGERS) LENGTH

KHEADER(NCMBRIL )=KRBODRIL

!*          1.3.7       TYPE DEPENDENT PART (INTEGERS+REALS) LENGTH

KHEADER(NCMBTL  )=KRBODTL

!*          1.3.8       TYPE DEPENDENT PART (INTEGERS) LENGTH

KHEADER(NCMBTIL )=KRBODTIL

!*          1.4         REPORT's SEQUENCE NO.

KHEADER(NCMONM )=KRSQNO

!*          1.5         OBSERVATION TYPE

KHEADER(NCMOTP )=KOBTYP

!*          1.6         OBSERVATION CHARACTERISTICS 
!                       (OBSERVATION CODE TYPE)

KHEADER(NCMOCH )=KOBCHAR

!*          1.7         OBSERVATION LATITUDE

PHEADER(NCMLAT )=PLAT

!*          1.8         OBSERVATION LONGITUDE

PHEADER(NCMLON )=PLON

!*          1.9         OBSERVATION DATE

KHEADER(NCMDAT )=KDATE

!*          1.10        OBSERVATION EXACT TIME

KHEADER(NCMETM )=KTIME

!*          1.11        STATION ID

KHEADER(NCMSID )=KSTID1

!*          1.12        STATION ID

KHEADER(NCMSID2)=KSTID2

!*          1.13        STATION ID

KHEADER(NCMSID3)=KSTID3

!*          1.14        STATION ID

KHEADER(NCMSID4)=KSTID4

!*          1.15        STATION ID

KHEADER(NCMSID5)=KSTID5

!*          1.16        STATION ID

KHEADER(NCMSID6)=KSTID6

!*          1.17        STATION ID

KHEADER(NCMSID7)=KSTID7

!*          1.18        STATION ID

KHEADER(NCMSID8)=KSTID8

!*          1.19        STATION ALTITUDE AND CHARACTERISTICS
!                       PUT PHASE OF AIRCRAFT FLIGHT INTO STATION
!                       CHARACTERISTICS WORD
PHEADER(NCMALT )=PALT

!*          1.20        NO. OF BODY ENTRIES

KHEADER(NCMNLV )=KNOBDE

!*          1.21        REPORT FLAGS (ON LAT/LONG/DATE/TIME/ALT)

KHEADER(NCMRFL )=KREPFL

!*          1.22        REPORT STATUS

KHEADER(NCMRST )=KREPST

!*          1.23        REPORT EVENTS (FIRST PART)

KHEADER(NCMREV1)=KREPEV1

!*          1.24        REPORT BLACKLIST EVENTS (DEFAULT KEPT)


!*          1.25        MODEL'S OROGRAPHY

PHEADER(NCMMOR )=PMDOROG

!*          1.26   SORTING BOX

KHEADER(NCMBOX )=KSORBOX

!*          1.27   TRANSFORMED LAT.

PHEADER(NCMTLA )=PTRALAT

!*          1.28   TRANSFORMED LON.

PHEADER(NCMTLO )=PTRALON
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FILFHDR
