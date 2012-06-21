SUBROUTINE SUCMAHF

!**** SUBROUTINE SUCMAHF - CMA HEADER (FIXED PART) FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        SET CMA HEADER (FIXED PART) FORMAT

!**   INTERFACE
!     ---------

!        SUCMAHF IS CALLED BY SUBROUTINE SUCMAF

!**   METHOD
!     ------

!        CMA HEADER (FIXED PART) FORMAT IS DEFINED.

!**   EXTERNALS
!     ---------

!        CALL SUCMAHF

!        SUCMAHFP - HEADER FIXED PART PACKED INFO. DEFINITIONS

!**   MODIFICATIONS
!     ------------

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMHDR , ONLY : NCMFHL   ,NCMFIHL  ,NCMFCHL  ,NCMFRHL  ,&
            &NCMRLN   ,NCMIRLN  ,NCMHLN   ,NCMIHLN  ,NCMHFLN  ,&
            &NCMFHILN ,NCMFHCLN ,NCMOHILN ,NCMBLN   ,NCMBILN  ,&
            &NCMBFL   ,NCMBFIL  ,NCMBRL   ,NCMBRIL  ,NCMBTL   ,&
            &NCMBTIL  ,NCMONM   ,NCMOTP   ,NCMOCH   ,NCMDAT   ,&
            &NCMETM   ,NCMNLV   ,NCMRFL   ,NCMRST   ,NCMREV1  ,&
            &NCMRBLE  ,NCMBOX   ,NCMSTD   ,NCMSID   ,NCMSID2  ,&
            &NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,&
            &NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,&
            &NCMTLA   ,NCMTLO   ,NCMSUBTYPE
USE YOMCT0B, ONLY : LECMWF

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: NCMLET, IOLDCMA

IF (LECMWF) THEN
  IOLDCMA=0
ELSE
  IOLDCMA=-1
ENDIF


!*

!        1.           CMA HEADER (FIXED INTEGER PART) FORMAT
!                     --------------------------------------


!*          1.1       REPORT LENGTH


!*          1.1.1     TOTAL (INTEGERS+REALS)

NCMRLN  =   1

!*          1.1.2     INTEGER PART

NCMIRLN =   2

!*          1.2       HEADER LENGTH


!*          1.2.1     TOTAL (INTEGERS+REALS)

NCMHLN  =   3

!*          1.2.2     INTEGER PART (FIXED+OPTIONAL)

NCMIHLN =   4

!*          1.2.2.1   FIXED PART (INTEGERS+CHARACTERS+REALS)

NCMHFLN =   5

!*          1.2.2.2   FIXED PART INTEGERS SECTION

NCMFHILN=   6

!*          1.2.2.3   FIXED PART CHARACTERS SECTION

NCMFHCLN=   7

!*          1.2.2.4   OPTIONAL PART INTEGERS SECTION

NCMOHILN=   8

!*          1.3       BODY ENTRY LENGTH


!*          1.3.1     TOTAL (INTEGERS+REALS)

NCMBLN  =   9

!*          1.3.2     INTEGER PART (FIXED+RUN DEPENDENT+OPTIONAL)

NCMBILN =  10

!*          1.3.2.1   FIXED PART (INTEGERS+REALS)

NCMBFL  =  11

!*          1.3.2.2   FIXED PART (INTEGERS)

NCMBFIL =  12

!*          1.3.2.3   RUN DEPENDENT (INTEGERS+REALS)

NCMBRL  =  13

!*          1.3.2.4   RUN DEPENDENT (INTEGERS)

NCMBRIL =  14

!*          1.3.2.5   TYPE DEPENDENT PART (INTEGERS+REALS)

NCMBTL  =  15

!*          1.3.2.6   TYPE DEPENDENT PART (INTEGERS)

NCMBTIL =  16

!*          1.4       OBSERVATION SEQUENCE

NCMONM  =  17

!*          1.5       OBSERVATION TYPE

NCMOTP  =  18

!*          1.6       OBSERVATION CHARACTERISTICS

NCMOCH  =  19

!*          1.7       OBS. DATE

NCMDAT  =  20

!*          1.8       OBS. EXACT TIME

NCMETM  =  21

!*          1.1       NO. OF BODY ENTRIES

NCMNLV  =  22

!*          1.10      REPORT'S FLAGS

NCMRFL  =  23

!*          1.11      REPORT'S STATUS

NCMRST  =  24

!*          1.12      REPORT'S EVENTS (PART 1)

NCMREV1 =  25

!*          1.13      REPORT'S BLACKLIST EVENTS

NCMRBLE =  26

!*          1.14      SORTING BOX

NCMBOX  =  27

!*          1.15      Site dependant

NCMSTD  =  28

!*          1.16      BUFR subtype for reference

NCMSUBTYPE = 29

!*
!-----------------------------------------------------------------------

!        2.           CMA HEADER (FIXED CHARACTER PART) FORMAT
!                     ---------------------------------------


!*          2.1       STATION ID (CHARACTER NO. 1)

NCMSID  =  30+IOLDCMA

!*          2.2       STATION ID (CHARACTER NO. 2)

NCMSID2 =  31+IOLDCMA

!*          2.3       STATION ID (CHARACTER NO. 3)

NCMSID3 =  32+IOLDCMA

!*          2.4       STATION ID (CHARACTER NO. 4)

NCMSID4 =  33+IOLDCMA

!*          2.5       STATION ID (CHARACTER NO. 5)

NCMSID5 =  34+IOLDCMA

!*          2.6       STATION ID (CHARACTER NO. 6)

NCMSID6 =  35+IOLDCMA

!*          2.7       STATION ID (CHARACTER NO. 7)

NCMSID7 =  36+IOLDCMA

!*          2.8       STATION ID (CHARACTER NO. 8)

NCMSID8 =  37+IOLDCMA
!*
!-----------------------------------------------------------------------

!        3.           CMA HEADER (FIXED REAL PART) FORMAT
!                     -----------------------------------


!*          3.1       LATITUDE

NCMLAT  =  38+IOLDCMA

!*          3.2       LONGITUDE

NCMLON  =  39+IOLDCMA

!*          3.3       ALTITUDE

NCMALT  =  40+IOLDCMA

!*          3.4       MODEL'S OROGRAPHY

NCMMOR  =  41+IOLDCMA

!*          3.5       TRANSFORMED LAT.

NCMTLA  =  42+IOLDCMA

!*          3.6       TRANSFORMED LON.

NCMTLO  =  43+IOLDCMA
!*
!-----------------------------------------------------------------------

!        4.           CMA FIXED HEADER FORMAT TOTALS
!                     ------------------------------


!*          4.1       LENGTH


!*          4.0.1     TOTAL

NCMFHL  =  43+IOLDCMA
NCMLET  = NCMFHL

!*          4.0.2     INTEGER PART

NCMFIHL =  29+IOLDCMA

!*          4.0.3     CHARACTER PART

NCMFCHL =   8

!*          4.0.4     REAL PART

NCMFRHL =  NCMFHL - (NCMFIHL+NCMFCHL)
!*
!-----------------------------------------------------------------------

!        5.          DEFINE STRUCTURES FOR PACKED WORDS
!                    ----------------------------------

CALL SUCMAHFP
!*
!-----------------------------------------------------------------------

!        6.          RETURN
!                    ------

RETURN
END SUBROUTINE SUCMAHF
