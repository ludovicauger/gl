      SUBROUTINE SETBUFRF(KOUT)

!**** SUBROUTINE SETBUFRF - DEFINE BUFR FORMATS

!        D. VASILJEVIC   ECMWF    28/9/93

!     PURPOSE
!     -------

!        DEFINE BUFR FORMATS

!**   INTERFACE
!     ---------

!        CALL SETBUFRF(KOUT)
!     WHERE:
!           KOUT = OUTPUT UNIT

!        SETBUFRF IS CALLED BY SUBROUTINE

!**   METHOD
!     ------

!        BUFR SUPPLEMENTARY ARRAY, SECTION 0, 1, 2 AND 3 FORMATS ARE
!     DEFINED. ALSO, EXPCECTED FORMATRS FOR VARIOUS OBS. TYPES ARE
!     SET.

!**   EXTERNALS
!     ---------

!        NONE

!**   MODIFICATION
!     ------------
!-----------------------------------------------------------------------


      USE COMSUP   , ONLY : NSP001   ,NSP002   ,NSP003   ,NSP004   ,
     &            NSP005   ,NSP006   ,NSP007   ,NSP008   ,NSP009
      USE COMSEC0  , ONLY : NS0001   ,NS0002   ,NS0003
      USE COMSEC1  , ONLY : NS1001   ,NS1002   ,NS1003   ,NS1004   ,
     &            NS1005   ,NS1006   ,NS1007   ,NS1008   ,NS1009   ,
     &            NS1010   ,NS1011   ,NS1012   ,NS1013   ,NS1014   ,
     &            NS1015   ,NS1016   ,NS1017   ,NS1018   ,NS1019   ,
     &            NS1020   ,NS1021   ,NS1022   ,NS1023   ,NS1024   ,
     &            NS1025   ,NS1026   ,NS1027   ,NS1028   ,NS1029   ,
     &            NS1030   ,NS1031   ,NS1032   ,NS1033   ,NS1034   ,
     &            NS1035   ,NS1036   ,NS1037   ,NS1038   ,NS1039   ,
     &            NS1040
      USE COMSEC2  , ONLY : NS2001   ,NS2002   ,NS2003   ,NS2004   ,
     &            NS2005   ,NS2006   ,NS2007   ,NS2008   ,NS2009   ,
     &            NS2010   ,NS2011   ,NS2012   ,NS2013   ,NS2014   ,
     &            NS2015   ,NS2016   ,NS2017   ,NS2018   ,NS2019   ,
     &            NS2020   ,NS2021   ,NS2022   ,NS2023   ,NS2024   ,
     &            NS2025   ,NS2026   ,NS2027   ,NS2028   ,NS2029   ,
     &            NS2030   ,NS2031   ,NS2032   ,NS2033   ,NS2034   ,
     &            NS2035   ,NS2036   ,NS2037   ,NS2038   ,NS2039   ,
     &            NS2040   ,NS2041   ,NS2042   ,NS2043   ,NS2044   ,
     &            NS2045   ,NS2046   ,NS2047   ,NS2048   ,NS2049   ,
     &            NS2050   ,NS2051   ,NS2052   ,NS2053   ,NS2054   ,
     &            NS2055   ,NS2056   ,NS2057   ,NS2058   ,NS2059   ,
     &            NS2060   ,NS2061   ,NS2062   ,NS2063   ,NS2064
      USE COMSEC3  , ONLY : NS3001   ,NS3002   ,NS3003   ,NS3004   ,
     &            NCMPBBP
      USE COMSEC4  , ONLY : NS4001   ,NS4002
      USE COMKEY   , ONLY : NKY001   ,NKYTYP   ,NKYSBT   ,NKYYEA   ,
     &            NKYMON   ,NKYDAY   ,NKYHOU   ,NKYMIN   ,NKYSEC   ,
     &            NKYLNW   ,NKYLTS   ,NKYLNE   ,NKYLTN   ,NKYNUM   ,
     &            NKYSID   ,NKY016   ,NKY017   ,NKY018   ,NKY019   ,
     &            NKY020   ,NKY021   ,NKY022   ,NKY023   ,NKY024   ,
     &            NKY025   ,NKY026   ,NKY027   ,NKY028   ,NKY029   ,
     &            NKY030   ,NKY031   ,NKY032   ,NKY033   ,NKY034   ,
     &            NKY035   ,NKY036   ,NKY037   ,NKY038   ,NKY039   ,
     &            NKY040   ,NKY041   ,NKY042   ,NKY043   ,NKY044   ,
     &            NKY045   ,NKY046

#include "implic.h"
!*       1.             SUPPLEMENTARY ARRAY FORMAT
!                       --------------------------


!*          1.1         DIMENSION OF SECTION 1

      NSP001 =  1

!*          1.2         DIMENSION OF SECTION 2

      NSP002 =  2

!*          1.3         DIMENSION OF SECTION 3

      NSP003 =  3

!*          1.4         DIMENSION OF SECTION 4

      NSP004 =  4

!*          1.5         REAL NO. OF EXPANDED ELEMENTS

      NSP005 =  5

!*          1.6         NO. SUBSETS

      NSP006 =  6

!*          1.7         REAL NO. OF ELEMENTS IN CVALS ARRAY

      NSP007 =  7

!*          1.8         TOTAL BUFR MESSAGE LEN. IN BYTES

      NSP008 =  8

!*          1.9         DIMENSION OF SECTION 0

      NSP009 =  9
!*
!-----------------------------------------------------------------------

!        2.             SECTION 0
!                       ---------


!*          2.1         LEN. OF SEC. 0 IN BYTES

      NS0001 =  1

!*          2.2         TOTAL LEN. OF BUFR MESSAGE

      NS0002 =  2

!*          2.3         BUFR EDITION NO.

      NS0003 =  3
!*
!-----------------------------------------------------------------------

!        3.             SECTION 1
!                       ---------


!*          3.1         LEN. OF SEC. 1 IN BYTES

      NS1001 =  1

!*          3.2         BUFR EDITION NO.

      NS1002 =  2

!*          3.3         ORIGINATING CENTRE

      NS1003 =  3

!*          3.4         UPDATE SQ. NO.

      NS1004 =  4

!*          3.5         FLAG (PRESENCE OF SECTION 2 IN MESSAGE)

      NS1005 =  5

!*          3.6         BUFR MESSAGE TYPE (BUFR TABLE A)

      NS1006 =  6

!*          3.7         BUFR MESSAGE SUBTYPE (LOCAL USE)

      NS1007 =  7

!*          3.8         VERSION NO. OF LOCAL TABLE USED

      NS1008 =  8

!*          3.9         CENTURY YEAR

      NS1009 =  9

!*          3.10        MONTH

      NS1010 = 10

!*          3.11        DAY

      NS1011 = 11

!*          3.12        HOUR

      NS1012 = 12

!*          3.13        MINUTE

      NS1013 = 13

!*          3.14        BUFR MESSAGE TABLE NO.

      NS1014 = 14

!*          3.15        VERSION NO. OF MASTER TABLE USED

      NS1015 = 15

!*          3.16        LOCAL ADP CENTRE INFORMATION (BYTE BY BYTE)

      NS1016 = 16
      NS1017 = 17
      NS1018 = 18
      NS1019 = 19
      NS1020 = 20
      NS1021 = 21
      NS1022 = 22
      NS1023 = 23
      NS1024 = 24
      NS1025 = 25
      NS1026 = 26
      NS1027 = 27
      NS1028 = 28
      NS1029 = 29
      NS1030 = 30
      NS1031 = 31
      NS1032 = 32
      NS1033 = 33
      NS1034 = 34
      NS1035 = 35
      NS1036 = 36
      NS1037 = 37
      NS1038 = 38
      NS1039 = 39
      NS1040 = 40
!*
!-----------------------------------------------------------------------

!        4.             SECTION 2
!                       ---------


!*          4.1         LEN. OF SECTION 2 IN BYTES

      NS2001 =  1

!*          4.2         RDB KEY IN PACKED FORM

      NS2002 =  2
      NS2003 =  3
      NS2004 =  4
      NS2005 =  5
      NS2006 =  6
      NS2007 =  7
      NS2008 =  8
      NS2009 =  9
      NS2010 = 10
      NS2011 = 11
      NS2012 = 12
      NS2013 = 13
      NS2014 = 14
      NS2015 = 15
      NS2016 = 16
      NS2017 = 17
      NS2018 = 18
      NS2019 = 19
      NS2020 = 20
      NS2021 = 21
      NS2022 = 22
      NS2023 = 23
      NS2024 = 24
      NS2025 = 25
      NS2026 = 26
      NS2027 = 27
      NS2028 = 28
      NS2029 = 29
      NS2030 = 30
      NS2031 = 31
      NS2032 = 32
      NS2033 = 33
      NS2034 = 34
      NS2035 = 35
      NS2036 = 36
      NS2037 = 37
      NS2038 = 38
      NS2039 = 39
      NS2040 = 40
      NS2041 = 41
      NS2042 = 42
      NS2043 = 43
      NS2044 = 44
      NS2045 = 45
      NS2046 = 46
      NS2047 = 46
      NS2048 = 48
      NS2049 = 49
      NS2050 = 50
      NS2051 = 51
      NS2052 = 52
      NS2053 = 53
      NS2054 = 54
      NS2055 = 55
      NS2056 = 56
      NS2057 = 57
      NS2058 = 58
      NS2059 = 59
      NS2060 = 60
      NS2061 = 61
      NS2062 = 62
      NS2063 = 63
      NS2064 = 64
!*
!-----------------------------------------------------------------------

!        5.             SECTION 3
!                       ---------


!*          5.1         LEN. OF SECTION 3 IN BYTES

      NS3001 =  1

!*          5.2         RESERVED

      NS3002 =  2

!*          5.3         NO. OF SUBSETS

      NS3003 =  3

!*          5.4         FLAG (DATA TYPE, COMPRESSION)

      NS3004 =  4

!*          5.4.1       COMPRESSED DATA FLAG BIT POSITION

      NCMPBBP=  6
!*
!-----------------------------------------------------------------------

!        6.             SECTION 4
!                       ---------


!*          6.1         LEN. OF SECTION 4 IN BYTES

      NS4001 =  1

!*          6.2         RESERVED

      NS4002 =  2
!*
!-----------------------------------------------------------------------

!        7.             KEY
!                       ---


!*          7.1         LEN. OF SECTION 2 IN BYTES

      NKY001 =  1

!*          7.2         RDB TYPE

      NKYTYP =  2

!*          7.3         RDB SUBTYPE

      NKYSBT =  3

!*          7.4         YEAR

      NKYYEA =  4

!*          7.5         MONTH

      NKYMON =  5

!*          7.6         DAY

      NKYDAY =  6

!*          7.7         HOUR

      NKYHOU =  7

!*          7.8         MINUTE

      NKYMIN =  8

!*          7.9         SECONDE

      NKYSEC =  9

!*          7.10        LONGITUDE 1

      NKYLNW = 10

!*          7.11        LATITUDE 1

      NKYLTS = 11

!*          7.12        LONGITUDE 2

      NKYLNE = 12

!*          7.13        LATITUDE 2

      NKYLTN = 13

!*          7.14        NO. OF SUBSETS

      NKYNUM = 14

!*          7.15        ID (NUMERIC AS SATELLITE NO.)

      NKYSID = 15

!*          7.16        ID (CCITTA5) ONE CHARACTER

      NKY016 = 16

!*          7.17        ID (CCITTA5) ONE CHARACTER

      NKY017 = 17

!*          7.18        ID (CCITTA5) ONE CHARACTER

      NKY018 = 18

!*          7.19        ID (CCITTA5) ONE CHARACTER

      NKY019 = 19

!*          7.20        ID (CCITTA5) ONE CHARACTER

      NKY020 = 20

!*          7.21        ID (CCITTA5) ONE CHARACTER

      NKY021 = 21

!*          7.22        ID (CCITTA5) ONE CHARACTER

      NKY022 = 22

!*          7.23        ID (CCITTA5) ONE CHARACTER

      NKY023 = 23

!*          7.24        ID (CCITTA5) ONE CHARACTER

      NKY024 = 24

!*          7.25        TOTAL BUFR MESSAGE LEN. IN BYTES

      NKY025 = 25

!*          7.26        DAY (RDB INSERTION)

      NKY026 = 26

!*          7.27        HOUR (RDB INSERTION)

      NKY027 = 27

!*          7.28        MINUTE (RDB INSERTION)

      NKY028 = 28

!*          7.29        SECONDE (RDB INSERTION)

      NKY029 = 29

!*          7.30        DAY (MDB INSERTION)

      NKY030 = 30

!*          7.31        HOUR (MDB INSERTION)

      NKY031 = 31

!*          7.32        MINUTE (MDB INSERTION)

      NKY032 = 32

!*          7.33        SECONDE (MDB INSERTION)

      NKY033 = 33

!*          7.34        CORRECTION NO.

      NKY034 = 34

!*          7.35        PART RECEIVED (FOR TEMP/PILOT)

      NKY035 = 35

!*          7.36        NOT USED

      NKY036 = 36

!*          7.37        CORRECTION NO.

      NKY037 = 37

!*          7.38        PART RECEIVED (FOR TEMP/PILOT)

      NKY038 = 38

!*          7.39        NOT USED

      NKY039 = 39

!*          7.40        CORRECTION NO.

      NKY040 = 40

!*          7.41        PART RECEIVED (FOR TEMP/PILOT)

      NKY041 = 41

!*          7.42        NOT USED

      NKY042 = 42

!*          7.43        CORRECTION NO.

      NKY043 = 43

!*          7.44        PART RECEIVED (FOR TEMP/PILOT)

      NKY044 = 44

!*          7.45        NOT USED

      NKY045 = 45

!*          7.46        LOWEST QC % CONFIDENCE

      NKY046 = 46
!*
!-----------------------------------------------------------------------

!        8.             SETUP DONE
!                       ----------

!     WRITE(KOUT,'(''0SUBROUTINE SETBUFRF; BUFR SETUP DONE'')')
!*
!-----------------------------------------------------------------------

!        9.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SETBUFRF

