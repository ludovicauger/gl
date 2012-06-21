MODULE NMBRING


#include "tsmbkind.h"

IMPLICIT NONE


!*     NMBRING - VARIABLES NUMBERING COMMON
!*                     DEFINED IN SUBROUTINE SETNMB

!        D. VASILJEVIC    ECMWF    17/10/1984


!     VARIABLE     / TYPE /                    MEANING                 /
!     --------       ----                      -------
!     NVAR  (13)       I   VARIABLES EXTRACTION NUMBERING:
!                          NVAR  ( 1) = 1 (PRESSURE)
!                            "   ( 2) = 2 (WIND DIRECTION)
!                            "   ( 3) = 3 (WIND SPEED)
!                            "   ( 4) = 4 (TEMPERATURE OR 2M TEMP.)
!                            "   ( 5) = 5 (DEW-POINT OR 2M DEW-POINT)
!                            "   ( 6) = 6 (PRESSURE TENDENCY)
!                            "   ( 7) = 7 (GEOPOTENTIAL)
!                            "   ( 8) = 8 (THICKNESS)
!                            "   ( 9) = 9 (WEATHER GROUP)
!                            "   (10) =10 (GENERAL CLOUD GROUP)
!                            "   (11) =11 (PRECITABLE WATER CONTENT)
!                            "   (12) =12 (SURFACE TEMPERATURE)
!     NVNUMB(46)       I   OUTPUT VARIABLES NUMBERING:
!                          NVNUMB( 1) = 3 (U COMPONENT)
!                            "   ( 2) = 4 (V COMPONENT)
!                            "   ( 3) = 1 (GEOPOTENTIAL)
!                            "   ( 4) =57 (THICKNESS)
!                            "   ( 5) =29 (RELATIVE HUMIDITY)
!                            "   ( 6) = 9 (PRECITABLE WATER CONTENT)
!                            "   ( 7) =58 (SYNOP BOGUS REL. HUM.)
!                            "   ( 8) = 2 (TEMPERATURE)
!                            "   ( 9) =59 (DEW-POINT)
!                            "   (10) =39 (2M TEMPERATURE)
!                            "   (11) =40 (2M DEW-POINT)
!                            "   (12) =11 (SURFACE TEMPERATURE)
!                            "   (13) =30 (PRESSURE TENDENCY)
!                            "   (14) =60 (W)
!                            "   (15) =61 (WW)
!                            "   (16) =62 (V)
!                            "   (17) =63 (CH)
!                            "   (18) =64 (CM)
!                            "   (19) =65 (CL)
!                            "   (20) =66 (NH)
!                            "   (21) =67 (NN)
!                            "   (22) =68 (HSHS)
!                            "   (23) =69 (C)
!                            "   (24) =70 (NS)
!                            "   (25) =71 (S)
!                            "   (26) =72 (E)
!                            "   (27) =73 (TGTG)
!                            "   (28) =74 (SPSP)
!                            "   (29) =75 (SPSP)
!                            "   (30) =76 (RS)
!                            "   (31) =77 (ESES)
!                            "   (32) =78 (IS)
!                            "   (33) =79 (TRTR)
!                            "   (34) =80 (RR)
!                            "   (35) =81 (JJ)
!                            "   (36) =82 (VS)
!                            "   (37) =83 (DS)
!                            "   (38) =84 (HWHW)
!                            "   (39) =85 (PWPW)
!                            "   (40) =86 (DWDW)
!                            "   (41) =87 (GENERAL CLOUD GROUP)
!                            "   (42) =88 (RH FROM LOW CLOUDS)
!                            "   (43) =89 (RH FROM MIDDLE CLOUDS)
!                            "   (44) =90 (RH FROM HIGH CLOUDS)
!                            "   (45) =91 (TOTAL AMOUNT OF CLOUDS)
!                            "   (46) =92 (SNOW FROM RAIN INFORM.)
!     NOBNUM           I   OBSERVATION NUMBER
!     NVRPOE(5)        I   VARIABLES NUMBERING FOR OBS. AND PRESISTENCE
!                          ERROR CALCULATION:
!                          NVRPOE( 1) = 1 (U COMPONENT)
!                            "   ( 2) = 2 (V COMPONENT)
!                            "   ( 3) = 3 (GEOPOTENTIAL)
!                            "   ( 4) = 4 (THICKNESS)
!                            "   ( 5) = 5 (RELATIVE HUMIDITY)
!     NDZEX ( 8)       I   THICKNESS EXTRACTION TABLE
!     NZEX  ( 8)       I   GEOPOTENTIAL EXTRACTION TABLE
!     NUEX  ( 8)       I   U-COMP. EXTRACTION TABLE
!     NVEX  ( 8)       I   V-COMP. EXTRACTION TABLE
!     NTEX  ( 8)       I   TEMPERATURE EXTRACTION TABLE
!     NTDEX ( 8)       I   DEW-POINT EXTRACTION TABLE
!     NPRLEX( 8)       I   REF. LEVEL PRESSURE EXTRACTION TABLE
!     NQEX  ( 8)       I   WATER CONTENT EXTRACTION TABLE
!     NT2EX ( 8)       I   2M TEMPERATURE EXTRACTION TABLE
!     NTD2EX( 8)       I   2M DEW-POINT EXTRACTION TABLE
!     NSTEX ( 8)       I   SURFACE TEMPERATURE EXTRACTION TABLE
!     NPTEX ( 8)       I   PRESSURE TENDENCY EXTRACTION TABLE
!     NWWEX ( 3)       I   WEATHER GROUP EXTRACTION TABLE
!                          NWWEX ( 1)  =  PAST WEATHER
!                          NWWEX ( 2)  =  WW
!                          NWWEX ( 3)  =  V
!     NGCLEX( 6)       I   GENERAL CLOUD GROUP EXTRACTION TABLE
!                          NGCLEX( 1)  =  CH
!                          NGCLEX( 2)  =  CM
!                          NGCLEX( 3)  =  H
!                          NGCLEX( 4)  =  CL
!                          NGCLEX( 5)  =  NH
!                          NGCLEX( 6)  =  N
!     NACLEX( 3)       I   ADDITIONAL CLOUD GROUPS EXTRACTION TABLE
!                          NACLEX( 1)  =  HSHS
!                          NACLEX( 2)  =  C
!                          NACLEX( 3)  =  NS
!     NGRNEX( 3)       I   GROUND GROUP EXTRACTION TABLE
!                          NGRNEX( 1)  =  S
!                          NGRNEX( 2)  =  E
!                          NGRNEX( 3)  =  TGTG
!     NSPPEX( 2)       I   SPECIAL PHENOMENA GROUP TABLE
!                          NSPPEX( 1)  =  SPSP
!                          NSPPEX( 2)  =  SPSP
!     NICEEX( 3)       I   ICE GROUP EXTRACTION TABLE
!                          NICEEX( 1)  =  RS
!                          NICEEX( 2)  =  ESES
!                          NICEEX( 3)  =  IS
!     NRAINE( 3)       I   RAIN GROUP EXTRACTION TABLE
!                          NRAINE( 1)  =  TRTR
!                          NRAINE( 2)  =  RR
!                          NRAINE( 3)  =  JJ
!     NSHIPE( 2)       I   SHIP GROUP EXTRACTION TABLE
!                          NSHIPE( 1)  =  VS
!                          NSHIPE( 2)  =  DS
!     NWAVEE( 3)       I   WAVE GROUPS EXTRACTION TABLE
!                          NWAVEE( 1)  =  HWHW
!                          NWAVEE( 2)  =  PWPW
!                          NWAVEE( 3)  =  DWDW
!     NDZOT ( 8)       I   THICKNESS OUTPUT TABLE
!     NZOT  ( 8)       I   GEOPOTENTIAL OUTPUT TABLE
!     NUOT  ( 8)       I   U-COMP. OUTPUT TABLE
!     NVOT  ( 8)       I   V-COMP. OUTPUT TABLE
!     NTOT  ( 8)       I   TEMPERATURE OUTPUT TABLE
!     NTDOT ( 8)       I   DEW-POINT OUTPUT TABLE
!     NQOT  ( 8)       I   WATER CONTENT OUTPUT TABLE
!     NT2OT ( 8)       I   2M TEMPERATURE OUTPUT TABLE
!     NTD2OT( 8)       I   2M DEW-POINT OUTPUT TABLE
!     NSTOT ( 8)       I   SURFACE TEMPERATURE OUTPUT TABLE
!     NPTOT ( 8)       I   PRESSURE TENDENCY OUTPUT TABLE
!     NRHOT ( 8)       I   RELATIVE HUMIDITY OUTPUT TABLE
!     NWWOT ( 3)       I   WEATHER GROUP OUTPUT TABLE
!                          NWWOT ( 1)  =  PAST WEATHER
!                          NWWOT ( 2)  =  WW
!                          NWWOT ( 3)  =  V
!     NCLOUT               GENERLA CLOUD GROUP OUTPUT
!     NGCLOT( 6)       I   GENERAL CLOUD GROUP OUTPUT TABLE
!                          NGCLOT( 1)  =  CH
!                          NGCLOT( 2)  =  CM
!                          NGCLOT( 3)  =  H
!                          NGCLOT( 4)  =  CL
!                          NGCLOT( 5)  =  NH
!                          NGCLOT( 6)  =  N
!     NACLOT( 3)       I   ADDITIONAL CLOUD GROUPS OUTPUT TABLE
!                          NACLOT( 1)  =  HSHS
!                          NACLOT( 2)  =  C
!                          NACLOT( 3)  =  NS
!     NGRNOT( 3)       I   GROUND GROUP OUTPUT TABLE
!                          NGRNOT( 1)  =  S
!                          NGRNOT( 2)  =  E
!                          NGRNOT( 3)  =  TGTG
!     NSPPOT( 2)       I   SPECIAL PHENOMENA GROUP OUTPUT TABLE
!                          NSPPOT( 1)  =  SPSP
!                          NSPPOT( 2)  =  SPSP
!     NICEOT( 3)       I   ICE GROUP OUTPUT TABLE
!                          NICEOT( 1)  =  RS
!                          NICEOT( 2)  =  ESES
!                          NICEOT( 3)  =  IS
!     NRAINO( 3)       I   RAIN GROUP OUTPUT TABLE
!                          NRAINO( 1)  =  TRTR
!                          NRAINO( 2)  =  RR
!                          NRAINO( 3)  =  JJ
!     NSHIPO( 2)       I   SHIP GROUP OUTPUT TABLE
!                          NSHIPO( 1)  =  VS
!                          NSHIPO( 2)  =  DS
!     NWAVEO( 3)       I   WAVE GROUPS OUTPUT TABLE
!                          NWAVEO( 1)  =  HWHW
!                          NWAVEO( 2)  =  PWPW
!                          NWAVEO( 3)  =  DWDW
!     NVRSEC( 6)       I   POINTERS TO FIRST GUESS VARIABLES
!                          NVRSEC( 1) = U
!                          NVRSEC( 2) = V
!                          NVRSEC( 3) = GEOPOTENTIAL
!                          NVRSEC( 4) = THICKNESS
!                          NVRSEC( 5) = TEMPERATURE
!                          NVRSEC( 6) = 2M TEMPERATURE
!     NMWVNM( 6)       I   MASS AND WIND OUTPUT VARIABLES NUMBERING:
!                          NMWVNM( 1) = 3 (U COMPONENT)
!                            "   ( 2) = 4 (V COMPONENT)
!                            "   ( 3) = 1 (GEOPOTENTIAL)
!                            "   ( 4) =57 (THICKNESS)
!                            "   ( 5) = 2 (TEMPERATURE)
!                            "   ( 6) =39 (2M TEMPERATURE)
!     NOMWVS               NUMBER OF MASS AND WIND OUTPUT VARIABLES (=6)
!     NORESN               TOTAL NUMBER OF EVENTS
!     NODREV               NUMBER OF DEFINED REPORT EVENTS
!     NODDEV               NUMBER OF DEFINED DATA EVENTS
!     NRESON(25)       I   "EVENTS" NUMBERING :
!                                         [REP.- POS. OUT OF RANGE
!                           NRESON( 1)= 1 [
!                                         [DAT.- LAND SATEM & P>100MB

!                                         [REP.- TIME OUT OF RANGE
!                           NRESON( 2)= 2 [
!                                         [DAT.- LAND SURFACE WIND

!                                         [REP.- LAND PAOB OR LAT<19S
!                           NRESON( 3)= 3 [
!                                         [DAT.- REDUNDANT LEVEL IN REP.

!                                         [REP.- MOD.SUR.-ST.ALT.>800M
!                           NRESON( 4)= 4 [
!                                         [DAT.- REDUN. LEVEL (TEM-PIL)
!                                         [REP.- LAND SATOB
!                           NRESON( 5)= 5 [
!                                         [DAT.- PRESSURE MISSING

!                                         [REP.- NO DATA IN THE REP.
!                           NRESON( 6)= 6 [
!                                         [DAT.- NO FIRST GUESS VALUE

!                                         [REP.- REDUNDANT SYNOP/DRIBU
!                           NRESON( 7)= 7 [
!                                         [DAT.- DEPARTURE TOO BIG

!                                         [REP.- ALL DATA REJECTED
!                           NRESON( 8)= 8 [
!                                         [DAT.- ERROR TOO BIG

!                                         [REP.- CO-LOCATED SATEM/TOVS
!                           NRESON( 9)= 9 [
!                                         [DAT.- PRESSURE TOO HIGH

!                                         [REP.- NO PRESS. TEND. CORR.
!                           NRESON(10)=10 [
!                                         [DAT.- REFERENCE LEVEL PRESS.
!                                                TOO HIGH

!                                         [REP.-
!                           NRESON(11)=11 [
!                                         [REP.- NOT ANALYSIS LAYER

!                                         [REP.-
!                           NRESON(12)=12 [
!                                         [DAT.- MULTI LEVEL CHECK

!                                         [REP.-
!                           NRESON(13)=13 [
!                                         [DAT.- DUE TO REDUNDANT SHIP/
!                                                DRIBU

!                                         [REP.-
!                           NRESON(14)=14 [
!                                         [DAT.- ERROR IN PMSL

!                                         [REP.-
!                           NRESON(15)=15 [
!                                         [DAT.- BAD REPORTING PRACTICE

!                                         [REP.-
!                           NRESON(16)=16 [
!                                         [DAT.- LAYER CREATED BY
!                                                SUMMING

!                                         [REP.-
!                           NRESON(17)=17 [
!                                         [DAT.- LAYER CREATED BY
!                                                THINNING

!                                         [REP.-
!                           NRESON(18)=18 [
!                                         [DAT.- NOT ANALYSIS VARIABLE

!                                         [REP.-
!                           NRESON(19)=19 [
!                                         [DAT.- HUM. OVER ALLOWED LEVEL

!                                         [REP.-
!                           NRESON(20)=20 [
!                                         [DAT.- DUPLICATE SATEM
!                                                THICKNESS LAYER

!                                         [REP.-
!                           NRESON(21)=21 [
!                                         [DAT.- FORCED HUMIDITY VALUE

!                                         [REP.-
!                           NRESON(22)=22 [
!                                         [DAT.- TOO MANY SURFACE LEVELS

!                                         [REP.-
!                           NRESON(23)=23 [
!                                         [DAT.- PWC BOGUS LAYER

!                                         [REP.-
!                           NRESON(24)=24 [
!                                         [DAT.- PWC BOGUS LAYER NOT
!                                                CREATED

!                                         [REP.-
!                           NRESON(25)=25 [
!                                         [DAT.-

INTEGER_M :: NVAR(13)
INTEGER_M :: NVNUMB(46)
INTEGER_M :: NVRPOE(5)
INTEGER_M :: NOBNUM
INTEGER_M :: NDZEX(8)
INTEGER_M :: NZEX(8)
INTEGER_M :: NUEX(8)
INTEGER_M :: NVEX(8)
INTEGER_M :: NTEX(8)
INTEGER_M :: NTDEX(8)
INTEGER_M :: NQEX(8)
INTEGER_M :: NT2EX(8)
INTEGER_M :: NTD2EX(8)
INTEGER_M :: NSTEX(8)
INTEGER_M :: NPTEX(8)
INTEGER_M :: NPRLEX(8)
INTEGER_M :: NWWEX(3)
INTEGER_M :: NGCLEX(6)
INTEGER_M :: NACLEX(3)
INTEGER_M :: NGRNEX(3)
INTEGER_M :: NSPPEX(2)
INTEGER_M :: NICEEX(3)
INTEGER_M :: NRAINE(3)
INTEGER_M :: NSHIPE(2)
INTEGER_M :: NWAVEE(3)
INTEGER_M :: NDZOT(8)
INTEGER_M :: NZOT(8)
INTEGER_M :: NUOT(8)
INTEGER_M :: NVOT(8)
INTEGER_M :: NTOT(8)
INTEGER_M :: NTDOT(8)
INTEGER_M :: NQOT(8)
INTEGER_M :: NT2OT(8)
INTEGER_M :: NTD2OT(8)
INTEGER_M :: NSTOT(8)
INTEGER_M :: NPTOT(8)
INTEGER_M :: NRHOT(8)
INTEGER_M :: NWWOT(3)
INTEGER_M :: NGCLOT(6)
INTEGER_M :: NACLOT(3)
INTEGER_M :: NGRNOT(3)
INTEGER_M :: NSPPOT(2)
INTEGER_M :: NICEOT(3)
INTEGER_M :: NRAINO(3)
INTEGER_M :: NSHIPO(2)
INTEGER_M :: NWAVEO(3)
INTEGER_M :: NCLOUT
INTEGER_M :: NORESN
INTEGER_M :: NODREV
INTEGER_M :: NODDEV
INTEGER_M :: NRESON(25)
INTEGER_M :: NVRSEC(6)
INTEGER_M :: NMWVNM(6)
INTEGER_M :: NOMWVS


!-----------------------------------------------------------------------

END MODULE NMBRING
