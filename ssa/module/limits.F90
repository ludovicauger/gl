MODULE LIMITS


#include "tsmbkind.h"

IMPLICIT NONE


!*     LIMITS - DIFFERENT SORT OF LIMITS COMMON
!*                    DEFINED IN SUBROUTINE SETLIM

!     D. VASILJEVIC    ECMWF   09/10/1984
!     S. SAARINEN      ECMWF   30/11/1995 (revised for snow analysis)


!     TIME LIMITS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      RTIMRN(2)  R     TIME RANGE TO ACCEPT REPORT
!      RTMLIM     I     PRESS. TEND. CORRECTION APPLICATION AND
!                       TEMP-PILOT REDUNDANCY CHECK TIME LIMIT
!      NSYDAT     I     DATE FOR LOOKING AT THE POSSIBLE ERROR IN PMSL

!     FLAG LIMIT TO ACCEPT/REJECT DATUM/REPORT AND ITS INDEX
!     VARIABLE  / TYPE /                  MEANING                      /
!     --------    ----                    --------
!     NPFLIM       I     FLAG LIMIT TO ACCEPT/REJECT PRESSURE
!     NFLLIM(2)    I     FLAG LIMIT TO ACCEPT/REJECT DATUM DEPENDING ON
!                        STANDARD/NON-STANDARD LEVEL CASE
!     NDEX         I     INDEX OF NFLLIM ARRAY (STAND./NON-STAND. LEVEL)

!     CLOUD LIMITS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      NHTLIM     I     CLOUD BASE HEIGHT LIMIT
!      NCLTOP     I     MAX. CODE FOR TOTAL AMOUNT AND SORT OF CLOUDS
!      NCLBTM     I     MIN. CODE FOR TOTAL AMOUNT AND SORT OF CLOUDS

!     TEMPERATURE LIMIT
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      RTTLIM     R     TEMP. LIM. BELOW WHICH REL. HUM. ERROR IS
!                       BEING INCREASED

!     REL. HUM. LIMITS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------  ----                      -------
!      RRHLIM     R      REL. HUM. LIM. BELOW WHICH REL.HUM. ERR. IS
!                        BEING INCREASED
!      RPWCLM     R      REL. HUM. LIMIT FOR EXTRA LEVEL OF SATEM
!                        HUMIDITY DATA CONTROL
!      RTSHLM     R      REL. HUM. LIMIT FOR EXTRA LEVEL OF TEMP/
!                        SYNOP HUMIDITY DATA CONTROL
!      RHLTLM     R      CRITICAL LATITUDE LIMIT FOR FIRST GUESS
!                        HUMIDITY ERROR ASSIGNMENT
!      RFGHE1     R      FIRST GUESS HUMIDITY ERROR ASSIGNED ABOVE
!                        CRITICAL LATITUDE
!      RFGHE2     R      FIRST GUESS HUMIDITY ERROR ASSIGNED BELOW
!                        CRITICAL LATITUDE
!      ATOL       R      AREA TOLERANCE (BECAUSE OF ROUNDING OFF
!                        PROBLEM)

!     PRESS. TENDENCY 24HR/3HR LIMIT
!     VARIABLE / TYPE /                   MEANING                      /
!     --------  ----                      -------
!      NPTBND     I      24HR/3HR PRESS. TEND. LIMIT

!     PRESS. LIMIT FOR SATEM DATA ACCEPTANCE
!     VARIABLE / TYPE /                   MEANING                      /
!     --------  ----                      -------
!      RSTMPP     R      PRESS. LIMIT BELOW WHICH SATEM DATA ARE NOT
!                        USED

!     PRESSURE CONSTANTS FOR PMSL ERROR CHECK
!     VARIABLE / TYPE /                   MEANING                      /
!     --------  ----                      -------
!      RERRPP     R      MSL PRESSURE ABOVE WHICH OBSERVED PRESSURE IS
!                        RECKONED TO BE ERRONEOUS
!      RPPADJ     R      PRESSURE ADJUSTMENT VALUE
!      RPPDIF     R      ALLOWED DIFFERNCE BETWEEN FIRST GUESS PRESSURE
!                        AND CORRECTED/OBSERVED PRESSURE
!      RPPLMT     R      PRESSURE LIMIT USED TO DECIDE WHETHER TO ADD OR
!                        SUBTRACT PRESSURE ADJUSTMENT VALUE

!     LATITUDE/LONGITUDE LIMITS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------  ----                      -------
!      RLTMAX     R      MAX. VALUE FOR LATITUDE
!      RLTMIN     R      MIN. VALUE FOR LATITUDE
!      RLNMAX     R      MAX. VALUE FOR LONGITUDE
!      RLNMIN     R      MIN. VALUE FOR LONGITUDE
!      RLTLIM     R      LATITITUDE LIMIT FOR APPLYING TEND. CORRECTION
!      RLTPAO     R      LATITITUDE LIMIT FOR USING PAOB DATA
!      RSTBNL     R      LAT. LIMIT FOR USING SATOB DATA OVER LAND
!      RSTBSL     R      LAT. LIMIT FOR USING SATOB DATA OVER LAND

!     WIND DIRECTION CHECK LIMITS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      RAVRWS     R      WIND SPEED ABOVE WHICH WIND DIR. CHECK IS DONE
!      RDF060     R      WIND DIFF. OF 060 DEGREE (FLAG=1)
!      RDF110     R      WIND DIFF. OF 090 DEGREE (FLAG 2)
!      RDF140     R      WIND DIFF. OF 120 DEGREE (FLAG 3)

!     PRESSURE LIMITS FOR SYNOP BOGUS LAYERS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      RPP300     R      TOP LEVEL UP TO WHICH BOGUS LAYERS ARE MADE
!      RPP50      R      DEPTH OF THE FIRST BOGUS LAYER

!     PRESSURE AND GEOPOTENTIAL LIMITS FOR SURFACE LEVEL WIND REJECTION
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      RPP10      R      PRESSURE LIMIT
!      RZZ50      R      GEOPOTENTIAL LIMIT

!     ALLOWED RANGES OF VALUES FOR PACKING PURPOSES
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      RMINDP     R      MIN. VALUE FOR SCALED NORMALISED DEPARTURE
!      RMAXDP     R      MAX. VALUE FOR SCALED NORMALISED DEPARTURE
!      RMINER     R      MIN. VALUE FOR SCALED NORMALISED ERROR
!      RMAXER     R      MAX. VALUE FOR SCALED NORMALISED ERROR

!     LIST OF AMBIGUOUS MOVING PLATFORMS AND ITS LENGTH
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      NPLTFL     I      LENGTH OF AMBIGUOUS PLATFORM LIST
!      NPLATF(8)  I      AMBIGUOUS PLATFORMS LIST

!     HEIGHT/PRESSURE LIMITS FOR REPORTING PRACTICE CHECK
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      RH300      R      300M STATION HEIGHT LIMIT APPLIED AS:
!                         - MIN. HEIGHT IF STATION REPORT 900MB LEVEL
!      RH800      R      800M STATION HEIGHT LIMIT APPLIED AS:
!                         - MAX. HEIGHT IF STATION REPORTS PMSL
!                         - MAX. HEIGHT IF STATION REPORTS 1000MB LEVEL
!                         - MIN. ALLOWED IF STATION REPORTS 850MB LEVEL
!      RH1700     R     1700M STATION HEIGHT LIMIT APPLIED AS:
!                         - MAX. HEIGHT IF STATION REPORTS 900MB LEVEL
!      RH2300     R     2300M STATION HEIGHT LIMIT APPLIED AS:
!                         - MAX. HEIGHT IF STATION REPORTS 850MB LEVEL
!                         - MIN. HEIGHT IF STATION REPORTS 700MB LEVEL
!      RH3700     R     3700M STATION HEIGHT LIMIT APPLIED AS:
!                         - MAX. HEIGHT IF STATION REPORTS 700MB LEVEL
!                         - MIN. HEIGHT IF STATION REPORTS 500MB LEVEL
!      RP1000     R     FIRST CRITICAL PRESSURE LEVEL FOR TEMP/PILOT
!                       REPORTING PRACTICE CHECK
!      RP850      R     SECOND CRITICAL PRESSURE LEVEL FOR TEMP/PILOT
!                       REPORTING PRACTICE CHECK
!      RP700      R     THIRD CRITICAL PRESSURE LEVEL FOR TEMP/PILOT
!      RHTWLM     R      STATION/MODEL HEIGHT LIMIT FOR LAND 10M WINDS
!      DPSYNT     R      PRESSURE REJECTION LIMIT FOR SYNOP CO-LOCATED
!                        WITH TEMP

!     PRESSURE LIMIT FOR SATOB CHECKS
!     VARIABLE / TYPE /                   MEANING
!     --------   ----                     -------
!      RP500      R     PRESSURE LIMIT HIGH/LOW LEVEL WINDS
!     SURFACE ANALYSIS LIMITS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      RSNOWL(2)  R     SNOW DEPTH LIMITS
!      RSNSML     R     SMALL VALUE FOR SNOW IN MM OF WATER
!      RTSNOW(2)  R     TEMPERATURE LIMITS FOR SNOW INFORMATION CHECK
!      RRAINT(2)  R     RAIN PERIOD LIMITS
!      RRAINL     R     AMOUNT OF RAIN LIMIT
!      RAINTP     R     PERIOD FOR WHICH RAIN INFORMATION IS USED
!      RSLECL     R     SEA/LAND LIMIT FOR EC SEA/LAND MASK
!      RSLLNM     R     SEA/LAND LIMIT FOR NMC SEA/LAND MASK
!      RAMBNM     R     AMBIGUOUS NMC POINTS
!      RUNPEC     R     UNDEFINED EC POINTS FROM NMC GRID IN EC
!                       SEA/LAND/ICE MASK
!      RNEWWT     R     NEW WATER POINT IN EC SEA/LAND/ICE MASK
!      RNEWIC     R     NEW ICE POINT IN EC SEA/LAND/ICE MASK
!      RWATER     R     WATER POINT IN EC/NMC MASK
!      RICE       R     ICE POINT IN EC/NMC MASK
!      RLAND      R     LAND POINT IN EC/NMC MASK
!      RSTLTL     R     SST LAT. LIMIT
!      RSMOLM     R     HIGHT LIMIT FOR ST. ALT. - MODEL HEIGHT

REAL_B :: RTIMRN(2)
REAL_B :: RTMLIM
REAL_B :: RTTLIM
REAL_B :: RRHLIM
REAL_B :: RPWCLM
REAL_B :: RHLTLM
REAL_B :: RTSHLM
REAL_B :: RFGHE1
REAL_B :: RFGHE2
REAL_B :: RSTMPP
REAL_B :: RERRPP
REAL_B :: RPPADJ
REAL_B :: RPPDIF
REAL_B :: RPPLMT
REAL_B :: RLTMAX
REAL_B :: RLTMIN
REAL_B :: RLNMAX
REAL_B :: RLNMIN
REAL_B :: ATOL
REAL_B :: RLTLIM
REAL_B :: RLTPAO
REAL_B :: RSTBNL
REAL_B :: RSTBSL
REAL_B :: RAVRWS
REAL_B :: RDF060
REAL_B :: RDF110
REAL_B :: RDF140
REAL_B :: RPP300
REAL_B :: RPP50
REAL_B :: RPP10
REAL_B :: RZZ50
REAL_B :: RMINDP(2)
REAL_B :: RMAXDP(2)
REAL_B :: RMINER
REAL_B :: RMAXER
REAL_B :: RH300
REAL_B :: RH800
REAL_B :: RH1700
REAL_B :: RH2300
REAL_B :: RH3700
REAL_B :: RP1000
REAL_B :: RP850
REAL_B :: RP700
REAL_B :: RHTWLM
REAL_B :: DPSYNT
REAL_B :: RP500
REAL_B :: RSNOWL(2)
REAL_B :: RTSNOW(2)
REAL_B :: RRAINT(2)
REAL_B :: RRAINL
REAL_B :: RAINTP
REAL_B :: RSNSML
REAL_B :: RSLECL
REAL_B :: RSLLNM
REAL_B :: RAMBNM
REAL_B :: RUNPEC
REAL_B :: RNEWWT
REAL_B :: RNEWIC
REAL_B :: RWATER
REAL_B :: RICE
REAL_B :: RLAND
REAL_B :: RSTLTL
REAL_B :: RSMOLM
REAL_B :: RICELM
INTEGER_M :: NSYDAT
INTEGER_M :: NPFLIM
INTEGER_M :: NFLLIM(2)
INTEGER_M :: NDEX
INTEGER_M :: NHTLIM
INTEGER_M :: NCLTOP
INTEGER_M :: NCLBTM
INTEGER_M :: NPTBND
INTEGER_M :: NPLTFL
INTEGER_M :: NPLATF(8)

!-----------------------------------------------------------------------

END MODULE LIMITS
