      SUBROUTINE SETCOMCM(KOUT)

!**** SUBROUTINE SETCOMCM - DEFINE SOME CMA GENERAL COMMON VARIABLES

!        D. VASILJEVIC   ECMWF     05/9/94

!     PURPOSE
!     -------

!        DEFINE SOME CMA GENERAL COMMON VARIABLES

!**   INTERFACE
!     ---------

!        CALL SETCOMCM(KOUT)
!     WHERE:
!           KOUT = OUTPUT UNIT

!        SETCOMCM IS CALLED FROM SUBROUTINES

!**   METHOD
!     ------

!-----------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXGRCL
      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXDEP   ,NMXUPD   ,
     &            NMXNVO   ,NMXVAR   ,NMXVPL   ,NMXOTP   ,NMXOCT   ,
     &            NMXSATS  ,NMXTOCH  ,NMXATOCH ,NMXSSMCH ,NMXMSUCH ,
     &            NMXSSUCH ,NMXAMSUCH,NMXASSUCH,NMXBEL   ,NMXBFL   ,
     &            NMXBREL  ,NMXTDBL  ,NMXHEL   ,NMXFHL   ,NMXTDHL  ,
     &            NMXCRL   ,NMXDDRS  ,NMXDCL

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.       SHARED CMA GENERAL COMMON VARIABLES
!                 -----------------------------------


!*          1.1   MAX. NO. OF ADDITIONAL OBS. DEPARTURES

      NMXDEP  =        5

!*          1.2   MAX. NO. OF UPDATES

      NMXUPD  =        5

!*          1.3   MAX. NO. OF LEVELS

      NMXNVO  =      300

!*          1.4   MAX. NO. OF VARIABLES

      NMXVAR  =       68

!*          1.4.1 MAX. NO. OF VARIABLES PER LEVEL

      NMXVPL  =        7

!*          1.5   MAX. NO. OF OBS. TYPES

      NMXOTP  =       10

!*          1.6   MAX. NO. OF OBS. CODE TYPES

      NMXOCT  =       11

!*          1.7   MAX. NO. TOVS/ATOVS/SSMI CHANNELS


!*          1.7.1   TOVS CHANNELS


!*          1.7.1.1 MAX. NO. TOVS CHANNELS

      NMXTOCH =       27

!*          1.7.1.2 MAX. NO. OF MSU CHANNELS

      NMXMSUCH=        4

!*          1.7.1.3 MAX. NO. OF SSU CHANNELS

      NMXSSUCH=        3

!*          1.7.2   ATOVS CHANNELS


!*          1.7.2.1 MAX. NO. TOVS CHANNELS

      NMXATOCH =       27

!*          1.7.2.2 MAX. NO. OF MSU CHANNELS

      NMXAMSUCH=        4

!*          1.7.2.3 MAX. NO. OF SSU CHANNELS

      NMXASSUCH=        3

!*          1.7.3   SSMI CHANNELS

      NMXSSMCH=        7

!*          1.8   MAX. LENGTH OF CMA REPORT BODY ENTRY


!*          1.8.1 MAX. LENGTH OF CMA FIXED PART OF A BODY ENTRY

      NMXBFL  =       20

!*          1.8.2 MAX. LENGTH OF CMA RUN DEPENDENT PART OF A
!                 BODY ENTRY

      NMXBREL = NMXUPD*(4+NMXDEP)

!*          1.8.3 MAX. LENGTH OF CMA OBS./CODE TYPE DEPENDENT PART OF
!                 BODY ENTRY

      NMXTDBL =        7

!*          1.8.4 COMBINE

      NMXBEL  = NMXBFL + NMXBREL + NMXTDBL

!*          1.9   MAX. LENGTH OF CMA REPORT HEADER


!*          1.9.1 MAX. LENGTH OF CMA FIXED PART REPORT HEADER

      NMXFHL  =  41

!*          1.9.2 MAX. LENGTH OF CMA OBS./CODE TYPE DEPENDENT PART
!                 OF REPORT HEADER

!     NMXTDHL =  2 + 15 + 7 + 8 + 40*5 + 31*4 +15
      NMXTDHL =  2 + 15 + 7 + 16 + 43*7 + 6 + 31*4 + 15

!*          1.9.3 COMBINE

      NMXHEL  = NMXFHL + NMXTDHL

!*          1.10  MAX. LENGTH OF CMA REPORT/GLOBAL ARRAY

      NMXCRL  = NMXHEL +
     &          NMXVAR*NMXBEL +
     &          NMXNVO*NMXBEL*NMXVPL

      NMXGICML=        1
!     NMXGRCML=   NMXCRL
      NMXGRCML=   MAX(NMXCRL,JPMXGRCL)

!*          1.11  NUMBER OF CMA DDRS AND THEIR LENGTHS

      NMXDDRS =        2
      NMXDCL  =     3072

!*          1.12  MAX. NO. OF SATELLITES

      NMXSATS  =       6
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SETCOMCM
