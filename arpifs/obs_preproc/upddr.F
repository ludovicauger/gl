      SUBROUTINE UPDDR(KCURPO,KSLOT)

!**** *UPDDR* - UPDATE THE DDR OF COMPRESSED CMA FILE

!          HEIKKI JARVINEN      ECMWF       15/SEP/1995

!*    PURPOSE
!     -------

!           UPDATE THE DDR OF COMPRESSED CMA FILE

!*    INTERFACE
!     ---------

!*    ***CALL* *UPDDR(KCURPO)
!     WHERE KCURPO = POINTER TO THE CURRENT REPORT IN ROBSAR
!           KSLOT  = CURRENT TIME SLOT

!*    METHOD
!     ------

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------

!*   ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,
     &            NPAOB    ,NSCATT   ,NRARAD
      USE YOMCMDDR , ONLY : NCD1DR   ,NCD1TO   ,NCD1NSY  ,NCD1NAI  ,
     &            NCD1NSA  ,NCD1NDB  ,NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,
     &            NCD1NT   ,NCD1NPA  ,NCD1SC   ,NCD1NRR  ,NCD1AL
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMOCH   ,NCDTBP   ,
     &            NCDTOC

      IMPLICIT LOGICAL (L)

!*
#include "fcobs.h"
!     ----------------------------------------------------------------

!        1.       NUMBER OF DATA RECORDS
!                 ----------------------

      MOBDD1(NCD1DR,KSLOT) = MOBDD1(NCD1DR,KSLOT)-1
!*
!     UPDATED IN "COMPRES":
!     - NCD1MR = MAXIMUM LENGTH OF DATA RECORD
!     - NCD1RM = MAXIMUM LENGTH OF CMA REPORT
!     - NCD1AL = TOTAL LENGTH OF CMA IF ANY LEVELS ARE REMOVED
!*
!     ----------------------------------------------------------------

!        2.       TOTAL NUMBER OF OBSERVATIONS
!                 ----------------------------

      MOBDD1(NCD1TO,KSLOT) = MOBDD1(NCD1TO,KSLOT)-1
!*
!     ----------------------------------------------------------------

!        3.       NUMBER OF OBSERVATIONS OF DIFFERENT TYPES
!                 -----------------------------------------

      ICMOTP = INTREA(ROBSAR(KCURPO+NCMOTP))
!*
!           3.1   SYNOP

      IF(ICMOTP.EQ.NSYNOP) THEN
        MOBDD1(NCD1NSY,KSLOT) = MOBDD1(NCD1NSY,KSLOT)-1
!*
!           3.2   AIREP

      ELSEIF(ICMOTP.EQ.NAIREP) THEN
        MOBDD1(NCD1NAI,KSLOT) = MOBDD1(NCD1NAI,KSLOT)-1
!*
!           3.3   SATOB

      ELSEIF(ICMOTP.EQ.NSATOB) THEN
        MOBDD1(NCD1NSA,KSLOT) = MOBDD1(NCD1NSA,KSLOT)-1
!*
!           3.4   DRIBU

      ELSEIF(ICMOTP.EQ.NDRIBU) THEN
        MOBDD1(NCD1NDB,KSLOT) = MOBDD1(NCD1NDB,KSLOT)-1
!*
!           3.5   TEMP

      ELSEIF(ICMOTP.EQ.NTEMP) THEN
        MOBDD1(NCD1NTE,KSLOT) = MOBDD1(NCD1NTE,KSLOT)-1
!*
!           3.6   PILOT

      ELSEIF(ICMOTP.EQ.NPILOT) THEN
        MOBDD1(NCD1NPI,KSLOT) = MOBDD1(NCD1NPI,KSLOT)-1
!*
!           3.7   SATEM

      ELSEIF(ICMOTP.EQ.NSATEM) THEN
        ICMOCH = INTREA(ROBSAR(KCURPO+NCMOCH))
        ICODTP = IBITS(ICMOCH, NCDTBP, NCDTOC)
        IF(ICODTP.EQ.NSTMCD .OR. ICODTP.EQ.NSTOVS) THEN
          MOBDD1(NCD1NSM,KSLOT) = MOBDD1(NCD1NSM,KSLOT)-1
        ELSE
          MOBDD1(NCD1NT ,KSLOT) = MOBDD1(NCD1NT ,KSLOT)-1
        ENDIF
!*
!           3.8   PAOB

      ELSEIF(ICMOTP.EQ.NPAOB ) THEN
        MOBDD1(NCD1NPA,KSLOT) = MOBDD1(NCD1NPA,KSLOT)-1
!*
!           3.9   SCATT

      ELSEIF(ICMOTP.EQ.NSCATT) THEN
        MOBDD1(NCD1SC ,KSLOT) = MOBDD1(NCD1SC ,KSLOT)-1
!*
!           3.10  RAW RADIANCE

      ELSEIF(ICMOTP.EQ.NRARAD) THEN
        MOBDD1(NCD1NRR,KSLOT) = MOBDD1(NCD1NRR,KSLOT)-1
      ENDIF
!*
!     ----------------------------------------------------------------

!        4.       TOTAL LENGTH OF CMA
!                 -------------------

      ICMRLN = INTREA(ROBSAR(KCURPO+NCMRLN))
      MOBDD1(NCD1AL,KSLOT) = MOBDD1(NCD1AL,KSLOT)-ICMRLN
!*
!     -----------------------------------------------------------------

!        5.       RETURN
!                 ------
      RETURN
      END SUBROUTINE UPDDR

