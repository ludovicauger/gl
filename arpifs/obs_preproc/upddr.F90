SUBROUTINE UPDDR(KCURPO)

!**** *UPDDR* - UPDATE THE DDR OF COMPRESSED CMA FILE

!          HEIKKI JARVINEN      ECMWF       15/SEP/1995

!*    PURPOSE
!     -------

!           UPDATE THE DDR OF COMPRESSED CMA FILE

!*    INTERFACE
!     ---------

!*    ***CALL* *UPDDR(KCURPO)
!     WHERE KCURPO = POINTER TO THE CURRENT REPORT IN ROBSAR

!*    METHOD
!     ------

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------

!*   ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,&
            &NPAOB    ,NSCATT   ,NRARAD
USE YOMCMDDR , ONLY : NCD1DR   ,NCD1TO   ,NCD1NSY  ,NCD1NAI  ,&
            &NCD1NSA  ,NCD1NDB  ,NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,&
            &NCD1NT   ,NCD1NPA  ,NCD1SC   ,NCD1NRR  ,NCD1AL
USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMOCH   ,NCDTBP   ,NCDTOC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCURPO



!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMOCH, ICMOTP, ICMRLN, ICODTP


!*
#include "fcobs.h"
!     ----------------------------------------------------------------

!        1.       NUMBER OF DATA RECORDS
!                 ----------------------

MOBDD1(NCD1DR) = MOBDD1(NCD1DR)-1
!*
!     UPDATED IN "COMPRES":
!     - NCD1MR = MAXIMUM LENGTH OF DATA RECORD
!     - NCD1RM = MAXIMUM LENGTH OF CMA REPORT
!     - NCD1AL = TOTAL LENGTH OF CMA IF ANY LEVELS ARE REMOVED
!*
!     ----------------------------------------------------------------

!        2.       TOTAL NUMBER OF OBSERVATIONS
!                 ----------------------------

MOBDD1(NCD1TO) = MOBDD1(NCD1TO)-1
!*
!     ----------------------------------------------------------------

!        3.       NUMBER OF OBSERVATIONS OF DIFFERENT TYPES
!                 -----------------------------------------

ICMOTP = INTREA(ROBSAR(KCURPO+NCMOTP))
!*
!           3.1   SYNOP

IF(ICMOTP == NSYNOP) THEN
  MOBDD1(NCD1NSY) = MOBDD1(NCD1NSY)-1
!*
!           3.2   AIREP

ELSEIF(ICMOTP == NAIREP) THEN
  MOBDD1(NCD1NAI) = MOBDD1(NCD1NAI)-1
!*
!           3.3   SATOB

ELSEIF(ICMOTP == NSATOB) THEN
  MOBDD1(NCD1NSA) = MOBDD1(NCD1NSA)-1
!*
!           3.4   DRIBU

ELSEIF(ICMOTP == NDRIBU) THEN
  MOBDD1(NCD1NDB) = MOBDD1(NCD1NDB)-1
!*
!           3.5   TEMP

ELSEIF(ICMOTP == NTEMP) THEN
  MOBDD1(NCD1NTE) = MOBDD1(NCD1NTE)-1
!*
!           3.6   PILOT

ELSEIF(ICMOTP == NPILOT) THEN
  MOBDD1(NCD1NPI) = MOBDD1(NCD1NPI)-1
!*
!           3.7   SATEM

ELSEIF(ICMOTP == NSATEM) THEN
  ICMOCH = INTREA(ROBSAR(KCURPO+NCMOCH))
  ICODTP = IBITS(ICMOCH, NCDTBP, NCDTOC)
  IF(ICODTP == NSTMCD .OR. ICODTP == NSTOVS) THEN
    MOBDD1(NCD1NSM) = MOBDD1(NCD1NSM)-1
  ELSE
    MOBDD1(NCD1NT ) = MOBDD1(NCD1NT )-1
  ENDIF
!*
!           3.8   PAOB

ELSEIF(ICMOTP == NPAOB ) THEN
  MOBDD1(NCD1NPA) = MOBDD1(NCD1NPA)-1
!*
!           3.9   SCATT

ELSEIF(ICMOTP == NSCATT) THEN
  MOBDD1(NCD1SC ) = MOBDD1(NCD1SC )-1
!*
!           3.10  RAW RADIANCE

ELSEIF(ICMOTP == NRARAD) THEN
  MOBDD1(NCD1NRR) = MOBDD1(NCD1NRR)-1
ENDIF
!*
!     ----------------------------------------------------------------

!        4.       TOTAL LENGTH OF CMA
!                 -------------------

ICMRLN = INTREA(ROBSAR(KCURPO+NCMRLN))
MOBDD1(NCD1AL) = MOBDD1(NCD1AL)-ICMRLN
!*
!     -----------------------------------------------------------------

!        5.       RETURN
!                 ------
RETURN
END SUBROUTINE UPDDR


