      SUBROUTINE UPDOBS(KSLOT)

!**** SUBROUTINE UPDOBS - UPDATE OBS. (CMA) DDR

!        D. VASILJEVIC   ECMWF     20/01/1992

!     PURPOSE
!     -------

!        UPDATE CMA DDRS

!**   INTERFACE
!     ---------

!        CALL UPDOBS(KSLOT)
!     WHERE KSLOT = SLOT NUMBER

!        UPDOBS IS CALLED FROM SUBROUTINE STEPO

!     METHOD
!     ------


!     EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------

!        Heikki Jarvinen 95-09-20 : New CMA- file format
!        MATS HAMRUD     95-09-20 : New CMA- file format

!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : CNMEXP   ,NCONF    ,NSTOP    ,LOBSC1   ,
     &            LOBSREF
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL  ,NUPTRA
      USE YOMCMA   , ONLY : NDEPLISL ,NDEPLIST
      USE YOMOBA   , ONLY : MOBDD1   ,MOBDD2   ,COBDD1
      USE YOMCMDDR , ONLY : NCD1NUP  ,NCD1CON  ,NCD1NST  ,NCD1EN1  ,
     &            NCD1EN16 ,NCD2NS   ,NCD2SD
      USE YOMANCS  , ONLY : NMDI     ,NOBITS
      USE YOMDIMO  , ONLY : NOBFNUM

      IMPLICIT LOGICAL(L)


#include "fcobs.h"
!     ------------------------------------------------------------------

!        1.       FIRST DDR.
!                 ----------

      ISLOT=MIN(KSLOT,NOBFNUM)
!*          1.1  NO. OF UPDATES 

      IF(NCONF.NE.151.OR.NCONF.NE.101) THEN
        MOBDD1(NCD1NUP,ISLOT) = NUPTRA
      ENDIF

!*          1.2  EXP. NAME

      COBDD1(ISLOT)(NCD1EN1:NCD1EN16) = CNMEXP
      

!*          1.3  IFS CONFIGURATION

      MOBDD1(NCD1CON,ISLOT) = NCONF

!*          1.4  NSTOP

      MOBDD1(NCD1NST,ISLOT) = NSTOP      

!     ------------------------------------------------------------------

!        2.       SECOND DDR.
!                 -----------


!*          2.1  NO OF SIMULATIONS PERFORMED

      IF(MOBDD2(NCD2NS,ISLOT).NE.NMDI)                  THEN
        IF(NDIAG.NE.0.AND..NOT.LOBSC1.AND..NOT.LOBSREF) THEN
          IF(NSIM4D.NE.NSIM4DL)                         THEN
            MOBDD2  (NCD2NS,ISLOT) = NSIM4D + 1
          ELSE
            MOBDD2  (NCD2NS,ISLOT) = MOBDD2(NCD2NS,ISLOT) + 1
          ENDIF
        ENDIF
      ENDIF

!*         2.2  LIST OF ADDITIONAL DEPARTURES

      IF(MOBDD2(NCD2SD,ISLOT).NE.NMDI) THEN
        IMAXB = MIN(NDEPLISL,NOBITS*MOBDD2(NCD2SD,ISLOT)-1)
        IMAXB = MIN(IMAXB,NSIM4D)
        DO JBIT=0,IMAXB
          IWORD = NCD2SD+1+JBIT/NOBITS
          IBIT  = MOD(JBIT,NOBITS)
          MOBDD2(IWORD,ISLOT)=INSERT(MOBDD2(IWORD,ISLOT),
     &     NDEPLIST(JBIT),IBIT)
        ENDDO
      ENDIF    

      RETURN
      END SUBROUTINE UPDOBS



