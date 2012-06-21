      SUBROUTINE SULIM

!**** SUBROUTINE SULIM - SETUP LIMITS

!        D. VASILJEVIC    ECMWF   06/09/1994

!**   PURPOSE
!     -------

!        SETUP LIMITS

!**   INTERFACE
!     ---------

!        CALL SULIM

!        SULIM IS CALLED BY

!**   METHOD
!     ------

!        NECESSARY LIMITS ARE DEFINED.

!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMLIM   , ONLY : NLAT90   ,NLAT20   ,NCENYEAL ,NSTBSID1 ,
     &            NSTBSID2 ,NSTBSID3 ,NSTBSID4 ,NSTBSID5 ,NFLLIMOP ,
     &            NSYCCHA  ,RLAT90   ,RLAT20   ,RLON360  ,RLON0    ,
     &            RCONLIM  ,RP700    ,RP250    ,RERRPP   ,RPPADJ   ,
     &            RPPLMT   ,RPPDIF   ,RRHLIM   ,RRHTLIM
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

!*       1.       NUMERICAL LIMITS
!                 ----------------


!*          1.1   LAT./LON. LIMITS

      NLAT90 = 9000
      RLAT90 =   90.
      NLAT20 = 2000
      RLAT20 =   20.
      RLON360=  360.
      RLON0  =    0.

!*          1.2   CONVERGENCE LIMIT

      RCONLIM=1.

!*          1.3   TIME LIMITS

      NCENYEAL = 50

!*          1.4   PRESSURE LIMITS

      RP700    = 70000.
      RP250    = 25000.

!*          1.5   SATOB STATION ID. LIMITS

      NSTBSID1 = 100
      NSTBSID2 = 200
      NSTBSID3 = 300
      NSTBSID4 = 400
      NSTBSID5 = 500

!*          1.6   FLAG LIMITS (OBSPROC USE ONLY)

      NFLLIMOP(1)=   1
      NFLLIMOP(2)=   2
      NFLLIMOP(3)=   3
 
!*          1.7   RELATIVE HUMIDITY LIMITS

      RRHLIM  =   0.2
      RRHTLIM = 233.

!*          1.8   MSL PRESSURE CORRECTION (DUE TO SYNOP CODE CHANGE)
!                 LIMITS

      NSYCCHA = 19820430  
      RERRPP  =   106000.
      RPPADJ  =    10000.
      RPPLMT  =   100000.
      RPPDIF  =     3000.
!*
!-----------------------------------------------------------------------

!        2.       SETUP DONE
!                 ----------

      WRITE(NOUT,'(''0NUMERICAL LIMITS SETUP'')')
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SULIM
