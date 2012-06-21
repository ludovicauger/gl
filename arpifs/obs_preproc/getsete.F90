SUBROUTINE GETSETE(KP,&
                  &PREF1,PREF2,PVAL,&
                  &PFGERR,PFGCC1,PFGCC2,&
                  &PPERR,POERR,PFERR,PRERR,&
                  &PFGDEP,PANDEP,&
                  &KSTAT,KEVEN1,KEVEN2,KRDBFL,KANFL,&
                  &KVFLAG,KPFLAG)

!**** SUBROUTINE GETSETE - GET/SET BODY ENTRY VALUES

!        D. VASILJEVIC     ECMWF     10/05/01

!     PURPOSE
!     -------

!        GET/SET BODY ENTRY VALUES

!**   INTERFACE
!     ---------

!        CALL GETSEEN(KP,
!                     PREF1,PREF2,PVAL,
!                     PFGERR,PFGCC1,PFGCC2,
!                     PPERR,POERR,PFERR,PRERR,
!                     PFGDEP,PANDEP,
!                     KSTAT,KEVEN1,KEVEN2,KRDBFL,KANFL,
!                     KVFLAG,KPFLAG
!     WHERE:
!            KP      = BODY ENTRY POINTER
!            PREF1   = VERTICAL COORDINATE 1
!            PREF2   = VERTICAL COORDINATE 2
!            PVAL    = OBSERVED VALUE
!            PFGERR  = FG ERROR
!            PFGCC1  = FG CHECK CONSTATAT 1  
!            PFGCC2  = FG CHECK CONSTATAT 2  
!            PPERR   = PERSISTENCE ERROR
!            POERR   = OBSERVATION ERROR
!            PFERR   = FINAL OBSERVATION ERROR
!            PRERR   = REPRESENTATIVNESS ERROR
!            PFGDEP  = FG DEPARTURE
!            PANDEP  = ANALYSIS DEPARTURE
!            KSTAT   = STATUS
!            KEVEN1  = EVENT 1
!            KEVEN2  = EVENT 2
!            KRDBFL  = RDB FLAGS
!            KANFL   = ANALYSIS FLAGS
!            KVFLAG  = VARIABLE FLAG
!            KPFLAG  = VERTICAL COORIDINATE FLAG


!        GETSETE IS CALLED BY SUBROUTINE ????????

!     METHOD
!     ------



!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDB
USE YOMCMBDY , ONLY : NCMBPFBP ,NCMBVFBP ,NCMBFLBP ,NCMBFLOC
USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES ,RADIANS  ,&
            &         RNLATLIM ,RSLATLIM ,RELONLIM ,RWLONLIM ,&
            &         RMINPHOU ,RREDPERR ,EPSMAC   ,RPAPM    ,&
            &         RKELVN   ,RREDPEW1 ,RREDPEW2 ,&
            &         RTICE    ,RTWAT    ,R2ES     ,R3IES    ,&
            &         R3LES    ,R4IES    ,R4LES    ,RTT
USE YOMLUN   , ONLY : NULOUT


!-----------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSTAT,KEVEN1,KEVEN2,KRDBFL,KANFL
INTEGER_M :: KVFLAG,KPFLAG
INTEGER_M :: KP

!-----------------------------------------------------------------------

!     DUMMY REAL SCALARS
REAL_B :: PDD, PFF, PCONF, PTARG

!     DUMMY REAL SCALARS
REAL_B :: PVAL, PREF1, PREF2, &
          &PPERR, POERR, PFERR, PRERR, &
          &PFGERR, PFGCC1, PFGCC2, &
          &PFGDEP, PANDEP


!-----------------------------------------------------------------------

#include "fcobs.h"
#include "stmfun_ifs.h"
#include "openmp_obs.h"
!*

!        1.             PRESET
!                       ------


!*
!-----------------------------------------------------------------------

!        2.             GET/SET VALUES
!                       -------------------------


PREF1  = RMDI
PREF2  = RMDI
PVAL   = RMDI

PFGERR = RMDI
PFGCC1 = RMDI
PFGCC2 = RMDI

PPERR  = RMDI
POERR  = RMDI
PFERR  = RMDI
PRERR  = RMDI

PFGDEP = RMDI
PANDEP = RMDI

KSTAT  = MOBODY(KP,MDBDSTA)
KEVEN1 = MOBODY(KP,MDBDEV1)
KEVEN2 = MOBODY(KP,MDBDEV2)
KRDBFL = MOBODY(KP,MDBRDFL)
KANFL  = MOBODY(KP,MDBFLG )

KVFLAG = IBITS(MOBODY(KP,MDBRDFL),NCMBVFBP+NCMBFLBP,NCMBFLOC)
KPFLAG = IBITS(MOBODY(KP,MDBRDFL),NCMBPFBP+NCMBFLBP,NCMBFLOC)

!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE GETSETE
