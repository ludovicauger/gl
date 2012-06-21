SUBROUTINE SYNOPIN(KSYNP,&
                  &KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,&
                  &LDMESAGE,LDTAKEN)

!**** SUBROUTINE SYNOPIN - PROCESS INPUT SYNOP

!        D. VASILJEVIC     ECMWF     13/12/00 (original 04/07/94)

!     PURPOSE
!     -------

!        PROCESS INPUT SYNOP

!**   INTERFACE
!     ---------

!        CALL SYNOPIN(KSYNP,
!                     KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,
!                     LDMESAGE,LDTAKEN)
!     WHERE:
!            KSYNP   = REPORT POINTER
!            KOBTYP  = OBS. TYPE
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPE SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            LDMESAGE= OUTPUT MESSAGE SWITCH  
!            LDTAKEN = REPORT TAKEN ("ODB" REPORT UPDATED) SWITCH  

!        SYNOPIN IS CALLED BY SUBROUTINE ????????

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        PRLMCHK  - PRELIMINARY CHECKS
!        GETSETE  - GET/SET BODY ENTRY
!        ERRSTAT  - OBS. ERROR
!        SYNOPBE  - UPDATE SYNOP BODY ENTRY
!        PPVAFL   - PRESSURE/VARIABLE FLAG RESET
!        OBINSTP  - INTSTRUMENT TYPE
!        OBSCHAR  - OBS. CHARACTERISTICS

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXVAR
USE YOMDB
USE YOMCMHDR , ONLY : NALFLBP  ,NFLGBP   ,NFLGOC
USE YOMCMBDY , ONLY : NCMBPFBP ,NCMBVFBP ,NCMBFLBP ,NCMBFLOC
USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES ,RADIANS  ,&
            &         RNLATLIM ,RSLATLIM ,RELONLIM ,RWLONLIM ,&
            &         RMINPHOU ,RREDPERR ,EPSMAC   ,RPAPM    ,&
            &         RKELVN   ,RREDPEW1 ,RREDPEW2 ,&
            &         RTICE    ,RTWAT    ,R2ES     ,R3IES    ,&
            &         R3LES    ,R4IES    ,R4LES    ,RTT      ,&
            &         RSYNANMH ,RSYNBARH ,&
            &         RSHIPDH  ,RSANMOMH ,RSBAROMH ,&
            &         RDRIBUDH ,RDANMOMH ,RDBAROMH ,&
            &         RMDB     ,RUPMLIM  ,RDWMLIM  ,EPSBUFR
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMCOD , ONLY : NPRESVC  ,NHEIGVC  ,NPRESCD
USE YOMMKODB , ONLY : LERRPERS ,NMKCMVSE ,NTBMAR   ,NTFMAR   ,&
            &         LTENDCOR ,&
            &         LCHSHIP  ,LCHDRIBU,LSHDRCHO ,LSHDRCHOC
USE YOMLIM   , ONLY : RLAT20   ,RP700    ,RP250   ,NFLLIMOP  ,&
            &         RRHLIM   ,RRHTLIM
USE YOMOERR  , ONLY : RHERR1   ,RHERR2   ,RHERR3
USE YOMERR   , ONLY : LRHERRMO
USE YOMCST   , ONLY : RG
USE YOMCOCTP , ONLY : NSHSCD   ,NABSCD   ,NSHRED   ,NATSHS
USE YOMLUN   , ONLY : NULOUT   ,NULERR


!-----------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP
INTEGER_M :: KSYNP

!     DUMMY LOGICAL SCALARS
LOGICAL LDMESAGE
LOGICAL LDTAKEN

!-----------------------------------------------------------------------

!     LOCAL INTEGER SCALARS
INTEGER_M :: IOBDATE

!     LOCAL LOGICAL SCALARS

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLSTID

!     LOCAL REAL SCALARS
REAL_B :: PDD, PFF, PCONF, PTARG

!-----------------------------------------------------------------------

#include "fcobs.h"
#include "stmfun_ifs.h"
#include "openmp_obs.h"
!*
!        1.             BRANCH OFF
!                       ----------

IF(KCDTYP == NSHSCD .OR. &
  &KCDTYP == NABSCD .OR. &
  &KCDTYP == NSHRED .OR. &
  &KCDTYP == NATSHS       ) THEN
  CALL SHIPIN (KSYNP,&
               &KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,&
               &LDMESAGE,LDTAKEN)
ELSE
  CALL LANSYIN(KSYNP,&
               &KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,&
               &LDMESAGE,LDTAKEN)
ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

2 CONTINUE
RETURN
END SUBROUTINE SYNOPIN
