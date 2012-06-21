SUBROUTINE EXPBUFSC(KREPUQN,KBUFREP,PBUFREP,KLEN,&
                    &KSUP,KSEC0,KSEC1,KSEC2,&
                    &LDFAIL,KERR                  )

!**** SUBROUTINE EXPBUFSC - EXPAND BUFR SECTIONS

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        BUFR SECTIONS EXPANSION

!**   INTERFACE
!     ---------

!        CALL EXPBUFSC(KREPUQN,KBUFREP,PBUFREP,KLEN,
!                      KSUP,KSEC0,KSEC1,KSEC2       )
!     WHERE:
!           KREPUQN  = BUFR REPORT UNIQUE NO.
!           KBUFREP  = BUFR REPORT(S)
!           PBUFREP  = BUFR REPORT(S)
!           KLEN     = BUFR REPORT LEN.
!           KSUP     = BUFR SUP. ARRAY
!           KSEC0    = BUFR SEC. 0
!           KSEC1    = BUFR SEC. 1
!           KSEC2    = BUFR SEC. 2
!           LDFAIL   = FAIL SWITCH
!           KERR     = RETURN ERROR CODE

!        EXPBUFSC IS CALLED BY

!     METHOD
!     ------

!        CRACK BUFR SUPPLEMENTARY ARRAY AND SECTIONS 0, 1 AND 2.

!     EXTERNALS
!     ---------

!        BUS012  - DECODE BUFR SECTIONS 0,1 AND 2
!        ENDRUN  - ABORT

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KERR
INTEGER_M :: KLEN
INTEGER_M :: KREPUQN

!     DUMMY LOGICAL SCALARS
LOGICAL LDFAIL

REAL_B ::PBUFREP(NPBFLI)

!-----------------------------------------------------------------------

INTEGER_M ::&
 &KBUFREP(NPBFLI)&

 &,KSUP   (NPSUP ) , KSEC0  (NPSEC0) , KSEC1 (NPSEC1)&
 &,KSEC2  (NPSEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             EXPAND BUFR SECTIONS
!                       --------------------


!*          1.1         DECODE BUFR SECTIONS 0,1 AND 2

IERR=0
CALL BUS012(KLEN,KBUFREP,KSUP,KSEC0,KSEC1,KSEC2,IERR)
IF(IERR /= 0) THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE EXPBUFSC'')')
  WRITE(NOUT,'('' ERROR EXPANDING BUFR SECTIONS 0,1,2'')')
  WRITE(NOUT,'('' IERR           : '',I10)') IERR
  WRITE(NOUT,'('' BUFR REPORT NO.: '',I10)') KREPUQN
  IF(LDFAIL)       THEN
    CALL ABOR1('SUBROUTINE EXPBUFSC')
  ENDIF
ENDIF

!*          1.2         RETURN ERROR CODE

KERR = IERR
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE EXPBUFSC



