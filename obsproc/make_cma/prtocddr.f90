SUBROUTINE PRTOCDDR(CDDDR,PCMDDR,KCMDDR)

!**** SUBROUTINE PRTOCDDR - PRINT OLD CMA DDRS

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        OLD CMA DDR PRINT OUT

!**   INTERFACE
!     ---------

!        CALL PRTOCDDR(CDDDR,PCMDDR,KCMDDR)
!     WHERE:
!           CDDDR   = 'DDR 1'/DDR 2'  
!           PCMDDR  = DDR TO BE PRINTED
!           KCMDDR  = DDR TO BE PRINTED

!        PRTOCDDR IS CALLED BY

!     METHOD
!     ------

!        OLD CMA DDR IS PRINTED.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMOCMA  , ONLY : NMXOCMDL
USE YOMOCMAF , ONLY : NOCM1LN  ,NOCM1IL  ,NOCM1P1  ,NOCM2LN  ,&
            &NOCM2IL  ,NOCM2P1  ,NOCM2P2
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE
CHARACTER*(*)CDDDR

!-----------------------------------------------------------------------

REAL_B ::PCMDDR(NMXOCMDL)

!-----------------------------------------------------------------------

INTEGER_M ::KCMDDR(NMXOCMDL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDDRCLN, IDDRILN, IDDRLN, IDDRRLN, IENDCS,&
             &IENDIS, IENDRS, ISTCS, ISTIS, ISTRS, JCHA, &
             &JINT, JREA, KBP, KVAL, KVAR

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

!        1.             PRINT OLD CMA DDRS
!                       ------------------

IF(CDDDR == 'DDR 1')           THEN
  WRITE(NOUT,'(''0******** OLD CMA FIRST DDR *********'')')
  IDDRLN  = KCMDDR(NOCM1LN)
  IDDRILN = KCMDDR(NOCM1IL)
  IDDRRLN = 0
  IDDRCLN = IDDRLN - (IDDRILN+IDDRRLN)

  ISTIS   = 1
  IENDIS  = IDDRILN
  ISTRS   = 0
  IENDRS  = ISTRS + IDDRRLN - 1
  ISTCS   = KCMDDR(NOCM1P1)
  IENDCS  = IDDRLN
ELSEIF(CDDDR == 'DDR 2')      THEN
  WRITE(NOUT,'(''0******** OLD CMA SECOND DDR *********'')')
  IDDRLN  = KCMDDR(NOCM2LN)
  IDDRILN = KCMDDR(NOCM2IL)
  IDDRRLN = KCMDDR(NOCM2P2) - KCMDDR(NOCM2P1)
  IDDRCLN = IDDRLN - (IDDRILN+IDDRRLN)

  ISTIS   = 1
  IENDIS  = IDDRILN
  ISTRS   = IDDRILN +1
  IENDRS  = ISTRS + IDDRRLN - 1
  ISTCS   = IDDRILN + IDDRRLN + 1
  IENDCS  = ISTCS + IDDRCLN - 1
ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRTOCDDR'')')
  WRITE(NOUT,'('' NOT KNOWN DDR; CDDDR='',A)') CDDDR
  CALL ABOR1('SUBROUTINE PRTOCDDR')
ENDIF

!*          1.1         INTEGR SECTION

WRITE(NOUT,'('' INTEGER SECTION'')')
DO JINT =  ISTIS , IENDIS
  WRITE(NOUT,'('' '',I4,1X,I10)') JINT,KCMDDR(JINT)
ENDDO

!*          1.2         REAL SECTION (THERE IS NOT ONE)

WRITE(NOUT,'('' REAL SECTION'')')
DO JREA =  ISTRS , IENDRS
  WRITE(NOUT,'('' '',I4,1X,F10.2)') JREA,PCMDDR(JREA)
ENDDO

!*          1.3         CHARACTER SECTION

WRITE(NOUT,'('' CHARACTER SECTION'')')
DO JCHA =  ISTCS  , IENDCS
  WRITE(NOUT,'('' '',I4,1X,A)') JCHA,KCMDDR(JCHA)
ENDDO
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE PRTOCDDR
