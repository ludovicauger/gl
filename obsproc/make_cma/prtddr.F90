SUBROUTINE PRTDDR(CDDDR,PCMDDR,KCMDDR)

!**** SUBROUTINE PRTDDR - PRINT CMA DDRS

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        CMA DDR PRINT OUT

!**   INTERFACE
!     ---------

!        CALL PRTDDR(CDDDR,PCMDDR,KCMDDR)
!     WHERE:
!           CDDDR   = 'DDR 1'/DDR 2'  
!           PCMDDR  = DDR TO BE PRINTED
!           KCMDDR  = DDR TO BE PRINTED

!        PRTDDR IS CALLED BY

!     METHOD
!     ------

!        CMA DDR IS PRINTED.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXDCL
USE YOMCMDDR , ONLY : NCD1IL   ,NCD1LFS  ,NCD1LSS  ,NCD2IL   ,&
            &NCD2LFS  ,NCD2LSS
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE
CHARACTER*(*)CDDDR

!-----------------------------------------------------------------------

REAL_B ::PCMDDR(NMXDCL)

!-----------------------------------------------------------------------

INTEGER_M ::KCMDDR(NMXDCL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IENDCH, IENDIN, IENDRE, ISTCH, ISTIN, ISTRE,&
             &JCHA, JINT, JREA, KBP, KVAL, KVAR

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

!        1.             PRINT CMA DDR
!                       -------------

ISTIN  =  0
ISTRE  =  0
ISTCH  =  0
IENDIN =  0
IENDRE =  0
IENDCH =  0
IF(CDDDR == 'DDR 1')           THEN
  WRITE(NOUT,'(''0******** CMA FIRST DDR *********'')')
  ISTIN  =  1
  ISTRE  =  KCMDDR(NCD1IL ) + 1
  ISTCH  =  KCMDDR(NCD1IL ) + KCMDDR(NCD1LFS) + 1
  IENDIN =  KCMDDR(NCD1IL )
  IENDRE =  KCMDDR(NCD1IL ) + KCMDDR(NCD1LFS)
  IENDCH =  KCMDDR(NCD1IL ) + KCMDDR(NCD1LFS) + KCMDDR(NCD1LSS)
ELSEIF(CDDDR == 'DDR 2')      THEN
  WRITE(NOUT,'(''0******** CMA SECOND DDR *********'')')
  ISTIN  =  1
  ISTRE  =  KCMDDR(NCD2IL ) + 1
  ISTCH  =  KCMDDR(NCD2IL ) + KCMDDR(NCD2LFS) + 1
  IENDIN =  KCMDDR(NCD2IL )
  IENDRE =  KCMDDR(NCD2IL ) + KCMDDR(NCD2LFS)
  IENDCH =  KCMDDR(NCD2IL ) + KCMDDR(NCD2LFS) + KCMDDR(NCD2LSS)
ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRTDDR'')')
  WRITE(NOUT,'('' NOT KNOWN DDR; CDDDR='',A)') CDDDR
  CALL ABOR1('SUBROUTINE PRTDDR')
ENDIF

!*          1.1         INTEGR SECTION

WRITE(NOUT,'('' INTEGER SECTION'')')
DO JINT =  ISTIN  , IENDIN
  WRITE(NOUT,'('' '',I4,1X,I10)') JINT,KCMDDR(JINT)
ENDDO

!*          1.2         REAL SECTION

WRITE(NOUT,'('' REAL SECTION'')')
DO JREA =  ISTRE  , IENDRE
  WRITE(NOUT,'('' '',I4,1X,F10.2)') JREA,PCMDDR(JREA)
ENDDO

!*          1.3         CHARACTER SECTION

WRITE(NOUT,'('' CHARACTER SECTION'')')
DO JCHA =  ISTCH  , IENDCH
  WRITE(NOUT,'('' '',I4,1X,A)') JCHA,KCMDDR(JCHA)
ENDDO
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE PRTDDR
