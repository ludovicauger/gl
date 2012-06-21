SUBROUTINE CMFDBACK

!**** SUBROUTINE CMFDBACK - START-UP OF OLD CMA FEEDBACK

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        START-UP FOR OLD CMA FEEDBACK

!**   INTERFACE
!     ---------


!     METHOD
!     ------


!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMRUN   , ONLY : LMPP
USE PARCMA   , ONLY : JPMXGICL ,JPMXICRL ,JPMXICHL ,JPMXICBL ,&
            &JPMXICDL ,JPMXOCRL ,JPMXOCHL ,JPMXOCBL ,JPMXOCDL ,&
            &JPMXOTP  ,JPMXOCT
USE YOMCMA   , ONLY : NMXGRCML
USE PAROCMA  , ONLY : JPXROCML ,JPXOCMRL ,JPMXROWS
USE YOMOCMA  , ONLY : LOCMAF
USE YOMGLP   , ONLY : LINCREM  ,LCANARI
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE
REAL_B ::&
 &ZIREPORT(JPMXOCRL)  ,  ZIHEADER(JPMXOCHL)  ,  ZIBODYE(JPMXOCBL)&
 &,ZICMDDR1(JPMXOCDL)  ,  ZICMDDR2(JPMXOCDL)&

!    1,ZIGLOCMA(JPMXGRCL)
!--   Modified to be an automatic array with JPMXGRCL => NMXGRCML@yomcma.h
 &,ZIGLOCMA(NMXGRCML)&

#ifdef OCMA
 &,ZGLOCMA (JPXGLOCM)  ,  ZIRWOCMA(JPXROCML)  ,  ZOCMAREP(JPXOCMRL)&
#else
 &,ZGLOCMA (       1)  ,  ZIRWOCMA(JPXROCML)  ,  ZOCMAREP(JPXOCMRL)
#endif

!-----------------------------------------------------------------------

INTEGER_M ::&
 &IIREPORT(JPMXICRL)  ,  IIHEADER(JPMXICHL)  ,  IIBODYE(JPMXICBL)&
 &,IICMDDR1(JPMXICDL)  ,  IICMDDR2(JPMXICDL)&


 &,IIGLOCMA(JPMXGICL)&

 &,ICMPROR (JPMXOCT,JPMXOTP) , ICMREPE (JPMXOCT,JPMXOTP)&
 &,ICMREPR (JPMXOCT,JPMXOTP) , IDUMMY  (JPMXOCT,JPMXOTP)&

#ifdef OCMA
 &,IGLOCMA (JPXGLOCM)  ,  IIRWOCMA(JPXROCML)  ,  IOCMAREP(JPXOCMRL)&
#else
 &,IGLOCMA (       1)  ,  IIRWOCMA(JPXROCML)  ,  IOCMAREP(JPXOCMRL)&
#endif

 &,ITABLE  (JPMXROWS)&

 &,IOCMPROR(JPMXOCT,JPMXOTP)&
 &,IOCMREPE(JPMXOCT,JPMXOTP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: KBP, KVAL, KVAR

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLRUN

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

#ifdef OCMA
EQUIVALENCE &
!    1 (ZIREPORT(1),IIREPORT(1))
!    2,(ZIHEADER(1),IIHEADER(1))
!    3,(ZIBODYE (1),IIBODYE (1))
!    4 (ZICMDDR1(1),IICMDDR1(1))
!    5,(ZICMDDR2(1),IICMDDR2(1))
!    6,(ZIGLOCMA(1),IIGLOCMA(1))
 &(ZGLOCMA (1),IGLOCMA (1))&
 &,(ZIRWOCMA(1),IIRWOCMA(1))&
 &,(ZOCMAREP(1),IOCMAREP(1))
#endif

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             INITIALISE COMMON VARIABLES
!                       ---------------------------

CLRUN = 'CMFDBACK'

!*          1.1         DEFINE I/O DEVICE NUMBERS

!     CALL SUIOD  (CLRUN)

!*          1.2         DEFINE NUMERICAL CONSTANTS

!     LLRNAML = .TRUE.
!     CALL SUNUMC(NOUT,LLRNAML)

!*          1.3         PRESET COMMON VARIABLES

!     CALL SETCOM (CLRUN)

!*          1.4         DEFINE RUN

!     CALL DEFRUN (CLRUN)

!*          1.5         DEFINE VARIOUS LIMITS

CALL SULIM

!*          1.6         DEFINE VARIABLE NUMBERS

CALL SUVNMB(NOUT)

!*          1.7         DEFINE LEVEL/LAYER STRUCTURES

CALL SULEVLAY

!*          1.8         DEFINE OBS./CODE TYPES

CALL SUCMOCTP(NOUT)

!*          1.9         DEFINE EVENTS

CALL SUEVENTS(NOUT)

!*          1.10        DEFINE FLAGS

CALL SUFLTXT(NOUT)

!*          1.11        DEFINE CODES

CALL SUCODES

!*          1.12        DEFINE CMA RELATED PARAMETERS

CALL SUCMA(LINCREM,LCANARI,NMDI)

!*          1.13        DEFINE OLD CMA RELATED PARAMETERS

IF(LOCMAF)      THEN
  CALL SUOCMA(CLRUN)
ENDIF

!*          1.14        DEFINE SATELLITE ID's AND RETRIEVAL TYPES

CALL SUSATID
CALL SUSATRET

!*          1.15        GET MODEL DESCRIPTORS

CALL MDLDDR
!*
!-----------------------------------------------------------------------

!        2.             PRINT RUN DESCRIPTION
!                       ---------------------

CALL PREAMB(CLRUN)
!*
!-----------------------------------------------------------------------

!        3.             BRANCH OFF
!                       ----------


!*          3.1         MPP RUN

IF(LMPP     )      THEN
  WRITE(NOUT,'(''0CMFDBACK; MPP OPTION NOT IMPLEMENTED YET'')')
  CALL ABOR1('SUBROUTINE CMFDBACK')
ELSE
  CALL CFDBASIN(CLRUN,&
   &ZICMDDR1,ZICMDDR2,&
   &IICMDDR1,IICMDDR2,&
   &ZIREPORT,ZIHEADER,ZIBODYE ,&
   &IIREPORT,IIHEADER,IIBODYE ,&
   &ZIGLOCMA,IIGLOCMA,&
   &ICMPROR ,ICMREPE ,ICMREPR ,&
   &ZIRWOCMA,IIRWOCMA,&
   &ZGLOCMA ,IGLOCMA ,ITABLE  ,&
   &ZOCMAREP,IOCMAREP,&
   &IOCMPROR,IOCMREPE          )
ENDIF
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

RETURN
END SUBROUTINE CMFDBACK
