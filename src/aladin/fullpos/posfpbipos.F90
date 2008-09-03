SUBROUTINE POSFPBIPOS(KEBLOCK,CDCONF)

!**** *POSFPBIPOS*  - Reads biperiodicized fields on extension zone, correct them
!                  and writes back to final E-zone buffer.

!**   INTERFACE.
!     ----------
!       *CALL* *POSFPBIPOS(KEBLOCK,CDCONF)*

!     EXPLICIT ARGUMENTS
!     --------------------
!        KEBLOCK : working block number
!        CDCONF  : configuration of work
!                 'A' : dynamic fields
!                 'G' : auxilary surface fields
!                 'P' : surface fields

!     IMPLICIT ARGUMENTS
!     ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       Calls FPNILPHY,FPCORPHY,FPCLIPHY,FPCORDYN

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        G. Radnoti

!     MODIFICATIONS.
!     --------------
!        980909 ORIGINAL
!        R. El Khatib : 99-02-18 interface
!        J. Boutahar: 2000-03-01:new treatment of the Lakes in Fullpos
!        R. El Khatib : 00-04-13 IKIND for fpnilphy
!        R. Randriamampianina remove all *IO* 
!        R. El Khatib : 00-08-23 CFPVT0
!        R. El Khatib : 00-08-18 derived type
!        R. El Khatib : 01-03-26 change IKIND to prevent unexpected abort
!        R. El Khatib : 03-04-17 Fullpos improvments
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad: 31-01-2007 Cleaning + adapt calls to FPCLIPHY and FPNILPHY
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPCLI   ,NFPLAKE
USE YOMFPEZO , ONLY : NFPROMEL ,NEFPSTART,NEFPEND
USE YOMDFPB  , ONLY : HEFPBUF  ,NESTAHFP
USE YOMRFPB  , ONLY : REFPBUF  ,NESTARFP
USE YOMPFPB  , ONLY : GEFPBUF  ,NESTAGFP
USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMRFPDS , ONLY : NRFPOS
USE PTRFPB2  , ONLY : NFPVT0

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KEBLOCK 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZROWE(NFPROMEL,NFPBFOUT) ! output fields
REAL(KIND=JPRB), ALLOCATABLE :: ZCLI(:,:)   ! output climatology & geometry
REAL(KIND=JPRB), ALLOCATABLE :: ZAUX(:,:)   ! auxilary surface fields

LOGICAL :: LLAUX                   ! .T. if auxilary row at disposal
LOGICAL :: LLINTER

INTEGER(KIND=JPIM) :: IEND, IST, IFPLAKE, IBLOC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fpcliphy.intfb.h"
#include "fpcordyn.intfb.h"
#include "fpcorphy.intfb.h"
#include "fpnilphy.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sc2wrgfp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. Preparations

IST =NEFPSTART(KEBLOCK)
IEND=NEFPEND(KEBLOCK)

! Dirty trick indeed : FPLAKE should not be called inside FPCORPHY !
IFPLAKE=NFPLAKE
NFPLAKE=0
IBLOC=0
!     ------------------------------------------------------------------

!*       2. Read fields, correct them and write back

SELECT CASE (CDCONF)

CASE ('A')

  CALL SC2RDGFP(NFPROMEL,NFPBFOUT,HEFPBUF,NESTAHFP(KEBLOCK),IST,IEND,ZROWE)
  CALL FPCORDYN(NFPBFOUT,IST,IEND,ZROWE,NFPROMEL)
  CALL SC2WRGFP(NFPROMEL,NFPBFOUT,HEFPBUF,NESTAHFP(KEBLOCK),IST,IEND,ZROWE)

CASE ('G')

  CALL SC2RDGFP(NFPROMEL,NFPBFOUT,GEFPBUF,NESTAGFP(KEBLOCK),IST,IEND,ZROWE)
  ALLOCATE(ZCLI(NFPROMEL,NRFPOS))
  ALLOCATE(ZAUX(NFPROMEL,NFPVT0))
  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL SC2RDGFP(NFPROMEL,NRFPOS,REFPBUF,NESTARFP(KEBLOCK),IST,IEND,ZCLI)
    CALL FPCLIPHY(NFPBFOUT,IST,IEND,NFPROMEL,NRFPOS,PCLI=ZCLI,PROW=ZROWE)
  ENDIF
  LLAUX=.FALSE.
  CALL FPCORPHY(IBLOC,IST,IEND,NFPROMEL,NFPBFOUT,ZROWE,NFPVT0,ZAUX,NRFPOS, &
   & ZCLI,LLAUX)  
  DEALLOCATE(ZAUX)
  DEALLOCATE(ZCLI)
  CALL SC2WRGFP(NFPROMEL,NFPBFOUT,GEFPBUF,NESTAGFP(KEBLOCK),IST,IEND,ZROWE)

CASE ('P')

  CALL SC2RDGFP(NFPROMEL,NFPBFOUT,HEFPBUF,NESTAHFP(KEBLOCK),IST,IEND,ZROWE)
  ALLOCATE(ZCLI(NFPROMEL,NRFPOS))
  ALLOCATE(ZAUX(NFPROMEL,NFPVT0))
  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL SC2RDGFP(NFPROMEL,NRFPOS,REFPBUF,NESTARFP(KEBLOCK),IST,IEND,ZCLI)
    CALL FPCLIPHY(NFPBFOUT,IST,IEND,NFPROMEL,NRFPOS,PCLI=ZCLI,PROW=ZROWE)
  ENDIF
  ! Use auxilary row if present
  IF (NFPVT0 > 0) THEN
    CALL SC2RDGFP(NFPROMEL,NFPVT0,GEFPBUF,NESTAGFP(KEBLOCK),IST,IEND,ZAUX)
    LLINTER=.FALSE.
    CALL FPNILPHY(NFPBFOUT,IST,IEND,NFPROMEL,NFPVT0,LLINTER,PAUX=ZAUX, &
     & PROW=ZROWE)
    LLAUX=.TRUE.
  ELSE
    LLAUX=.FALSE.
  ENDIF
  CALL FPCORPHY(IBLOC,IST,IEND,NFPROMEL,NFPBFOUT,ZROWE,NFPVT0,ZAUX,NRFPOS, &
   & ZCLI,LLAUX)  
  DEALLOCATE(ZAUX)
  DEALLOCATE(ZCLI)
  CALL SC2WRGFP(NFPROMEL,NFPBFOUT,HEFPBUF,NESTAHFP(KEBLOCK),IST,IEND,ZROWE)
      
CASE DEFAULT

  CALL ABOR1('POSFPBIPOS : UNKNOWN CONFIGURATION')

END SELECT

NFPLAKE=IFPLAKE
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE POSFPBIPOS
