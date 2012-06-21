SUBROUTINE SU3FPOS

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NDGLG    ,NDGSAFPH ,NDGENFPH ,NDLUXG   ,NDGUXG
USE YOMRFPDS , ONLY : NRFPOS
USE YOMWFPDS , ONLY : NWFPOS
USE YOMFPG   , ONLY : RFPLA    ,RFPLO    ,RFPGM    ,RFPNORX  ,&
 & RFPNORY  ,NFPRGPL  
USE YOMGEM   , ONLY : NLOENG   ,R4JP
USE YOMCST   , ONLY : RPI
USE YOMMP    , ONLY : NFRSTLOFF
USE YOMLEG   , ONLY : RLATIG
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMFPEZO , ONLY : EFPGM    ,EFPNORX  ,EFPNORY
#ifdef DOC

!**** *SU3FPOS*  - INITIALIZE FULL-POS level 3

!     PURPOSE.
!     --------
!        INITIALIZE BUFFERS RFPBUF AND WFPBUF

!**   INTERFACE.
!     ----------
!       *CALL* *SU3FPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      SUHOW1, SUEHOW1, SURFPBUF, SUWFPBUF.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 97-03-04 R. El Khatib (move FPFILTER from STEPO to setup)
!        Modified by K. YESSAD:
!          - Preliminary optimisations necessary for parallelisation.
!          - Parallelisation of FULL-POS.
!        C.Fischer: 97-10-23 Plug in SUEHOW1 for Aladin
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of NDGLG, LRPOLE and LLPOLE in 'CALL SUHOW1'.
!        G. Radnoti: 98-09-07 deallocation of ezone arrays 
!            of map-factor and compass
!        98-10-16 R. El Khatib : no more interpolations below surfpbuf
!        99-08-27 D. Giard : remove useless arg. IBINL for suwfpbuf
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ILA(NFPRGPL)
INTEGER(KIND=JPIM) :: ILON(NFPRGPL)
INTEGER(KIND=JPIM) :: ILONN(NFPRGPL)
INTEGER(KIND=JPIM) :: ILOS(NFPRGPL)
INTEGER(KIND=JPIM) :: ILOSS(NFPRGPL)
REAL(KIND=JPRB) :: ZDLAT(NFPRGPL)
REAL(KIND=JPRB) :: ZDLO (NFPRGPL)
REAL(KIND=JPRB) :: ZDLO1(NFPRGPL)
REAL(KIND=JPRB) :: ZDLO2(NFPRGPL)
REAL(KIND=JPRB) :: ZDLO3(NFPRGPL)

INTEGER(KIND=JPIM) :: IBINL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suehow1.intfb.h"
#include "suhow1.intfb.h"
#include "surfpbuf.intfb.h"
#include "suwfpbuf.intfb.h"

!     ------------------------------------------------------------------

!*       1. INITIALIZE BUFFER RFPBUF
!           ------------------------
IF (LHOOK) CALL DR_HOOK('SU3FPOS',0,ZHOOK_HANDLE)
CALL GSTATS(1985,0)

IF (NRFPOS > 0) THEN
  CALL SURFPBUF
ENDIF

!     ------------------------------------------------------------------

!*       2. INITIALIZE BUFFER WFPBUF
!           ------------------------

IF (NWFPOS > 0) THEN
  IBINL=0
  IF (LELAM) THEN
    CALL SUEHOW1(NDGLG,&
     & NDGSAFPH,NDGENFPH,NFRSTLOFF,RPI,&
     & NLOENG(NDGSAFPH+NFRSTLOFF),&
     & IBINL,RFPLA,RFPLO,NFPRGPL,&
     & EDELX,EDELY,&
     & 1,NDLUXG,1,NDGUXG,&
     & ILA,ILON,ILONN,ILOS,ILOSS,&
     & ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)  
  ELSE
    CALL SUHOW1(NDGSAFPH,NDGENFPH,NFRSTLOFF,R4JP,RPI,&
     & NLOENG(NDGSAFPH+NFRSTLOFF),&
     & RLATIG(NDGSAFPH+NFRSTLOFF),&
     & IBINL,RFPLA,RFPLO,NFPRGPL,&
     & ILA,ILON,ILONN,ILOS,ILOSS,&
     & ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)  
  ENDIF
  CALL SUWFPBUF(ILA,ILON,ILONN,ILOS,ILOSS,ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)
ENDIF

!     ------------------------------------------------------------------

!*       4. RELEASE SORTED WORKING ARRAYS
!           -----------------------------

IF (ALLOCATED(RFPGM)) DEALLOCATE(RFPGM)
IF (ALLOCATED(RFPNORX)) DEALLOCATE(RFPNORX)
IF (ALLOCATED(RFPNORY)) DEALLOCATE(RFPNORY)
IF (ALLOCATED(RFPLA)) DEALLOCATE(RFPLA)
IF (ALLOCATED(RFPLO)) DEALLOCATE(RFPLO)
IF (ALLOCATED(EFPGM)) DEALLOCATE(EFPGM)
IF (ALLOCATED(EFPNORX)) DEALLOCATE(EFPNORX)
IF (ALLOCATED(EFPNORY)) DEALLOCATE(EFPNORY)
!     ------------------------------------------------------------------
CALL GSTATS(1985,1)

IF (LHOOK) CALL DR_HOOK('SU3FPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SU3FPOS
