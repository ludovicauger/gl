SUBROUTINE SU3FPOS


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NDGLG    ,NDGSAFPH ,NDGENFPH ,NSMAX    ,&
            &NCMAX    ,NFPSPD   ,NDLUNG   ,NDLUXG   ,NDGUNG   ,&
            &NDGUXG
USE YOMRFPDS , ONLY : NRFPOS
USE YOMWFPDS , ONLY : NWFPOS
USE YOMFPC   , ONLY : NFP3PV
USE YOMFPF   , ONLY : LFPFIL
USE YOMFPG   , ONLY : RFPLA    ,RFPLO    ,RFPGM    ,RFPNORX  ,&
            &RFPNORY  ,NFPRGPL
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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE



!     LOCAL:
INTEGER_M :: ILA(NFPRGPL)
INTEGER_M :: ILON(NFPRGPL)
INTEGER_M :: ILONN(NFPRGPL)
INTEGER_M :: ILOS(NFPRGPL)
INTEGER_M :: ILOSS(NFPRGPL)
REAL_B :: ZDLAT(NFPRGPL)
REAL_B :: ZDLO (NFPRGPL)
REAL_B :: ZDLO1(NFPRGPL)
REAL_B :: ZDLO2(NFPRGPL)
REAL_B :: ZDLO3(NFPRGPL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBINL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLPOLE


!     ------------------------------------------------------------------

!*       1. INITIALIZE BUFFER RFPBUF
!           ------------------------

IF (NRFPOS > 0) THEN
  CALL SURFPBUF
ENDIF

!     ------------------------------------------------------------------

!*       2. INITIALIZE BUFFER WFPBUF
!           ------------------------

IF (NWFPOS > 0) THEN
  IBINL=0
  LLPOLE=.FALSE.
  IF (LELAM) THEN
    CALL SUEHOW1(NDGLG,&
     &NDGSAFPH,NDGENFPH,NFRSTLOFF,RPI,&
     &NLOENG(NDGSAFPH+NFRSTLOFF),&
     &IBINL,RFPLA,RFPLO,NFPRGPL,&
     &EDELX,EDELY,&
     &NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
     &ILA,ILON,ILONN,ILOS,ILOSS,&
     &ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)
  ELSE
    CALL SUHOW1(NDGSAFPH,NDGENFPH,NFRSTLOFF,R4JP,RPI,&
     &NLOENG(NDGSAFPH+NFRSTLOFF),&
     &RLATIG(NDGSAFPH+NFRSTLOFF),&
     &IBINL,RFPLA,RFPLO,NFPRGPL,&
     &ILA,ILON,ILONN,ILOS,ILOSS,&
     &ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)
  ENDIF
  CALL SUWFPBUF(ILA,ILON,ILONN,ILOS,ILOSS,ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)
ENDIF

!     ------------------------------------------------------------------

!*       3. INITIALIZE FILTERS ARRAY
!           ------------------------

IF (LFPFIL.AND.(NCMAX > NSMAX)) THEN
  IF (NFPSPD > 0.OR.NFP3PV > 0) THEN
    CALL FPFILTER
  ENDIF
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

RETURN
END SUBROUTINE SU3FPOS
