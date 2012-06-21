SUBROUTINE SUWFPBUF(KLA,KLON,KLONN,KLOS,KLOSS,&
 & PDLAT,PDLO,PDLO1,PDLO2,PDLO3)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM    ,NPROC    ,LARPEGEF ,LALLOPR
USE YOMAFN   , ONLY : GFP_LSM  ,GFP_ST
USE YOMFPC   , ONLY :    NFPCLI
USE YOMDIM   , ONLY : NDGLG    ,NDGSAFPH ,NDGENFPH 
USE YOMLEG   , ONLY : RLATIG
USE YOMFPG   , ONLY : NFPRGPG  ,NFPRGPL  ,NFPRGPLX ,NFPNUMD
USE YOMPHY1  , ONLY : TMERGL
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND   ,NFPSORT
USE YOMWFPDS , ONLY : NWFPOS   ,MBOX     ,MILA     ,MILON    ,MILOS    ,&
 & MILONN   ,MILOSS   ,MWSTD    ,MWLSM   ,MWSTD4   ,MWLSM4   ,&
 & MWIC   
USE YOMWFPB  , ONLY : NLENWFPBL,WFPBUF   ,NSTAWFPB
USE YOMMP    , ONLY : NAFPB1   ,NFRSTLOFF,MYPROC
USE YEMGEO   , ONLY : EDELY

#ifdef DOC

!**** *SUWFPBUF*  - INITIALIZE BUFFER WFPBUF, WHICH CONTAINS THE WORKING FIELDS
!                   FOR HORIZONTAL INTERPOLATIONS : SIZE OF THE BOX, INDEXES
!                   AND WEIGHTS

!     PURPOSE.
!     --------
!        READ OR COMPUTE INPUT/OUTPUT LAND-SEA MASK, COMPUTE WEIGHTS AND INDEX,
!        THEN FILL BUFFER
!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Points number 1 to 12 are used if 12 points interpolations.
!       Points number 1 to 4 are used if bilinear interpolations.

!**   INTERFACE.
!     ----------
!       *CALL* *SUWFPBUF*

!        EXPLICIT ARGUMENTS
!        --------------------
!     INPUT:
!      KLA      : Latitude index of the point numbered 1
!                 (DM-local).
!      KLON     : Longitude index of the point numbered 7
!                 (DM-local).
!      KLONN    : Longitude index of the point numbered 13
!                 (DM-local).
!      KLOS     : Longitude index of the point numbered 9
!                 (DM-local).
!      KLOSS    : Longitude index of the point numbered 15
!                 (DM-local).
!      PDLAT    : Meridian linear weight.
!                 (DM-local).
!      PDLO     : Zonal linear weight for the latitude of the point numbered 5.
!                 (DM-local).
!      PDLO1    : Zonal linear weight for the latitude of the point numbered 1.
!                 (DM-local).
!      PDLO2    : Zonal linear weight for the latitude of the point numbered 3.
!                 (DM-local).
!      PDLO3    : Zonal linear weight for the latitude of the point numbered 11.
!                 (DM-local).

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls:
!       - CPCLIMI,CPCLIMO,RDCLIMO,RDECCLIMO,SUHOW2,SUHOWLSM,SC2WRG
!       - the DM processor communication routine FPDISPTOPROC1
!       - some MIO routines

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
!        g. radnoti 95-01-30: call suehow in ALADIN case
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        Modified by K. YESSAD (MARCH 1997):
!          - optimisations.
!          - parallelisation of FULL-POS.
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.
!        C.Fischer: 97-10-23 Plug in SUEHOW2, SUEHOWLSM for Aladin
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of NDGLG, LRPOLE/LLPOLE in 'CALL SUHOW2/SUHOWLSM'.
!        G. Radnoti: 98-09-09 new calling sequence for rdclimo
!        R. El Khatib : 98-10-07 Simplified scanning & substantial rewrite
!        D. Giard : 99-07-26 argument KBINL suppressed 
!        R. El Khatib : 99-03-18 NFPSIZEL replaced by NFPNUMD
!        J.Boutahar : 2000-03-01 new treatment of the Lakes in Fullpos
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-01-29 Remove SM aspects.
!    R. El Khatib : 03-04-17 Fullpos improvments
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE

!     DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KLA(NFPRGPL) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON(NFPRGPL) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLONN(NFPRGPL) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOS(NFPRGPL) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOSS(NFPRGPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(NFPRGPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(NFPRGPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO1(NFPRGPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO2(NFPRGPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO3(NFPRGPL) 
INTEGER(KIND=JPIM) :: ICLAC(NFPRGPL)
INTEGER(KIND=JPIM) :: ICOD(1)
REAL(KIND=JPRB) :: ZWORK(MAX(1,NFPRGPL),NWFPOS)
REAL(KIND=JPRB) :: ZFP(NFPROMA,NWFPOS)
REAL(KIND=JPRB) :: ZDUM(1)

INTEGER(KIND=JPIM),ALLOCATABLE :: IL0(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZITMIN(:), ZTSIN(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZITMOUT(:), ZITMOUTG(:), ZTSOUT(:)

LOGICAL :: LLMASK(1)

INTEGER(KIND=JPIM) :: IAFPB, IEND, JBLOC, ILENBUF, ILSIM, IPARAM, IPKTBUF, IST, JFLD,&
 & JFP, IBINL, IWSTD, IWLSM  

LOGICAL :: LLEZON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cpclimi.intfb.h"
#include "cpclimo.intfb.h"
#include "ircvgpffp.intfb.h"
#include "isndgpffp.intfb.h"
#include "rdclimo.intfb.h"
#include "rdecclimo.intfb.h"
#include "sc2wrgfp.intfb.h"
#include "suehow2.intfb.h"
#include "suehowlsm.intfb.h"
#include "sufpsc2b.intfb.h"
#include "suhow2.intfb.h"
#include "suhowlsm.intfb.h"

!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS AND ALLOCATIONS.
!           --------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUWFPBUF',0,ZHOOK_HANDLE)
IAFPB=NAFPB1
IPKTBUF=1
ILENBUF=IAFPB*IPKTBUF

!     ------------------------------------------------------------------

!*       5. COMPUTE STANDART WEIGHTS AND INDEXES
!           ------------------------------------

!*       1. QUADRATIC (12 POINTS) INTERPOLATIONS

IF (MWSTD > 0) THEN

  IBINL=0
  IWSTD=MWSTD
  IF (LELAM) THEN
    CALL SUEHOW2(NDGLG,NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     & IBINL,NFPRGPL,KLA,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,EDELY,ZWORK(1,IWSTD))  
  ELSE
    CALL SUHOW2(NDGSAFPH,NDGENFPH,NFRSTLOFF,RLATIG(NDGSAFPH+NFRSTLOFF),&
     & IBINL,NFPRGPL,KLA,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZWORK(1,IWSTD))  
  ENDIF

ENDIF

!*       2. BILINEAR (4 POINTS) INTERPOLATIONS

IF (MWSTD4 > 0) THEN

  IBINL=1
  IWSTD=MWSTD4
  IF (LELAM) THEN
    CALL SUEHOW2(NDGLG,NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     & IBINL,NFPRGPL,KLA,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,EDELY,ZWORK(1,IWSTD))  
  ELSE
    CALL SUHOW2(NDGSAFPH,NDGENFPH,NFRSTLOFF,RLATIG(NDGSAFPH+NFRSTLOFF),&
     & IBINL,NFPRGPL,KLA,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZWORK(1,IWSTD))  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       6. COMPUTE LAND/SEA MASK-DEPENDANT WEIGHTS
!           ---------------------------------------

IF (MWLSM > 0 .OR. MWLSM4 > 0) THEN

!       Quadratic versus bilinear interpolations
  IF (MWLSM4 > 0) THEN
    IBINL=1
    IWLSM=MWLSM4
  ELSE
    IBINL=0
    IWLSM=MWLSM
  ENDIF

!       NB : IL0 should be computed somewhere here once.
  ALLOCATE(IL0(NFPRGPL,0:3))

!*       1. READ INPUT LAND-SEA MASK, FILL INTERPOLATION BUFFER
!           (remark : interpolation buffer is REALLY needed only if NFPCLI=0)

  ALLOCATE(ZITMIN(ILENBUF))
  ICOD(1)=GFP_LSM%ICOD
  CALL CPCLIMI(KLA,KLON,KLONN,KLOS,KLOSS,ZITMIN,IL0,NFPRGPL,ICOD(1))

!*       2. READ INPUT SURFACE TEMPERATURE, FILL INTERPOLATION BUFFER
!           (remark : interpolation buffer is REALLY needed only if NFPCLI=0)

  ALLOCATE(ZTSIN(ILENBUF))
  ICOD(1)=GFP_ST%ICOD
  CALL CPCLIMI(KLA,KLON,KLONN,KLOS,KLOSS,ZTSIN,IL0,NFPRGPL,ICOD(1))

!*       3. Compute output land-sea mask

  ALLOCATE(ZITMOUT(NFPRGPLX))

  IF (NFPCLI == 0) THEN

!         Interpolate land-sea mask
    CALL CPCLIMO(IBINL,KLA,KLON,KLONN,KLOS,KLOSS,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZITMOUT,NFPRGPL)  

  ELSE

!         read land-sea mask from output climatology :
    IPARAM=172
    ALLOCATE(ZITMOUTG(NFPRGPG))

!         Processor #1 reads from file and send to all processors
    IF (MYPROC == 1) THEN
      LLMASK(:)=.FALSE.
      IF (.NOT.LARPEGEF) THEN
        ICOD(1)=GFP_LSM%ICOD
        CALL RDECCLIMO(ZITMOUTG,NFPRGPG,1,ICOD,NFPCLI,LLMASK)
      ELSE
        LLEZON=.FALSE.
        ICOD(1)=GFP_LSM%ICOD
        CALL RDCLIMO(LLEZON,ZDUM,1,ZITMOUTG,NFPRGPG,1,ICOD,NFPCLI,LLMASK)
      ENDIF
      IF(NPROC > 1)THEN
        CALL ISNDGPFFP(ZITMOUTG,ZITMOUT,IPARAM,0)
      ELSE
        ZITMOUT(1:NFPRGPL)=ZITMOUTG(1:NFPRGPL)
      ENDIF
    ENDIF

!         All processors recieve local array from processor #1
    IF(NPROC > 1)THEN
      CALL IRCVGPFFP(ZITMOUT,ZITMOUTG,IPARAM,0,1)
    ENDIF

    DEALLOCATE(ZITMOUTG)

  ENDIF

!*       4. Compute output surface temperature

  ALLOCATE(ZTSOUT(NFPRGPL))
  DO JFP=1,NFPRGPL
    ZTSOUT(JFP)=-999._JPRB
  ENDDO

!*       5. Compute resulting weights

  ILSIM=1

  IF (LELAM) THEN
    CALL SUEHOWLSM(NDGLG,NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     & IAFPB,IPKTBUF,&
     & TMERGL,ZTSIN,ZITMIN,ZTSOUT,ZITMOUT,&
     & ILSIM,IBINL,NFPRGPL,KLA,IL0,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,EDELY,&
     & ICLAC,ZWORK(1,IWLSM))  
  ELSE
    CALL SUHOWLSM(NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     & RLATIG(NDGSAFPH+NFRSTLOFF),IAFPB,IPKTBUF,&
     & TMERGL,ZTSIN,ZITMIN,ZTSOUT,ZITMOUT,&
     & ILSIM,IBINL,NFPRGPL,KLA,IL0,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,&
     & ICLAC,ZWORK(1,IWLSM))  
  ENDIF

!*       6. Deallocations

  DEALLOCATE(ZITMIN)
  DEALLOCATE(ZTSIN)
  DEALLOCATE(ZITMOUT)
  DEALLOCATE(ZTSOUT)
  DEALLOCATE(IL0)

ENDIF

!     ------------------------------------------------------------------

!*       7. INITIALIZE BUFFER/WORKFILE VIA AN INTERMEDIATE MEMORY
!           TRANSFER IN ARRAY ZWORK.
!           -----------------------------------------------------

!*       7.2 FILL ZWORK.

DO JFP=1,NFPRGPL
  IF (MILA   > 0) ZWORK(JFP,MILA  )=REAL(KLA(JFP)    ,JPRB)
  IF (MILON  > 0) ZWORK(JFP,MILON )=REAL(KLON(JFP)   ,JPRB)
  IF (MILOS  > 0) ZWORK(JFP,MILOS )=REAL(KLOS(JFP)   ,JPRB)
  IF (MILONN > 0) ZWORK(JFP,MILONN)=REAL(KLONN(JFP)  ,JPRB)
  IF (MILOSS > 0) ZWORK(JFP,MILOSS)=REAL(KLOSS(JFP)  ,JPRB)
  IF (MBOX   > 0) ZWORK(JFP,MBOX  )=REAL(NFPNUMD(JFP),JPRB)
  IF (MWIC   > 0) ZWORK(JFP,MWIC  )=REAL(ICLAC(JFP)  ,JPRB)
ENDDO

!*       7.4 ALLOCATE BUFFER

ALLOCATE(NSTAWFPB(NFPBLOCS))
CALL SUFPSC2B(NWFPOS,NSTAWFPB,NLENWFPBL,NFPROMA,NFPBLOCS)
ALLOCATE(WFPBUF(NLENWFPBL))
IF (LALLOPR) THEN
  WRITE(NULOUT,9990) 'NSTAWFPB  ',SIZE(NSTAWFPB),SHAPE(NSTAWFPB)
  WRITE(NULOUT,9990) 'WFPBUF    ',SIZE(WFPBUF  ),SHAPE(WFPBUF  )
ENDIF

!*       7.5 FILL BUFFER AND WRITE RECORD

DO JBLOC=1,NFPBLOCS

  IST =NFPSTART(JBLOC)
  IEND=NFPEND(JBLOC)

  DO JFLD=1,NWFPOS
    DO JFP=IST,IEND
      ZFP(JFP,JFLD)=ZWORK(NFPSORT(JFP,JBLOC),JFLD)
    ENDDO
    DO JFP=IEND+1,NFPROMA
      ZFP(JFP,JFLD)=0.0_JPRB
    ENDDO
  ENDDO

  CALL SC2WRGFP(NFPROMA,NWFPOS,WFPBUF,NSTAWFPB(JBLOC),IST,IEND,ZFP)

ENDDO

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUWFPBUF',1,ZHOOK_HANDLE)
END SUBROUTINE SUWFPBUF
