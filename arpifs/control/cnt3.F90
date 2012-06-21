SUBROUTINE CNT3

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NSTOP    ,LNF      ,&
 & LFPOS    ,LOBSC1   ,LELAM  
USE YEMCT0   , ONLY : LEQLIMSAT
USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,LNMIRQ   ,LSTDNMI  ,&
 & LNPROJ
USE YOMINI   , ONLY : NEINI
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMVAR   , ONLY : LTEST    ,LMODERR, LINITCV
USE YOMMP    , ONLY : NUMVMO
USE YOEPHY   , ONLY : LEO3CH, LEPCLD, LEPHYS
USE YOMSTOPH , ONLY : LFORCENL 
USE GFL_SUBS , ONLY : DEACT_CLOUD_GFL, REACT_CLOUD_GFL

#ifdef DOC

!**** *CNT3*  - Controls integration job at level 3

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CNT3

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Calls SU3YOM, SUALSPA, RERESF, CSTA, UPSPEC, SUORCTV, ARCHFP,
!            CNMI, CMAC, FLTMODE, FLTRG, EDFI, CNT4, SPNORM.
!      Called by CNT2, TESTLI, ...

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 90-01-22 Bill Heckley - option to filter initial state
!        Modified : 91-09-25 p.c and JN.T - remove useless logic
!        Modified : 92-10-19 Bill Heckley - reduce gravity mode amplitude
!                                           to aid 3/4DVAR conditioning
!        Modified : 92-12-24 G. Radnoti   - option for digital filter init.
!        Modified : 92-12-25 J-N Thepaut  - update spectral array (conf 131)
!        Modified : 93-04-13 L. Labbe     - Init. grid point orography as
!                                           control variable
!        Modified : 94-03-03 R. El Khatib - Full-POS inplementation
!        Modified : 94-03_09  "   "       - Use of NMI after the run (821)
!        Modified : 94-07-05 J-N Thepaut  - dummy call to cnt4 (conf 131)
!        Modified : 94-07-26 D. Giard     - call to MATCLOSE after filtering
!        Modified : 95-09-04 R. El Khatib - FullPOS internal part 2 out of CNT4
!        Modified : 95-10-30 M.Hamrud     - Changed CLCONF
!        Modified : 95-09-25 J.-N Thepaut - write spec traj with FullPos
!        Modified : 97-10-02 D. Dent      - replace SECOND with USER_CLOCK
!        Modified : 98-10-05 A. Untch     - setup ozone chemistry if restart
!        Modified : 99-09-17 M. Fisher    - Don't modify SITR and SIPR
!        Modified : 00-11-06 J. Barkmeijer- Use perturbed tendencies
!        R. El Khatib : 01-08-07 Pruning options
!        Modified : 02-09-30 V.Guidard&C.Fischer - 3dfgat coupling switched on
!        J. Masek : 12-10-2002: Call of SUPONG moved from SUDYN.
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 02-11-12  Pruning LREFFP
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        C. Fischer 04-02-26 Merge Aladin into Arpege/IFS cnt3
!        C. Fischer 04-10-20 call sueqlimsat
!        Y.Tremolet    21-Jul-2004 Model error
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

LOGICAL :: LLOVER

REAL(KIND=JPRB) :: ZCT, ZVT, ZWT

CHARACTER (LEN = 9) ::  CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

INTERFACE
#include "user_clock.h"
END INTERFACE

#include "cmac.intfb.h"
#include "cnmi.intfb.h"
#include "cnt4.intfb.h"
#include "cprep4.intfb.h"
#include "csta.intfb.h"
#include "dealnmi.intfb.h"
#include "edfi.intfb.h"
#include "elsac.intfb.h"
#include "fltmode.intfb.h"
#include "opdis.intfb.h"
#include "suinimoderr.intfb.h"
#include "reresf.intfb.h"
#include "spnorm.intfb.h"
#include "su3fpos.intfb.h"
#include "su3yom.intfb.h"
#include "su4fpos.intfb.h"
#include "sueqlimsat.intfb.h"
#include "suforce.intfb.h"
#include "supong.intfb.h"
#include "swap73.intfb.h"
#include "swap37.intfb.h"
#include "updo3ch.intfb.h"
#include "upspec.intfb.h"

!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS.
!              ---------------------------

IF (LHOOK) CALL DR_HOOK('CNT3',0,ZHOOK_HANDLE)
WRITE(UNIT=NULOUT,FMT='('' START CNT3'')')
CALL SU3YOM
IF (LEPHYS) THEN
  IF (LEPCLD) THEN
    CALL REACT_CLOUD_GFL
  ELSE
    CALL DEACT_CLOUD_GFL
  ENDIF
ENDIF
!      -----------------------------------------------------------

!*       2.    RESTART.
!              --------

IF(NCONF == 1) THEN
!  ** OPDIS IS CALLED HERE ONLY TO AVOID MEMORY FRAGMENTAION **
  CLCONF='000000000'
  CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
  ZCT=ZCT-RSTART
  ZVT=ZVT-RVSTART
  ZWT=ZWT-RTIMEF
  CALL OPDIS(CLCONF,'CNT3    ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
ENDIF

IF (.NOT.LELAM) THEN

!*       3.0   ARPEGE/IFS INITIALIZATION
!              -------------------------

  IF (NCONF == 1.AND..NOT.LFPART2) THEN
    CALL RERESF
!   SETUP OZONE CHEMISTRY IN CASE OF RESTART
    IF(.NOT.LNF.AND.LEO3CH) THEN
      CALL UPDO3CH
    ENDIF
  ELSE
    LNF=.TRUE.
  ENDIF
!      -----------------------------------------------------------

!*       3.    START.
!              ------

  IF (LNF) THEN
    IF (LFORCENL) CALL SUFORCE
    CALL CSTA
    IF (LMODERR) CALL SUINIMODERR
  ENDIF

!*       3.1  INITIALIZE CLIMATOLOGY FOR HORIZONTAL POST-PROCESSING
!             -----------------------------------------------------

  IF(LFPOS)THEN
    CALL SU3FPOS
  ENDIF

!*       3.2   Update spectral array.
!              ----------------------

  IF (.NOT.LFPART2) THEN
    IF (LOBSC1.AND.LINITCV) CALL UPSPEC
  ENDIF

!      -----------------------------------------------------------

!*       4.    FILTERING
!              ---------

  IF (.NOT.LFPART2) THEN

!*       4.1   Jc COMPUTATION.
!              ---------------
!        ALL COMPUTATION IN CNT3AD

!*       4.2   NORMAL MODE INITIALIZATION.
!              ---------------------------

    IF(LNF) THEN
      CALL SPNORM(0)
      IF (LNMIRQ) THEN
        IF (LSTDNMI) THEN
          CALL CNMI
        ELSE
          CALL CMAC
        ENDIF
      ELSEIF (LNPROJ) THEN
        CALL FLTMODE(NVMOD,NVMODPP,NUMVMO)
      ENDIF
    ENDIF

!*       4.4   Jg COMPUTATION.
!              ---------------
!        ALL COMPUTATION IN CNT3AD

!      -----------------------------------------------------------

!*       4.5   DIGITAL FILTER INITIALIZATION
!              -----------------------------

    IF (LNF.AND.(NEINI == 2.OR.NEINI == 4)) CALL EDFI

  ENDIF

ELSE

!*       4.7   LAM INITIALIZATION
!              ------------------

!******** temporarly moved into elsac  **********
!         IF (LFPOS) THEN
!            CALL SU3FPOS
!         ENDIF
!***********************************************

  IF (NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF == 801.OR.&
     & NCONF == 501.OR.NCONF == 401.OR.&
     & ((NCONF/100==1).AND.(NSTOP>0)).OR.&
     & NCONF == 601) THEN  
    IF(LTEST.AND.NCONF == 801) CALL SWAP37
    CALL ELSAC
    IF(LTEST.AND.NCONF == 801) CALL SWAP73
  ENDIF

  ! Yannick's model error term for whenever ...

  IF (LMODERR) CALL SUINIMODERR

  ! update spectral array not active in Aladin

  IF (.NOT.LFPART2) THEN
    IF (LEQLIMSAT) CALL SUEQLIMSAT
    IF (LOBSC1) THEN
!     CALL UPSPEC
      WRITE(NULOUT,*)' CNT3: UPDATE SPECTRAL ARRAY NOT ACTIVATED'
    ENDIF
  ENDIF

  ! sponge setup
  IF ( NFLEVG > 1 ) THEN
    CALL SUPONG
  ENDIF

ENDIF

!      -----------------------------------------------------------

!*       5.    INTEGRATION.
!              ------------

IF (.NOT.LFPART2) THEN

! Deallocate arrays only used in normal mode initialization

  IF (NCONF/100 == 0) THEN
    CALL DEALNMI
  ENDIF

  CALL CNT4

ELSE
  CALL SU4FPOS(0)
  CLCONF(1:1)='0'
  CALL CPREP4(CLCONF,LLOVER)
ENDIF

WRITE(UNIT=NULOUT,FMT='('' END CNT3'')')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CNT3',1,ZHOOK_HANDLE)
END SUBROUTINE CNT3
