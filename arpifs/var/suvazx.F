      SUBROUTINE SUVAZX(KULOUT)

!**** *SUVAZX*  - Initialize the control variable

!     Purpose.
!     --------
!           Initialize the control variable (first step of the descent).

!**   Interface.
!     ----------
!        *CALL* *SUVAZX(KULOUT)

!        Explicit arguments :   KULOUT
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!             CAININ - inverse of Canonical injection

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 87-10-15
!        L. Isaksen : 95-06-06 - Reordering of spectral arrays
!        M. Hamrud  : 95-10-01 - Interface block for SUSPEC
!        L. Isaksen : 96-02-02 - Message passing option added
!        F. Rabier  : 96-09-25 - Read orography for L801TL
!        R. El Khatib : 98-04-02 - Cleanup ALADIN
!        E. Holm    : 97-11-28 - Ozone included
!        M.Hamrud   : 98-03-01 - Attempt at making understandable
!        E.Andersson: 98-07-06 - TOVS control variable

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NFD2D    ,NSPEC2
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,
     &            SPT      ,SPQ      ,SPO3     ,SPW      ,SPS      ,
     &            SPSPD    ,SPSVD    ,SPSV     ,SPSP     ,SPOR
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LSIMOB   ,LELAM
      USE YOMVAR   , ONLY : NUPTRA   ,LAVCGL   ,LTOVSCV
      USE YOMPHY   , ONLY : LREASUR
      USE YOMCVA   , ONLY : NVADIM   ,VAZX
      USE YOMMP    , ONLY : NPSP
      USE YOMVFP   , ONLY : LARCHFP
      USE YOMVRTL  , ONLY : L801TL
      USE YOMCAIN  , ONLY : CAININ   ,CAIN
      USE YEMECAIN , ONLY : ECAIN    ,ECAININ
      USE YOMIOMI  , ONLY : LWARM
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMTVRAD , ONLY : TOVSCVX

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: KULOUT

      INTERFACE
#include "suspec.h"
#include "sugridf.h"
      END INTERFACE

      LOGICAL LLINOR,LLSPOR,LLFIRST
      INTEGER JLEV
!      ----------------------------------------------------------------

!*       1.    Set spectral arrays and control variable to 0
!              ----------------------------------------------

      SPA3(:,:,:)=0.

      IF(NPSP.EQ.1) THEN       ! I have surface pressure on my processor
        IF(.NOT.LOROCTV) THEN
          SPA2(:,1:NFD2D)=0.0  ! NOT USING OROGRAPHY AS CONTROL VARIABLE
        ELSE
          SPA2(:,:)=0.
        ENDIF
      ELSE
        SPA2(:,:)=-99999.
      ENDIF
      IF(LTOVSCV) TOVSCVX(:,:)=0.

      VAZX%LOCAL(:)=0.


!      ----------------------------------------------------------------

!*       2.    Initialize spectral fields.
!              ---------------------------



      IF(NCONF.EQ.131) THEN
        IF(NUPTRA.EQ.0) THEN  ! First minimization
          IF(LGUESS) THEN     ! TERM OF FIRST GUESS INCLUDED (almost always)
            CALL SP7TO3
          ELSE
            IF(LARCHFP) THEN  !  High and Low resolution run merged "outside"
              IF (LELAM) THEN
                LLINOR =.TRUE.
              ELSE
                LLINOR=.FALSE.
              ENDIF
              LLFIRST=.TRUE.
              CALL SUSPEC(LLFIRST,1,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,
     &                    SPSPD,SPSVD,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,
     &                    LLSPOR)
            ELSE
              CALL UPSPEC
            ENDIF
          ENDIF
        ELSE
!  Spectral fields initialized from control variable
        ENDIF
      ELSE
        IF(NCONF.EQ.101.AND.LGUESS) THEN
          CALL SP7TO3
        ELSE
          IF (L801TL) THEN
            LLINOR=.TRUE.
          ELSE
            IF (LELAM) THEN
              LLINOR =.TRUE.
            ELSE
              LLINOR=.FALSE.
            ENDIF
          ENDIF
          LLFIRST=.TRUE.
          CALL SUSPEC(LLFIRST,1,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,
     &                SPSPD,SPSVD,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,
     &                LLSPOR)
        ENDIF
      ENDIF

!      ----------------------------------------------------------------

!*       3.   Initialize grid point fields.
!             -----------------------------

      IF(LREASUR) THEN
        CALL SUGRIDF(LLFIRST,1,SPOR,LLINOR,LLSPOR)
      ENDIF

!     ------------------------------------------------------------------



!*       5.    CANONICAL INJECTION
!              -------------------

      IF ( ((NCONF==131).OR.(NCONF==101).OR.(NCONF==151)) .AND.
     &     .NOT.LAVCGL .AND. NUPTRA.NE.0 )  CALL GETMINI

      IF(NCONF.NE.131) THEN
        CALL CHAVAR
        IF (LELAM) THEN
          CALL ECAININ(VAZX)
        ELSE
          CALL CAININ (VAZX)
        ENDIF
      ELSEIF(NCONF.EQ.131.AND..NOT.LSIMOB.AND.NUPTRA.NE.0) THEN
! These calls will not produce correct values for TOVSCVX (TOVS control
! variable) but it does not matter. The table to un-sort VAZX to form
! TOVSCVX has not been set yet, it requires mkglobstab to be called first. 
! Proper TOVSCVX will be created in sim4d.
        IF (LELAM) THEN
          CALL ECAIN(VAZX)
        ELSE
          CALL CAIN (VAZX)
        ENDIF
        CALL CHAVARIN
      ELSEIF (LSIMOB) THEN
        IF (LELAM) THEN
          CALL ECAININ(VAZX)
        ELSE
          CALL CAININ (VAZX)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUVAZX
