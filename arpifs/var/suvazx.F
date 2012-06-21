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

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NFD2D    ,NSPEC2
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,
     &            SPT      ,SPQ      ,SPW      ,SPS      ,SPSPD    ,
     &            SPSVD    ,SPSV     ,SPSP     ,SPOR
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LSIMOB   ,LELAM
      USE YOMVAR   , ONLY : NUPTRA
      USE YOMPHY   , ONLY : LREASUR
      USE YOMCVA   , ONLY : NVADIM   ,VAZX
      USE YOMMP    , ONLY : NPSP
      USE YOMVFP   , ONLY : LARCHFP
      USE YOMVRTL  , ONLY : L801TL

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "suspec.h"
#include "sugridf.h"
      END INTERFACE

      REAL :: ZSPUB(1:NFLEV), ZSPVB(1:NFLEV)

!      ----------------------------------------------------------------

!*       1.    Initialize initial point of the minimization.
!              ---------------------------------------------

      SPA3(:,:,:)=0.

      IF(NPSP.EQ.1) THEN
        IF(.NOT.LSIMOB) THEN

!       WE ARE NOT GOING TO USE OROGRAPHY AS CONTROL VARIABLE

          DO JVAR=1,NFD2D
            DO JNM=2,NSPEC2
              SPA2(JNM,JVAR)=0.
            ENDDO
          ENDDO
        ELSE
          SPA2(:,:)=0.
        ENDIF
      ELSE
        SPA2(:,:)=-99999.
      ENDIF

      VAZX(:)=0.

!      ----------------------------------------------------------------

!*       2.    Initialize spectral fields.
!              ---------------------------

      IF (L801TL) THEN
        LLINOR=.TRUE.
        LLSPOR=.TRUE.
      ELSE
        LLINOR=.FALSE.
        LLSPOR=.FALSE.
      ENDIF
      IF(NCONF.NE.131) THEN

!      ----------------------------------------------------------------

!*       2.    Initialize spectral fields from *FA* file.
!              ------------------------------------------



        IF(NCONF.EQ.101.AND.LGUESS) THEN
          CALL SP7TO3
        ELSE
          IF (LELAM) THEN
            LLFIRST=.TRUE.
            LLINOR =.TRUE.
          ENDIF
          CALL SUSPEC(LLFIRST,1,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,SPSV,SPSP,
     &              SPOR,SPSPD,SPSVD,ZSPUB,ZSPVB,LLINOR,LLSPOR)
        ENDIF

!     -----------------------------------------------------------------

!*       3. Initialise spectral fields from high resolution trajectory.
!           ----------------------------------------------------------

      ELSE
        IF(NUPTRA.EQ.0) THEN
          IF(LGUESS) THEN
            CALL SP7TO3
          ELSE
            IF(.NOT.LARCHFP) THEN
              CALL UPSPEC
            ELSE
              LLINOR=.FALSE.
              LLSPOR=.FALSE.
              IF (LELAM) THEN
                LLFIRST=.TRUE.
                LLINOR =.TRUE.
              ENDIF
              CALL SUSPEC(LLFIRST,1,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,
     &         SPSV,SPSP,SPOR,SPSPD,SPSVD,ZSPUB,ZSPVB,LLINOR,LLSPOR)
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!      ----------------------------------------------------------------

!*       4.   Initialize grid point fields from *FA* file.
!             --------------------------------------------

      IF(LREASUR) THEN
        IF(LELAM) LLFIRST=.TRUE.
        CALL SUGRIDF(LLFIRST,1,SPOR,LLINOR,LLSPOR)
      ENDIF
!     ------------------------------------------------------------------
!*    4. Final setting of spectral state variable in aladin case
!        -------------------------------------------------------

      IF (LELAM) THEN
        DO JLEV = 1, NFLEV
          SPUB(JLEV) = ZSPUB(JLEV)
          SPVB(JLEV) = ZSPVB(JLEV)
        ENDDO
      ENDIF
!     ------------------------------------------------------------------


!*       5.    CANONICAL INJECTION
!              -------------------

      IF (LSIMOB) THEN
        IF (LELAM) THEN
          CALL ECAININ(NVADIM,VAZX)
        ELSE
          CALL CAININ(NVADIM,VAZX)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       6.    SETUP OF THE COVARIANCES MATRIX.
!              --------------------------------

!           **** NOT YET IMPLEMENTED *****
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUVAZX
