      SUBROUTINE CVARBL(PRVOR,PRDIV,PRT,PGVOR,PGDIV,PGT)

!**** *CVARBL*    - TRANSFORMATION OF MODEL FIELDS AND SPLIT INTO
!                  HOUGH MODES

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES TO NORMALIZED DEPARTURES
!        OF MODEL VARIABLES FROM A BACKGROUND FIELD

!**   INTERFACE.
!     ----------

!        *CALL* *CVARBL*

!        INPUT:

!        OUTPUT:

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *CVARU2* - convert T, ln(Ps) to mass field P
!             *CVARU3* - convert from X to X'
!             *SPX2RG*- split into Hough components
!             *SWAPVDT*-swap spectral arrays


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        Original:  18:09:92 Bill Heckley          ECMWF
!        Modified:  02:03:93 Bill Heckley  Treat Rossby, gravity and univariate
!                                          components.
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        E. Andersson  94-10-xx   CPU savings when univariate part is zero
!        F. Bouttier   94-10-07   LLTOUCHQ switch = if humidity is changed
!        Mike Fisher   95-01-20   LSUBFG to control call TRJDIFS
!        L. Isaksen    95-06-06   Reordering of spectral arrays
!        Mike Fisher   95-09-20   Univariate tropics if LJGUTRP
!        M.Hamrud      95-12-12   Interface block for SWAPVDT
!        L. Isaksen    96-04-04   Adapted for Message Passing
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT
      USE YOMJG    , ONLY : LINBAL   ,LNOQ     ,LSUBFG   ,LJGUTRP  ,
     &            LJGG     ,LJGR     ,LJGU
      USE YOMNMIA  , ONLY : NVMODF1  ,NVMODJB  ,NVMODJBPP,LTIDEDG  ,
     &            LINITER  ,LNPROJ   ,LRPROJ   ,LGPROJ   ,LFLTBAL  ,
     &            LIFILT
      USE YOMMP    , ONLY : NUMVMOJB

      IMPLICIT LOGICAL(L)


      REAL PRVOR(NFLEVL,NSPEC2),PRDIV(NFLEVL,NSPEC2)
      REAL PRT(NFLEVL,NSPEC2)
      REAL PGVOR(NFLEVL,NSPEC2),PGDIV(NFLEVL,NSPEC2)
      REAL PGT(NFLEVL,NSPEC2)

      INTERFACE
#include "swapvdt.h"
      END INTERFACE

      LJGG=.FALSE.
      LJGR=.FALSE.
      LJGU=.FALSE.

!     ------------------------------------------------------------------

!*    1.    COMPUTE DIFFERENCES IN SPECTRAL SPACE -
!           ---------------------------------------

!*    4DVAR:
!*          COMPUTE THE DIFFERENCE BETWEEN THE FIRST GUESS (SP7)
!*          AND START POINT (SP5) OF THE TRAJECTORY, RESULT IN SP3.
!*    3DVAR:
!*          COMPUTE THE DIFFERENCE BETWEEN THE FIRST GUESS (SP7)
!*          AND CONTROL VARIABLE (SP3), RESULT IN SP3.

      IF (LSUBFG) CALL TRJDIFS

!     ------------------------------------------------------------------

!*    2.    CONVERT FROM TEMPERATURE AND ln(Ps) TO P
!           ----------------------------------------

      CALL CVARU2

!     ------------------------------------------------------------------

!*    3.    Split fields into Rossby and Gravity components
!           -----------------------------------------------


!*    3.1   Save original NMI settings
!           --------------------------

      LLNITER = LINITER
      LLNPROJ = LNPROJ
      LLRPROJ = LRPROJ
      LLGPROJ = LGPROJ
      LLTDEDG = LTIDEDG
      LLFILT  = LIFILT

!*    3.2   SET SWITCHES FOR PROJECTION
!           ---------------------------

      LFLTBAL = .TRUE.
      LINITER = .FALSE.
      LNPROJ  = .TRUE.
      LTIDEDG = .FALSE.
      LIFILT  = .FALSE.

!*    3.3   Split fields
!           ------------


      CALL SPX2RG(PRVOR,PRDIV,PRT,PGVOR,PGDIV,PGT,NVMODJB,NVMODJBPP,
     &            NUMVMOJB)

!*    3.4   Restore original NMI settings
!           -----------------------------

      LFLTBAL = .FALSE.
      LINITER = LLNITER
      LNPROJ  = LLNPROJ
      LRPROJ  = LLRPROJ
      LGPROJ  = LLGPROJ
      LTIDEDG = LLTDEDG
      LIFILT  = LLFILT

      IF (LJGUTRP) THEN
        SPVOR(:,:) = SPVOR(:,:) + PRVOR(:,:) + PGVOR(:,:)
        SPDIV(:,:) = SPDIV(:,:) + PRDIV(:,:) + PGDIV(:,:)
        SPT(:,:)   = SPT(:,:)   + PRT(:,:)   + PGT(:,:)
      ENDIF

!    -------------------------------------------------------------

!*    4.    UNIVARIATE PART (if there is one)
!           ---------------------------------

      LJGU=.TRUE.
      LLNOQ = LNOQ
      IF (.NOT. (LINBAL .OR. NVMODF1.EQ.NFLEVG)
     &    .OR. .NOT.LNOQ .OR.LJGUTRP          ) THEN
        LLTOUCHQ=.FALSE.
        CALL CVARU3(LLTOUCHQ)
      ENDIF
      LJGU=.FALSE.

!    -------------------------------------------------------------

!*    5.    ROSSBY
!           ------

!*    5.1 SWAP SP3 AND ROSSBY ARRAYS
!         ---------------------------

      CALL SWAPVDT(SPVOR,SPDIV,SPT,PRVOR,PRDIV,PRT)

!*    5.2 TRANSFORM FROM X TO X'
!         ----------------------

      LJGR=.TRUE.
      LLTOUCHQ=.FALSE.
      LNOQ = .TRUE.
      CALL CVARU3(LLTOUCHQ)
      LJGR=.FALSE.

!*    5.3 SWAP BACK SP3 AND ROSSBY ARRAYS
!         -------------------------------

      CALL SWAPVDT(SPVOR,SPDIV,SPT,PRVOR,PRDIV,PRT)

!    -------------------------------------------------------------

!*    6.    GRAVITY
!           -------

!*    6.1 SWAP SP3 AND GRAVITY ARRAYS
!         ---------------------------

      CALL SWAPVDT(SPVOR,SPDIV,SPT,PGVOR,PGDIV,PGT)

!*    6.2 TRANSFORM FROM X TO X'
!         ----------------------

      LJGG=.TRUE.
      LLTOUCHQ=.FALSE.
      LNOQ = .TRUE.
      CALL CVARU3(LLTOUCHQ)
      LNOQ = LLNOQ
      LJGG=.FALSE.

!*    6.5 SWAP BACK SP3 AND GRAVITY ARRAYS
!         --------------------------------

      CALL SWAPVDT(SPVOR,SPDIV,SPT,PGVOR,PGDIV,PGT)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CVARBL
