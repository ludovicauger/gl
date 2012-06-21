#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE SUPHLI

!     ------------------------------------------------------------------

!**   *SUPHLI* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOEPHLI*

!     J.F. MAHFOUF         E.C.M.W.F.      96/06/23


!     PURPOSE
!     -------

!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOEPHLI*

!     INTERFACE.
!     ----------

!     CALL *SUPHLI* FROM *SUPHEC*


!     METHOD.
!     -------

!         INITIALIZATION OF THE CONSTANTS USED IN THE LINEARIZED
!         PHYSICS

!     EXTERNALS.
!     ----------

!        NONE

!     REFERENCE.
!     ----------

!     MODIFICATIONS
!     -------------
!----------------------------------------------------------------------


      USE YOETHF   , ONLY : RTWAT    ,RTICE
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1   ,RLPAL2   ,
     &            RLPBB    ,RLPCC    ,RLPDD    ,RLPMIXL  ,RLPBETA  ,
     &            RLPDRAG  ,RLPEVAP  ,RLPP00

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*         1.     SET LOGICAL TO SWICH ON LINEARIZED PHYSICS
!                 ------------------------------------------


      LPHYLIN = .FALSE.

!*         2.     SET CONSTANTS RELATED TO WATER MIXED PHASE
!                 ------------------------------------------


      RLPTRC=RTICE+(RTWAT-RTICE)/SQRT(2.)
      RLPAL1=0.15
      RLPAL2=20.


!*         3.     SET CONSTANTS RELATED TO VERTICAL DIFFUSION
!                 -------------------------------------------


!     CONSTANTS OF THE LOUIS FORMULATION 

      RLPBB=5.
      RLPCC=5.
      RLPDD=5.

!     PSEUDO DEPTH OF THE BOUNDARY LAYER

      RLPMIXL=4000.

!     REDUCTION FACTOR OF THE ASYMPTOTIC MIXING LENGTH

      RLPBETA=0.2


!*         4.     SET CONSTANTS RELATED TO GRAVITY WAVE DRAG
!                 ------------------------------------------

      RLPDRAG=0.0


!*         5.     SET CONSTANTS RELATED TO RAINFALL EVAPORATION 
!                 ---------------------------------------------

      RLPEVAP=0.05


!*         6.     SET CONSTANTS RELATED TO RADIATION
!                 ----------------------------------

!     Pressure level above which long-wave cooling is not applied

      RLPP00=30000.

!     -------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPHLI
