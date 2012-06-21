      SUBROUTINE COSJC

!**** *COSJC*    - Controls JC term computation.

!     PURPOSE.
!     --------

!        Manage data flow and control of JC

!**   INTERFACE.
!     ----------

!        *CALL* *COSJC*

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!           STEPO,SWAP53,JCCOMP,ADD5TO3

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        J.N.THEPAUT and P.COURTIER   *ECMWF*

!     MODIFICATIONS.
!     --------------
!        M Hamrud    : 98-01-10 - Remove use of CAIN.. for temp. storing




      USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2   ,NCPEC    ,NCPEC2   ,
     &            NS3D     ,NS2D     ,NFLSUR
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM
      USE YOMVRTL  , ONLY : L131TL

      IMPLICIT LOGICAL (L)
      REAL ZSPA3(NFLSUR,NSPEC2,NS3D),ZSPA2(NSPEC2,NS2D)
!     ------------------------------------------------------------------

!*    1.    PRINT.
!           ------

      WRITE(UNIT=NULOUT,FMT='('' START JC COMPUTATIONS '')')
!     ------------------------------------------------------------------

!*    2.    Read trajectory.
!           ----------------


      CALL STEPO('BE0000000')
!     ------------------------------------------------------------------

!*    3.    Swap gradient and trajectory.
!           -----------------------------

      IF(L131TL) THEN

!*    building of Xb + dX in SP5 before swaping.

!     save gradient SP3 locally.
        ZSPA3(:,:,:) = SPA3(:,:,:)
        ZSPA2(:,:) = SPA2(:,:)

!     read dX in SP3
        CALL STEPO('J00000000')

!     add Xb + dX in SP5

        CALL ADD3TO5
!     restore SP3
        SPA3(:,:,:) = ZSPA3(:,:,:)
        SPA2(:,:) = ZSPA2(:,:)
      ENDIF
      CALL SWAP53
!     ------------------------------------------------------------------

!*    4.    Evaluate JC and its gradient.
!           -----------------------------

      CALL JCCOMP
!     ------------------------------------------------------------------

!*    5.    Combines the gradients.
!           -----------------------

      CALL ADD5TO3
!     ------------------------------------------------------------------

!*    6.    PRINT.
!           ------

      WRITE(UNIT=NULOUT,FMT='('' END JC COMPUTATIONS '')')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COSJC

