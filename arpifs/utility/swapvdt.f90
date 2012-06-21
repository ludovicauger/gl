      SUBROUTINE SWAPVDT(PVOR1,PDIV1,PT1,PVOR2,PDIV2,PT2)

!**** *SWAPVDT* - ROUTINE TO SWAP SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SWAPVDT*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        W. HECKLEY  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-06-07
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-12-12 M.hamrud   - Interface block
!                   95-10-12 F. Veerse  - NFLEV/NFLSUR correction
!        Modified : 96-05-05 L. Isaksen - Adapted for Message Passing

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2

      IMPLICIT LOGICAL (L)
      REAL PVOR1(:,:),PDIV1(:,:),PT1(:,:)
      REAL PVOR2(:,:),PDIV2(:,:),PT2(:,:)
! === END OF INTERFACE BLOCK ===

      REAL ZSP(3,NSPEC2)

!     ------------------------------------------------------------------

!*    1.    SWAP P1 AND P2
!           --------------


      DO JLEV=1,NFLEVL
        ZSP(1,:)      = PVOR1(JLEV,:)
        PVOR1(JLEV,:) = PVOR2(JLEV,:)
        PVOR2(JLEV,:) = ZSP(1,:)
        ZSP(2,:)      = PDIV1(JLEV,:)
        PDIV1(JLEV,:) = PDIV2(JLEV,:)
        PDIV2(JLEV,:) = ZSP(2,:)
        ZSP(3,:)      = PT1  (JLEV,:)
        PT1  (JLEV,:) = PT2  (JLEV,:)
        PT2  (JLEV,:) = ZSP(3,:)
      ENDDO    

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SWAPVDT
