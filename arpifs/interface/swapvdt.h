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
      END SUBROUTINE SWAPVDT
