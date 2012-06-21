      SUBROUTINE COVANMO(KOBTODO)

!**** *COVANMO*  - Analysis of the model state

!     Purpose.
!     --------
!           Assimilation with the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *COVANMO(KOBTODO: input)

!     Explicit arguments :
!     --------------------
!        KOBTODO number of observations to process

!     Implicit arguments :
!     --------------------
!        input : VKWEI gain matrix (YOMCVA)
!                VAZG guess-field model state
!                VKAZ innovation = obs - model at obs locations = z-Hx

!        output : VAZG analysed model state

!     Method.
!     -------
!      computes: VAZG = VAZG + VKWEI*VKAZ = X+K(z-Hx)

!     Externals.
!     ----------
!        MXVA

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        P. Moll, P. Veyre and F. Bouttier *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-09-25 after KLANLA (P.Moll, P.Gauthier, P. Veyre)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM
      USE YOMCVA   , ONLY : NVADIM   ,NOBPAC   ,VAZG     ,VKAZ     ,
     &            VKWEI

      IMPLICIT LOGICAL(L)
      INTEGER KOBTODO
      REAL ZINC(NVADIM)
      REAL ZTRA(0:NDLSM,1,NDGSA:NDGEN),ZGDPT(NDLON,NDGL)

!*    1. Compute and add the increments to model state
!        ---------------------------------------------

!       Product ZINC=VKWEIxVKAZ=K(z-Hx)
      CALL MXVA(VKWEI,1,NVADIM,VKAZ,1,ZINC,1,NVADIM,NOBPAC)

      DO J1=1,NVADIM
        VAZG(J1)=VAZG(J1)+ZINC(J1)
      ENDDO

      RETURN
      END SUBROUTINE COVANMO
