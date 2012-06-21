      SUBROUTINE COVANCO(KOBTODO)

!**** *COVANCO*  - Analysis of the covariance matrix

!     Purpose.
!     --------
!           Assimilation with the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *COVANCO(KOBTODO: input)

!     Explicit arguments :
!     --------------------
!        KOBTODO number of observations to process

!     Implicit arguments :
!     --------------------
!        input : VKAH observation operator, VKWEI gain matrix (YOMCVA)
!                RCOVK guess-field covariance matrix
!        output : RCOVK analysis covariance matrix

!     Method.
!     -------
!      computes: RCOVK=RCOVK - VKWEI*(VKAH*RCOVK)

!     Externals.
!     ----------
!        MXMA

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        P. Moll, P.Veyre and F.Bouttier     *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-09-25 after KLCOVA (P.Moll, P.Gauthier, P. Veyre)
!     ------------------------------------------------------------------

      USE YOMCVA   , ONLY : NVADIM   ,NOBPAC   ,RCOVK    ,VKAH     ,
     &            VKWEI
      USE YOMKAL   , ONLY : NLTRA

      IMPLICIT LOGICAL(L)
      INTEGER KOBTODO
!      Matrix to save intermediate storage space
      REAL ZTRA1(NOBPAC,NVADIM),ZTRA2(NVADIM,NLTRA)

!*    1. Compute H.P=VKAH.RCOVK
!        ----------------------

      CALL MXMA(VKAH,1,NOBPAC,RCOVK,1,NVADIM,ZTRA1,1,NOBPAC,
     & NOBPAC,NVADIM,NVADIM)

!*    2. Subtract K.H.P=VKWEI.ZTRA1 to RCOVK in vertical slices
!        ------------------------------------------------------

      DO J1=1,NVADIM,NLTRA
        JDIM=MIN(NLTRA,NVADIM+1-J1)
        CALL MXMA(VKWEI,1,NVADIM,ZTRA1(1,J1),1,NOBPAC,ZTRA2,1,NVADIM,
     &   NVADIM,NOBPAC,JDIM)
        DO J2=J1,J1+JDIM-1
          DO J3=1,NVADIM
            RCOVK(J3,J2)=RCOVK(J3,J2)-ZTRA2(J3,J2-J1+1)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE COVANCO
