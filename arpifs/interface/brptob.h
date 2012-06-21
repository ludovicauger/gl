      SUBROUTINE BRPTOB(PPSP,PSPT,PSPTALLG)

!***** *BRPTOB*  ****  BRoadcast Pressure TO Bset of processors

!     Purpose.
!     --------
!               For the adjoint Horizontal Diffusion computations, the 
!               pressure at ground level is needed on all processors.
!               However, after the trgtol transpose only the  processors
!               with NPSP.eq.1 have this 2D field in their own memory.
!               Temperatures for all NFLEVG levels are also required on
!               all PE's. Both pressure and temperature fields are only
!               required for the local spectral coefficients (NSPEC2). 


!**   Interface.
!     ----------
!        *CALL* *BRPTOB(PPSP,PSPT,PSPTALLG)

!        Explicit arguments : PPSP - distributed surface pressure
!        -------------------- PSPT - distributed temperature
!                             PSPTALLG - temperatures for NFLEVG levels

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  - communication interface

!     Reference.
!     ----------


!     Author.
!     -------
!        MPP Group *METEO FRANCE*

!     Modifications.
!     --------------
!        Original   : 96-10-10 
!        L. Isaksen : 96-12-12  Temperature field added
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2
      USE YOMCT0   , ONLY : NPROCA   ,NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NPTRLL   ,MYSENDB  ,
     &            MYRECVB  ,NPSP
      USE YOMTAG   , ONLY : MTAGBRPR
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM

      IMPLICIT LOGICAL (L)

      REAL,INTENT(INOUT) :: PPSP (:)
      REAL,INTENT(IN)    :: PSPT  (:,:)
      REAL,INTENT(OUT)   :: PSPTALLG(:,:)

      END SUBROUTINE BRPTOB
