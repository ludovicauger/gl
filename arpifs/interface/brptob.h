      SUBROUTINE BRPTOB(PPSP,PSPT,PSPTALLG)

!***** *brptob*  ****  BRoadcast Pressure TO Bset of processors

!     Purpose.
!     --------
!               for the Horizontal Diffusion computations, the 
!               pressure at ground level is used in all processors.
!               However, after the trgtol transpose only the  processor
!               with NPSP.eq.1 has this 2D field in its memory.
!               Within spcdmhd the H.D. computations are done without
!               any other transpose (in the Bset) since trgtol, we then
!               need to broadcast the pressure field coefficients to
!               all processors within a B-set. (and NPROCA broadcasts
!               occur simultaneously)


!**   Interface.
!     ----------
!        *call* *brptob

!        Explicit arguments : PPSP - distributed surface pressure
!        -------------------- 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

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
