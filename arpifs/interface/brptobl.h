      SUBROUTINE BRPTOBL(KLEN,PPSP)

!***** *brptob*  ****  BRoadcast Pressure TO Bset of processors, 
!                    after Legendre transforms for Fourier space
!                   horizontal diffusion

!     Purpose.
!     --------
!               for the Horizontal Diffusion computations, the 
!               pressure at ground level is used in all processors.
!               However, after Legendre transforms only the  processor
!               with NPSP.eq.1 has this 2D field in its memory.
!               We then
!               need to broadcast the pressure field coefficients to
!               all processors within a B-set. (and NPROCA broadcasts
!               occur simultaneously)


!**   Interface.
!     ----------
!        *call* *brptobl

!        Explicit arguments : PPSP - distributed surface pressure
!        -------------------- 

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
!        M.Tolstykh after BRPTOB,
!        MPP Group *METEO FRANCE*

!     Modifications.
!     --------------
!        Original   : 96-10-23 
!     ------------------------------------------------------------------



      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,MYSENDB  ,MYRECVB  ,NPSP
      USE YOMTAG   , ONLY : MTAGLM
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM


      IMPLICIT LOGICAL (L)

      REAL,INTENT(INOUT) :: PPSP (:)

      END SUBROUTINE BRPTOBL
