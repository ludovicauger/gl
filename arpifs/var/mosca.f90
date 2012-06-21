      SUBROUTINE MOSCA(KSIM)

!**** *MOSCA  - Computes a preconditioning.

!     Purpose.  Estimate the diagonal of the Hessian by randomization.
!     --------

!**   Interface.  CALL MOSCA(KSIM)
!     ----------

!     Explicit arguments : KSIM (in) = number of simulations to be used
!     --------------------

!     Externals.
!     ----------
!                  SIM4D  - simulator (for X computes J and grad(J) )
!                  SCAAS  - scalar product computation
!                  SETRAN - initialize random number generator
!                  GASDEV - Gaussian random number generator

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-04-04
!     F. Bouttier : 96-01-11 - Clean and simplify interface
!     E.Andersson : 96-08-01 - Precalculate SQRT(SCALP)
!     M.Fisher    : 97-02-17 - Gaussian random number generator
!     M.Hamrud    : 98-01-10 - Extend use of parallel vectors
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG     ,SCALP    ,
     &            SCALPSQRT,SCALP_DV ,SCALPSQRT_DV
      USE YOMVAR   , ONLY : LMOSCA
      USE YOM_DISTRIBUTED_VECTORS
      USE SUB_SCAAS

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KSIM
      REAL ZTRA(NVADIM),ZVAZX(NVADIM),ZVAZG(NVADIM)

!     ------------------------------------------------------------------

!        1.       Initializations
!                 ---------------

      ZTRA(:)=0.
      ZVAZGN=0.
      LMOSCA=.TRUE.

      CALL SETRAN

!        2.       Main loop.
!                 ----------

      DO JCUM=1,KSIM
        ZVAZX(:)=VAZX
        CALL GASDEV (ZVAZX,NVADIM)
        VAZX=ZVAZX(:)
        CALL SIM4D(4,NVADIM,VAZX,ZF,VAZG,0)
        CALL SCAAS(NVADIM,VAZG,VAZG,ZVAZGN)
        WRITE(UNIT=NULOUT,FMT='(1X,'' CUMULATION = '',I4,
     &  '' COST FUNCTION = '',E13.7,'' SQUARE NORM OF THE GRADIENT = ''
     &  ,E13.7)') JCUM,ZF,ZVAZGN

        ZVAZG(:)=VAZG
        DO JN=1,NVADIM
          ZTRA(JN)=ZTRA(JN)+ZVAZG(JN)*ZVAZG(JN)/REAL(KSIM)
        ENDDO

      ENDDO

!        3.       Update scalar product.
!                 ----------------------

      DO JN=1,NVADIM
        SCALP(JN)=(SCALP(JN)**2)*ZTRA(JN)
        SCALPSQRT(JN)=SQRT(SCALP(JN))
      ENDDO
      SCALP_DV=SCALP(:)
      SCALPSQRT_DV=SCALPSQRT(:)

      LMOSCA=.FALSE.
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MOSCA
