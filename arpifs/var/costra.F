      SUBROUTINE COSTRA

!**** *COSTRA*  - SIMULATED COST FUNCTION

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSTRA

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------

!                  Original : 87-10-15
!  F.Rabier and J.N Thepaut : 91-01-15 (diagnostics)
!               P. Courtier : 92-07-14 (cleaning)
!               P. Courtier : 93-06-18 (local diagnostics)
!               F. Bouttier : 95-04-12 (split into subroutines)
!               L. Isaksen  : 95-06-06 (Reordering of spectral arrays)
!               L. Bergot   : 97-08    (introduction of enstrophy case)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFTHER
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF
      USE YOMVAR   , ONLY : LMOSCA
      USE YOMSENS  , ONLY : NJROPT

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------
!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION OF EACH SET
!                      OF OBSERVATIONS (BY WAVE NUMBER)

!      --------------------------------------------------------------

!*       1. Select cost-function
!           --------------------

      IF((NCONF.EQ.101.OR.NCONF.EQ.801).AND.NFTHER.EQ.2)THEN
        IF(NJROPT.EQ.1)THEN
          IF(.NOT.LMOSCA)THEN
!           Usual 3D quadratic spectral cost-function
            WRITE(NULOUT,*) ' COSTRA ====       '
            CALL COSJR
          ELSE
!           Monitoring of scalar product
            WRITE(NULOUT,*) ' COSTRA ==== MOSCA '
            CALL COSMOSC
          ENDIF
        ELSEIF(NJROPT.EQ.2)THEN
!         Linear 3D spectral cost-function for sensitivity studies
          WRITE(NULOUT,*) ' COSTRA ==== LINEAR COST-FUNCTION '
          CALL COSJL
        ELSEIF(NJROPT.EQ.3)THEN
!         enstrophy cost-function for sensitivity studies
          WRITE(NULOUT,*) ' COSTRA ==== ENSTROPHY COST-FUNCTION '
          CALL COSENS
        ELSE
          CALL ABOR1('ERROR COSTRA - NJROPT CASE NOT IMPLEMENTED')
        ENDIF
      ELSEIF(NCONF.EQ.121.OR.NCONF.EQ.821
     &   .OR.NCONF.EQ.122.OR.NCONF.EQ.123 )THEN
        IF(NJROPT.EQ.1)THEN
!         2-D quadratic cost-function 
          CALL COSJR2
        ELSE
          CALL ABOR1('ERROR COSTRA - 2D NJROPT CASE NOT IMPLEMENTED')
        ENDIF
      ELSE
        CALL ABOR1('ERROR COSTRA - NCONF NOT IMPLEMENTED')
      ENDIF

      RETURN
      END SUBROUTINE COSTRA
