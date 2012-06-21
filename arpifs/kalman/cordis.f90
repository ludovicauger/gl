      SUBROUTINE CORDIS(PDG,PCHA)

!**** *CORDIS*  - Computes the mapping of influence radius

!     Purpose.
!     --------
!           Global characterization of correlations

!**   Interface.
!     ----------
!        *CALL* *CORDIS(PDG:input,PCHA:output)

!     Explicit arguments :
!     --------------------
!        PDG(NDLON,NDGL,NDLON,NDGL) correlation matrix
!        PCHA(NDLON,NDGL) mapping

!     Implicit arguments :
!     --------------------
!        THRESCO threshold defining the distance on the sphere (YOMKAL)

!     Method.
!     -------
!     The influence radius for a correlation field relative
!     to point M is defined as the maximum distance at which
!     abs(r) is greater than some threshold defined by THRESCO
!     This is done to check roughly which correlation fields
!     depart from localness.

!     Externals.
!     ----------
!        COVANG

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 91-12-18 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RA
      USE YOMKAL   , ONLY : THRESCO

      IMPLICIT LOGICAL(L)
      REAL PDG(NDLON,NDGL,NDLON,NDGL),PCHA(NDLON,NDGL)
!     ------------------------------------------------------------------
!**      1.  Computations.


      WRITE(NULOUT,*) 'Computing extension above THRESCO=',THRESCO
      DO J1=1,NDLON
        DO J2=1,NDGL

!       1.1  Scan for max distance above threshold

          ZDMAX=-10000.
          DO J3=1,NDLON
            DO J4=1,NDGL
              IF (ABS(PDG(J1,J2,J3,J4)).GT.THRESCO) THEN
                CALL COVANG(J1,J2,J3,J4,ZCOSA)
                ZDIS=RA*ACOS(ZCOSA)
                IF (ZDIS.GT.ZDMAX) ZDMAX=ZDIS
              ENDIF
            ENDDO
          ENDDO

!       1.2 Store extension at M as field element

          PCHA(J1,J2)=ZDMAX
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CORDIS
