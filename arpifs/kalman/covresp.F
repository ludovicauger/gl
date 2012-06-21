      SUBROUTINE COVRESP(PDG)

!**** *COVRESP*  - Gridpoint->spectral covariance matrix conversion

!     Purpose.
!     --------
!           Matrix space change

!**   Interface.
!     ----------
!        *CALL* *COVRESP(PDG:input)

!     Explicit arguments :
!     --------------------
!        PDG(NDLON,NDGL,NDLON,NDGL) Gridpoint covariance matrix

!     Implicit arguments :
!     --------------------
!        Output : matrix RCOVK (YOMCVA)

!     Method.
!     -------
!        Variant/contravariant space change using REESPESM

!     Externals.
!     ----------
!        REESPESM

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-04-02 Francois Bouttier
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZPHYS layout
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSEFRE   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,RCOVK
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ

      IMPLICIT LOGICAL(L)
      REAL PDG(NDLON,NDGL,NDLON,NDGL),ZTRA(NSEFRE,NDLON,NDGL)
      REAL ZPHYS(NBDYSZ),ZSPEC(1,NSPEC2)
!     ------------------------------------------------------------------

!*    1. Initializations.
!        ----------------

      WRITE(NULOUT,*) 'MATRIX CONVERSION : GRIDPOINT TO SPECTRAL SPACE'

      IF (NVADIM.NE.NSEFRE) CALL ABOR1('COVRESP : NVADIM.NE.NSEFRE')

!*    2. Column transform
!        ----------------

      DO JLON=1,NDLON
        DO JGL=1,NDGL
          DO J1=1,NDLON
            DO J2=1,NDGL
              ZPHYS(J1+NSTAGP(J2))=PDG(J1,J2,JLON,JGL)
            ENDDO
          ENDDO
          CALL REESPESM(1,1,ZSPEC,ZPHYS)
          DO JJ=1,NSEFRE
            ZTRA(JJ,JLON,JGL)=ZSPEC(1,NSPINDX(JJ))
          ENDDO
        ENDDO
      ENDDO

!*    3. Line transform
!        --------------

      DO JJ=1,NVADIM
        DO JLON=1,NDLON
          DO JGL=1,NDGL
            ZPHYS(JLON+NSTAGP(JGL))=ZTRA(JJ,JLON,JGL)
          ENDDO
        ENDDO
        CALL REESPESM(1,1,ZSPEC,ZPHYS)
        DO JK=1,NVADIM
          RCOVK(JJ,JK)=ZSPEC(1,NSPINDX(JK))
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE COVRESP
