      SUBROUTINE COVSPRE(PDG)

!**** *COVSPRE*  - Spectral to gridpoint covariance matrix conversion

!     Purpose.
!     --------
!           Matrix space change

!**   Interface.
!     ----------
!        *CALL* *COVSPRE(PDG:output)

!     Explicit arguments :
!     --------------------
!        PDG(NDLON,NDGL,NDLON,NDGL) gridpoint covariance matrix

!     Implicit arguments :
!     --------------------
!        Input spectral matrix in RCOVK (YOMCVA)

!     Method.
!     -------
!       Variant/contravariant space change using SPEREESM

!     Externals.
!     ----------
!        SPEREESM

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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSEFRE   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : RCOVK
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ

      IMPLICIT LOGICAL(L)
      REAL PDG(NDLON,NDGL,NDLON,NDGL),ZTRA(NSEFRE,NDLON,NDGL)
      REAL ZPHYS(NBDYSZ),ZSPEC(1,NSPEC2)
!     ------------------------------------------------------------------
!*       1. Initializations.


      WRITE(NULOUT,*) 'MATRIX CONVERSION: SPECTRAL TO GRIDPOINT SPACE'

!*       2. Column transform


      DO JJ=1,NSEFRE
        DO JK=1,NSEFRE
          ZSPEC(1,NSPINDX(JK))=RCOVK(JK,JJ)
        ENDDO
        CALL SPEREESM(1,1,ZSPEC,ZPHYS)
        DO JLON=1,NDLON
          DO JGL=1,NDGL
            ZTRA(JJ,JLON,JGL)=ZPHYS(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
      ENDDO

!*       3. Line transform


      DO JLON=1,NDLON
        DO JGL=1,NDGL
          DO JJ=1,NSEFRE
            ZSPEC(1,NSPINDX(JK))=ZTRA(JJ,JLON,JGL)
          ENDDO
          CALL SPEREESM(1,1,ZSPEC,ZPHYS)
          DO J1=1,NDLON
            DO J2=1,NDGL
              PDG(JLON,JGL,J1,J2)=ZPHYS(J1+NSTAGP(J2))
            ENDDO
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE COVSPRE
