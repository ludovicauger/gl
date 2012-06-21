      SUBROUTINE SWAP73

!**** *SWAP73* - ROUTINE TO SWAP SP3 AND SP7 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SWAP73*

!        IMPLICIT ARGUMENTS :  SP7Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        W. HECKLEY *ECMWF*  (based on SWAP53)

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-11-22
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-05-05 L. Isaksen - Adapted for Message Passing
!        Modified : 97-05-26 L. Dragulanescu - 3DVAR ALADIN

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NSPEC2   ,NS3D
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2
      USE YEMSP    , ONLY : SPA1     ,SP7A1
      USE YOMCT0   , ONLY : LELAM
      USE YOMMP    , ONLY : NPSP

      IMPLICIT LOGICAL (L)
      REAL Z(NSPEC2)
      REAL Z1(NFLEVL,2)

!     ------------------------------------------------------------------

!*    1.    COPY SPAx INTO SP7Ax.
!           ---------------------

      DO JVAR=1,NS3D
        DO JLEV=1,NFLEVL
          Z(:)              =SPA3 (JLEV,:,JVAR)
          SPA3 (JLEV,:,JVAR)=SP7A3(JLEV,:,JVAR)
          SP7A3(JLEV,:,JVAR)=Z(:)
        ENDDO
      ENDDO

      IF (NPSP.EQ.1) THEN
        DO JVAR=1,NFD2D
          Z(:)         =SPA2 (:,JVAR)
          SPA2 (:,JVAR)=SP7A2(:,JVAR)
          SP7A2(:,JVAR)=Z(:)
        ENDDO
      ENDIF

      IF (LELAM) THEN
        DO J=1,2
          DO JLEV=1,NFLEVL 
            Z1(JLEV,J)   = SPA1(JLEV,J)
            SPA1(JLEV,J) = SP7A1(JLEV,J)
            SP7A1(JLEV,J)= Z1(JLEV,J)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SWAP73

