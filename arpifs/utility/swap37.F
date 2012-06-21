      SUBROUTINE SWAP37
!**** *SWAP37* - ROUTINE TO SWAP SP3 AND SP7 SPECTRAL ARRAYS
!     PURPOSE.
!     --------
!**   INTERFACE.
!     ----------
!        *CALL* *SWAP37*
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
!        Liviu DRAGULANESCU  (based on SWAP73)
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 97-05-16
!     ------------------------------------------------------------------
      USE YOMDIM   , ONLY : NFLEV    ,NFLEVL   ,NFLEVG   ,NFD2D    ,
     &            NSPEC2   ,NS3D
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2
      USE YEMSP    , ONLY : SPA1     ,SP7A1
      USE YOMCT0   , ONLY : LELAM
      IMPLICIT LOGICAL (L)
      REAL Z(NSPEC2)
      REAL Z1(NFLEV,2)
!     ------------------------------------------------------------------
!*    1.    COPY SP7Ax INTO SPAx.
!           ---------------------
      DO JVAR=1,NS3D
        DO JLEV=1,NFLEVL
          Z(:)         =SP7A3 (JLEV,:,JVAR)
          SP7A3 (JLEV,:,JVAR)=SPA3(JLEV,:,JVAR)
          SPA3(JLEV,:,JVAR)  =Z(:)
        ENDDO
      ENDDO
      DO JVAR=1,NFD2D
        Z(:)          =SP7A2 (:,JVAR)
        SP7A2 (:,JVAR)=SPA2(:,JVAR)
        SPA2(:,JVAR)  =Z(:)
      ENDDO
      IF(LELAM)THEN
        DO J=1,2
          DO JLEV=1,NFLEVG
            Z1(JLEV,J)      =SP7A1(JLEV,J)
            SP7A1(JLEV,J)   =SPA1(JLEV,J)
            SPA1(JLEV,J)    =Z1(JLEV,J)
          ENDDO
        ENDDO
      ENDIF
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SWAP37
