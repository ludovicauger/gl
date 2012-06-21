      SUBROUTINE SWAP53

!**** *SWAP53* - ROUTINE TO SWAP SP3 AND SP5 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SWAP53*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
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
!        P. COURTIER *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-09-24
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-05-05 L. Isaksen - Adapted for Message Passing

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2
      USE YOMMP    , ONLY : NPSP

      IMPLICIT LOGICAL (L)
      REAL Z(NSPEC2)

!     ------------------------------------------------------------------

!*    1.    COPY SPAx INTO SP5Ax.
!           ---------------------

      DO JVAR=1,NS3D
        DO JLEV=1,NFLEVL
          Z(:)              =SPA3 (JLEV,:,JVAR)
          SPA3 (JLEV,:,JVAR)=SP5A3(JLEV,:,JVAR)
          SP5A3(JLEV,:,JVAR)=Z(:)
        ENDDO
      ENDDO

      IF (NPSP.EQ.1) THEN
        DO JVAR=1,NS2D
          Z(:)         =SPA2 (:,JVAR)
          SPA2 (:,JVAR)=SP5A2(:,JVAR)
          SP5A2(:,JVAR)=Z(:)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SWAP53
