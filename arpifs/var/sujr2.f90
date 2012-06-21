      SUBROUTINE SUJR2

!**** *SUJR2* - Routine to initialize cost function common - YOMCOSJR

!     Purpose.
!     --------
!           Initialize YOMCOSJR for 2D model

!**   Interface.
!     ----------

!        *CALL* *SUJR2

!     Explicit arguments :
!     --------------------
!           NONE

!     Implicit arguments :
!     --------------------
!        COMMON YOMCOSJR

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ...

!     Author.
!     -------
!      Laurent LABBE *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original   : 93-01-15 (from SUJR)
!        L. Isaksen : 96-04-04 Adapted for Message Passing
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NF3D     ,NFD2D
      USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
      USE YOMSENS  , ONLY : NPSCAL
      USE YOMMP    , ONLY : NPSP

      IMPLICIT LOGICAL(L)
      INTEGER IVAR3(NF3D),IVAR2(NFD2D)
!      -----------------------------------------------------------

!*       1.    RESET REFERENCE COST FUNCTION TO 0.
!              -----------------------------------

      FSPALT(:,:,:)=0.
      IF (NPSP.EQ.1) FSPSUR(:,:)=0.

!      -----------------------------------------------------------

!*       2.    CONTROL OF COST-FUNCTION.
!              -------------------------

!      Use of variables : JVAR 3D = 1 : Vorticity
!                         JVAR 3D = 2 : Divergence
!                         JVAR 2D = 1 : Geopotential


!*    2.1 Default values

      IVAR3(:)=0
      IVAR2(:)=0

      IF(NPSCAL.EQ.1)THEN
        IVAR3(1)=1
        IVAR3(2)=1
        IVAR2(1)=1
      ELSEIF(NPSCAL.EQ.2)THEN
        IVAR3(1)=0
        IVAR3(2)=0
        IVAR2(1)=1
      ENDIF

      DO JVAR=1,NF3D
        DO JLEV=1,NFLEVG
          FALTSEL(JLEV,JVAR)=IVAR3(JVAR)
        ENDDO
      ENDDO

      IF (NPSP.EQ.1) FSURSEL(1:NFD2D)=IVAR2(1:NFD2D)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUJR2
