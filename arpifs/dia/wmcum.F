      SUBROUTINE WMCUM(KPROMA,KGL1,KGL2,KSTABUF,PFRTH)

!**** *WMCUM* - EXTRACT PHYSICAL FIELDS FOR MOVIES

!     Purpose.
!     --------
!           EXTRACT PHYSICAL FIELDS FOR MOVIES    .

!**   Interface.
!     ----------
!        *CALL* *WMCUM*

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       KSTABUF                - KSTABUF(JGL) FOR LATITUDE JGL        (INPUT)
!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS:

!       PFRTH (KPROMA) - FLUX DE RAYONNEMENT THERMIQUE.       (INPUT)


!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        NONE

!     Author.
!     -------
!        Y. BOUTELOUP

!     Modifications.
!     --------------
!        Original    : 93-02-29
!        Y.Bouteloup : 95-12-11 (Modif for semi-lag)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM
      USE YOMGEM   , ONLY : NLOEN
      USE YOMWM    , ONLY : FTHSOR

      IMPLICIT LOGICAL (L)


      INTEGER KSTABUF(KGL1:KGL2)
      REAL PFRTH (KPROMA)
      REAL ZTHSOR(0:NDLSM,NDGSA:NDGEN)

!     CUMUL


      IROF=KSTABUF(KGL1)-1
      DO JGL=KGL1,KGL2
        DO JLON=0,NLOEN(JGL)+2
          IROF=IROF+1
          ZTHSOR(JLON,JGL)=PFRTH(IROF)
        ENDDO
      ENDDO

      DO JGL=MAX(1,KGL1),MIN(NDGL,KGL2)
        DO JLON=1,NDLON
          FTHSOR(JLON,JGL)=ZTHSOR(JLON,JGL)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE WMCUM
