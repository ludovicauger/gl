      SUBROUTINE WMCUM(KPROMA,KGL1,KGL2,KST,KEND,KSTABUF,PFRTH,KSTGLO)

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
     &            NDLSM    ,NDGUXG
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP  ,NBDYSZG
      USE YOMWM    , ONLY : FTHSOR
      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL (L)

      INTEGER KSTABUF(KGL1:KGL2)
      INTEGER KSTAGP(1:NDGL)
      REAL PFRTH (KPROMA)
      REAL ZTHSOR(NBDYSZG)

!     CUMUL

      IF (.NOT.LMESSP) THEN
        KROF=0
        DO JGL=1,NDGL
          KSTAGP(JGL)=KROF
          KROF=KROF+NLOEN(JGL)
        ENDDO

        IROF=KSTABUF(KGL1)-1
        DO JGL=KGL1,KGL2
          DO JLON=0,NLOEN(JGL)+2
            IROF=IROF+1
            ZTHSOR(JLON+NSTAGP(JGL))=PFRTH(IROF)
          ENDDO
        ENDDO

        DO JGL=MAX(1,KGL1),MIN(NDGL,KGL2)
          DO JLON=1,NLOEN(JGL)
            FTHSOR(JLON+KSTAGP(JGL))=ZTHSOR(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
      ELSE
        DO JROF=KST,KEND
            FTHSOR(JROF+KSTGLO-1)=PFRTH(JROF)
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE WMCUM
