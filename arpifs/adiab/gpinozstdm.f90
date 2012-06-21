      SUBROUTINE GPINOZSTDM(KSTART,KPROF,KSTGLO,PKOZO)

      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMDPHY  , ONLY : NVCLIS   ,NTOZ2D   ,NTOZ3D
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NONL     ,NFRSTLAT ,
     &            NLSTLAT  ,NPTRFLOFF
      USE YOMOZODM , ONLY : TOZ2DDM  ,TOZ3DBDM

      IMPLICIT LOGICAL (L)


!     Ozone arrays
!     ------------


!     Subgrid surface temperature
!     ---------------------------

!     --- CHAMPS DE CONSTANTES EN ALTITUDE ---
!     --- UPPER AIR CONSTANTS FIELDS ---

      REAL PKOZO(NPROMA,NFLEVG*NVCLIS)

      INTEGER IGRILAT(NGPTOT)

      IROF=0
      DO JGL=1,NLSTLAT(MYSETA)-NFRSTLAT(MYSETA)+1
        DO JLON=1,NONL(NPTRFLOFF+JGL,MYSETB)
          IROF=IROF+1
          IGRILAT(IROF)=JGL
        ENDDO
      ENDDO
      IROFST=KSTGLO
      ISTART=KSTART
      ISTOP =KPROF

      IF (NTOZ3D.EQ.1) THEN
        DO JFLEV=1,NFLEVG
          DO JVCLI=1,NVCLIS
            ICH=(JVCLI-1)*NFLEVG+JFLEV
            IROF=IROFST
            DO JROF=ISTART,ISTOP
              PKOZO(JROF,ICH)=TOZ3DBDM(IROF,ICH)
              IROF=IROF+1
            ENDDO
          ENDDO
        ENDDO
      ENDIF

      IF (NTOZ2D.EQ.1) THEN
        DO JFLEV=1,NFLEVG
          DO JVCLI=1,NVCLIS
            ICH=(JVCLI-1)*NFLEVG+JFLEV
            IROF=IROFST
            DO JROF=ISTART,ISTOP
              ILAT=IGRILAT(IROF)
              PKOZO(JROF,ICH)=TOZ2DDM(ILAT,ICH)
              IROF=IROF+1
            ENDDO
          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE GPINOZSTDM
