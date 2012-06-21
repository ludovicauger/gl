      SUBROUTINE GPINOZSTSM(KSTART,KPROF,KSTGLO,
     &                    KGL1,KGL2,PKOZO,PTSSG)

      USE YOMCT0   , ONLY : LMESSP
      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMDPHY  , ONLY : NVCLIS   ,NTOZ1D   ,NTOZ2D   ,NTOZ3D 
     &             ,NTSSG
      USE YOMGEM   , ONLY : NLOEN
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMGC    , ONLY : NGPLAT
      USE YOMOZOSM , ONLY : TOZ1D    ,TOZ2D    ,TOZ3DB
      USE YOMSSG   , ONLY : TSSGB

      IMPLICIT LOGICAL (L)

!     Ozone arrays
!     ------------


!     Subgrid surface temperature
!     ---------------------------


!     --- CHAMPS DE CONSTANTES EN ALTITUDE ---
!     --- UPPER AIR CONSTANTS FIELDS ---
      REAL PKOZO(NPROMA,NFLEVG*NVCLIS+1)
!     --- CHAMPS DE CONSTANTES EN SUFACE ---
!     --- SURFACE CONSTANT FIELDS ---
      REAL PTSSG(NPROMA,NTSSG)

      DO JVAR=1,NTOZ3D*NVCLIS*NFLEVG
        IROF=NSTABUF(KGL1)
        DO JGL =KGL1,KGL2
          IF(JGL.EQ.KGL1) THEN
            IST1=1
          ELSE
            IST1=0
          ENDIF
          IF(JGL.EQ.KGL2) THEN
            IEN1=NLOEN(JGL)
          ELSE
            IEN1=NLOEN(JGL)+2
          ENDIF
          DO JLON=IST1,IEN1
            IROF=IROF+1
            PKOZO(IROF,JVAR)=TOZ3DB(JLON,JVAR,JGL)
          ENDDO
        ENDDO
      ENDDO

      DO JVAR=1,NTOZ2D*NVCLIS*NFLEVG
        IF(LMESSP) THEN
          DO JJ=KSTART,KPROF
            IGL=NGPLAT(JJ-KSTART+KSTGLO)
            PKOZO(JJ,JVAR)=TOZ2D(JVAR,IGL)
          ENDDO
        ELSE
          IROF=NSTABUF(KGL1)
          DO JGL =KGL1,KGL2
            IF(JGL.EQ.KGL1) THEN
              IST1=1
            ELSE
              IST1=0
            ENDIF
            IF(JGL.EQ.KGL2) THEN
              IEN1=NLOEN(JGL)
            ELSE
              IEN1=NLOEN(JGL)+2
            ENDIF
            DO JLON=IST1,IEN1
              IROF=IROF+1
              PKOZO(IROF,JVAR)=TOZ2D(JVAR,JGL)
            ENDDO
          ENDDO
        ENDIF
      ENDDO

      DO JVAR=1,NTOZ1D*NVCLIS*NFLEVG
        IROF=NSTABUF(KGL1)
        DO JGL =KGL1,KGL2
          IF(JGL.EQ.KGL1) THEN
            IST1=1
          ELSE
            IST1=0
          ENDIF
          IF(JGL.EQ.KGL2) THEN
            IEN1=NLOEN(JGL)
          ELSE
            IEN1=NLOEN(JGL)+2
          ENDIF
          DO JLON=IST1,IEN1
            IROF=IROF+1
            PKOZO(IROF,JVAR)=TOZ1D(JGL)
          ENDDO
        ENDDO
      ENDDO

      DO JVAR=1,NTSSG
        IROF=NSTABUF(KGL1)
        DO JGL =KGL1,KGL2
          IF(JGL.EQ.KGL1) THEN
            IST1=1
          ELSE
            IST1=0
          ENDIF
          IF(JGL.EQ.KGL2) THEN
            IEN1=NLOEN(JGL)
          ELSE
            IEN1=NLOEN(JGL)+2
          ENDIF
          DO JLON=IST1,IEN1
            IROF=IROF+1
            PTSSG(IROF,JVAR)=TSSGB(JLON,JVAR,JGL)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE GPINOZSTSM
      
