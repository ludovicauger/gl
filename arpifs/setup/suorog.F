      SUBROUTINE SUOROG(PSPOR,LDORTRA)

      USE YOMDIM   , ONLY : NDGLG    ,NDGSA    ,NDGEN    ,NSPEC2
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NBDYSZ
      USE YOMCT0   , ONLY : LRPOLE   ,LNHDYN   ,LMESSP   ,LELAM
      USE YOMGC    , ONLY : OROG     ,OROGL    ,OROGM    ,OROGLL   ,
     &            OROGMM   ,OROGLM
      USE YOMGC5   , ONLY : OROG5    ,OROG5L   ,OROG5M

#ifdef DOC

!**** *SUOROG*  - Routine to initialize the grid-point orography fields.

!     Purpose.
!     --------
!           Initialize the grid-point orography fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUOROG(.....)*

!        Explicit arguments :
!        --------------------
!               PSPOR  - spectral orography field

!        Implicit arguments :
!        --------------------
!        The grid-point fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        SPEREESM
!        REESPESM
!        SPEUVSM

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        David Dent *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-05-19  following code in subroutine SUSPEC
!        Modified : 93-04-13  L.Labbe (Switch for trajectory or current
!                                      value of grid point orography)
!        Modified : 94-05-27  R. El Khatib (Initialize extensions)
!        Modified : 95-01-26  R. Bubnova   (Second order derivatives)
!        Modified : 95-06-06  L. Isaksen (Reordering of spectral arrays)
!        Modified : 98-02-11  R. El Khatib (Case LELAM)

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      REAL PSPOR(NSPEC2)
      REAL, ALLOCATABLE :: ZREEL(:), ZU(:), ZV(:), ZDIV(:), ZSWORK(:)

!     ------------------------------------------------------------------

!*       1.    INITIALIZE GRIDPOINT OROGRAPHY.
!              -------------------------------

      IF (LELAM) THEN
        CALL SUEOROG(PSPOR)
        RETURN
      ENDIF


      ALLOCATE(ZREEL(NBDYSZ)) 
      ALLOCATE(ZU(NBDYSZ)) 
      ALLOCATE(ZV(NBDYSZ)) 
      ALLOCATE(ZDIV(NSPEC2)) 
      ALLOCATE(ZSWORK(NSPEC2)) 

!*       1.1   INITIALIZE GRIDPOINT OROGRAPHY

      IF (NDGSA.LE.0.AND.LRPOLE) THEN
        LLPOLE=.TRUE.
        ISL=0
        IEL=NDGLG+1
      ELSE
        LLPOLE=.FALSE.
        ISL=1
        IEL=NDGLG
      ENDIF
      IF (.NOT.LMESSP) THEN
         CALL SPEREESM(1,1,PSPOR,ZREEL,LLPOLE)
      ELSE
         CALL SPEREEDM(1,1,PSPOR,ZREEL,LLPOLE)
      ENDIF
      DO JROF=1,NBDYSZ
        IF(LDORTRA)THEN
          OROG5(JROF)= ZREEL(JROF)
        ELSE
          OROG(JROF) = ZREEL(JROF)
        ENDIF
      ENDDO

!*       1.2   COMPUTE DERIVATIVE OF OROGRAPHY.

      DO JSE=1,NSPEC2
        ZDIV(JSE)=0.
      ENDDO

      IF (.NOT.LMESSP) THEN
        CALL SPEUVSM(ZDIV,PSPOR,ZU,ZV,1,1,2,LLPOLE)
      ELSE
        CALL SPEUVDM(ZDIV,PSPOR,ZU,ZV,1,1,2,LLPOLE)
      ENDIF

      DO JROF =1,NBDYSZ
        IF(LDORTRA)THEN
          OROG5L(JROF) = ZU(JROF)
          OROG5M(JROF) = ZV(JROF)
        ELSE
          OROGL(JROF) = ZU(JROF)
          OROGM(JROF) = ZV(JROF)
        ENDIF
      ENDDO

      IF(LNHDYN) THEN
        IF (.NOT.LMESSP) THEN
          CALL REESPESM(1,1,ZSWORK,ZU)
          CALL SPEUVSM(ZDIV,ZSWORK,ZU,ZREEL,1,1,2,LLPOLE)
        ELSE
          CALL REESPEDM(1,1,ZSWORK,ZU)
          CALL SPEUVDM(ZDIV,ZSWORK,ZU,ZREEL,1,1,2,LLPOLE)
        ENDIF
        DO JROF =1,NBDYSZ
          OROGLL(JROF) = ZU(JROF)
          OROGLM(JROF) = ZREEL(JROF)
        ENDDO
        IF (.NOT.LMESSP) THEN
          CALL REESPESM(1,1,ZSWORK,ZV)
          CALL SPEUVSM(ZDIV,ZSWORK,ZU,ZV,1,1,2,LLPOLE)
        ELSE
          CALL REESPEDM(1,1,ZSWORK,ZV)
          CALL SPEUVDM(ZDIV,ZSWORK,ZU,ZV,1,1,2,LLPOLE)
        ENDIF
        DO JROF =1,NBDYSZ
          OROGMM(JROF) = ZV(JROF)
        ENDDO
      ENDIF


!*       1.3   COMPUTE EXTENSIONS FOR SM VERSION

      IF (.NOT.LMESSP) THEN
        IF(LDORTRA)THEN
          IF(LLPOLE)THEN
            DO JLON=1,NLOENG(1)
              IOFF=JLON+NSTAGP(-1)
              OROG5 (IOFF) = ZREEL(JLON+NSTAGP(1))
              OROG5L(IOFF) = ZU(JLON+NSTAGP(1))
              OROG5M(IOFF) = ZV(JLON+NSTAGP(1))
            ENDDO
            DO JLON=1,NLOENG(NDGLG)
              IOFF=JLON+NSTAGP(NDGLG+2)
              OROG5 (IOFF) = ZREEL(JLON+NSTAGP(NDGLG))
              OROG5L(IOFF) = ZU(JLON+NSTAGP(NDGLG))
              OROG5M(IOFF) = ZV(JLON+NSTAGP(NDGLG))
            ENDDO
          ELSEIF(NDGSA.LE.0)THEN
            DO JLON=1,NLOENG(1)
              IOFF=JLON+NSTAGP(0)
              OROG5 (IOFF) = ZREEL(JLON+NSTAGP(1))
              OROG5L(IOFF) = ZU(JLON+NSTAGP(1))
              OROG5M(IOFF) = ZV(JLON+NSTAGP(1))
            ENDDO
            DO JLON=1,NLOENG(NDGLG)
              IOFF=JLON+NSTAGP(NDGLG+1)
              OROG5 (IOFF) = ZREEL(JLON+NSTAGP(NDGLG))
              OROG5L(IOFF) = ZU(JLON+NSTAGP(NDGLG))
              OROG5M(IOFF) = ZV(JLON+NSTAGP(NDGLG))
            ENDDO
            DO JLON=1,NLOENG(2)
              IOFF=JLON+NSTAGP(-1)
              OROG5 (IOFF) = ZREEL(JLON+NSTAGP(2))
              OROG5L(IOFF) = ZU(JLON+NSTAGP(2))
              OROG5M(IOFF) = ZV(JLON+NSTAGP(2))
            ENDDO
            DO JLON=1,NLOENG(NDGLG-1)
              IOFF=JLON+NSTAGP(NDGLG+2)
              OROG5 (IOFF) = ZREEL(JLON+NSTAGP(NDGLG-1))
              OROG5L(IOFF) = ZU(JLON+NSTAGP(NDGLG-1))
              OROG5M(IOFF) = ZV(JLON+NSTAGP(NDGLG-1))
            ENDDO
          ENDIF

          DO JGL=NDGSA,NDGEN
            OROG5 (0+NSTAGP(JGL)) = ZREEL(NLOENG(JGL)+NSTAGP(JGL))
            OROG5L(0+NSTAGP(JGL)) = ZU(NLOENG(JGL)+NSTAGP(JGL))
            OROG5M(0+NSTAGP(JGL)) = ZV(NLOENG(JGL)+NSTAGP(JGL))
            OROG5 (NLOENG(JGL)+1+NSTAGP(JGL)) = ZREEL(1+NSTAGP(JGL))
            OROG5L(NLOENG(JGL)+1+NSTAGP(JGL)) = ZU(1+NSTAGP(JGL))
            OROG5M(NLOENG(JGL)+1+NSTAGP(JGL)) = ZV(1+NSTAGP(JGL))
            OROG5 (NLOENG(JGL)+2+NSTAGP(JGL)) = ZREEL(2+NSTAGP(JGL))
            OROG5L(NLOENG(JGL)+2+NSTAGP(JGL)) = ZU(2+NSTAGP(JGL))
            OROG5M(NLOENG(JGL)+2+NSTAGP(JGL)) = ZV(2+NSTAGP(JGL))
          ENDDO

        ELSE

          IF(LLPOLE)THEN
            DO JLON=1,NLOENG(1)
              IOFF=JLON+NSTAGP(-1)
              OROG (IOFF) = ZREEL(JLON+NSTAGP(1))
              OROGL(IOFF) = ZU(JLON+NSTAGP(1))
              OROGM(IOFF) = ZV(JLON+NSTAGP(1))
            ENDDO
            DO JLON=1,NLOENG(NDGLG)
              IOFF=JLON+NSTAGP(NDGLG+2)
              OROG (IOFF) = ZREEL(JLON+NSTAGP(NDGLG))
              OROGL(IOFF) = ZU(JLON+NSTAGP(NDGLG))
              OROGM(IOFF) = ZV(JLON+NSTAGP(NDGLG))
            ENDDO
          ELSEIF(NDGSA.LE.0)THEN
            DO JLON=1,NLOENG(1)
              IOFF=JLON+NSTAGP(0)
              OROG (IOFF) = ZREEL(JLON+NSTAGP(1))
              OROGL(IOFF) = ZU(JLON+NSTAGP(1))
              OROGM(IOFF) = ZV(JLON+NSTAGP(1))
            ENDDO
            DO JLON=1,NLOENG(NDGLG)
              IOFF=JLON+NSTAGP(NDGLG+1)
              OROG (IOFF) = ZREEL(JLON+NSTAGP(NDGLG))
              OROGL(IOFF) = ZU(JLON+NSTAGP(NDGLG))
              OROGM(IOFF) = ZV(JLON+NSTAGP(NDGLG))
            ENDDO
            DO JLON=1,NLOENG(2)
              IOFF=JLON+NSTAGP(-1)
              OROG (IOFF) = ZREEL(JLON+NSTAGP(2))
              OROGL(IOFF) = ZU(JLON+NSTAGP(2))
              OROGM(IOFF) = ZV(JLON+NSTAGP(2))
            ENDDO
            DO JLON=1,NLOENG(NDGLG-1)
              IOFF=JLON+NSTAGP(NDGLG+2)
              OROG (IOFF) = ZREEL(JLON+NSTAGP(NDGLG-1))
              OROGL(IOFF) = ZU(JLON+NSTAGP(NDGLG-1))
              OROGM(IOFF) = ZV(JLON+NSTAGP(NDGLG-1))
            ENDDO
          ENDIF

          DO JGL=NDGSA,NDGEN
            OROG(0+NSTAGP(JGL))  = ZREEL(NLOENG(JGL)+NSTAGP(JGL))
            OROGL(0+NSTAGP(JGL)) = ZU(NLOENG(JGL)+NSTAGP(JGL))
            OROGM(0+NSTAGP(JGL)) = ZV(NLOENG(JGL)+NSTAGP(JGL))
            OROG(NLOENG(JGL)+1+NSTAGP(JGL))  = ZREEL(1+NSTAGP(JGL))
            OROGL(NLOENG(JGL)+1+NSTAGP(JGL)) = ZU(1+NSTAGP(JGL))
            OROGM(NLOENG(JGL)+1+NSTAGP(JGL)) = ZV(1+NSTAGP(JGL))
            OROG(NLOENG(JGL)+2+NSTAGP(JGL))  = ZREEL(2+NSTAGP(JGL))
            OROGL(NLOENG(JGL)+2+NSTAGP(JGL)) = ZU(2+NSTAGP(JGL))
            OROGM(NLOENG(JGL)+2+NSTAGP(JGL)) = ZV(2+NSTAGP(JGL))
          ENDDO
        ENDIF
      ENDIF

      DEALLOCATE(ZREEL)
      DEALLOCATE(ZU)
      DEALLOCATE(ZV)
      DEALLOCATE(ZDIV)
      DEALLOCATE(ZSWORK)
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUOROG

