      SUBROUTINE CAIN(KDPROB,PVAZX)

!**** *CAIN*  - CANONICAL INJECTION

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *CAIN(KDPROB,PVAZX)

!        Explicit arguments :
!        --------------------
!        PVAZX(KDPROB) : CONTROL VARIABLE (INPUT)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 92-09-10 F.Bouttier reset to 0 outside control variable
!        Modified : 93-04-19 L.Labbe NCONF=821 : 2D model
!        Modified ; 95-06-06 L.Isaksen : Reordering of spectral arrays
!        Modified : 96-02-02 L.Isaksen : Message passing option added
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2G  ,
     &            NSPEC2   ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NCONF    ,NPROC
      USE YOMMP    , ONLY : MYLEVS   ,NPSP
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D    ,
     &            SCALP
      USE YOMLAP   , ONLY : NSPINDXG ,NVAINDX  ,NSPZERO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SPA3     ,SPA2

      IMPLICIT LOGICAL(L)
      REAL PVAZX(KDPROB)
      REAL ZSPA3(NFLEVG,NSPEC2G,NS3D)
      REAL ZSPA2(NSPEC2G,NS2D)
!     ------------------------------------------------------------------

!     1.    ALLOCATE LOCAL GLOBAL SPA ARRAYS FOR DM VERSION
!           -----------------------------------------------
      IF (NPROC.GT.1) THEN
!C      ALLOCATE(ZSPA3(NFLEVG,NSPEC2G,NS3D))
!C      ALLOCATE(ZSPA2(NSPEC2G,NS2D))
      ELSE
!cli    ZSPA3 => SPA3
!cli    ZSPA2 => SPA2
      ENDIF
!     ------------------------------------------------------------------

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------
      IF (NCONF/100.NE.1.AND.NCONF.NE.801) THEN
        DO J=1,NVADIM
          IF(SCALP(J).EQ.0.) THEN
            PVAZX(J)=0.
          ENDIF
        ENDDO
      ENDIF

!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
      IF (NCONF/100.EQ.2.OR.NCONF/10.EQ.12.OR.
     &   NCONF/10.EQ.32.OR.NCONF/10.EQ.42.OR.NCONF/10.EQ.52
     &   .OR.NCONF/10.EQ.62.OR.NCONF/10.EQ.82) THEN
        LL2DIMO=.TRUE.
      ELSE
        LL2DIMO=.FALSE.
      ENDIF
!     ------------------------------------------------------------------

!     3.    3-D FIELDS.
!           -----------
      I=0
      DO JFIE=1,NS3D
        DO JNM=1,NVAFRE
!DIR$ IVDEP
!OCL NOVREC
          DO JLEV=1,NFLEVG
            IF(NVA3D(JFIE,JLEV).EQ.1)THEN
              I=I+1
              ZSPA3(JLEV,NSPINDXG(JNM),JFIE)=PVAZX(I)
            ELSE
              IF (LL2DIMO) ZSPA3(JLEV,NSPINDXG(JNM),JFIE)=0.
            ENDIF
          ENDDO
        ENDDO
      ENDDO

      DO JFIE=1,NS3D
        DO JLEV=1,NFLEVG
          DO JN=0,NSMAX
            ZSPA3(JLEV,NSPZERO(JN),JFIE)=0.
          ENDDO
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!     4.    2-D FIELDS.
!           -----------
      DO JFIE=1,NS2D
        IF (NVA2D(JFIE).EQ.1) THEN
!DIR$ IVDEP
!OCL NOVREC
          DO JNM=1,NVAFRE
            I=I+1
            ZSPA2(NSPINDXG(JNM),JFIE)=PVAZX(I)
          ENDDO
        ELSE
          IF (LL2DIMO) THEN
!DIR$ IVDEP
!OCL NOVREC
            DO JNM=1,NVAFRE
              ZSPA2(NSPINDXG(JNM),JFIE)=0.
            ENDDO
          ENDIF
        ENDIF
      ENDDO

      DO JFIE=1,NS2D
        DO JN=0,NSMAX
          ZSPA2(NSPZERO(JN),JFIE)=0.
        ENDDO
      ENDDO

      IF(I.NE.NVADIM)THEN
        WRITE(NULOUT,FMT='('' ERROR CAIN '',2I6)')I,NVADIM
        CALL ABOR1('CAIN: ABOR1 CALLED')
      ENDIF
!     ------------------------------------------------------------------

!     5.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
!           ----------------------------------------------------------
      IF (NPROC.GT.0) THEN
        DO JFIE=1,NS3D
          DO JLLOC=1,NFLEVL
            ILEV=MYLEVS(JLLOC)
            IF(NVA3D(JFIE,ILEV).EQ.1)THEN
!OCL NOALIAS
              DO JSP=1,NSPEC2
                SPA3(JLLOC,JSP,JFIE)=ZSPA3(ILEV,NVAINDX(JSP),JFIE)
              ENDDO
            ELSEIF (LL2DIMO) THEN
              DO JSP=1,NSPEC2
                SPA3(JLLOC,JSP,JFIE)=0.0
              ENDDO
            ENDIF
          ENDDO
        ENDDO

        IF (NPSP.EQ.1) THEN
          DO JFIE=1,NS2D
            IF (NVA2D(JFIE).EQ.1) THEN
!OCL NOALIAS
              DO JSP=1,NSPEC2
                SPA2(JSP,JFIE)=ZSPA2(NVAINDX(JSP),JFIE)
              ENDDO
            ENDIF
          ENDDO
        ENDIF
      ENDIF

      IF (NPROC.GT.1) THEN
!cli    DEALLOCATE(ZSPA3)
!cli    IF (NPSP.EQ.1) DEALLOCATE(ZSPA2)
      ELSE
!cli    NULLIFY(ZSPA3)
!cli    IF (NPSP.EQ.1) NULLIFY(ZSPA2)
      ENDIF

      RETURN
      END SUBROUTINE CAIN
