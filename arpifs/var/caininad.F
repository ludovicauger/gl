      SUBROUTINE CAININAD(KDPROB,PVAZG)

!**** *CAININAD*  - ADJOINT INVERSE CANONICAL INJECTION

!     Purpose.
!     --------
!           ADJOINT INVERSE CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *CAININAD

!        Explicit arguments :
!        --------------------
!        None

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
!        Modified by D. Vasiljevic: rename of the routine
!        Modified 92-09-10 F.Bouttier: reset to 0 outside control variable
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 96-02-20 by L.Isaksen : Message Passing option added
!        Modified 96-07-08 by E.Andersson Fujitsu vectorisation
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2G  ,
     &            NSPEC2   ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NCONF    ,NPROC
      USE YOMCVA   , ONLY : NVATRU   ,NVAFRE   ,NVADIM   ,NVA3D    ,
     &            NVA2D    ,SCALP
      USE YOMLAP   , ONLY : NSPINDXG ,NVAINDX  ,NSPZERO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

      IMPLICIT LOGICAL(L)
      REAL PVAZG(KDPROB)
      REAL ZMULM(NVAFRE)
      REAL ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
!     ------------------------------------------------------------------

!     0.    CHANGE THE METRIC.
!           ------------------
      DO J=1,NVADIM
        PVAZG(J)=PVAZG(J)*SCALP(J)
      ENDDO

!     0.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
      IF(NCONF/100.EQ.2.OR.NCONF/10.EQ.12.OR.
     &   NCONF/10.EQ.32.OR.NCONF/10.EQ.42.OR.NCONF/10.EQ.52
     &   .OR.NCONF/10.EQ.62)THEN
        LL2DIMO=.TRUE.
      ELSE
        LL2DIMO=.FALSE.
      ENDIF
!     ------------------------------------------------------------------

!     1.    3-D FIELDS.
!           -----------
      I=0
      DO JN=0,NVATRU
        DO JM=-JN,JN
          I=I+1
          ZMULM(I)=1./(1.+REAL(MIN(1,ABS(JM))) )
        ENDDO
      ENDDO

      I=0
      DO JFIE=1,NS3D
        DO JNM=1,NVAFRE
          DO JLEV=1,NFLEVG
            IF(NVA3D(JFIE,JLEV).EQ.1)THEN
              I=I+1
!               Below, Z stands for the cont.var. space inner product
!               while (1+min(1,abs(jm))) stands for the spectral space
!               inner product (because m.ne.0 coeffs are there twice)
              ZSPA3(JLEV,NSPINDXG(JNM),JFIE)=PVAZG(I)*ZMULM(JNM)
            ELSE
              IF(LL2DIMO) ZSPA3(JLEV,JNM,JFIE)=0.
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

!     2.    2-D FIELDS.
!           -----------
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE).EQ.1)THEN
          DO JNM=1,NVAFRE
            I=I+1
            ZSPA2(NSPINDXG(JNM),JFIE)=PVAZG(I)*ZMULM(JNM)
          ENDDO
        ELSE
          IF (LL2DIMO) THEN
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
        WRITE(NULOUT,FMT='('' ERROR CAININAD '',2I6)')I,NVADIM
        CALL ABOR1('CAININAD: ABOR1 CALLED')
      ENDIF
!     ------------------------------------------------------------------

!     3.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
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
            ENDIF
          ENDDO
        ENDDO

        IF (NPSP.EQ.1) THEN
          DO JFIE=1,NS2D
            IF(NVA2D(JFIE).EQ.1)THEN
!OCL NOALIAS
              DO JSP=1,NSPEC2
                SPA2(JSP,JFIE)=ZSPA2(NVAINDX(JSP),JFIE)
              ENDDO
            ENDIF
          ENDDO
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE CAININAD
