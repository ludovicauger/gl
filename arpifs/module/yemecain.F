      MODULE YEMECAIN

#ifdef DOC
!**** *ECAIN*      - CANONICAL INJECTION FOR ALADIN
!**** *ECAININ*    - INVERSE CANONICAL INJECTION
!**** *ECAINAD*    - ADJOINT CANONICAL INJECTION
!**** *ECAININAD*  - INVERSE ADJOINT CANONICAL INJECTION

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *CAIN(PVAZX)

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
!       ALADIN documentation about TL and AD

!     Author.
!     -------
!       Andras Horanyi CNRM/GMAP/EXT (based on CAIN)

!     Modifications.
!     --------------
!      Original :    95-08-03
!      Modification: 96-02-16 A. Horanyi: reordering of spectral arrays
!                    97-06-05 M. Janiskova: Message passing option added
!                    98-06-13 C. Soci: collected routines into a module
!     ------------------------------------------------------------------
#endif
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2G  ,NSPEC2   ,
     &                      NSMAX    ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NCONF    ,NPROC
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D    ,
     &                      NVATRU   ,SCALP    ,SCALP_DV
      USE YEMCVA   , ONLY : NVA1D
      USE YOMLAP   , ONLY : NSPINDXG ,NVAINDX  ,NSPZERO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR  ,SPDIV
      USE YEMSP    , ONLY : SPA1
      USE YOMMP    , ONLY : MYLEVS   ,NPSP 
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT NONE

      PRIVATE
      PUBLIC ECAIN, ECAININ, ECAINAD, ECAININAD

      INTERFACE ECAIN
        MODULE PROCEDURE ECAIN_ARRAY, ECAIN_DISTVEC
      END INTERFACE

      INTERFACE ECAININ
        MODULE PROCEDURE ECAININ_ARRAY, ECAININ_DISTVEC
      END INTERFACE

      INTERFACE ECAINAD
        MODULE PROCEDURE ECAINAD_ARRAY, ECAINAD_DISTVEC
      END INTERFACE

      INTERFACE ECAININAD
        MODULE PROCEDURE ECAININAD_ARRAY, ECAININAD_DISTVEC
      END INTERFACE

      CONTAINS

        SUBROUTINE ECAIN_DISTVEC(PVAZX)
          TYPE (distributed_vector), INTENT(INOUT) :: PVAZX
	  REAL ZVAZX(NVADIM)

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------

          IF (NCONF/100.NE.1.AND.NCONF.NE.801) THEN
            WHERE(SCALP_DV%LOCAL(:).EQ.0.) PVAZX%LOCAL(:)=0
       	  ENDIF

          ZVAZX(:) = PVAZX
          CALL ECAIN_HELPER (ZVAZX)

          RETURN
        END SUBROUTINE ECAIN_DISTVEC

        SUBROUTINE ECAIN_ARRAY (PVAZX)
          REAL, INTENT(INOUT) :: PVAZX(NVADIM)
          INTEGER J

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------

          IF (NCONF/100.NE.1.AND.NCONF.NE.801) THEN
            DO J=1,NVADIM
              IF(SCALP(J).EQ.0.) THEN
                PVAZX(J)=0.
              ENDIF
            ENDDO
          ENDIF

          CALL ECAIN_HELPER (PVAZX)

          RETURN
        END SUBROUTINE ECAIN_ARRAY

        SUBROUTINE ECAIN_HELPER (PVAZX)
          REAL, INTENT(IN) :: PVAZX(NVADIM)
          REAL ZSPA3(NFLEVG,NSPEC2G,NS3D)
          REAL ZSPA2(NSPEC2G,NS2D)
          REAL ZSPA1(NFLEVG,2)
          INTEGER JFIE, JLEV, JNM, I, JLLOC, ILEV, JSP, IOFF, IST, JN
          LOGICAL LL2DIMO
!     ------------------------------------------------------------------


!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
          IF (NCONF/100.EQ.2.OR.NCONF/10.EQ.12.OR.
     &       NCONF/10.EQ.32.OR.NCONF/10.EQ.42.OR.NCONF/10.EQ.52
     &       .OR.NCONF/10.EQ.62.OR.NCONF/10.EQ.82) THEN
            LL2DIMO=.TRUE.
          ELSE
            LL2DIMO=.FALSE.
          ENDIF
!     ------------------------------------------------------------------

!     3.    3-D FIELDS.
!           -----------
          IOFF=0
          DO JFIE=1,NS3D
            IF(NVA3D(JFIE).EQ.1)THEN
              IST   = IOFF
              IOFF  = IOFF+NFLEVG*NVAFRE
              DO JLEV=1,NFLEVG
                IST = IST+1
!DIR$ IVDEP
                DO JNM=1,NVAFRE
                  ZSPA3(JLEV,NSPINDXG(JNM),JFIE)=
     &               PVAZX(IST+(JNM-1)*NFLEVG)
                ENDDO
              ENDDO
            ELSEIF (LL2DIMO) THEN
              DO JNM=1,NVAFRE
                ZSPA3(1,NSPINDXG(JNM),JFIE)=0.
              ENDDO
            ENDIF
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
          I=IOFF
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

!     ------------------------------------------------------------------
!     5.    OTHER FIELDS (MEAN).
!           --------------------
!
      DO JFIE=1,2
        DO JLEV=1,NFLEVG
       	  IF(NVA1D(JFIE,JLEV).EQ.1) THEN
            I=I+1
            ZSPA1(JLEV,JFIE)=PVAZX(I)
          ELSE
            IF (LL2DIMO) THEN
                ZSPA1(JLEV,JFIE)=0.
            ENDIF
          ENDIF
        ENDDO
      ENDDO
!
      IF(I.NE.NVADIM)THEN
        WRITE(NULOUT,FMT='('' ERROR ECAIN '',2I6)')I,NVADIM
        CALL ABOR1
      ENDIF
!     ------------------------------------------------------------------

!     6.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
!           ----------------------------------------------------------

         IF (NPROC.GT.0) THEN
            DO JFIE=1,NS3D
              IF(NVA3D(JFIE).EQ.1)THEN
                DO JLLOC=1,NFLEVL
                  ILEV=MYLEVS(JLLOC)
!OCL NOALIAS
                  DO JSP=1,NSPEC2
                    SPA3(JLLOC,JSP,JFIE)=ZSPA3(ILEV,NVAINDX(JSP),JFIE)
                  ENDDO
                ENDDO
              ELSEIF (LL2DIMO) THEN
                DO JLLOC=1,NFLEVL
                  DO JSP=1,NSPEC2
                    SPA3(JLLOC,JSP,JFIE)=0.0
                  ENDDO
                ENDDO
              ENDIF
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

          RETURN
        END SUBROUTINE ECAIN_HELPER


        SUBROUTINE ECAININ_DISTVEC (PVAZX)
          TYPE (distributed_vector), INTENT(OUT) :: PVAZX
          CALL ECAININ_HELPER (PVAZX%local,PVAZX%local_start,
     &                        PVAZX%local_end)
          RETURN
        END SUBROUTINE ECAININ_DISTVEC

        SUBROUTINE ECAININ_ARRAY (PVAZX)
          REAL,    INTENT(OUT) :: PVAZX(NVADIM)
          CALL ECAININ_HELPER (PVAZX,1,NVADIM)
          RETURN
        END SUBROUTINE ECAININ_ARRAY

        SUBROUTINE ECAININ_HELPER (PVAZX,KSTART,KEND)

          REAL,    INTENT(OUT) :: PVAZX(KSTART:KEND)
          INTEGER, INTENT(IN)  :: KSTART,KEND
          REAL ZSPA3(NFLEVG,NSPEC2G,NS3D)
          REAL ZSPA2(NSPEC2G,NS2D)
          REAL ZSPA1(NFLEVG,2)
          INTEGER JFIE, JLEV, JNM, I, IOFF, IST
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
          IF (NPROC.GT.1) THEN
             CALL ABOR1 ('ECAININ: NOT PREPARED FOR NPROC.GT.1')
!            CALL GATHERSPA(ZSPA3,ZSPA2)
          ELSE
            ZSPA3(:,:,:)=SPA3(:,:,:)
            ZSPA2(:,:)=SPA2(:,:)
            ZSPA1(:,:)=SPA1(:,:)
          ENDIF
!     ------------------------------------------------------------------

!     2.    3-D FIELDS.
!           -----------

         IOFF=0
          DO JFIE=1,NS3D
            IF(NVA3D(JFIE).EQ.1)THEN
              IST   = IOFF
              IOFF  = IOFF+NFLEVG*NVAFRE
              IF(KSTART<=IOFF.OR.KEND>=IST+1) THEN
                DO JLEV=1,NFLEVG
                  IST = IST+1
                  DO JNM=1,NVAFRE
                    I = IST+(JNM-1)*NFLEVG
                    IF (I.GE.KSTART .AND. I.LE.KEND)
     &               PVAZX(I) = ZSPA3(JLEV,NSPINDXG(JNM),JFIE)
                  ENDDO
                ENDDO
              ENDIF
            ENDIF
          ENDDO
!     ------------------------------------------------------------------

!     3.    2-D FIELDS.
!           -----------
          I = IOFF
          DO JFIE=1,NS2D
            IF(NVA2D(JFIE).EQ.1)THEN
              DO JNM=1,NVAFRE
                I=I+1
                IF (I.GE.KSTART .AND. I.LE.KEND)
     &            PVAZX(I)=ZSPA2(NSPINDXG(JNM),JFIE)
              ENDDO
            ENDIF
          ENDDO

!     ------------------------------------------------------------------

!     4.    OTHER FIELDS (MEAN WIND)
!           -------------------------
         DO JFIE=1,2
           DO JLEV=1,NFLEVG
             IF(NVA1D(JFIE,JLEV).EQ.1)THEN
               I=I+1
               PVAZX(I)=ZSPA1(JLEV,JFIE)
             ENDIF
           ENDDO
         ENDDO
!
         IF(I.NE.NVADIM)THEN
           WRITE(NULOUT,FMT='('' ERROR ECAININ '',2I6)')I,NVADIM
           CALL ABOR1
         ENDIF

          RETURN
        END SUBROUTINE ECAININ_HELPER

        SUBROUTINE ECAINAD_DISTVEC (PVAZG)
          TYPE (distributed_vector), INTENT(INOUT) :: PVAZG
          CALL ECAINAD_HELPER (PVAZG%local,PVAZG%local_start,
     &                        PVAZG%local_end)
          RETURN
        END SUBROUTINE ECAINAD_DISTVEC

        SUBROUTINE ECAINAD_ARRAY (PVAZG)
          REAL,    INTENT(INOUT) :: PVAZG(NVADIM)
          CALL ECAINAD_HELPER (PVAZG,1,NVADIM)
          RETURN
        END SUBROUTINE ECAINAD_ARRAY

        SUBROUTINE ECAINAD_HELPER (PVAZG,KSTART,KEND)

          INTEGER, INTENT(IN)   :: KSTART,KEND
          REAL,   INTENT(INOUT) :: PVAZG(KSTART:KEND)
          REAL ZMULM(NVAFRE)
          REAL ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
          REAL ZSPA1(NFLEVG,2)
          REAL ZVAZG(KSTART:KEND)
          INTEGER I, IOFF, JFIE, JLEV, JNM, JN, JM, IST
          REAL Z
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
          IF (NPROC.GT.1) THEN
            CALL ABOR1 ('ECAINAD: NOT PREPARED FOR NPROC.GT.1')
!             CALL GATHERSPA(ZSPA3,ZSPA2,ZSPA1)
          ELSE
            ZSPA3(:,:,:)=SPA3(:,:,:)
            ZSPA2(:,:)=SPA2(:,:)
            ZSPA1(:,:)=SPA1(:,:)
          ENDIF
!     ------------------------------------------------------------------

!     2.    3-D FIELDS.
!           -----------
          I=0
          DO JN=0,NVATRU
            DO JM=-JN,JN
              I=I+1
              ZMULM(I)=1.+REAL(MIN(1,ABS(JM)))
            ENDDO
          ENDDO

          IOFF=0
          DO JFIE=1,NS3D
            IF(NVA3D(JFIE).EQ.1)THEN
              IST   = IOFF
              IOFF  = IOFF+NFLEVG*NVAFRE
              DO JLEV=1,NFLEVG
                IST = IST+1
                DO JNM=1,NVAFRE
                  I=IST+(JNM-1)*NFLEVG
                  IF (I.GE.KSTART .AND. I.LE.KEND) THEN
!               Below, Z stands for the cont.var. space inner product
!               while (1+min(1,abs(jm))) stands for the spectral space
!               inner product (because m.ne.0 coeffs are there twice)
                    ZVAZG(I)=ZSPA3(JLEV,NSPINDXG(JNM),JFIE)*ZMULM(JNM)
                  ENDIF
                ENDDO
              ENDDO
            ENDIF
          ENDDO

!     ------------------------------------------------------------------

!     3.    2-D FIELDS.
!           -----------

          I=IOFF
          DO JFIE=1,NS2D
            IF(NVA2D(JFIE).EQ.1)THEN
              DO JNM=1,NVAFRE
                I=I+1
                IF (I.GE.KSTART .AND. I.LE.KEND) THEN
                  ZVAZG(I)= ZSPA2(NSPINDXG(JNM),JFIE)*ZMULM(JNM)
                ENDIF
              ENDDO
            ENDIF
          ENDDO

!     ------------------------------------------------------------------

!     3.    MEAN FIELDS.
!           -----------
          DO JFIE=1,2
            DO JLEV=1,NFLEVG
              IF(NVA1D(JFIE,JLEV).EQ.1)THEN
                I=I+1
                IF(SCALP(I).EQ.0.)THEN
                  Z=0.
                ELSE
                  Z=1./SCALP(I)
                ENDIF
                PVAZG(I)=PVAZG(I) +
     &                   ZSPA1(JLEV,JFIE)*Z
              ENDIF
            ENDDO
          ENDDO


          IF(I.NE.NVADIM)THEN
            WRITE(NULOUT,FMT='('' ERROR ECAINAD '',2I6)')I,NVADIM
            CALL ABOR1
          ENDIF

          RETURN
        END SUBROUTINE ECAINAD_HELPER

        SUBROUTINE ECAININAD_DISTVEC (PVAZG)
          TYPE (distributed_vector), INTENT(IN) :: PVAZG
          REAL ZVAZG(NVADIM)

          ZVAZG(:) = PVAZG
          CALL ECAININAD_ARRAY (ZVAZG)
          RETURN
        END SUBROUTINE ECAININAD_DISTVEC

        SUBROUTINE ECAININAD_ARRAY (PVAZG)

          REAL,    INTENT(IN) :: PVAZG(NVADIM)
          REAL ZMULM(NVAFRE)
          REAL ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
          REAL ZSPA1(NFLEVG,2)
          LOGICAL LL2DIMO
          INTEGER I, JN, JM, JFIE, JNM, JLEV, JLLOC, ILEV, JSP
          REAL Z
!     ------------------------------------------------------------------

!     0.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
          IF(NCONF/100.EQ.2.OR.NCONF/10.EQ.12.OR.
     &       NCONF/10.EQ.32.OR.NCONF/10.EQ.42.OR.NCONF/10.EQ.52
     &       .OR.NCONF/10.EQ.62)THEN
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
              ZMULM(I)=1./(1.+REAL(MIN(1,ABS(JM))))
            ENDDO
          ENDDO

          I=0
          DO JFIE=1,NS3D
            IF(NVA3D(JFIE).EQ.1)THEN
              DO JNM=1,NVAFRE
                DO JLEV=1,NFLEVG
                  I=I+1
                  Z = SCALP(I)
!               Below, Z stands for the cont.var. space inner product
!               while (1+min(1,abs(jm))) stands for the spectral space
!               inner product (because m.ne.0 coeffs are there twice)
                  ZSPA3(JLEV,NSPINDXG(JNM),JFIE)=PVAZG(I)*ZMULM(JNM)*Z
                ENDDO
              ENDDO
            ELSEIF(LL2DIMO) THEN
              DO JNM=1,NVAFRE
                ZSPA3(1,NSPINDXG(JNM),JFIE)=0.
             ENDDO
            ENDIF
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
                Z = SCALP(I)
                ZSPA2(NSPINDXG(JNM),JFIE)=PVAZG(I)*ZMULM(JNM)*Z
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

!     3.    MEAN FIELDS.
!           -----------
          DO JFIE=1,2
            DO JLEV=1,NFLEVG
              IF(NVA1D(JFIE,JLEV).EQ.1)THEN
                I=I+1
                ZSPA1(JLEV,JFIE)=PVAZG(I)
              ELSE
                IF (LL2DIMO) THEN
                  ZSPA1(JLEV,JFIE)=0.
                ENDIF
              ENDIF
            ENDDO
          ENDDO

          IF(I.NE.NVADIM)THEN
            WRITE(NULOUT,FMT='('' ERROR ECAININAD '',2I6)')I,NVADIM
            CALL ABOR1
          ENDIF
!     ------------------------------------------------------------------

!     3.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
!           ----------------------------------------------------------
          IF (NPROC.GT.0) THEN
            DO JFIE=1,NS3D
              IF(NVA3D(JFIE).EQ.1)THEN
                DO JLLOC=1,NFLEVL
                  ILEV=MYLEVS(JLLOC)
!OCL NOALIAS
                  DO JSP=1,NSPEC2
                    SPA3(JLLOC,JSP,JFIE)=ZSPA3(ILEV,NVAINDX(JSP),JFIE)
                  ENDDO
                ENDDO
              ENDIF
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

            DO JFIE=1,2
              DO JLLOC=1,NFLEVL
                ILEV=MYLEVS(JLLOC)
                IF(NVA1D(JFIE,ILEV).EQ.1)THEN
!OCL NOALIAS
                  SPA1(JLLOC,JFIE)=ZSPA1(ILEV,JFIE)
                ELSEIF (LL2DIMO) THEN
                  SPA1(JLLOC,JFIE)=0.0
                ENDIF
              ENDDO
            ENDDO
          ENDIF

          RETURN
        END SUBROUTINE ECAININAD_ARRAY
      END MODULE YEMECAIN
