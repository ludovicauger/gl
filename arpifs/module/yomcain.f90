      MODULE YOMCAIN

!**** *CAIN*      - CANONICAL INJECTION
!**** *CAININ*    - INVERSE CANONICAL INJECTION
!**** *CAINAD*    - ADJOINT CANONICAL INJECTION
!**** *CAININAD*  - INVERSE ADJOINT CANONICAL INJECTION

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *CAIN(PVAZX)

!        Explicit arguments :
!        --------------------
!        PVAZX(NVADIM) : CONTROL VARIABLE (INPUT)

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
!        Modified : 97-12-12 M.Fisher  : Collected routines into a module
!        Modified : 98-07-03 E.Andersson TOVS control variable
!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOVG  ,NOBTOV
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2G  ,
     &            NSPEC2   ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NCONF    ,NPROC
      USE YOMMP    , ONLY : MYLEVS   ,NPSP     ,MYSETA   ,NPROCM   ,
     &            MYPROC
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D    ,
     &                      NVATRU   ,SCALP    ,SCALP_DV ,
     &                      NVATOV   ,NVATOVV
      USE YOMLAP   , ONLY : NSPINDXG ,NVAINDX  ,NSPZERO,NASM0
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR  ,SPDIV
      USE YOMTVRAD , ONLY : TOVSCVX  ,NVATOVINDX,NVATOVOFF
      USE YOM_DISTRIBUTED_VECTORS
      USE YOMVAR   , ONLY : LTOVSCV

      IMPLICIT NONE

      PRIVATE
      PUBLIC CAIN, CAININ, CAINAD, CAININAD

      INTERFACE CAIN
        MODULE PROCEDURE CAIN_ARRAY, CAIN_DISTVEC
      END INTERFACE

      INTERFACE CAININ
        MODULE PROCEDURE CAININ_ARRAY, CAININ_DISTVEC
      END INTERFACE

      INTERFACE CAINAD
        MODULE PROCEDURE CAINAD_ARRAY, CAINAD_DISTVEC
      END INTERFACE

      INTERFACE CAININAD
        MODULE PROCEDURE CAININAD_ARRAY, CAININAD_DISTVEC
      END INTERFACE

      CONTAINS

        SUBROUTINE CAIN_DISTVEC (PVAZX)
          TYPE (distributed_vector), INTENT(INOUT) :: PVAZX
          REAL ZVAZX(NVADIM)

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------

          IF (NCONF/100.NE.1.AND.NCONF.NE.801) THEN
            WHERE(SCALP_DV%LOCAL(:).EQ.0.) PVAZX%LOCAL(:)=0 
          ENDIF

          ZVAZX(:) = PVAZX
          CALL CAIN_HELPER (ZVAZX)

          RETURN
        END SUBROUTINE CAIN_DISTVEC

        SUBROUTINE CAIN_ARRAY (PVAZX)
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

          CALL CAIN_HELPER (PVAZX)

          RETURN
        END SUBROUTINE CAIN_ARRAY

        SUBROUTINE CAIN_HELPER (PVAZX)
          REAL, INTENT(IN) :: PVAZX(NVADIM)
          REAL ZSPA3(NFLEVG,NSPEC2G,NS3D)
          REAL ZSPA2(NSPEC2G,NS2D)
          REAL, ALLOCATABLE :: ZTOVSCVX(:,:)
          INTEGER J, IOFF, JFIE, IST, JLEV, JNM, JN, I, JLLOC, ILEV,
     &            JSP
          LOGICAL LL2DIMO
!     ------------------------------------------------------------------


          IF(LTOVSCV) ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))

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
              DO JNM=1,NVAFRE
                I=I+1
                ZSPA2(NSPINDXG(JNM),JFIE)=PVAZX(I)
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

!     4.1   TOVS CONTROL VARIABLE
          IF(LTOVSCV) THEN
            DO JFIE=1,NVATOVV
              IOFF=I
              DO J=1,NOBTOVG
                I=I+1
                ZTOVSCVX(J,JFIE)=PVAZX(IOFF+NVATOVINDX(J))
              ENDDO
            ENDDO
          ENDIF

!     4.2   CHECK NVADIM
          IF(I.NE.NVADIM)THEN
            WRITE(NULOUT,FMT='('' ERROR CAIN '',2I6)')I,NVADIM
            CALL ABOR1('CAIN: ABOR1 CALLED')
          ENDIF
!     ------------------------------------------------------------------

!     5.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
!           ----------------------------------------------------------
          IF (NPROC.GT.0) THEN
            DO JFIE=1,NS3D
              IF(NVA3D(JFIE).EQ.1)THEN
                DO JLLOC=1,NFLEVL
                  ILEV=MYLEVS(JLLOC)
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
                  DO JSP=1,NSPEC2
                    SPA2(JSP,JFIE)=ZSPA2(NVAINDX(JSP),JFIE)
                  ENDDO
                ENDIF
              ENDDO
            ENDIF

            IF(LTOVSCV) THEN
              DO JFIE=1,NVATOVV
                DO J=1,NOBTOV
                  TOVSCVX(J,JFIE)=ZTOVSCVX(J+NVATOVOFF(MYPROC),JFIE)
                ENDDO
              ENDDO
            ENDIF
          ENDIF

!     Security
          IF (MYSETA.EQ.NPROCM(0)) THEN
            SPVOR(1:NFLEVL,NASM0(0))=0.
            SPDIV(1:NFLEVL,NASM0(0))=0.
          ENDIF
          IF(LTOVSCV) DEALLOCATE(ZTOVSCVX)

          RETURN
        END SUBROUTINE CAIN_HELPER

        SUBROUTINE CAININ_DISTVEC (PVAZX)
          TYPE (distributed_vector), INTENT(OUT) :: PVAZX
          CALL CAININ_HELPER (PVAZX%local,PVAZX%local_start,
     &                        PVAZX%local_end)
          RETURN
        END SUBROUTINE CAININ_DISTVEC

        SUBROUTINE CAININ_ARRAY (PVAZX)
          REAL,    INTENT(OUT) :: PVAZX(NVADIM)
          CALL CAININ_HELPER (PVAZX,1,NVADIM)
          RETURN
        END SUBROUTINE CAININ_ARRAY

        SUBROUTINE CAININ_HELPER (PVAZX,KSTART,KEND)

          REAL,    INTENT(OUT) :: PVAZX(KSTART:KEND)
          INTEGER, INTENT(IN)  :: KSTART,KEND
          REAL ZSPA3(NFLEVG,NSPEC2G,NS3D)
          REAL ZSPA2(NSPEC2G,NS2D)
          REAL, ALLOCATABLE :: ZTOVSCVX(:,:)
          INTEGER IOFF,JFIE,IST,JLEV,JNM,I,J,IT
          REAL ZDUM
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
          IF(LTOVSCV) ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))

          IF (NPROC.GT.1) THEN
            IF(LTOVSCV) THEN
              CALL GATHERSPA(ZSPA3,ZSPA2,ZTOVSCVX)
            ELSE
              CALL GATHERSPA(ZSPA3,ZSPA2,ZDUM)
            ENDIF
          ELSE
            ZSPA3(:,:,:)=SPA3(:,:,:)
            ZSPA2(:,:)=SPA2(:,:)
            IF(LTOVSCV) ZTOVSCVX(:,:)=TOVSCVX(:,:)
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

!     3.1   TOVS CONTROL VARIABLE
          IF(LTOVSCV) THEN
            DO JFIE=1,NVATOVV
              IOFF=I
              DO J=1,NOBTOVG
                I=I+1
                IT=IOFF+NVATOVINDX(J)
                IF (IT.GE.KSTART .AND. IT.LE.KEND)
     &            PVAZX(IT)=ZTOVSCVX(J,JFIE)
              ENDDO
            ENDDO
          ENDIF

!     3.2   CHECK NVADIM

          IF(I.NE.NVADIM)THEN
            WRITE(NULOUT,FMT='('' ERROR CAININ '',2I6)')I,NVADIM
            CALL ABOR1('CAININ: ABOR1 CALLED')
          ENDIF
          IF(LTOVSCV) DEALLOCATE(ZTOVSCVX)

          RETURN
        END SUBROUTINE CAININ_HELPER

        SUBROUTINE CAINAD_DISTVEC (PVAZG)
          TYPE (distributed_vector), INTENT(INOUT) :: PVAZG
          CALL CAINAD_HELPER (PVAZG%local,PVAZG%local_start,
     &                        PVAZG%local_end)
          RETURN
        END SUBROUTINE CAINAD_DISTVEC

        SUBROUTINE CAINAD_ARRAY (PVAZG)
          REAL,    INTENT(INOUT) :: PVAZG(NVADIM)
          CALL CAINAD_HELPER (PVAZG,1,NVADIM)
          RETURN
        END SUBROUTINE CAINAD_ARRAY

        SUBROUTINE CAINAD_HELPER (PVAZG,KSTART,KEND)

          INTEGER, INTENT(IN)   :: KSTART,KEND
          REAL,   INTENT(INOUT) :: PVAZG(KSTART:KEND)
          REAL ZMULM(NVAFRE)
          REAL ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
          REAL ZVAZG(KSTART:KEND)
          REAL, ALLOCATABLE :: ZTOVSCVX(:,:)
          INTEGER I,JN,JM,IOFF,JFIE,IST,JLEV,JNM,J,IT
          REAL Z,ZDUM
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
          IF(LTOVSCV) ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))

          IF (NPROC.GT.1) THEN
            IF(LTOVSCV) THEN
              CALL GATHERSPA(ZSPA3,ZSPA2,ZTOVSCVX)
            ELSE
              CALL GATHERSPA(ZSPA3,ZSPA2,ZDUM)
            ENDIF
          ELSE
            ZSPA3(:,:,:)=SPA3(:,:,:)
            ZSPA2(:,:)=SPA2(:,:)
            IF(LTOVSCV) ZTOVSCVX(:,:)=TOVSCVX(:,:)
          ENDIF
!     ------------------------------------------------------------------

!     2.    3-D FIELDS.
!           -----------
          I=0
          DO JN=0,NVATRU
            DO JM=-JN,JN
              I=I+1
              ZMULM(I)=(1.+REAL(MIN(1,ABS(JM))) )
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

!     3.1   TOVS CONTROL VARIABLE
          IF(LTOVSCV) THEN
            DO JFIE=1,NVATOVV
              IOFF=I
              DO J=1,NOBTOVG
                I=I+1
                IT=IOFF+NVATOVINDX(J)
                IF (IT.GE.KSTART .AND. IT.LE.KEND) THEN
                  ZVAZG(IT)=ZTOVSCVX(J,JFIE)
                ENDIF
              ENDDO
            ENDDO
          ENDIF

!     3.2   CHECK NVADIM

          IF(I.NE.NVADIM)THEN
            WRITE(NULOUT,FMT='('' ERROR CAINAD '',2I6)')I,NVADIM
            CALL ABOR1('CAINAD: ABOR1 CALLED')
          ENDIF

!      APPLY CONTROL VARIABLE SPACE INNER PRODUCT

          DO J=KSTART,KEND
            IF(SCALP(J).NE.0.0) THEN
              PVAZG(J)=PVAZG(J)+ZVAZG(J)/SCALP(J)
            ENDIF
          ENDDO
          IF(LTOVSCV) DEALLOCATE(ZTOVSCVX)

          RETURN
        END SUBROUTINE CAINAD_HELPER

        SUBROUTINE CAININAD_DISTVEC (PVAZG)
          TYPE (distributed_vector), INTENT(IN) :: PVAZG
          REAL ZVAZG(NVADIM)

          ZVAZG(:) = PVAZG
          CALL CAININAD_ARRAY (ZVAZG)
          RETURN
        END SUBROUTINE CAININAD_DISTVEC

        SUBROUTINE CAININAD_ARRAY (PVAZG)

          REAL,    INTENT(IN) :: PVAZG(NVADIM)
          REAL ZMULM(NVAFRE)
          REAL ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
          REAL, ALLOCATABLE :: ZTOVSCVX(:,:)
          LOGICAL LL2DIMO
          INTEGER I,JN,JM,JFIE,JNM,JLEV,JLLOC,ILEV,JSP,J,IOFF
          REAL Z
!     ------------------------------------------------------------------

          IF(LTOVSCV) ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))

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
              ZMULM(I)=1./(1.+REAL(MIN(1,ABS(JM))) )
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

!     4.1   TOVS CONTROL VARIABLE
          IF(LTOVSCV) THEN
            DO JFIE=1,NVATOVV
              IOFF=I
              DO J=1,NOBTOVG
                I=I+1
                ZTOVSCVX(J,JFIE)=PVAZG(IOFF+NVATOVINDX(J))
              ENDDO
            ENDDO
          ENDIF

!     4.2   CHECK NVADIM

          IF(I.NE.NVADIM)THEN
            WRITE(NULOUT,FMT='('' ERROR CAININAD '',2I6)')I,NVADIM
            CALL ABOR1('CAININAD: ABOR1 CALLED')
          ENDIF
!     ------------------------------------------------------------------

!     3.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
!           ----------------------------------------------------------

          IF (NPROC.GT.0) THEN
            DO JFIE=1,NS3D
              IF(NVA3D(JFIE).EQ.1)THEN
                DO JLLOC=1,NFLEVL
                  ILEV=MYLEVS(JLLOC)
                  DO JSP=1,NSPEC2
                    SPA3(JLLOC,JSP,JFIE)=ZSPA3(ILEV,NVAINDX(JSP),JFIE)
                  ENDDO
                ENDDO
              ENDIF
            ENDDO

            IF (NPSP.EQ.1) THEN
              DO JFIE=1,NS2D
                IF(NVA2D(JFIE).EQ.1)THEN
                  DO JSP=1,NSPEC2
                    SPA2(JSP,JFIE)=ZSPA2(NVAINDX(JSP),JFIE)
                  ENDDO
                ENDIF
              ENDDO
            ENDIF

            IF(LTOVSCV) THEN
              DO JFIE=1,NVATOVV
                DO J=1,NOBTOV
                  TOVSCVX(J,JFIE)=ZTOVSCVX(J+NVATOVOFF(MYPROC),JFIE)
                ENDDO
              ENDDO
            ENDIF
          ENDIF

!     Security
          IF (MYSETA.EQ.NPROCM(0)) THEN
            SPVOR(1:NFLEVL,NASM0(0))=0.
            SPDIV(1:NFLEVL,NASM0(0))=0.
          ENDIF

          IF(LTOVSCV) DEALLOCATE(ZTOVSCVX)

          RETURN
        END SUBROUTINE CAININAD_ARRAY
      END MODULE YOMCAIN
