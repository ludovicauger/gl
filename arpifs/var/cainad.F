      SUBROUTINE CAINAD(KDPROB,PVAZG)

!**** *CAINAD*  - ADJOINT OF CANONICAL INJECTION

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *CAINAD

!        Explicit arguments :
!        --------------------
!        PVAZG(KDPROB) : CONTROL VARIABLE (OUTPUT)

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
!        Modified by D. Vasiljevic: 91-02-21
!        Modified by M. Hamrud: 94-07-20 (vectorization)
!        Modified by L.Isaksen : 95-06-06 Reordering of spectral arrays
!        Modified by L.Isaksen : 96-02-20 Message passing option added
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2G  ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NPROC
      USE YOMCVA   , ONLY : NVATRU   ,NVAFRE   ,NVADIM   ,NVA3D    ,
     &            NVA2D    ,SCALP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMLAP   , ONLY : NSPINDXG
      USE YOMSP    , ONLY : SPA3     ,SPA2

      IMPLICIT LOGICAL(L)
      REAL PVAZG(KDPROB)
      REAL ZMULM(NVAFRE)
      REAL ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
      IF (NPROC.GT.1) THEN
        CALL GATHERSPA(ZSPA3,ZSPA2)
      ELSE
        ZSPA3(:,:,:)=SPA3(:,:,:)
        ZSPA2(:,:)=SPA2(:,:)
      ENDIF
!     ------------------------------------------------------------------

!     2.    3-D FIELDS.
!           -----------
      LLSAME=.TRUE.
      DO JFIE=1,NS3D
        DO JLEV=1,NFLEVG
          IF(NVA3D(JFIE,JLEV).NE.NVA3D(JFIE,1)) THEN
            LLSAME=.FALSE.
          ENDIF
        ENDDO
      ENDDO

      I=0
      DO JN=0,NVATRU
        DO JM=-JN,JN
          I=I+1
          ZMULM(I)=(1.+REAL(MIN(1,ABS(JM))) )
        ENDDO
      ENDDO

      IF(LLSAME) THEN
        I=0
        DO JFIE=1,NS3D
          IF(NVA3D(JFIE,1).EQ.1)THEN
            DO JNM=1,NVAFRE
              DO JLEV=1,NFLEVG
                I=I+1
                IF(SCALP(I).EQ.0.)THEN
                  Z=0.
                ELSE
                  Z=1./SCALP(I)
                ENDIF
!               Below, Z stands for the cont.var. space inner product
!               while (1+min(1,abs(jm))) stands for the spectral space
!               inner product (because m.ne.0 coeffs are there twice)
                PVAZG(I)=PVAZG(I) +ZSPA3(JLEV,NSPINDXG(JNM),JFIE)*
     &                   ZMULM(JNM)*Z
              ENDDO  
            ENDDO  
          ENDIF
        ENDDO
      ELSE
        I=0
        DO JFIE=1,NS3D
          DO JNM=1,NVAFRE
            DO JLEV=1,NFLEVG
              IF(NVA3D(JFIE,JLEV).EQ.1)THEN
                I=I+1
                IF(SCALP(I).EQ.0.)THEN
                  Z=0.
                ELSE
                  Z=1./SCALP(I)
                ENDIF
!               Below, Z stands for the cont.var. space inner product
!               while (1+min(1,abs(jm))) stands for the spectral space
!               inner product (because m.ne.0 coeffs are there twice)
                PVAZG(I)=PVAZG(I) +ZSPA3(JLEV,NSPINDXG(JNM),JFIE)*
     &                   ZMULM(JNM)*Z
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!     3.    2-D FIELDS.
!           -----------
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE).EQ.1)THEN
          DO JNM=1,NVAFRE
            I=I+1
            IF(SCALP(I).EQ.0.)THEN
              Z=0.
            ELSE
              Z=1./SCALP(I)
            ENDIF
            PVAZG(I)=PVAZG(I) + ZSPA2(NSPINDXG(JNM),JFIE)*ZMULM(JNM)*Z
          ENDDO
        ENDIF
      ENDDO

      IF(I.NE.NVADIM)THEN
        WRITE(NULOUT,FMT='('' ERROR CAINAD '',2I6)')I,NVADIM
        CALL ABOR1('CAINAD: ABOR1 CALLED')
      ENDIF

      RETURN
      END SUBROUTINE CAINAD
