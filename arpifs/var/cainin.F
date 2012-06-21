      SUBROUTINE CAININ(KDPROB,PVAZX)

!**** *CAININ*  - INVERSE CANONICAL INJECTION

!     Purpose.
!     --------
!           INVERSE CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *CAININ(KDPROB,PVAZX)

!        Explicit arguments :
!        --------------------
!        PVAZX(KDPROB) : CONTROL VARIABLE (OUTPUT)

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
!        Original  : 87-10-15
!        L.Isaksen : 95-06-06 : Reordering of spectral arrays
!        L.Isaksen : 96-02-02 : Message passing option added
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2G  ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NPROC
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D
      USE YOMLAP   , ONLY : NSPINDXG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SPA3     ,SPA2

      IMPLICIT LOGICAL(L)
      REAL PVAZX(KDPROB)
      REAL ZSPA3(NFLEVG,NSPEC2G,NS3D)
      REAL ZSPA2(NSPEC2G,NS2D)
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
      I=0
      DO JFIE=1,NS3D
        DO JNM=1,NVAFRE
          DO JLEV=1,NFLEVG
            IF(NVA3D(JFIE,JLEV).EQ.1)THEN
              I=I+1
              PVAZX(I)=ZSPA3(JLEV,NSPINDXG(JNM),JFIE)
            ENDIF
          ENDDO
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!     3.    2-D FIELDS.
!           -----------
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE).EQ.1)THEN
          DO JNM=1,NVAFRE
            I=I+1
            PVAZX(I)=ZSPA2(NSPINDXG(JNM),JFIE)
          ENDDO
        ENDIF
      ENDDO
      IF(I.NE.NVADIM)THEN
        WRITE(NULOUT,FMT='('' ERROR CAIN '',2I6)')I,NVADIM
        CALL ABOR1('CAININ: ABOR1 CALLED')
      ENDIF

      RETURN
      END SUBROUTINE CAININ
