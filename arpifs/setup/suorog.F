      SUBROUTINE SUOROG(PSPOR,LDORTRA)

      USE YOMDIM   , ONLY : NDGLG    ,NDGSA    ,NDGEN    ,NSPEC2   ,
     &            NDGSUR
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NBDYSZ
      USE YOMCT0   , ONLY : LNHDYN   ,LMESSP   ,LELAM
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
!          INPUT:
!            PSPOR   - spectral orography field
!            LDORTRA - T: write trajectory.

!        Implicit arguments :
!        --------------------
!        The grid-point fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        SPEREESM/SPEREEDM
!        REESPESM/REESPEDM
!        SPEUVSM/SPEUVDM
!        EXTPOLB if shared memory.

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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option + cleanings.
!         - removal of LRPOLE in YOMCT0.
!         - removal of LLPOLE and code under LRPOLE, LLPOLE.
!         - removal of LLPOLE in 'CALL SPEREESM/DM', 'CALL SPEUVSM/DM'.
!         - correct extra-polar calculations (previously incorrect and
!           not valid for any value of NDGSUR) if SM mode, at least to
!           avoid the use of false or uninitialised values in NBDYSZ-do loops
!           memory transfers (in practical the extrapolar values of OROG..
!           arrays are currently not used elsewhere in the code, at least 
!           in cycle 19).

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      REAL PSPOR(NSPEC2)
      LOGICAL LDORTRA

!     LOCAL:
      REAL, ALLOCATABLE :: ZREEL(:), ZU(:), ZV(:), ZDIV(:), ZSWORK(:)

!     ------------------------------------------------------------------

!*       1.    INITIALIZE GRIDPOINT OROGRAPHY.
!              -------------------------------

!*       1.1   PLANE GEOMETRY.

      IF (LELAM) THEN
        CALL SUEOROG(PSPOR)
        RETURN
      ENDIF

!*       1.2   SPHERICAL GEOMETRY.

!*       1.2.1   ALLOCATIONS.

      ALLOCATE(ZREEL(NBDYSZ)) 
      ALLOCATE(ZU(NBDYSZ)) 
      ALLOCATE(ZV(NBDYSZ)) 
      ALLOCATE(ZDIV(NSPEC2)) 
      ALLOCATE(ZSWORK(NSPEC2)) 

!*       1.2.2   INITIALIZE GRIDPOINT OROGRAPHY

      IF (.NOT.LMESSP) THEN
        CALL SPEREESM(1,1,PSPOR,ZREEL)
        IF(NDGSUR.GE.1)THEN
          ZMUL=1.
          DO JGLSUR=1,NDGSUR
            IXN=JGLSUR
            IYN=1-JGLSUR
            IXS=NDGLG+1-JGLSUR
            IYS=NDGLG+JGLSUR
            CALL EXTPOLB(IXN,IYN,NBDYSZ,1,NSTAGP,NLOENG(IXN),ZREEL,
     &       ZREEL,ZMUL)
            CALL EXTPOLB(IXS,IYS,NBDYSZ,1,NSTAGP,NLOENG(IXS),ZREEL,
     &       ZREEL,ZMUL)
          ENDDO
        ENDIF
!DIR$ IVDEP
!OCL NOVREC
        DO JGL=NDGSA,NDGEN
          ZREEL (0+NSTAGP(JGL)) = ZREEL(NLOENG(JGL)+NSTAGP(JGL))
          ZREEL (NLOENG(JGL)+1+NSTAGP(JGL)) = ZREEL(1+NSTAGP(JGL))
          ZREEL (NLOENG(JGL)+2+NSTAGP(JGL)) = ZREEL(2+NSTAGP(JGL))
        ENDDO
      ELSE
        CALL SPEREEDM(1,1,PSPOR,ZREEL)
      ENDIF
      DO JROF=1,NBDYSZ
        IF(LDORTRA)THEN
          OROG5(JROF)= ZREEL(JROF)
        ELSE
          OROG(JROF) = ZREEL(JROF)
        ENDIF
      ENDDO

!*       1.2.3   COMPUTE FIRST ORDER DERIVATIVES OF OROGRAPHY.

      DO JSE=1,NSPEC2
        ZDIV(JSE)=0.
      ENDDO

      IF (.NOT.LMESSP) THEN
        CALL SPEUVSM(ZDIV,PSPOR,ZU,ZV,1,1,2)
        IF(NDGSUR.GE.1)THEN
          ZMULDER=-1.
          DO JGLSUR=1,NDGSUR
            IXN=JGLSUR
            IYN=1-JGLSUR
            IXS=NDGLG+1-JGLSUR
            IYS=NDGLG+JGLSUR
            CALL EXTPOLB(IXN,IYN,NBDYSZ,1,NSTAGP,NLOENG(IXN),ZU,
     &       ZU,ZMULDER)
            CALL EXTPOLB(IXN,IYN,NBDYSZ,1,NSTAGP,NLOENG(IXN),ZV,
     &       ZV,ZMULDER)
            CALL EXTPOLB(IXS,IYS,NBDYSZ,1,NSTAGP,NLOENG(IXS),ZU,
     &       ZU,ZMULDER)
            CALL EXTPOLB(IXS,IYS,NBDYSZ,1,NSTAGP,NLOENG(IXS),ZV,
     &       ZV,ZMULDER)
          ENDDO
        ENDIF
!DIR$ IVDEP
!OCL NOVREC
        DO JGL=NDGSA,NDGEN
          ZU(0+NSTAGP(JGL)) = ZU(NLOENG(JGL)+NSTAGP(JGL))
          ZV(0+NSTAGP(JGL)) = ZV(NLOENG(JGL)+NSTAGP(JGL))
          ZU(NLOENG(JGL)+1+NSTAGP(JGL)) = ZU(1+NSTAGP(JGL))
          ZV(NLOENG(JGL)+1+NSTAGP(JGL)) = ZV(1+NSTAGP(JGL))
          ZU(NLOENG(JGL)+2+NSTAGP(JGL)) = ZU(2+NSTAGP(JGL))
          ZV(NLOENG(JGL)+2+NSTAGP(JGL)) = ZV(2+NSTAGP(JGL))
        ENDDO
      ELSE
        CALL SPEUVDM(ZDIV,PSPOR,ZU,ZV,1,1,2)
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

!*       1.2.4   COMPUTE SOME SECOND ORDER DERIVATIVES OF OROGRAPHY FOR NH.

      IF(LNHDYN) THEN

        IF (LDORTRA) THEN
          CALL ABOR1(' SUOROG: LDORTRA UNAVAILABLE WITH LNHDYN=T')
        ENDIF

!       * orogll, oroglm.
        IF (.NOT.LMESSP) THEN
          CALL REESPESM(1,1,ZSWORK,ZU)
          CALL SPEUVSM(ZDIV,ZSWORK,ZU,ZREEL,1,1,2)
          IF(NDGSUR.GE.1)THEN
            ZMULDE2=1.
            DO JGLSUR=1,NDGSUR
              IXN=JGLSUR
              IYN=1-JGLSUR
              IXS=NDGLG+1-JGLSUR
              IYS=NDGLG+JGLSUR
              CALL EXTPOLB(IXN,IYN,NBDYSZ,1,NSTAGP,NLOENG(IXN),ZU,
     &         ZU,ZMULDE2)
              CALL EXTPOLB(IXN,IYN,NBDYSZ,1,NSTAGP,NLOENG(IXN),ZREEL,
     &         ZREEL,ZMULDE2)
              CALL EXTPOLB(IXS,IYS,NBDYSZ,1,NSTAGP,NLOENG(IXS),ZU,
     &         ZU,ZMULDE2)
              CALL EXTPOLB(IXS,IYS,NBDYSZ,1,NSTAGP,NLOENG(IXS),ZREEL,
     &         ZREEL,ZMULDE2)
            ENDDO
          ENDIF
!DIR$ IVDEP
!OCL NOVREC
          DO JGL=NDGSA,NDGEN
            ZU(0+NSTAGP(JGL)) = ZU(NLOENG(JGL)+NSTAGP(JGL))
            ZREEL(0+NSTAGP(JGL)) = ZREEL(NLOENG(JGL)+NSTAGP(JGL))
            ZU(NLOENG(JGL)+1+NSTAGP(JGL)) = ZU(1+NSTAGP(JGL))
            ZREEL(NLOENG(JGL)+1+NSTAGP(JGL)) = ZREEL(1+NSTAGP(JGL))
            ZU(NLOENG(JGL)+2+NSTAGP(JGL)) = ZU(2+NSTAGP(JGL))
            ZREEL(NLOENG(JGL)+2+NSTAGP(JGL)) = ZREEL(2+NSTAGP(JGL))
          ENDDO
        ELSE
          CALL REESPEDM(1,1,ZSWORK,ZU)
          CALL SPEUVDM(ZDIV,ZSWORK,ZU,ZREEL,1,1,2)
        ENDIF

        DO JROF =1,NBDYSZ
          OROGLL(JROF) = ZU(JROF)
          OROGLM(JROF) = ZREEL(JROF)
        ENDDO

!       * orogmm:
        IF (.NOT.LMESSP) THEN
          CALL REESPESM(1,1,ZSWORK,ZV)
          CALL SPEUVSM(ZDIV,ZSWORK,ZU,ZV,1,1,2)
          IF(NDGSUR.GE.1)THEN
            ZMULDE2=1.
            DO JGLSUR=1,NDGSUR
              IXN=JGLSUR
              IYN=1-JGLSUR
              IXS=NDGLG+1-JGLSUR
              IYS=NDGLG+JGLSUR
              CALL EXTPOLB(IXN,IYN,NBDYSZ,1,NSTAGP,NLOENG(IXN),ZV,
     &         ZV,ZMULDE2)
              CALL EXTPOLB(IXS,IYS,NBDYSZ,1,NSTAGP,NLOENG(IXS),ZV,
     &         ZV,ZMULDE2)
            ENDDO
          ENDIF
!DIR$ IVDEP
!OCL NOVREC
          DO JGL=NDGSA,NDGEN
            ZV (0+NSTAGP(JGL)) = ZV(NLOENG(JGL)+NSTAGP(JGL))
            ZV (NLOENG(JGL)+1+NSTAGP(JGL)) = ZV(1+NSTAGP(JGL))
            ZV (NLOENG(JGL)+2+NSTAGP(JGL)) = ZV(2+NSTAGP(JGL))
          ENDDO
        ELSE
          CALL REESPEDM(1,1,ZSWORK,ZV)
          CALL SPEUVDM(ZDIV,ZSWORK,ZU,ZV,1,1,2)
        ENDIF
        DO JROF =1,NBDYSZ
          OROGMM(JROF) = ZV(JROF)
        ENDDO
      ENDIF

!*       1.2.5   DEALLOCATIONS.

      DEALLOCATE(ZREEL)
      DEALLOCATE(ZU)
      DEALLOCATE(ZV)
      DEALLOCATE(ZDIV)
      DEALLOCATE(ZSWORK)
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUOROG

