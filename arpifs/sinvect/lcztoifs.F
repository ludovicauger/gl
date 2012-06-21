      SUBROUTINE LCZTOIFS (KTYPE,PVIN,PVOUT)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSEFRE   ,NS3D     ,NS2D
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D

#ifdef DOC

!**** *LCZTOIFS*


!     Purpose.
!     --------
!           Coordinate transformation from Lanczos space to IFS space.
!           KTYPE=1: from Lanczos to IFS space
!           KTYPE=2: inverse

!**   Interface.
!     ----------
!        *CALL* *LCZTOIFS*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Roberto Buizza :                   *ECMWF*

!     Modifications.
!     --------------
!        Original  : 93-11-12
!        L.Isaksen : 95-06-06 Reordering of spectral arrays
!        J.Barkmeijer/L.Isaksen : 96-01-28 Bug fix and rewrite
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
      REAL PVIN(NVADIM),PVOUT(NVADIM)

      REAL ZFACTOR(NSEFRE)

      IF(.NOT.(KTYPE.EQ.1.OR.KTYPE.EQ.2)) THEN
        WRITE(NULOUT,'('' >> ERROR LCZTOIFS KTYPE.NE.1.OR.2'')')
        CALL ABOR1('LCZTOIFS: ABOR1 CALLED')
      ENDIF

!     1. Calculate the weighting factors 
!     ----------------------------------

      III=0
      DO JN=0,NSMAX
        DO JM=-JN,JN
          III=III+1
          IF(KTYPE.EQ.1) THEN
            ZFACTOR(III)=SQRT( 1./( 1.+MIN(1.,ABS(REAL(JM))) ) )
          ELSEIF(KTYPE.EQ.2) THEN
            ZFACTOR(III)=SQRT( 1.+MIN(1.,ABS(REAL(JM))) )
          ENDIF
        ENDDO
      ENDDO


!     2. Multiply by weighting factors
!     --------------------------------

      IDIME=0
      DO JFIE=1,NS3D
        DO JNM=1,NSEFRE
          DO JLEV=1,NFLEVG
            IF(NVA3D(JFIE,JLEV).EQ.1) THEN
              IDIME=IDIME+1
              PVOUT(IDIME)=PVIN(IDIME)*ZFACTOR(JNM)
            ENDIF
          ENDDO
        ENDDO
      ENDDO

      DO JFIE=1,NS2D
        IF(NVA2D(JFIE).EQ.1) THEN
          DO JNM=1,NSEFRE
            IDIME=IDIME+1
            PVOUT(IDIME)=PVIN(IDIME)*ZFACTOR(JNM)
          ENDDO
        ENDIF
      ENDDO

      IF(IDIME.NE.NVADIM) THEN
        WRITE(NULOUT,'('' >> ERROR LCZTOIFS IDIME.NE.NVADIM'')')
        CALL ABOR1('LCZTOIFS: ABOR1 CALLED')
      ENDIF

      RETURN
      END SUBROUTINE LCZTOIFS
!     -----------------------------------------------------------------
