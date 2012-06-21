      MODULE YOM_LCZTOIFS

#ifdef DOC

!**** *LCZTOIFS*


!     Purpose.
!     --------
!           Coordinate transformation from Lanczos space to IFS space.
!           KTYPE=1: from Lanczos to IFS space
!           KTYPE=2: inverse
!           KTYPE=3: square of KTYPE=1
!           KTYPE=4: square of KTYPE=2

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

      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSEFRE   ,NS3D     ,NS2D
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT NONE
      SAVE
      PRIVATE
      PUBLIC LCZTOIFS

      INTERFACE LCZTOIFS
        MODULE PROCEDURE LCZTOIFS_AR_AR, LCZTOIFS_AR_DV,
     &                   LCZTOIFS_DV_AR, LCZTOIFS_DV_DV
      END INTERFACE

      CONTAINS

        SUBROUTINE LCZTOIFS_AR_AR (KTYPE,PVIN,PVOUT)
          REAL,    INTENT(IN)  :: PVIN(NVADIM)
          REAL,    INTENT(OUT) :: PVOUT(NVADIM)
          INTEGER, INTENT(IN)  :: KTYPE
          CALL LCZTOIFS_HELPER (KTYPE,PVIN,PVOUT,1,NVADIM)
          RETURN
        END SUBROUTINE LCZTOIFS_AR_AR

        SUBROUTINE LCZTOIFS_AR_DV (KTYPE,PVIN,PVOUT)
          REAL,    INTENT(IN)  :: PVIN(NVADIM)
          TYPE(distributed_vector), INTENT(INOUT) :: PVOUT
          INTEGER, INTENT(IN)  :: KTYPE
          INTEGER ISTART,IEND
          ISTART = PVOUT%local_start
          IEND   = PVOUT%local_end
          CALL LCZTOIFS_HELPER (KTYPE,PVIN(ISTART:IEND),PVOUT%local,
     &                          ISTART,IEND)
          RETURN
        END SUBROUTINE LCZTOIFS_AR_DV

        SUBROUTINE LCZTOIFS_DV_AR (KTYPE,PVIN,PVOUT)
          TYPE(distributed_vector), INTENT(IN)  :: PVIN
          REAL,                     INTENT(OUT) :: PVOUT(NVADIM)
          INTEGER, INTENT(IN)  :: KTYPE
          INTEGER ISTART,IEND
          ISTART = PVIN%local_start
          IEND   = PVIN%local_end
          CALL LCZTOIFS_HELPER (KTYPE,PVIN%local,PVOUT(ISTART:IEND),
     &                          ISTART,IEND)
          RETURN
        END SUBROUTINE LCZTOIFS_DV_AR

        SUBROUTINE LCZTOIFS_DV_DV (KTYPE,PVIN,PVOUT)
          TYPE(distributed_vector), INTENT(IN)  :: PVIN
          TYPE(distributed_vector), INTENT(OUT) :: PVOUT
          INTEGER, INTENT(IN)  :: KTYPE
          INTEGER ISTART,IEND
          ISTART = PVIN%local_start
          IEND   = PVIN%local_end
          CALL LCZTOIFS_HELPER (KTYPE,PVIN%local,PVOUT%local,
     &                          ISTART,IEND)
          RETURN
        END SUBROUTINE LCZTOIFS_DV_DV

        SUBROUTINE LCZTOIFS_HELPER (KTYPE,PVIN,PVOUT,KSTART,KEND)
          REAL,    INTENT(IN)  :: PVIN(KSTART:KEND)
          REAL,    INTENT(OUT) :: PVOUT(KSTART:KEND)
          INTEGER, INTENT(IN)  :: KTYPE,KSTART,KEND
          INTEGER III,JN,JM,IDIME,JFIE,JNM,JLEV
          REAL ZZ
          REAL ZFACTOR(NSEFRE)

          IF(KTYPE.LT.1.OR.KTYPE.GT.4) THEN
            WRITE(NULOUT,'('' >> ERROR IN LCZTOIFS: BAD KTYPE'')')
            CALL ABOR1('LCZTOIFS: ABOR1 CALLED')
          ENDIF

          III=0
          DO JN=0,NSMAX
            DO JM=-JN,JN
              III=III+1
              ZZ=1.+MIN(1.,ABS(REAL(JM)))
              IF (KTYPE.EQ.1) THEN
                ZFACTOR(III)=SQRT(1./ZZ)
              ELSE IF (KTYPE.EQ.2) THEN
                ZFACTOR(III)=SQRT(ZZ)
              ELSE IF (KTYPE.EQ.3) THEN
                ZFACTOR(III)=1./ZZ
              ELSE IF (KTYPE.EQ.4) THEN
                ZFACTOR(III)=ZZ
              ENDIF
            ENDDO
          ENDDO


          IDIME=0
          DO JFIE=1,NS3D
            IF(NVA3D(JFIE).EQ.1) THEN
              DO JNM=1,NSEFRE
                DO JLEV=1,NFLEVG
                  IDIME=IDIME+1
                  IF (IDIME.GE.KSTART .AND. IDIME.LE.KEND)
     &              PVOUT(IDIME)=PVIN(IDIME)*ZFACTOR(JNM)
                ENDDO
              ENDDO
            ENDIF
          ENDDO

          DO JFIE=1,NS2D
            IF(NVA2D(JFIE).EQ.1) THEN
              DO JNM=1,NSEFRE
                IDIME=IDIME+1
                IF (IDIME.GE.KSTART .AND. IDIME.LE.KEND)
     &            PVOUT(IDIME)=PVIN(IDIME)*ZFACTOR(JNM)
              ENDDO
            ENDIF
          ENDDO

          IF(IDIME.NE.NVADIM) THEN
            WRITE(NULOUT,'('' >> ERROR LCZTOIFS IDIME.NE.NVADIM'')')
            CALL ABOR1('LCZTOIFS: ABOR1 CALLED')
          ENDIF

          RETURN
        END SUBROUTINE LCZTOIFS_HELPER
      END MODULE YOM_LCZTOIFS
