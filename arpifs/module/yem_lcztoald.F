      MODULE YEM_LCZTOALD

#ifdef DOC

!**** *LCZTOALD*
!
!     Purpose.
!     --------
!           Coordinate transformation from Lanczos space to Aladin space.
!           KTYPE=1: from Lanczos to Aladin space
!           KTYPE=2: inverse
!
!**   Interface.
!     ----------
!        *CALL* *LCZTOALD*
!
!        Explicit arguments :
!        --------------------
!        None
!
!        Implicit arguments :
!        --------------------
!        None
!
!     Method.
!     -------
!        See documentation
!cf      Not implemented for distributed memory for the time being
!
!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"
!        Aladin Technical notes (C. Fischer or G. Radnoti)
!
!     Author.
!     -------
!        Claude Fischer :                   *Meteo-France*
!         after routine LCZTOIFS (CY18T3)
!
!     Modifications.
!     --------------
!        Original  : 98-05-12
!     ------------------------------------------------------------------
#endif

      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSEFRE   ,NS3D     ,NS2D
     &                     ,NMSMAX
      USE YEMLAP   , ONLY : NCPL4M
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT NONE
      SAVE
      PRIVATE
      PUBLIC LCZTOALD

      INTERFACE LCZTOALD
        MODULE PROCEDURE LCZTOALD_AR_AR, LCZTOALD_AR_DV,
     &                   LCZTOALD_DV_AR, LCZTOALD_DV_DV
      END INTERFACE

      CONTAINS

        SUBROUTINE LCZTOALD_AR_AR (KTYPE,PVIN,PVOUT)
          REAL,    INTENT(IN)  :: PVIN(NVADIM)
          REAL,    INTENT(OUT) :: PVOUT(NVADIM)
          INTEGER, INTENT(IN)  :: KTYPE
          CALL LCZTOALD_HELPER (KTYPE,PVIN,PVOUT,1,NVADIM)
          RETURN
        END SUBROUTINE LCZTOALD_AR_AR

        SUBROUTINE LCZTOALD_AR_DV (KTYPE,PVIN,PVOUT)
          REAL,    INTENT(IN)  :: PVIN(NVADIM)
          TYPE(distributed_vector), INTENT(INOUT) :: PVOUT
          INTEGER, INTENT(IN)  :: KTYPE
          INTEGER ISTART,IEND
          ISTART = PVOUT%local_start
          IEND   = PVOUT%local_end
          CALL LCZTOALD_HELPER (KTYPE,PVIN(ISTART:IEND),PVOUT%local,
     &                         ISTART,IEND)
          RETURN
        END SUBROUTINE LCZTOALD_AR_DV

        SUBROUTINE LCZTOALD_DV_AR (KTYPE,PVIN,PVOUT)
          TYPE(distributed_vector), INTENT(IN)  :: PVIN
          REAL,                     INTENT(OUT) :: PVOUT(NVADIM)
          INTEGER, INTENT(IN)  :: KTYPE
          INTEGER ISTART,IEND
          ISTART = PVIN%local_start
          IEND   = PVIN%local_end
          CALL LCZTOALD_HELPER (KTYPE,PVIN%local,PVOUT(ISTART:IEND),
     &                         ISTART,IEND)
          RETURN
        END SUBROUTINE LCZTOALD_DV_AR

        SUBROUTINE LCZTOALD_DV_DV (KTYPE,PVIN,PVOUT)
          TYPE(distributed_vector), INTENT(IN)  :: PVIN
          TYPE(distributed_vector), INTENT(OUT) :: PVOUT
          INTEGER, INTENT(IN)  :: KTYPE
          INTEGER ISTART,IEND
          ISTART = PVIN%local_start
          IEND   = PVIN%local_end
          CALL LCZTOALD_HELPER (KTYPE,PVIN%local,PVOUT%local,
     &                          ISTART,IEND)
          RETURN
        END SUBROUTINE LCZTOALD_DV_DV

        SUBROUTINE LCZTOALD_HELPER (KTYPE,PVIN,PVOUT,KSTART,KEND)
          REAL,    INTENT(IN)  :: PVIN(KSTART:KEND)
          REAL,    INTENT(OUT) :: PVOUT(KSTART:KEND)
          INTEGER, INTENT(IN)  :: KTYPE,KSTART,KEND
          INTEGER III,INN,JN,JM,IDIME,JFIE,JNM,JLEV
          REAL ZZ
          REAL ZFACTOR(NSEFRE)

          IF(.NOT.(KTYPE.EQ.1.OR.KTYPE.EQ.2)) THEN
            WRITE(NULOUT,'('' >> ERROR LCZTOALD KTYPE.NE.1.OR.2'')')
            CALL ABOR1('LCZTOALD: ABOR1 CALLED')
          ENDIF



!     1. Calculate the weighting factors
!     ----------------------------------

          III=0
          DO JM=0,NMSMAX
            DO JN=0,NCPL4M(JM)-1
              III=III+1
              INN=INT(JN/4)
              ZZ=REAL(2**MIN(1,JM))*REAL(2**MIN(1,INN))
              IF(KTYPE.EQ.1) THEN
                ZFACTOR(III)=SQRT( 1./ZZ)
              ELSEIF(KTYPE.EQ.2) THEN
                ZFACTOR(III)=SQRT(ZZ)
              ENDIF 
            ENDDO
          ENDDO

!     2. Multiply by weighting factors
!     --------------------------------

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
                PVOUT(IDIME)=PVIN(IDIME)*ZFACTOR(JNM)
              ENDDO
            ENDIF
          ENDDO

          IF(IDIME.NE.NVADIM) THEN
            WRITE(NULOUT,'('' >> ERROR LCZTOALD IDIME.NE.NVADIM'')')
            CALL ABOR1('LCZTOALD: ABOR1 CALLED')
          ENDIF

          RETURN
        END SUBROUTINE LCZTOALD_HELPER
      END MODULE YEM_LCZTOALD
