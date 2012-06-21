      SUBROUTINE SUEGTO0(KDPROB,PVAZG)

!**** *SUEGTO0*  - SETTING ZERO THE CONTROL VARIABLES

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *SUEGTO0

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
!       ARPEGE/ALADIN documentation about TL and AD

!     Author.
!     -------
!       Andras Horanyi CNRM/GMAP/EXT  (based on SUGTO0)      

!     Modifications.
!     --------------
!        Original : 95-08-07
!        J.Boutahar:98-07-07 Phasing With CY19 of Arpege
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG    ,NSMAX    ,NS3D     ,NS2D
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D
      USE YEMCVA   , ONLY : NVA1D
      USE YEMLAP   , ONLY : NCPL4N
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)
      REAL PVAZG(KDPROB)
!     ------------------------------------------------------------------

!     1.    3-D FIELDS.
!           -----------
      J=0
      DO JFIE=1,NS3D
       IF(NVA3D(JFIE).EQ.1)THEN
        DO JN=0,NSMAX
          DO JM=0,NCPL4N(JN)-1
            DO JLEV=1,NFLEVG
                J=J+1
                PVAZG(J)=0.
            ENDDO
          ENDDO
        ENDDO
       ENDIF
      ENDDO
!     ------------------------------------------------------------------

!     2.    2-D FIELDS.
!           -----------
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE).EQ.1)THEN
          DO JN=0,NSMAX
            DO JM=0,NCPL4N(JN)-1
              J=J+1
              PVAZG(J)=0.
            ENDDO
          ENDDO
        ENDIF
      ENDDO


!     ------------------------------------------------------------------

!     3.    MEAN FIELDS.
!           -----------
      DO JFIE=1,2
        DO JLEV=1,NFLEVG
          IF(NVA1D(JFIE,JLEV).EQ.1)THEN
            J=J+1
            PVAZG(J)=0.
          ENDIF
        ENDDO
      ENDDO

      IF (J.NE.NVADIM) THEN
        WRITE(NULOUT,FMT='('' ERROR SUEGTO0 '',2I6)') J,NVADIM
        CALL ABOR1
      ENDIF


      RETURN
      END SUBROUTINE SUEGTO0

