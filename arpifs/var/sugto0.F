      SUBROUTINE SUGTO0(KDPROB,PVAZG)

!**** *SUGTO0*  - ADJOINT OF CANONICAL INJECTION

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *SUGTO0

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
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-02-20 L. Isaksen - NFLEV --> NFLEVG
!        Modified : 98-07-28 E.Andersson- TOVS control variable
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D    ,
     &            NVATOV   ,NVATOVV
      USE YOMVAR   , ONLY : LTOVSCV
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIMO  , ONLY : NOBTOVG

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: KDPROB
      REAL, INTENT(OUT) :: PVAZG(KDPROB)
      INTEGER I
     &       ,JFIE,JNM,JLEV,J
!     ------------------------------------------------------------------

!     1.    3-D FIELDS.
!           -----------
      I=0
      DO JFIE=1,NS3D
        IF(NVA3D(JFIE).EQ.1)THEN
          DO JNM=1,NVAFRE
            DO JLEV=1,NFLEVG
              I=I+1
              PVAZG(I)=0.
            ENDDO
          ENDDO
        ENDIF
      ENDDO
!     ------------------------------------------------------------------

!     2.    2-D FIELDS.
!           -----------
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE).EQ.1)THEN
          DO JNM=1,NVAFRE
            I=I+1
            PVAZG(I)=0.
          ENDDO
        ENDIF
      ENDDO

      IF(LTOVSCV) THEN
        DO JFIE=1,NVATOVV
          DO J=1,NOBTOVG
            I=I+1
            PVAZG(I)=0.
          ENDDO
        ENDDO
      ENDIF

      IF(I.NE.NVADIM)THEN
        WRITE(NULOUT,FMT='('' ERROR SUGTO0 '',2I6)')I,NVADIM
        CALL ABOR1('SUGTO0')
      ENDIF
      RETURN
      END SUBROUTINE SUGTO0
