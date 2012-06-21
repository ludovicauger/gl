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
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)
      REAL PVAZG(KDPROB)
!     ------------------------------------------------------------------

!     1.    3-D FIELDS.
!           -----------
      I=0
      DO JFIE=1,NS3D
        DO JNM=1,NVAFRE
          DO JLEV=1,NFLEVG
            IF(NVA3D(JFIE,JLEV).EQ.1)THEN
              I=I+1
              PVAZG(I)=0.
            ENDIF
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
            PVAZG(I)=0.
          ENDDO
        ENDIF
      ENDDO

      IF(I.NE.NVADIM)THEN
        WRITE(NULOUT,FMT='('' ERROR SUGTO0 '',2I6)')I,NVADIM
        CALL ABOR1('SUGTO0')
      ENDIF
      RETURN
      END SUBROUTINE SUGTO0

