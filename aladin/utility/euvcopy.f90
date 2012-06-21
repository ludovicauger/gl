      SUBROUTINE EUVCOPY(LDREAD)

!**** *EUVCOPY*  - read or write mean wind (Aladin complement to RDSPEC/WRSPEC)

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EUVCOPY

!        Explicit arguments : 
!        --------------------
!                  LDREAD : .TRUE. to read mean wind ; .FALSE. to write it.


!        Implicit arguments :    
!        --------------------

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
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30 From STEPO
!     ------------------------------------------------------------------

      USE PARDIM   , ONLY : JPMXLE
      USE YEMSP    , ONLY : SPA1     ,SPUB     ,SPVB
      USE YOMDIM   , ONLY : NFLEVL
      USE YOMCT0   , ONLY : LALLOPR
      USE YOMLUN   , ONLY : NULOUT

      LOGICAL, INTENT(IN) :: LDREAD
      REAL, SAVE :: ZMEANU(JPMXLE), ZMEANV(JPMXLE)

!     ------------------------------------------------------------------

!*       1.    COPY MEAN WIND
!              --------------

      IF (LDREAD) THEN
        IF (.NOT.ALLOCATED(SPA1)) THEN
          ALLOCATE(SPA1(NFLEVL,2))
          IF (LALLOPR) THEN
            WRITE(NULOUT,'('' ARRAY '',A10,'' ALLOCATED'',8I8)')
     &      'SPA1     ',SIZE(SPA1),SHAPE(SPA1)
          ENDIF
          SPUB => SPA1(1:NFLEVL,1)
          SPVB => SPA1(1:NFLEVL,2)
        ENDIF
        SPUB(1:NFLEVL)  = ZMEANU(1:NFLEVL)
        SPVB(1:NFLEVL)  = ZMEANV(1:NFLEVL)
      ELSE
        ZMEANU(1:NFLEVL) = SPUB(1:NFLEVL)
        ZMEANV(1:NFLEVL) = SPVB(1:NFLEVL)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EUVCOPY

