      SUBROUTINE UPDSPTB1(KM,POA,PSPEC)

      USE YOMDIM   , ONLY : NLED4
      USE YOMLAP   , ONLY : NLTN     ,NATM0

#ifdef DOC

!**** *UPDSPTB1* - Update spectral tendencies after direct Legendre transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!        from values in POA (tendencies--> truncation NTMAX)

!**   Interface.
!     ----------
!        CALL UPDSPTB1(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  POA - work array
!                              PSPEC - spectral array

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        D. Giard * METEO-FRANCE * , from UPDSPB

!     Modifications.
!     --------------
!        Original : 93-03-19
!        Modified : 95-08-30 REK+DG : f90 + reordering of spectral arrays
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN)  :: KM
      REAL   ,INTENT(IN)  :: POA(NLED4,2)
      REAL   ,INTENT(OUT) :: PSPEC(:)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------


!*       1.1   KM=0
      IF (KM.EQ.0) THEN
        DO JN=2,NLTN(KM)
          INM=NATM0(KM)+NLTN(JN)*2
          IR=1
          PSPEC(INM  )= POA(JN,IR)
          PSPEC(INM+1)= 0.
        ENDDO

!*       1.2   KM!=0
      ELSE
        DO JN=2,NLTN(KM)
          INM=NATM0(KM)+(NLTN(JN)-KM)*2
          IR=1
          II=IR+1
          PSPEC(INM  )= POA(JN,IR)
          PSPEC(INM+1)= POA(JN,II)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDSPTB1
