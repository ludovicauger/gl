      SUBROUTINE UPDSPB1AD(KM,POA,PSPEC)

      USE YOMDIM   , ONLY : NSMAX    ,NLED4
      USE YOMLAP   , ONLY : NLTN     ,NASM0

#ifdef DOC

!**** *UPDSPB1AD* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        To update a spectral array for a fixed zonal wave-number
!        from values in POA.

!**   Interface.
!     ----------
!        CALL UPDSPBAD(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  
!                              POA - work array
!                              PSPEC - spectral array

!        Implicit arguments :  The spectral arrays of the model.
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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-02
!        D. Giard : 93-04-05 see UPDSPB
!        L. Isaksen : 95-01-10 Fill top of triangle with zeroes
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN) :: KM
      REAL POA(NLED4,2)
      REAL PSPEC(:)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------

      DO JN=NLTN(NSMAX),NLTN(KM)
        INM=NASM0(KM)+(NLTN(JN)-KM)*2
        IR=1
        II=IR+1
        POA(JN,IR)=PSPEC(INM)
        POA(JN,II)=PSPEC(INM+1)
        PSPEC(INM)  =0.
        PSPEC(INM+1)=0.
      ENDDO
      DO JN=1,NLTN(NSMAX)-1
        IR=1
        II=IR+1
        POA(JN,IR)=0.0
        POA(JN,II)=0.0
      ENDDO
      DO JN=NLTN(KM)+1,NLED4
        IR=1
        II=IR+1
        POA(JN,IR)=0.0
        POA(JN,II)=0.0
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDSPB1AD
