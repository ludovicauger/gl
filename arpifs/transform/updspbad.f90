      SUBROUTINE UPDSPBAD(KM,KFIRST,KLAST,POA,PSPEC)

      USE YOMDIM   , ONLY : NSMAX    ,NLED4
      USE YOMLAP   , ONLY : NLTN     ,NASM0

#ifdef DOC

!**** *UPDSPBAD* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        To update a spectral array for a fixed zonal wave-number
!        from values in POA.

!**   Interface.
!     ----------
!        CALL UPDSPBAD(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
!                              KFIELD - number of fields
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
!        L. Isaksen : 96-02-20 Adapted for Message Passing
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN)    :: KM,KFIRST,KLAST
      REAL   ,INTENT(OUT)   :: POA(NLED4,2*(KLAST-KFIRST+1))
      REAL   ,INTENT(INOUT) :: PSPEC(:,:)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------

      DO JN=NLTN(NSMAX),NLTN(KM)
        INM=NASM0(KM)+(NLTN(JN)-KM)*2
!DIR$ IVDEP
!OCL NOVREC
        DO JFLD=KFIRST,KLAST
          IR=2*(JFLD-KFIRST)+1
          II=IR+1
          POA(JN,IR)=PSPEC(JFLD,INM)
          POA(JN,II)=PSPEC(JFLD,INM+1)
          PSPEC(JFLD,INM)  =0.
          PSPEC(JFLD,INM+1)=0.
        ENDDO
      ENDDO
      DO JN=1,NLTN(NSMAX)-1
        DO JFLD=KFIRST,KLAST
          IR=2*(JFLD-KFIRST)+1
          II=IR+1
          POA(JN,IR)=0.0
          POA(JN,II)=0.0
        ENDDO
      ENDDO
      DO JN=NLTN(KM)+1,NLED4
        DO JFLD=KFIRST,KLAST
          IR=2*(JFLD-KFIRST)+1
          II=IR+1
          POA(JN,IR)=0.0
          POA(JN,II)=0.0
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDSPBAD
