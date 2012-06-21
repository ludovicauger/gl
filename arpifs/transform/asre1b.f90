      SUBROUTINE ASRE1B(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &                  PAOA,PSOA,PGPB,PBUF)

      USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NLEI3    ,NSTALB   ,
     &            NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NDGLU
      USE YOMGT0B  , ONLY : NPNTGTB1
      USE YOMMP    , ONLY : NPROCL

#ifdef DOC

!**** *ASRE1B* - Recombine antisymmetric and symmetric parts

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!        *CALL* *ASRE1B(..)

!        Explicit arguments :  LDIO - IO scheme or not (input-c)
!        -------------------   KFIELD - number of fields (input-c)
!                              KSTAB  - start adresses in fourier buf (input-c)
!                              KLENB  - first dimension of IO buffer (input-c)
!                              KLENGPB - length of fourier buffer (input-c)
!                              KM - zonal wavenumber(input-c) 
!                              KMLOC - local version of KM (input-c)
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM (input)
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM (input)
!                              PGPB - fourier buffer (output)
!                              PBUF  - IO buffer (output)
!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 93-05-25 M.Hamrud (optimization)
!        Modified : 95-10-01 MPP Group: Support for distributed memory
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      LOGICAL, INTENT(IN) :: LDIO
      INTEGER, INTENT(IN) :: KFIELD,KLENB,KLENGPB,KM,KMLOC
      INTEGER, INTENT(IN) :: KSTAB(NSTALB:NSTAUB)
      REAL, INTENT(IN)    :: PSOA(0:NLEI3,2*KFIELD)
      REAL, INTENT(IN)    :: PAOA(0:NLEI3,2*KFIELD)
      REAL, INTENT(OUT)   :: PGPB(:)
      REAL, INTENT(OUT)   :: PBUF(KLENB,NDGLG)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.    RECOMBINATION  OF SYMMETRIC AND ANTSYMMETRIC PARTS.
!              ---------------------------------------------------
      ISL = MAX(NDGNH-NDGLU(KM)+1,1)

!*       1.1      RECOMBINE (NON-MESSAGE PASSING VERSION)

      IF (.NOT.LMESSP) THEN
        IOFF = KLENB*KM
        DO JGL=ISL,NDGNH
          IGLS = NDGLG+1-JGL
          IN = KSTAB(JGL )+IOFF
          IS = KSTAB(IGLS)+IOFF
!OCL      NOVREC
          DO JFLD=1,2*KFIELD
            IF (LDIO) THEN
              PBUF(JFLD,JGL ) = PAOA(JGL,JFLD)+PSOA(JGL,JFLD)
              PBUF(JFLD,IGLS) = PSOA(JGL,JFLD)-PAOA(JGL,JFLD)
            ELSE
              PGPB(IN+JFLD) = PAOA(JGL,JFLD)+PSOA(JGL,JFLD)
              PGPB(IS+JFLD) = PSOA(JGL,JFLD)-PAOA(JGL,JFLD)
            ENDIF
          ENDDO
        ENDDO

!*       1.2      RECOMBINE (MESSAGE PASSING VERSION)

      ELSE
        DO JGL=ISL,NDGNH
          IPROC = NPROCL(JGL)
          ISTAN = (KSTAB(IPROC) + NPNTGTB1(KMLOC,JGL))*2*KFIELD
          JGLS = NDGLG+1-JGL
          IPROCS = NPROCL(JGLS)
          ISTAS = (KSTAB(IPROCS) + NPNTGTB1(KMLOC,JGLS))*2*KFIELD
!OCL      NOVREC
          DO JFLD=1,2*KFIELD
            PGPB(ISTAN+JFLD) = PAOA(JGL,JFLD)+PSOA(JGL,JFLD)
            PGPB(ISTAS+JFLD) = PSOA(JGL,JFLD)-PAOA(JGL,JFLD)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ASRE1B
