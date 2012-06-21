      SUBROUTINE ASRETC1B(KM,LDIO,KFIELD,KNDGL,KNDGNH,KNDGSA,KNDGEN
     &                   ,KNDGLU,KNLEI3,KSTAB,KLENB,KLENGPB
     &                   ,PAOA,PSOA,PGPB,PBUF)
#ifdef DOC

!**** *ASRETC1B* - Recombine antisymmetric and symmetric parts
!                  Version of ASRE1B without common blocks, can be used
!                  for a geometry different from the model geometry.

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the transformed
!        variables.

!**   Interface.
!     ----------
!        *CALL* *ASRETC1B(..)

!        Explicit arguments :
!        --------------------

!          INPUT:
!            KM          - zonal wavenumber.
!            LDIO        - IO scheme or not.
!            KFIELD      - number of fields.
!            KNDGL       - number of Gaussian/Lobatto latitudes (not
!                          including extra-polar latitudes).
!            KNDGNH      - half of the even integer > or = the number
!                          of Gaussian/Lobatto latitudes.
!            KNDGSA      - lower bound for Gaussian/Lobatto latitudes.
!                          KNDGSA < or = 1.
!            KNDGEN      - upper bound for Gaussian/Lobatto latitudes.
!                          KNDGEN > or = KNDGL.
!            KNDGLU      - number of "north hemisphere" Gaussian/Lobatto
!                          latitudes where the zonal wavenumber KM is
!                          represented.
!            KNLEI3      - first dimension of PAOA and PSOA.
!                          currently equal to kndgnh+mod(kndgnh,2).
!            KSTAB       - start adresses in fourier buffer.
!            KLENB       - first dimension of IO buffer.
!            KLENGPB     - length of fourier buffer.
!            PAOA        - antisymmetric part of Fourier
!                          fields for zonal wavenumber KM.
!            PSOA        - symmetric part of Fourier
!                          fields for zonal wavenumber KM.

!          OUTPUT:
!            PGPB        - fourier buffer.
!            PBUF        - IO buffer.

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
!        Modified : AUGUST 96 by K. YESSAD:
!          - provisional duplication into ASRETC1B.
!          - put all necessary common variables into dummy arguments
!            to allow use of this routine with a truncation different
!            from the model one.
!          - rewriting according to F90 norms.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of obsolete comments about poles.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) :: KM
      LOGICAL,INTENT(IN) :: LDIO
      INTEGER,INTENT(IN) :: KFIELD
      INTEGER,INTENT(IN) :: KNDGL
      INTEGER,INTENT(IN) :: KNDGNH
      INTEGER,INTENT(IN) :: KNDGSA
      INTEGER,INTENT(IN) :: KNDGEN
      INTEGER,INTENT(IN) :: KNDGLU
      INTEGER,INTENT(IN) :: KNLEI3
      INTEGER,INTENT(IN) :: KSTAB(KNDGSA:KNDGEN)
      INTEGER,INTENT(IN) :: KLENB
      INTEGER,INTENT(IN) :: KLENGPB
      REAL,INTENT(IN) :: PAOA(0:KNLEI3,2*KFIELD)
      REAL,INTENT(IN) :: PSOA(0:KNLEI3,2*KFIELD)
!     OUTPUT:
      REAL,INTENT(OUT) :: PGPB(KLENGPB)
      REAL,INTENT(OUT) :: PBUF(KLENB,KNDGL)
!     Interface not yet coded.

!     ------------------------------------------------------------------

!*       1.    RECOMBINATION  OF SYMMETRIC AND ANTSYMMETRIC PARTS.
!              ---------------------------------------------------
      ISL=KNDGNH-KNDGLU+1
      ISL=MAX(ISL,1)

      IF(.NOT.LDIO) THEN

!*       1.1      RECOMBINE (NOT IO SCHEME)

        IOFF=KLENB*KM
        DO JGL=ISL,KNDGNH
          IGLS=KNDGL+1-JGL
          IN=KSTAB(JGL )+IOFF
          IS=KSTAB(IGLS)+IOFF
          DO JFLD=1,2*KFIELD
            PGPB(IN+JFLD)=PAOA(JGL,JFLD)+PSOA(JGL,JFLD)
            PGPB(IS+JFLD)=PSOA(JGL,JFLD)-PAOA(JGL,JFLD)
          ENDDO
        ENDDO

      ELSE

!*       1.2      RECOMBINE (IO SCHEME)

        DO JGL=ISL,KNDGNH
          IGLS=KNDGL+1-JGL
          DO JFLD=1,2*KFIELD
            PBUF(JFLD,JGL )=PAOA(JGL,JFLD)+PSOA(JGL,JFLD)
            PBUF(JFLD,IGLS)=PSOA(JGL,JFLD)-PAOA(JGL,JFLD)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ASRETC1B


