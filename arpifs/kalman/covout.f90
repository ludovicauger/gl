      SUBROUTINE COVOUT(KLUN,CDCOM,KDATE,PGDPT)

!**** *COVOUT*  - Write a grid point field on disk in ascii

!     Purpose.
!     --------
!           Check Kalman Filter prediction on workstation

!**   Interface.
!     ----------
!        *CALL* *COVCHAZ(KLUN,CDCOM,KDATE,PGDPT:input)

!     Explicit arguments :
!     --------------------
!        KLUN logical unit
!        CDCOM*30 character : title
!        KDATE integer : date
!        PGDPT(NDLON,NDGL) : gridpoint field

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!        Write in easy-to-edit fashion

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-05-27 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)
      REAL PGDPT(NDLON,NDGL)
      CHARACTER CDCOM*30,CLCOM*30
!     --------------------------------------------------------------

!*    1. Space Transform & Write Field.
!        ------------------------------

      CLCOM=CDCOM//'                                      '
      WRITE(NULOUT,*) ' WRITING Z500 FIELD ON UNIT ',KLUN
      WRITE(NULOUT,*) '   WITH COMMENT : ',CLCOM
      WRITE(KLUN,*) '-----------------------------------'
      WRITE(KLUN,*) CLCOM
      WRITE(KLUN,*) KDATE
      WRITE(KLUN,*) NDLON,NDGL
      WRITE(KLUN,*) ((PGDPT(J1,J2),J1=1,NDLON),J2=1,NDGL)

      RETURN
      END SUBROUTINE COVOUT
