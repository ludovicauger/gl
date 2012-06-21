      SUBROUTINE GRNORMA (CDPREF,KLEV,CDSUFF,PREAL,KRD,KULOUT)

#ifdef DOC

!**** *GRNORMA*  - grid point norm on reduced grid for Arpege fields

!     PURPOSE.
!     --------
!        to print out the mean value of a field.

!**   INTERFACE.
!     ----------
!       *CALL* *GRNORMA*

!        EXPLICIT ARGUMENTS
!        --------------------
!           CDPREF : prefix of the field name
!           KLEV   : vertical level
!           CDSUFF : suffix of the field name
!           PREAL  : field array
!           KRD    : dimension of preal
!           KULOUT : output unit number

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-06-08
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*(*) CDPREF
      CHARACTER*(*) CDSUFF

      REAL PREAL(KRD) 

!*       1. PRINT OUT MEAN VALUE
!           --------------------

      ZMEAN=SSUM(KRD,PREAL,1)/REAL(KRD)
      IF (CDPREF(1:2).EQ.'S ') THEN
        WRITE(UNIT=KULOUT,FMT='(''GRNORMA '',A,I3.3,A,'' : '',E21.15)')
     &   CDPREF,KLEV,CDSUFF,ZMEAN
      ELSE
        WRITE(UNIT=KULOUT,FMT='(''GRNORMA '',A,A,'' : '',E21.15)')
     &   CDPREF,CDSUFF,ZMEAN
      ENDIF

      RETURN
      END SUBROUTINE GRNORMA


