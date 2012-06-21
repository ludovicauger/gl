      SUBROUTINE SUNMEN(KSMAX,KHTYP,KDGL,KLOEN,PSQM2,KDGSA,KDGEN,LDPOLE,
     &                  KMEN,PNLGINC)

#ifdef DOC

!**** *SUNMEN*  - Initialize maximum zonal wave number for each latitude

!     Purpose.
!     --------
!           Initialize maximum zonal wave number for each latitude

!**   Interface.
!     ----------
!        *CALL* *SUNMEN( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!               KSMAX : truncation
!               KHTYP : regular or reduced grid
!               KDGL  : number of latitudes
!               KLOEN : number of points on each latitude row
!               PSQM2 : square root of 1-Mu**2
!               KDGSA : first bound of arrays KLOEN,PSQM2
!               KDGEN : last bound of arrays KLOEN,PSQM2
!               LDPOLE: poles computed or not.
!               PNLGINC : increment to get non-linear grid 
!        OUTPUT :
!               KMEN  : maximum zonal wave number for each latitude

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        none.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 94-04-29 from SUGEM1
!        Modified by M. Tolstykh: 94-08-31 Set-up for CUD interpolation
!        Modified by K. YESSAD (MARCH 1995): Extra-latitudes computations
!                 according to value of NDGSUR and LDPOLE only.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      INTEGER KLOEN(KDGSA:KDGEN), KMEN(KDGSA:KDGEN)
      REAL PSQM2(KDGSA:KDGEN)
      REAL ZSQM2(KDGSA:KDGEN)
!     ------------------------------------------------------------------

!*       1.    Initialize KMEN for regular grid
!              --------------------------------

      IF(KHTYP.EQ.0)THEN
        DO JGL=KDGSA,KDGEN
          KMEN (JGL)=KSMAX
        ENDDO
      ENDIF

!*       2.    Initialize KMEN for reduced grid
!              --------------------------------


      IF(KHTYP.NE.0)THEN

        IDGNH=(KDGL+1)/2
        DO JGL=KDGSA,KDGEN
          ZSQM2(JGL)=PSQM2(JGL)*PNLGINC
        ENDDO

!        Northern hemisphere :
        KMEN(1)=MIN(KSMAX,
     &   INT(REAL(KLOEN(1)-1)/(2.+ZSQM2(1))))
        DO JGL=2,IDGNH
          KMEN(JGL)=MIN(KSMAX,MAX(KMEN(JGL-1),
     &     INT(REAL(KLOEN(JGL)-1)/(2.+ ZSQM2(JGL)))))
        ENDDO
!        Southern hemisphere :
        KMEN(KDGL)=MIN(KSMAX,
     &   INT(REAL(KLOEN(KDGL)-1)/(2.+ZSQM2(KDGL))))
        DO JGL=KDGL-1, IDGNH+1, -1
          KMEN(JGL)=MIN(KSMAX,MAX(KMEN(JGL+1),
     &     INT(REAL(KLOEN(JGL)-1)/(2.+ ZSQM2(JGL)))))
        ENDDO
!        Extra latitudes :
        IF (KDGSA.LE.-1) THEN
          IDGSUR=KDGEN-KDGL
          IF(LDPOLE)THEN
            KMEN( 0)=KMEN(1)
            KMEN(KDGL+1)=KMEN(KDGL)
!DIR$ IVDEP
!OCL NOVREC
            DO JGLSUR=2,IDGSUR
              KMEN(1-JGLSUR)=KMEN(JGLSUR-1)
            ENDDO
!DIR$ IVDEP
!OCL NOVREC
            DO JGLSUR=2,IDGSUR
              KMEN(KDGL+JGLSUR)=KMEN(KDGL+2-JGLSUR)
            ENDDO
          ELSE
!DIR$ IVDEP
!OCL NOVREC
            DO JGLSUR=1,IDGSUR
              KMEN(1-JGLSUR)=KMEN(JGLSUR)
            ENDDO
!DIR$ IVDEP
!OCL NOVREC
            DO JGLSUR=1,IDGSUR
              KMEN(KDGL+JGLSUR)=KMEN(KDGL+1-JGLSUR)
            ENDDO
          ENDIF
        ENDIF

      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUNMEN


