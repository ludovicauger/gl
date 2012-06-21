      SUBROUTINE TGBSEC2(KSEC2,KLEN2,PSEC2,KLENR2,KUQUAD,KUDGL,KUDLON,
     &                   KUSMAX,KUSTTYP,PSTRET,PMUCEN,PLOCEN,KUHTYP,
     &                   KULOEN,KDIMLOEN,KUFLEV,PVALH,PVBH,KLEVMN,
     &                   KLEVMX,KULOUT)


      USE YOMCST   , ONLY : RPI

#ifdef DOC

!**** *TGBSEC2*   - Routine to translate grib section 2 into parameters for Arpege/Aladin/Ifs

!     Purpose.
!     --------
!           Initialize geometry of model

!**   Interface.
!     ----------
!        *CALL* *TGBSEC2*

!        Explicit arguments :
!        --------------------

!           KSEC2    : grib integer section 2
!           KLEN2    : dimension of KSEC2
!           PSEC2    : grib real section 2
!           KLENR2   : dimension of PSEC2
!           KUQUAD   : gaussian quadrature
!           KUDGL    : number of latitude
!           KUDLON   : max. number of longitude
!           KUSMAX   : truncation
!           KUSTTYP  : horizontal transformation indicator
!           PSTRET   : stretching factor
!           PMUCEN   : sine of the latitude of the pole of interest
!           PLOCEN   : longitude of the pole of interest
!           KUHTYP   : grid reduction indicator
!           KULOEN   : number of longitude rows for each latitude
!           KDIMLOEN : dimension of KULOEN
!           KUFLEV   : number of vertical levels
!           PVALH    : vertical function *A*
!           PVBH     : vertical function *B*
!           KLEVMN   : lower dimension of PVALH and PVBH
!           KLEVMX   : upper dimension of PVALH and PVBH
!           KULOUT   : output unit number

!        Implicit arguments :
!        --------------------
!          common YOMCST

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SUARG

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-04
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      INTEGER, INTENT(IN)  :: KLEN2, KLENR2, KDIMLOEN, KLEVMN, KLEVMX 
      INTEGER, INTENT(IN)  :: KULOUT, KSEC2(KLEN2)
      REAL,    INTENT(IN)  :: PSEC2(KLENR2)
      INTEGER, INTENT(OUT) :: KUQUAD, KUDGL, KUDLON, KUSMAX, KUSTTYP
      INTEGER, INTENT(OUT) :: KUHTYP, KULOEN(KDIMLOEN), KUFLEV
      REAL,    INTENT(OUT) :: PSTRET, PMUCEN, PLOCEN
      REAL,    INTENT(OUT) :: PVALH(KLEVMN:KLEVMX), PVBH(KLEVMN:KLEVMX) 

!      ----------------------------------------------------------------

!*       1.    HORIZONTAL DEFINITION
!              ---------------------

      IF    (KSEC2(1).EQ. 0) THEN      
      ELSEIF(KSEC2(1).EQ. 4) THEN      ! Gaussian latitude/longitude grid
        KUQUAD=1
        KUDGL =KSEC2(3)
        IF (KUDGL.GT.KDIMLOEN) THEN
          WRITE(KULOUT,*) ' KDIMLOEN IS UNDER-DIMENSIONNED !!' 
          WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR ' 
          CALL ABOR1('TGBSEC2: ABOR1 CALLED')
        ENDIF
        KUDLON=2*KSEC2(3)
        KUSMAX=-999
        KUSTTYP=1
        PSTRET=1.0
        PMUCEN=1.0
        PLOCEN=0.0
        IF(KSEC2(17).EQ.0) THEN
          KUHTYP=0
          DO JLON=1,KUDGL
            KULOEN(JLON)=KUDLON
          ENDDO
        ELSE
          KUHTYP=2
          DO JLON=1,KUDGL
            KULOEN(JLON)=KSEC2(22+JLON)
          ENDDO
        ENDIF
      ELSEIF(KSEC2(1).EQ.14) THEN      ! Rotated gaussian latitude/longitude grid
        KUQUAD=1
        KUDGL =KSEC2(3)
        IF (KUDGL.GT.KDIMLOEN) THEN
          WRITE(KULOUT,*) ' KDIMLOEN IS UNDER-DIMENSIONNED !!' 
          WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR ' 
          CALL ABOR1('TGBSEC2: ABOR1 CALLED')
        ENDIF
        KUDLON=2*KSEC2(3)
        KUSMAX=-999
        KUSTTYP=2
        PSTRET=1.0
        PMUCEN=SIN(KSEC2(15)*RPI/(1000.*180.))
        PLOCEN=KSEC2(16)*RPI/(1000.*180.)
        IF(KSEC2(17).EQ.0) THEN
          KUHTYP=0
          DO JLON=1,KUDGL
            KULOEN(JLON)=KUDLON
          ENDDO
        ELSE
          KUHTYP=2
          DO JLON=1,KUDGL
            KULOEN(JLON)=KSEC2(22+JLON)
          ENDDO
        ENDIF
      ELSEIF(KSEC2(1).EQ.24) THEN      ! Stretched gaussian latitude/longitude grid
        KUQUAD=1
        KUDGL =KSEC2(3)
        IF (KUDGL.GT.KDIMLOEN) THEN
          WRITE(KULOUT,*) ' KDIMLOEN IS UNDER-DIMENSIONNED !!' 
          WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR ' 
          CALL ABOR1('TGBSEC2: ABOR1 CALLED')
        ENDIF
        KUDLON=2*KSEC2(3)
        KUSMAX=-999                       
        KUSTTYP=1
        PSTRET=PSEC2(2)
        PMUCEN=1.0
        PLOCEN=0.0
        IF(KSEC2(17).EQ.0) THEN
          KUHTYP=0
          DO JLON=1,KUDGL
            KULOEN(JLON)=KUDLON
          ENDDO
        ELSE
          KUHTYP=2
          DO JLON=1,KUDGL
            KULOEN(JLON)=KSEC2(22+JLON)
          ENDDO
        ENDIF
      ELSEIF(KSEC2(1).EQ.34) THEN      ! Stretched and rotated gaussian latitude/longitude grid
        KUQUAD=1
        KUDGL =KSEC2(3)
        IF (KUDGL.GT.KDIMLOEN) THEN
          WRITE(KULOUT,*) ' KDIMLOEN IS UNDER-DIMENSIONNED !!' 
          WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR ' 
          CALL ABOR1('TGBSEC2: ABOR1 CALLED')
        ENDIF
        KUDLON=2*KSEC2(3)
        KUSMAX=-999
        KUSTTYP=2
        PSTRET=PSEC2(2)
        PMUCEN=SIN(KSEC2(15)*RPI/(1000.*180.))
        PLOCEN=KSEC2(16)*RPI/(1000.*180.)
        IF(KSEC2(17).EQ.0) THEN
          KUHTYP=0
          DO JLON=1,KUDGL
            KULOEN(JLON)=KUDLON
          ENDDO
        ELSE
          KUHTYP=2
          DO JLON=1,KUDGL
            KULOEN(JLON)=KSEC2(22+JLON)
          ENDDO
        ENDIF
      ELSEIF(KSEC2(1).EQ.50) THEN      ! Spherical harmonic coefficients
        KUQUAD=-999
        KUDGL =-999
        KUDLON=-999
        KUSMAX=KSEC2(2)
        KUSTTYP=1
        PSTRET=1.0
        PMUCEN=1.0
        PLOCEN=0.0
        KUHTYP=-999
      ELSEIF(KSEC2(1).EQ.60) THEN      ! Rotated spherical harmonic coefficients
        KUQUAD=-999
        KUDGL =-999
        KUDLON=-999
        KUSMAX=KSEC2(2)
        KUSTTYP=2
        PSTRET=1.0
        PMUCEN=SIN(KSEC2(15)*RPI/(1000.*180.))
        PLOCEN=KSEC2(16)*RPI/(1000.*180.)
        KUHTYP=-999
      ELSEIF(KSEC2(1).EQ.70) THEN     ! Stretched spherical harmonic coefficients
        KUQUAD=-999
        KUDGL =-999
        KUDLON=-999
        KUSMAX=KSEC2(2)                           
        KUSTTYP=1
        PSTRET=PSEC2(2)
        PMUCEN=1.0
        PLOCEN=0.0
        KUHTYP=-999
      ELSEIF(KSEC2(1).EQ.80) THEN    ! Stretched and rotated spherical harmonic coefficients
        KUQUAD=-999
        KUDGL =-999
        KUDLON=-999
        KUSMAX=KSEC2(2)
        KUSTTYP=2
        PSTRET=PSEC2(2)
        PMUCEN=SIN(KSEC2(15)*RPI/(1000.*180.))
        PLOCEN=KSEC2(16)*RPI/(1000.*180.)
        KUHTYP=-999
      ELSE
      ENDIF

!*       2.    VERTICAL DEFINITION
!              -------------------

      KUFLEV=KSEC2(12)/2-1
      IF (KUFLEV.GT.KLEVMX) THEN
        WRITE(KULOUT,*) ' KLEVMX IS UNDER-DIMENSIONNED !!' 
        WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR ' 
        CALL ABOR1('TGBSEC2: ABOR1 CALLED')
      ENDIF
      IF (KLEVMN.NE.0) THEN
        WRITE(KULOUT,*) ' INTERNAL ERROR ON KLEVMN ' 
        CALL ABOR1('TGBSEC2: ABOR1 CALLED')
      ENDIF
      DO JLEV=0,KUFLEV
        PVALH(JLEV)=PSEC2(JLEV+11)
        PVBH (JLEV)=PSEC2(JLEV+11+KUFLEV+1)
      ENDDO

      RETURN
      END SUBROUTINE TGBSEC2
      
