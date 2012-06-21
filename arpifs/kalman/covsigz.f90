      SUBROUTINE COVSIGZ(PGDPT)

!**** *COVSIGZ*  - Extracts the standard height error field from RCOVK

!     Purpose.
!     --------
!           Kalman Filter output

!**   Interface.
!     ----------
!        *CALL* *COVSIGZ(PGDPT:output)

!     Explicit arguments :
!     --------------------
!        PGDPT(NDLON,NDGL) standard height error (meters)

!     Implicit arguments :
!     --------------------
!        RCOVK input spectral vorticity matrix

!     Method.
!     -------
!        1. Save RCOVK on disk
!        2. Convert RCOVK into spectral geopotential
!        3. Convert RCOVK into ZPDG gridpoint matrix,extract diagonal
!        4. Check positiveness
!        5. Print zonal mean,min,max
!        6. Recover initial matrix

!     Externals.
!     ----------
!        KCOVSPRE,BALAD.

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-11 Francois Bouttier
!        Modified 94-09-06 F.Bouttier   update interface with BALAD
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSEFRE
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR5
      USE YOMCVA   , ONLY : RCOVK
      USE YOMLAP   , ONLY : NASN0
      USE YOMGC    , ONLY : GELAT
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMGEM   , ONLY : NSTAGP

      IMPLICIT LOGICAL(L)
      REAL PGDPT(NDLON,NDGL)
      REAL ZVOR(NSEFRE),ZZ(NSEFRE)
      REAL ZPDG(NDLON,NDGL,NDLON,NDGL)

!*    1. Initializations.
!        ----------------

      WRITE(NULOUT,*) 'EXTRACTING HEIGHT STANDARD ERROR FROM RCOVK'
      CLOSE(NULUSR5)
      OPEN(NULUSR5,FORM='UNFORMATTED')
      WRITE(NULUSR5) RCOVK

!*    2. Matrix balance.
!        ---------------

      DO J1=1,NSEFRE
        DO J2=1,NSEFRE
          ZVOR(J2)=RCOVK(J1,J2)
        ENDDO
        CALL BALAD(.FALSE.,1./RG,1,NSMAX,NASN0,NSEFRE,ZVOR,ZZ)
        DO J2=1,NSEFRE
          RCOVK(J1,J2)=ZZ(J2)
        ENDDO
      ENDDO

      DO J1=1,NSEFRE
        DO J2=1,NSEFRE
          ZVOR(J2)=RCOVK(J2,J1)
        ENDDO
        CALL BALAD(.FALSE.,1./RG,1,NSMAX,NASN0,NSEFRE,ZVOR,ZZ)
        DO J2=1,NSEFRE
          RCOVK(J2,J1)=ZZ(J2)
        ENDDO
      ENDDO

!*    3. Extract diagonal in physical space
!        ----------------------------------

      CALL COVSPRE(ZPDG)
      DO JLON=1,NDLON
        DO JGL=1,NDGL
          PGDPT(JLON,JGL)=ZPDG(JLON,JGL,JLON,JGL)
        ENDDO
      ENDDO

!*    4. Check positiveness
!        ------------------

      JNEG=0
      DO JLON=1,NDLON
        DO JGL=1,NDGL
          IF (PGDPT(JLON,JGL).LE.0.) THEN
            JNEG=JNEG+1
            IF (JNEG.LT.20) THEN
              WRITE(NULOUT,*)'WARNING : NEG. VARIANCE AT (',JLON,',',
     &         JGL,')'
              WRITE(NULOUT,*)'         HAS BEEN RESET TO ZERO'
            ENDIF
            IF (JNEG.EQ.20) WRITE(NULOUT,*) '  ETC...   ETC...'
            PGDPT(JLON,JGL)=0.
          ELSE
            PGDPT(JLON,JGL)=SQRT(PGDPT(JLON,JGL))
          ENDIF
        ENDDO
      ENDDO

!*    5. Print zonal mean,min,max
!        ------------------------

      WRITE(NULOUT,*) ' ZONAL MEAN OF STD ERROR FIELD :'
      WRITE(NULOUT,*)'         LAT        MEAN        MIN         MAX'
      DO JGL=1,NDGL
        ZMEA=0.
        ZMIN=HUGE(ZMIN)
        ZMAX=-HUGE(ZMIN)
        DO JLON=1,NDLON
          ZMEA=ZMEA+PGDPT(JLON,JGL)
          IF (PGDPT(JLON,JGL).LT.ZMIN) ZMIN=PGDPT(JLON,JGL)
          IF (PGDPT(JLON,JGL).GT.ZMAX) ZMAX=PGDPT(JLON,JGL)
        ENDDO
        ZMEA=ZMEA/REAL(NDLON)
        WRITE(NULOUT,503) GELAT(1+NSTAGP(JGL))*180./RPI,ZMEA,ZMIN,ZMAX
      ENDDO
503   FORMAT(1X,4(1X,F12.4))

!*    6. Recover initial RCOVK
!        ---------------------

      WRITE(NULOUT,*) 'RECOVERING PREVIOUS RCOVK FROM NULUSR5'
      REWIND(NULUSR5)
      READ(NULUSR5) RCOVK
      CLOSE(NULUSR5)

      RETURN
      END SUBROUTINE COVSIGZ
