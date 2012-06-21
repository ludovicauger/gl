      SUBROUTINE PRLE1(KM,PLEPO,PLPBUF)


      USE YOMDIM   , ONLY : NDGNH    ,NSMAX    ,NTMAX    ,NLEI3    ,
     &            NLEI4
      USE YOMCT0   , ONLY : LIOLPOL
      USE YOMLEG   , ONLY : RPNM     ,NPMS
      USE YOMIOS   , ONLY : NIOLPOL  ,NBLIOLP  ,NIOBFLP
      USE YOMGEM   , ONLY : NDGLU

#ifdef DOC

!**** *PRLE1* - Prepare Legendre polonomials for inverse tranform.

!     Purpose.
!     --------
!        Copy the the Legendre polynomials for
!     specific zonal wavenumber KM to work arrays.

!**   Interface.
!     ----------
!        CALL PRLE1(...)

!        Explicit arguments :  KM - zonal wavenumber
!        -------------------   PLEPO - Legendre polonomial for zonal
!                                      wavenumber KM
!                              PLPBUF - IO buffer

!        Implicit arguments :  Common YOMLEG
!        --------------------

!     Method.
!     -------

!     Externals.   MIOREAD - read routine from MIO package
!     ----------   MIODONE - MIO package

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-27
!        Modified : 91-03-01 Mats Hamrud - Introduction of IO-scheme
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-03-19 D. Giard - NPM --> NPMS
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER, INTENT(IN) :: KM
      REAL, INTENT(OUT) :: PLEPO(0:NLEI3,NLEI4)
      REAL PLPBUF(NBLIOLP,NIOBFLP)

!     ------------------------------------------------------------------

!*       1.       COPY LEGENDRE POLONOMIALS.
!                 --------------------------

      ISL = MAX(NDGNH-NDGLU(KM)+1,1)

      IF (.NOT.LIOLPOL) THEN

        DO JN=1,NSMAX-KM+2
          DO JGL=ISL,NDGNH
            PLEPO(JGL,JN) = RPNM(JGL,NPMS(KM)+JN)
          ENDDO
        ENDDO


!     ------------------------------------------------------------------

!*       2.       READ LEGENDRE POLONOMIALS.
!                 --------------------------

      ELSE
        ILEN = 0
        IBUF = 0
        IREC = KM+1
        CALL MIOREAD(NIOLPOL,IREC,ILEN,IBUF,'WAIT')

!*       2.1      COPY INTO WORK SPACE.

        IC = (NTMAX-NSMAX)*(NDGNH-ISL+1)
        DO JN=1,NSMAX-KM+2
          DO JGL=ISL,NDGNH
            IC = IC+1
            PLEPO(JGL,JN) = PLPBUF(IC,IBUF)
          ENDDO
        ENDDO
        ICOUNT = MIODONE(NIOLPOL,IREC)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRLE1
