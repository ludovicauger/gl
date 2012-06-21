      SUBROUTINE LEDIRAD(KM,KFC,PAIA,PSIA,POA1,PLEPO)

!**** *LEDIRAD* - Direct Legendre transform.

!     Purpose.
!     --------
!        Direct Legendre tranform of state variables.

!**   Interface.
!     ----------
!        CALL LEDIRAD(KM,PAIA,PSIA,POA1,PLEPO)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFC - number of field to transform
!                              PAIA - antisymmetric part of Fouri
!                              fields for zonal wavenumber KM
!                              PSIA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              POA1 -  spectral
!                              fields for zonal wavenumber KM
!                              PLEPO - Legendre polonomials

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   MXMAOP - matrix multiply
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-01-28
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-04-05 D. Giard - truncation NTMAX
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGNH    ,NTMAX    ,NLED1    ,NLED3    ,
     &            NLED4
      USE YOMGEM   , ONLY : NDGLU

      IMPLICIT LOGICAL (L)
      REAL PSIA(0:NLED1,KFC),   PAIA(0:NLED1,KFC)
      REAL PLEPO(NLED3,0:NLED1)
      REAL POA1(NLED4,KFC)

!     ------------------------------------------------------------------

!*       1.       PERFORM LEGENDRE TRANFORM.
!                 --------------------------

!*       1.1      PREPARATIONS.

      IA=1+MOD(NTMAX-KM+2,2)
      IS=1+MOD(NTMAX-KM+1,2)
      ILA=(NTMAX-KM+2)/2
      ILS=(NTMAX-KM+3)/2
      ISL=MAX(NDGNH-NDGLU(KM)+1,1)
      ILED1P1=NLED1+1

      IF(KM.EQ.0)THEN
        ISKIP=2
        IFC=KFC/2
        DO J1=2,KFC,2
          DO JGL=ISL,NDGNH
            PSIA(JGL,J1)=0.
            PAIA(JGL,J1)=0.
          ENDDO
        ENDDO
      ELSE
        ISKIP=1
        IFC=KFC
      ENDIF


!*       1.2      ANTISYMMETRIC PART.

      IDGLU=MIN(NDGNH,NDGLU(KM))
      CALL MXMAOP(PLEPO(IA,ISL),NLED3,2,POA1(IA,1),2,NLED4*ISKIP
     &    ,PAIA(ISL,1),1,ILED1P1*ISKIP,IDGLU,ILA,IFC)

!*       1.3      SYMMETRIC PART.

      CALL MXMAOP(PLEPO(IS,ISL),NLED3,2,POA1(IS,1),2,NLED4*ISKIP
     &    ,PSIA(ISL,1),1,ILED1P1*ISKIP,IDGLU,ILS,IFC)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LEDIRAD

