      SUBROUTINE VDTUV(KM,KFIELD,PEPSNM,PVOR,PDIV,PU,PV)


      USE YOMDIM   , ONLY : NSMAX    ,NTMAX    ,NLEI1
      USE YOMLAP   , ONLY : RLAPIN   ,RN

#ifdef DOC

!**** *VDTUV* - Compute U,V in  spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the winds
!        from vorticity and divergence.

!**   Interface.
!     ----------
!        CALL VDTUV(...)

!        Explicit arguments :  KM -zonal wavenumber (input-c)
!        --------------------  KFIELD - number of fields (input-c)
!                              PEPSNM - REPSNM for wavenumber KM (input-c)
!                              PVOR(NLEI1,2*KFIELD) - vorticity (input)
!                              PDIV(NLEI1,2*KFIELD) - divergence (input)
!                              PU(NLEI1,2*KFIELD)   - u wind (output)
!                              PV(NLEI1,2*KFIELD)   - v wind (output)
!        Organisation within NLEI1:
!        NLEI1 = NSMAX+4+mod(NSMAX+4+1,2)
!                        overdimensioning
!        1        : n=NSMAX+2
!        2        : n=NSMAX+1
!        3        : n=NSMAX
!        .        :
!        .        :
!        NSMAX+3  : n=0
!        NSMAX+4  : n=-1

!        Implicit arguments :  Eigenvalues of inverse Laplace operator
!        --------------------  from YOMLAP

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER, INTENT(IN) :: KM,KFIELD
      REAL, INTENT(IN)    :: PEPSNM(0:NTMAX+2)
      REAL, INTENT(IN)    :: PVOR(NLEI1,2*KFIELD),PDIV(NLEI1,2*KFIELD)
      REAL, INTENT(OUT)   :: PU  (NLEI1,2*KFIELD),PV  (NLEI1,2*KFIELD)


!     ------------------------------------------------------------------

!*       1.    COMPUTE U V FROM VORTICITY AND DIVERGENCE.
!              ------------------------------------------

      ZKM = KM

!*       1.1      U AND V (KM=0) .

      IF(KM.EQ.0) THEN
        DO JN=KM,NSMAX+1
          IJ = NSMAX+3-JN
          DO J=1,KFIELD
            IR = 2*J-1
            PU(IJ,IR) = +
     &       RN(JN-1)*PEPSNM(JN)*RLAPIN(JN-1)*PVOR(IJ+1,IR)-
     &       RN(JN+2)*PEPSNM(JN+1)*RLAPIN(JN+1)*PVOR(IJ-1,IR)
            PV(IJ,IR) = -
     &       RN(JN-1)*PEPSNM(JN)*RLAPIN(JN-1)*PDIV(IJ+1,IR)+
     &       RN(JN+2)*PEPSNM(JN+1)*RLAPIN(JN+1)*PDIV(IJ-1,IR)
          ENDDO
        ENDDO

!*       1.2      U AND V (KM!=0) .

      ELSE
        DO JN=KM,NSMAX+1
          IJ = NSMAX+3-JN
!DIR$ IVDEP
!OCL NOVREC
          DO J=1,KFIELD
            IR = 2*J-1
            II = IR+1
            PU(IJ,IR) = -ZKM*RLAPIN(JN)*PDIV(IJ,II)+
     &       RN(JN-1)*PEPSNM(JN)*RLAPIN(JN-1)*PVOR(IJ+1,IR)-
     &       RN(JN+2)*PEPSNM(JN+1)*RLAPIN(JN+1)*PVOR(IJ-1,IR)
            PU(IJ,II) = +ZKM*RLAPIN(JN)*PDIV(IJ,IR)+
     &       RN(JN-1)*PEPSNM(JN)*RLAPIN(JN-1)*PVOR(IJ+1,II)-
     &       RN(JN+2)*PEPSNM(JN+1)*RLAPIN(JN+1)*PVOR(IJ-1,II)
            PV(IJ,IR) = -ZKM*RLAPIN(JN)*PVOR(IJ,II)-
     &       RN(JN-1)*PEPSNM(JN)*RLAPIN(JN-1)*PDIV(IJ+1,IR)+
     &       RN(JN+2)*PEPSNM(JN+1)*RLAPIN(JN+1)*PDIV(IJ-1,IR)
            PV(IJ,II) = +ZKM*RLAPIN(JN)*PVOR(IJ,IR)-
     &       RN(JN-1)*PEPSNM(JN)*RLAPIN(JN-1)*PDIV(IJ+1,II)+
     &       RN(JN+2)*PEPSNM(JN+1)*RLAPIN(JN+1)*PDIV(IJ-1,II)
          ENDDO 
        ENDDO 
      ENDIF 

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE VDTUV



